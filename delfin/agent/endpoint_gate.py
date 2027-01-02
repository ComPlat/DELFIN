"""A host-wide, per-endpoint limit on concurrent model requests.

Problem measured in a 60-agent run (2026-10): many DELFIN processes on one
host called the same model endpoint (the KIT toolbox) independently.
Together they exceeded its capacity: requests waited 600 s without a byte
("No byte from the endpoint in 600 s"), some ended in errors, and every
process retried on its own, which made the congestion worse. Nothing in
DELFIN coordinated requests across sessions or processes.

The gate is a counting semaphore over FILE LOCKS, not a threads lock:

    <runtime_dir>/endpoint_gates/<key>/
        slot-0 .. slot-N     flock'd for the lifetime of the holder;
                             released automatically when the process dies
        state.json           the adaptive limit (written atomically)
        state.lock           flock serialising limit updates

The runtime directory is the service's own (delfin.agent.service.rundir:
/tmp/delfin-<uid>, 0700, refused if it is not safely the user's own), so
every DELFIN process of the user shares it and no other user can touch it.
A slot's flock is held by an open file descriptor; the kernel releases it
when the process dies -- crashed or killed, there is nothing to leak and
no stale-holder sweep to run.

The limit is adaptive (AIMD) and SHARED, per (endpoint, model): every
process reads the current limit before it waits and updates it after a
result.

    start   agent.endpoint_max_concurrency (default 16; 0 disables the gate)
            is the TOTAL cap of one endpoint: how many concurrent requests
            may hit it at all, across every model behind it.
    halve   an HTTP 429, a 503, or a request that saw no first byte within
            the stall timeout (the "no byte from the endpoint" deadline).
            Each (endpoint, model) halves ONLY its OWN limit, so a slow
            model (GLM: first byte often minutes) stops throttling the fast
            ones (DeepSeek, Mistral) behind the same endpoint. ONE halving
            per burst: signals within _HALVE_COOLDOWN_S of the last halving
            were sent under the old limit and answer the same overload, so
            they reset the climb but do not halve again. A storm that
            outlasts the window halves once per window, down to the floor.
    floor   :func:`halving_floor`: one slot above the headless floor
            (``agent.endpoint_headless_floor``, default 4), so headless runs
            keep that many slots beside the person's reserved one; never
            above half the configured maximum, never below 2.
    +1      (a) after _SUCCESS_RUN credits of answered requests (a quick
            one, first byte within _QUICK_SUCCESS_S, earns two; a slow one
            one; none while a burst window is open, none for a round that
            ended without an answer), OR (b) after _QUIET_RECOVER_S without a congestion signal
            -- time recovery, the safety net for load with few answers.
            Never above the configured maximum.

When per-model limits are on, every request ALSO takes one slot in the
endpoint's own gate (the total per-endpoint cap), so N models each at
their own high limit cannot together exceed the endpoint's total cap.

The gate never makes a request fail that would otherwise have succeeded:
every flock error, a missing runtime directory, a corrupt state file, any
unexpected exception disables the gate for that call (best effort, the
request goes out ungated).
"""

from __future__ import annotations

import errno
import json
import os
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Callable, Iterator, Optional

from . import file_lock

#: Default for ``agent.endpoint_max_concurrency``. Zero disables the gate.
DEFAULT_MAX_CONCURRENCY = 16

#: Credits of successful requests that raise the limit by one again. Every
#: answer without a congestion signal earns one, a quick one two: a thinking
#: model (GLM, first byte 30 s and more) never answers "quickly", and when
#: only quick answers counted its limit climbed by time alone, +1 per
#: _QUIET_RECOVER_S -- 52 min from 2 back to 28 (measured 2027-01-02).
_SUCCESS_RUN = 4

#: A first byte within this time counts as a quick success -- the endpoint
#: was not saturated while the request ran. Roughly half of the measured
#: KIT median first-token time (18.5 s, 2026-10-19).
_QUICK_SUCCESS_S = 10.0

#: After this long with no congestion signal the limit climbs by one again
#: (time-based additive increase). This is the recovery that works under
#: load, where no quick success ever occurs to trigger the run-based climb:
#: without it a limit halved while the endpoint stayed saturated never rose
#: again (measured 2026-10: KIT AIMD sat at 1 for hours).
_QUIET_RECOVER_S = 120.0

#: How long a halved shared limit counts as "this endpoint is congested"
#: without a fresh congestion signal. The limit only climbs again when a
#: REQUEST comes back (quick-run or quiet-period climb in _note_result), so
#: an endpoint that goes idle after a 429 burst kept its halved limit -- and
#: is_congested kept answering True for it -- indefinitely (measured
#: 2026-12-20, PR #1323: silent-round recovery stayed switched off on an
#: endpoint that had answered nothing for hours). Two quiet-recovery spells:
#: a busy endpoint re-stamps the window on every halve and on every +1
#: recovery, so only an endpoint nobody has used since the burst decays out.
#: Stated window, chosen from the module's own recovery cadence, not
#: measured against the provider's reset interval (which it does not expose).
_CONGESTION_DECAY_S = 2 * _QUIET_RECOVER_S

#: The halving floor of ONE (endpoint, model) limit. 2, not 1: a limit of 1
#: makes a whole model nearly unusable (one slow request queues everything
#: behind it) and the model never produces the quick success that climbs
#: back. 1 request at a time is also below a usable queue for any real
#: retry ladder.
_HALVING_FLOOR = 2

#: Default for ``agent.endpoint_headless_floor``: the headless slots a model
#: keeps however often it is halved. Headless requests never take slot-0, so
#: at the old floor of 2 every headless member of a model shared ONE slot and
#: queued for it up to _SLOT_WAIT_TIMEOUT_S (2027-01-02: 172 such timeouts,
#: about 43 member-hours, while the endpoint had answered with a 429 burst).
DEFAULT_HEADLESS_FLOOR = 4

#: One halving per burst of congestion signals. The requests in flight when
#: the first 429 came back were sent under the old limit; their 429s are the
#: same overload, not new evidence, and halving on each of them took a model
#: from 28 to 2 in one burst (28 -> 14 -> 7 -> 3 -> 2). One window is the
#: provider's own reset scale: Blablador's retry hint is 47-60 s, KIT counts
#: requests per minute. A storm that outlasts it halves again, once per
#: window, so a sustained overload still backs off to the floor.
_HALVE_COOLDOWN_S = 60.0

#: How long after a congestion signal no answer earns climb credit: one
#: quiet-recovery period, twice the halving window. Measured in the closed
#: loop (60 requests/min, 40 members): holding credit only for the 60 s of the
#: halving window still let the climb catch up between halvings (4 turns ran
#: their retry ladder to 7/7); at 120 s none did over five seeds.
_CREDIT_HOLD_S = _QUIET_RECOVER_S

#: How long one wait for a slot may park on the state lock before it gives
#: up and the request goes out ungated. A healthy holder holds it for
#: milliseconds; anything longer means the file is stuck (NFS hiccup) and
#: throttling the request would be worse than skipping the gate.
_STATE_LOCK_TIMEOUT_S = 5.0

#: Maximum wait for a free slot before raising :class:`SlotWaitTimeout`.
#: Generous on purpose: the point of the gate is that waiting here replaces
#: waiting inside the overloaded endpoint (which answered nothing for
#: 600 s in the measurement above). Still bounded, so a wedged endpoint
#: cannot hang a turn forever -- the request raises and the client's own
#: transient-retry ladder takes over.
_SLOT_WAIT_TIMEOUT_S = 900.0



def display_url(url: str) -> str:
    """``url`` without userinfo (``user:secret@``), for messages a user reads."""
    try:
        from urllib.parse import urlsplit, urlunsplit
        p = urlsplit(str(url or ""))
        host = p.hostname or ""
        if p.port:
            host = f"{host}:{p.port}"
        return urlunsplit((p.scheme, host, p.path, "", ""))
    except Exception:
        return ""

class SlotWaitCancelled(RuntimeError):
    """The wait for a slot was ended by its caller (``should_stop``): the
    person pressed Stop while the request still queued for the endpoint."""


class SlotWaitTimeout(RuntimeError):
    """No slot became free within :data:`_SLOT_WAIT_TIMEOUT_S`."""


# ---------------------------------------------------------------------------
# The state: where it lives, what it says
# ---------------------------------------------------------------------------

def gate_root() -> Optional[Path]:
    """The directory the gates live in, or None when there is none.

    The service runtime directory is shared by every DELFIN process of the
    user on this host -- that sharing is the whole point. Its ``ensure``
    refuses a directory that is not safely ours (rundir.UnsafeRuntimeDir);
    a refusal disables the gate rather than failing the request.
    """
    try:
        from .service.rundir import ensure_runtime_dir
        return ensure_runtime_dir() / "endpoint_gates"
    except Exception:
        return None


def _endpoint_key(base_url: str, model: str = "",
                  per_model: bool = False) -> str:
    """The key one limit is shared under: the endpoint's base URL, lower
    cased, with a scheme marker so ``http://a:1`` never collides with
    ``https://a:1``. With ``per_model`` the model joins it -- for
    endpoints that limit per model, not per endpoint."""
    # Only scheme, host, port and path: user info (a password in the URL),
    # query and fragment never become part of a file name.
    from urllib.parse import urlsplit
    raw = (base_url or "").strip()
    try:
        parts = urlsplit(raw)
        if parts.scheme and parts.hostname:
            host = parts.hostname + (f":{parts.port}" if parts.port else "")
            raw = f"{parts.scheme}://{host}{parts.path}"
        else:
            raw = raw.split("?", 1)[0].split("#", 1)[0].rsplit("@", 1)[-1]
    except ValueError:
        raw = raw.split("?", 1)[0].split("#", 1)[0].rsplit("@", 1)[-1]
    u = raw.lower().rstrip("/")
    if not u:
        return ""
    key = u.replace("://", "_")
    safe = "".join(c if c.isalnum() or c in "-._" else "_" for c in key)
    if per_model:
        safe += "@" + "".join(
            c if c.isalnum() or c in "-._" else "_" for c in (model or ""))
    # Long keys overflow filename limits (255); a checksum suffix keeps
    # them unique. A checksum, not a cryptographic hash: it protects
    # nothing, it only tells two long keys apart.
    if len(safe) > 160:
        import zlib
        digest = f"{zlib.crc32(safe.encode('utf-8')) & 0xffffffff:08x}"
        safe = safe[:140] + "-" + digest
    return safe


def _agent_int(key: str, env: str, default: int) -> int:
    """``agent.<key>`` from the user's settings, overridden by ``env``.
    Missing -> ``default``; a non-number never raises."""
    value = default
    try:
        from delfin.user_settings import load_settings
        raw = ((load_settings() or {}).get("agent") or {}).get(key)
        if isinstance(raw, (int, float)) and not isinstance(raw, bool):
            value = int(raw)
    except Exception:
        pass
    try:
        got = os.environ.get(env, "")
        if got.strip():
            value = int(float(got))
    except (TypeError, ValueError):
        pass
    return value


def _config_limit() -> int:
    """``agent.endpoint_max_concurrency`` from the user's settings.
    Zero or missing -> the default; a non-number never raises."""
    return _agent_int("endpoint_max_concurrency",
                      "DELFIN_ENDPOINT_MAX_CONCURRENCY", DEFAULT_MAX_CONCURRENCY)


def halving_floor(config: Optional[int] = None) -> int:
    """The lowest limit a halving leaves one (endpoint, model) at.

    ``agent.endpoint_headless_floor`` headless slots plus the person's
    reserved slot-0 -- but never above HALF the configured maximum, so a
    small cap can still back off once, and never below :data:`_HALVING_FLOOR`.
    The floor only bounds the per-model limit: every request also takes a
    slot in the endpoint's total-cap gate, which stays at the configured
    maximum, so a floor can never put more requests on an endpoint than the
    person allowed it.
    """
    config = _config_limit() if config is None else int(config)
    headless = max(1, _agent_int("endpoint_headless_floor",
                                 "DELFIN_ENDPOINT_HEADLESS_FLOOR",
                                 DEFAULT_HEADLESS_FLOOR))
    return max(_HALVING_FLOOR, min(headless + 1, config // 2))


def _read_state(dirpath: Path) -> dict:
    try:
        return json.loads((dirpath / "state.json").read_text())
    except (OSError, ValueError):
        return {}


def _write_state(dirpath: Path, state: dict) -> None:
    """Atomically replace the state file: a reader sees the old limit or
    the new one, never a torn file."""
    try:
        from . import state_paths
        state_paths.write_text_atomic(
            dirpath / "state.json",
            json.dumps(state, indent=2))
    except Exception:
        pass


def _FileLock(path: Path) -> file_lock.DeadlineLock:
    """The state file's lock: :class:`file_lock.DeadlineLock` with this
    module's deadline, read when the lock is taken (a test or a caller
    that changes :data:`_STATE_LOCK_TIMEOUT_S` is honoured)."""
    return file_lock.DeadlineLock(path, _STATE_LOCK_TIMEOUT_S)


# ---------------------------------------------------------------------------
# The gate itself
# ---------------------------------------------------------------------------

class EndpointGate:
    """One endpoint's shared semaphore, resolved fresh per call.

    Constructing one is cheap and side-effect free; :meth:`acquire` does
    the work, so a limit the user changed applies without rebuilding the
    client.
    """

    def __init__(self, base_url: str, model: str = "",
                 interactive: bool = False) -> None:
        self.base_url = base_url or ""
        self.model = model or ""
        # Interactive = a session a person is talking to (dashboard, TUI,
        # phone/messenger): it scans only for the reserved lowest slot, so
        # it never queues behind headless runs (--unattended, swarm). Headless
        # (the default) never takes slot-0. Read per gate; a request may also
        # pass ``interactive`` at acquire() to override.
        self.interactive = bool(interactive)
        # Per-model is the DEFAULT: a slow model's congestion must not
        # throttle the fast models behind the same endpoint. The env var
        # now only DISABLES it (flip falsy -> legacy one-limit-per-endpoint);
        # an unset/empty value leaves the default ON.
        raw_pm = (os.environ.get("DELFIN_ENDPOINT_PER_MODEL_LIMIT", "")
                  .strip().lower())
        self._per_model = raw_pm not in ("0", "false", "no", "off")
        # The per-(endpoint, model) adaptive state: its own limit, its own
        # slots. ``_endpoint_key`` names the endpoint-wide TOTAL cap, the
        # slots every model behind this endpoint must also take.
        self._model_key = _endpoint_key(self.base_url, self.model,
                                        per_model=True)
        self._endpoint_key = _endpoint_key(self.base_url, "", per_model=False)
        if self._per_model:
            self._key = self._model_key
            self._cap_key = self._endpoint_key
        else:
            # Legacy mode: one limit per endpoint; there is no separate
            # endpoint cap (the single gate already spans the endpoint).
            self._key = self._endpoint_key
            self._cap_key = ""
        #: Emitted as a notice while waiting for a slot (the wait/notice
        #: mechanism the stream loop already shows the user).
        self.wait_notice = ""

    @property
    def enabled(self) -> bool:
        """Whether the gate is active: a keyed endpoint, a runtime
        directory, and a positive limit (0 disables it)."""
        if not self._key or _config_limit() <= 0:
            return False
        return gate_root() is not None

    # -- the shared limit ---------------------------------------------------

    def _dir(self) -> Optional[Path]:
        root = gate_root()
        if root is None or not self._key:
            return None
        try:
            from . import state_paths
            return state_paths.ensure_dir(root / self._key)
        except Exception:
            return None

    def _cap_dir(self) -> Optional[Path]:
        """The directory of the endpoint-wide TOTAL cap gate (empty when
        per-model is off and the single gate already spans the endpoint)."""
        if not self._cap_key:
            return None
        root = gate_root()
        if root is None:
            return None
        try:
            from . import state_paths
            return state_paths.ensure_dir(root / self._cap_key)
        except Exception:
            return None

    def current_limit(self, dirpath: Optional[Path] = None) -> int:
        """The limit in force right now: the configured maximum, or the
        lower adaptive value a peer halved after congestion."""
        config = _config_limit()
        if config <= 0:
            return 0
        if dirpath is None:
            dirpath = self._dir()
        if dirpath is None:
            return config
        try:
            state = _read_state(dirpath)
            adaptive = int(state.get("limit", config))
        except Exception:
            return config
        # A peer's halving survives only while it stays under the
        # configured maximum: raising the setting takes effect at once.
        return max(1, min(config, adaptive)) if adaptive > 0 else config

    def _note_result(self, dirpath: Path, *, halve: bool,
                     quick: bool, answered: bool = True) -> int:
        """Fold one result into the shared adaptive limit, returning the
        limit now in force. Atomic under the state lock; any failure is
        swallowed -- the limit is an optimisation, not a correctness
        requirement.

        Congestion (``halve``) halves the limit down to
        :func:`halving_floor` and records when it happened -- at most once
        per :data:`_HALVE_COOLDOWN_S`; a signal inside that window only
        resets the climb. Every ANSWER (``answered``) outside the credit
        hold (:data:`_CREDIT_HOLD_S` after the last signal) earns climb
        credit, and the limit may add one back: once :data:`_SUCCESS_RUN`
        credits have accumulated (two for a quick answer, one for a slow
        one), or once :data:`_QUIET_RECOVER_S` have
        passed without a congestion signal (the recovery that works under
        load). A limit under the floor (a state written with a lower one)
        is lifted to it by the next result.
        """
        config = _config_limit()
        if config <= 0:
            return 0
        try:
            with _FileLock(dirpath / "state.lock"):
                state = _read_state(dirpath)
                try:
                    limit = int(state.get("limit", config))
                except (TypeError, ValueError):
                    limit = config
                floor = min(config, halving_floor(config))
                limit = max(floor, min(config, limit))
                now = time.monotonic()
                try:
                    last_cong = float(
                        state.get("last_congestion_ts", now))
                except (TypeError, ValueError):
                    last_cong = now
                if halve:
                    try:
                        last_halve = float(state.get("last_halve_ts"))
                    except (TypeError, ValueError):
                        last_halve = None
                    if (last_halve is None
                            or not 0.0 <= now - last_halve < _HALVE_COOLDOWN_S):
                        # The first signal of a burst (or one past the
                        # window: the overload outlasted it) halves.
                        limit = max(floor, limit // 2)
                        state["last_halve_ts"] = now
                    state["limit"] = limit
                    # A congestion signal resets BOTH climb paths, inside the
                    # window too: the success run and the quiet-period
                    # baseline start over, or two successes after one halving
                    # would walk the limit back up while the endpoint is
                    # still saturated.
                    state["success_run"] = 0
                    state["last_congestion_ts"] = now
                    # The last real signal, apart from the quiet baseline
                    # (which a climb re-anchors): the credit climb waits for
                    # one clean window after it.
                    state["last_signal_ts"] = now
                    _write_state(dirpath, state)
                    return limit
                # A non-congestion result: the endpoint answered, so it has
                # spare capacity and may recover one slot.
                incremented = False
                try:
                    run = int(state.get("success_run", 0) or 0)
                except (TypeError, ValueError):
                    run = 0
                try:
                    last_signal = float(state.get("last_signal_ts"))
                except (TypeError, ValueError):
                    last_signal = None
                # No additive increase while the burst window is open: an
                # answer between two 429s of one storm is not spare capacity,
                # and a climb that outpaces one halving per window never backs
                # off (closed loop at 60 requests/min: 144 429s/min, 3.4x the
                # provider's rate). Only an answer earns a credit.
                in_burst = (last_signal is not None
                            and 0.0 <= now - last_signal < _CREDIT_HOLD_S)
                if answered and not in_burst:
                    run += 2 if quick else 1
                if run >= _SUCCESS_RUN and limit < config:
                    limit += 1
                    run = 0
                    incremented = True
                # Bounded: at the ceiling the credits have nothing to buy.
                state["success_run"] = min(run, _SUCCESS_RUN)
                if (not incremented and now - last_cong >= _QUIET_RECOVER_S
                        and limit < config):
                    limit += 1
                    incremented = True
                if incremented:
                    # One recovery per quiet period: re-anchor the baseline
                    # so the next +1 needs another full quiet spell.
                    state["last_congestion_ts"] = now
                state["limit"] = limit
                _write_state(dirpath, state)
                return limit
        except Exception:
            return self.current_limit(dirpath)

    # -- acquire / release ---------------------------------------------------

    def acquire(self, *, timeout_s: float = _SLOT_WAIT_TIMEOUT_S,
                should_stop: Optional[Callable[[], bool]] = None,
                interactive: Optional[bool] = None) -> Optional[int]:
        """Take one slot, or None when the gate is disabled.

        Polls the slot files with non-blocking flocks: slot ``i`` is taken
        by flocking ``slot-<i>``; a file whose flock is held by another
        process is in use. A holder that died had its descriptor closed by
        the kernel, so its slot is free -- no stale-holder sweep.  Never
        raises except :class:`SlotWaitTimeout` after ``timeout_s`` with no
        slot free anywhere (the caller turns that into the same
        transient-retry path a stalled request already takes).

        ``interactive`` overrides the gate's session kind for one request
        (or carries it on the gate when built with ``interactive=True``):
        an interactive request takes slot-0 first, then any free slot (so
        it never queues behind headless runs, and two of the person's
        sessions use two slots); a headless request scans slots 1..N-1
        only and, with more than one slot, never takes slot-0.

        With per-model limits on, the request ALSO takes one slot in the
        endpoint's own total-cap gate ``_cap_dir``, so N models each at
        their own high limit cannot together exceed the endpoint's cap.
        Both slots are acquired under one shared deadline, in a fixed
        order (model first, then endpoint); releasing happens in the
        opposite order in :meth:`release`. On an endpoint-cap timeout the
        already-taken model slot is released before re-raising, so no
        request ever holds a model slot ungated.
        """
        if not self.enabled:
            return None
        dirpath = self._dir()
        if dirpath is None:
            return None
        limit = self.current_limit(dirpath)
        deadline = time.monotonic() + max(0.0, float(timeout_s))
        interactive = (self.interactive
                       if interactive is None else bool(interactive))
        if (getattr(self, "_held_fd", None) is not None
                or getattr(self, "_cap_fd", None) is not None):
            # Re-entrant acquire would overwrite the outer slot's descriptor
            # and leak its flock on release. One set of slots per gate
            # instance; a second request in the same process gets its own
            # EndpointGate.
            raise RuntimeError(
                "EndpointGate already holds a slot; build a fresh "
                "EndpointGate for the second request")
        fd, index = self._take_slot(dirpath, limit, deadline, should_stop,
                                    interactive=interactive)
        if fd is None:
            return None                       # gate broken, go ungated
        self._held_fd = fd
        if self._cap_key:
            cap_dir = self._cap_dir()
            if cap_dir is None:
                self._close(fd); self._held_fd = None
                return None                   # cap gate broken, ungated
            try:
                # NO reservation in the endpoint's total-cap gate: it
                # protects the endpoint's total and must keep the FULL
                # capacity for whoever loads it -- a cap of 2 must still
                # serve two headless requests. The reservation only
                # decides WHICH per-model slot a person's request takes,
                # so a person never queues behind that model's headless
                # runs; the cap gate just counts everyone equally.
                cap_fd, _ = self._take_slot(cap_dir, _config_limit(),
                                            deadline, should_stop)
            except (SlotWaitTimeout, SlotWaitCancelled):
                # The endpoint is saturated by OTHER models: never leave a
                # model slot held ungated. Free it and let the caller treat
                # the wait as what it was -- waiting on the endpoint.
                self._close(fd); self._held_fd = None
                raise
            if cap_fd is None:
                self._close(fd); self._held_fd = None
                return None                   # cap gate broken, ungated
            self._cap_fd = cap_fd
        return index

    def _take_slot(self, dirpath: Path, n_slots: int,
                   deadline: float,
                   should_stop: Optional[Callable[[], bool]] = None,
                   *, interactive=None):
        """Flock one free slot file in ``dirpath`` within ``deadline``.

        ``interactive`` selects the pool of slots the request scans:

          - ``True``  a person's session: slot-0 first, then any free slot
                      (two of the person's sessions use slot-0 and slot-1
                      instead of queueing on one slot);
          - ``False`` headless: slots ``1 .. n_slots-1`` only -- with more
                      than one slot it NEVER takes slot-0, so the person's
                      slot stays free even under full headless load;
          - ``None``  no reservation (the endpoint-wide cap gate): every
                      slot, so the endpoint's total capacity serves whoever
                      loads it. The session kind is set per gate and per
                      request by each surface -- not inherited from a
                      process-wide env var, so headless children of an
                      attended session are never mistaken for it.

        So a person talking to the session never queues behind headless
        runs, headless still progress on the rest of the cap, and the total
        concurrency never exceeds ``n_slots``.

        Returns ``(fd, index)`` on success, ``(None, None)`` when the gate
        is broken (an open or flock error -- the request runs ungated),
        and raises :class:`SlotWaitTimeout` when ``deadline`` passes with
        every slot of the request's pool held. While it waits it reflects
        the in-use count into :attr:`wait_notice`, which the stream loop
        surfaces to the user.
        """
        if interactive is None:
            # The endpoint-wide cap gate: no reservation, full capacity for
            # whoever loads it -- it protects the endpoint's total, not a
            # person's queueing position.
            my_slots = range(n_slots)
        elif interactive:
            # A person's session: slot-0 first, then any free slot, so two
            # sessions of the person use two slots rather than queueing on
            # the single reserved one.
            my_slots = [*range(1), *range(1, n_slots)]
        else:
            # Headless: slots 1..N-1 only. With more than one slot it never
            # takes slot-0 -- even under saturation, so headless can never
            # put the person behind them again. A single slot (N==1) has no
            # second slot to reserve; everyone shares it.
            my_slots = range(1, n_slots) if n_slots > 1 else range(n_slots)
        announced = False
        while True:
            in_use = 0
            for i in my_slots:
                slot = dirpath / f"slot-{i}"
                try:
                    fd = os.open(str(slot), os.O_RDWR | os.O_CREAT, 0o600)
                except OSError:
                    return None, None         # gate broken, go ungated
                try:
                    import fcntl
                    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except OSError as exc:
                    os.close(fd)
                    if exc.errno in (errno.EWOULDBLOCK, errno.EAGAIN,
                                     errno.EACCES):
                        in_use += 1
                        continue
                    return None, None         # unexpected: ungated
                # The fd now holds the flock for this process's lifetime;
                # release() undoes it. A process that dies without
                # releasing has the kernel close it: the slot frees itself.
                # A slot free at once is no wait: nothing is said (it read
                # "waiting for a slot" with a slot taken on the first pass).
                return fd, i
            if not announced:
                announced = True
                self.wait_notice = (
                    f"waiting for a slot on {display_url(self.base_url) or 'endpoint'}:"
                    f" {in_use} in use")
            if should_stop is not None:
                try:
                    stop = bool(should_stop())
                except Exception:
                    stop = False
                if stop:
                    raise SlotWaitCancelled("stopped while waiting for a slot")
            if time.monotonic() >= deadline:
                raise SlotWaitTimeout(
                    f"no slot on {display_url(self.base_url)} within the "
                    f"allotted time ({n_slots} slots, all in use)")
            time.sleep(0.05)

    def _close(self, fd) -> None:
        """Unflock and close one slot descriptor. Safe on any fd."""
        try:
            import fcntl
            fcntl.flock(fd, fcntl.LOCK_UN)
        except OSError:
            pass
        try:
            os.close(fd)
        except OSError:
            pass

    def release(self) -> None:
        """Free the slots this gate holds. Held in ``finally`` by the
        caller; safe to call when nothing was acquired. Releases the
        endpoint-cap slot first, then the per-model slot (the reverse of
        the acquire order)."""
        for attr in ("_cap_fd", "_held_fd"):
            fd = getattr(self, attr, None)
            if fd is None:
                continue
            setattr(self, attr, None)
            self._close(fd)

    @contextmanager
    def slot(self, *, timeout_s: float = _SLOT_WAIT_TIMEOUT_S,
             ) -> Iterator[Optional[int]]:
        """Acquire and always release: ::

            with gate.slot() as slot_i:
                ... the request ...

        ``slot_i`` is None when the gate is disabled (the request runs
        ungated). Releasing happens on any exit path, including an
        exception inside the block.
        """
        index = self.acquire(timeout_s=timeout_s)
        try:
            yield index
        finally:
            self.release()


# ---------------------------------------------------------------------------
# The result classification the stream loop feeds back
# ---------------------------------------------------------------------------

def halve_for_exception(exc: BaseException) -> bool:
    """Whether this exception is a congestion signal (halve the shared
    limit): an HTTP 429 (rate limit), a 503, or a stall. Kept next to
    api_client's ``_is_transient_api_error``, class-name + status based so
    the openai exception hierarchy is not imported here."""
    name = type(exc).__name__.lower()
    if "ratelimit" in name or "overloaded" in name:
        return True
    status = getattr(exc, "status_code", None)
    if not isinstance(status, int):
        status = getattr(exc, "status", None)
    if isinstance(status, int) and status in (429, 503):
        return True
    msg = str(exc).lower()
    if " 429" in msg or "rate limit" in msg or " 503" in msg \
            or "service unavailable" in msg:
        return True
    # The stream loop raises TimeoutError("no byte from the endpoint in
    # Ns") when the deadline passed without a first byte: the shared
    # symptom of an endpoint beyond its capacity.
    if isinstance(exc, TimeoutError) and "no byte from the endpoint" in msg:
        return True
    return False


def _daily_body_of(exc: Optional[BaseException]) -> str:
    """The exception text a daily request quota 429 was answered with, or
    "" when *exc* is no such answer. Never raises."""
    try:
        if exc is None:
            return ""
        from .daily_quota import DAILY_QUOTA_429_MARKER
        if DAILY_QUOTA_429_MARKER not in str(exc).lower():
            return ""
        return str(exc)
    except Exception:
        return ""


def report_result(gate: Optional["EndpointGate"], *,
                  base_url: str = "", model: str = "",
                  exception: Optional[BaseException] = None,
                  first_byte_s: Optional[float] = None) -> None:
    """Fold one request's outcome into the shared adaptive limit.

    Called by the stream loop after each round: ``exception`` set means
    the round failed (halve when it was congestion); otherwise a first
    byte within :data:`_QUICK_SUCCESS_S` counts toward the climb.  Never
    raises.

    The provider's DAILY REQUEST quota rides along here because this is
    the one function the round loop calls with every request's outcome
    (api_client's gate slot hands its result in on every exit path).
    Two things happen on a daily-quota 429, neither of which the
    congestion path may do:

    * the shared counter is corrected from the endpoint's own numbers
      (field case 2026-12-01: nothing counted the 2,000/day key, so the
      swarm only learned the quota was gone by every member dying on it);
    * the adaptive limit is NOT halved. The key is spent, not the
      endpoint congested -- halving punished every later request for
      hours over a ceiling that a backoff cannot outlast.
    """
    if not isinstance(gate, EndpointGate) or not gate.enabled:
        return
    dirpath = gate._dir()
    if dirpath is None:
        return
    # The daily request quota sees this outcome first (see the docstring).
    try:
        from . import daily_quota as _daily
        if exception is not None:
            body = _daily_body_of(exception)
            if body:
                # The retry-path call passes base_url; the single-release
                # `finally` does not -- the gate carries the same URL.
                _daily.correct_from_429("", base_url or gate.base_url, body)
    except Exception:
        pass
    halve = exception is not None and halve_for_exception(exception)
    if halve and _daily_body_of(exception):
        halve = False                      # spent key, not congestion
    quick = (exception is None
             and first_byte_s is not None
             and first_byte_s <= _QUICK_SUCCESS_S)
    if exception is not None and not halve:
        return                                   # a deterministic failure: no signal
    # Only an answer earns a credit. The round loop's ``finally`` reports
    # exception=None and first_byte_s=None for a round that raised out of the
    # retry ladder (7/7 429s), a Retry-After it would not wait out, a stop or
    # a cut stream: none of those is a success.
    answered = exception is None and first_byte_s is not None
    try:
        gate._note_result(dirpath, halve=halve, quick=quick,
                          answered=answered)
    except Exception:
        pass


_MISSING = object()


#: Whether this process's current session serves a person (attended). A
#: Python module global, NOT an os.environ value: it is set by the surface
#: that built the engine (endpoint_gate.set_process_interactive) and it is
#: NOT inherited by a child process -- a delegate, a `--unattended` run or a
#: background job that forks+execs starts with the default ``False`` and
#: sets its own flag if it is itself attended. This is why headless children
#: of an attended session are never mistaken for a person.
_process_interactive = False


def set_process_interactive(flag: bool) -> None:
    """Record whether this process serves a person (attended). Set by the
    engine at session start from the surface that built it; headless runs
    (``--unattended``, delegates, swarm members) leave it ``False``."""
    global _process_interactive
    _process_interactive = bool(flag)


def for_client(base_url: str, model: str,
               interactive: object = _MISSING) -> Optional[EndpointGate]:
    """The gate a client's request round uses, or None when disabled.
    Constructed per round so a changed setting applies without
    rebuilding the client.

    ``interactive`` is the session kind, set by the surface that built the
    engine (``set_process_interactive``); a caller may also pass it per
    request. An attended TUI, dashboard or phone/messenger session reserves
    the gate's lowest slot, so a person never queues behind headless runs
    on the same endpoint key.

    The provider's DAILY REQUEST quota counts the request HERE, at the one
    place every request round passes through on its way out (the package
    that gates the request is the package that knows a request is being
    made; api_client calls this per round and cannot be edited from a
    contained session). Counting is shared through the runtime dir like
    the gate state, and it never gates the request itself: a broken
    counter answers None and the round goes on -- the endpoint stays the
    authority, and its daily-429 corrects the count (report_result).
    """
    try:
        from . import daily_quota as _daily
        _daily.count("", base_url)
    except Exception:
        pass
    if interactive is _MISSING:
        interactive = _process_interactive
    try:
        gate = EndpointGate(base_url, model, interactive=bool(interactive))
        return gate if gate.enabled else None
    except Exception:
        return None


def is_congested(base_url: str, model: str = "") -> bool:
    """Whether this (endpoint, model) is CURRENTLY signalling congestion.

    Read-only, and it reads only what :meth:`EndpointGate._note_result`
    already wrote: the shared limit sits below the configured maximum
    AND the last congestion signal is younger than
    :data:`_CONGESTION_DECAY_S`, or a congestion signal (429, 503, no
    first byte within the stall deadline) arrived less than one
    quiet-recovery period ago. No new state, nothing written.

    The stamp bound on the halved limit is the decay (2026-12-20, PR
    #1323 follow-up): the limit only climbs again when requests come
    back, so an endpoint that stays idle after a 429 burst kept its
    halved limit forever, and without the bound is_congested kept
    answering True for an endpoint that had answered nothing for hours
    — which silently switched off the silent-round recovery whose
    measured failure is transient. A busy endpoint is never decayed
    out: _note_result re-stamps ``last_congestion_ts`` on every halve
    and on every +1 recovery, so the window only lapses on an idle
    endpoint, where the next request's own 429 halves again at once.

    It exists for the callers that would otherwise ADD requests to an
    endpoint already at capacity — the retry of a round that answered
    nothing (``delfin.agent.silent_turn``) above all. This module's whole
    reason for existing is that independent retries made congestion worse;
    a helper that asks "should I send another request?" without asking the
    gate would contradict it.

    Any failure to read the shared state answers False. That is deliberate
    and stated: the gate is an optimisation, not a correctness gate (see
    the module docstring), so a missing state file must not turn into "the
    endpoint is down" and silence a recovery whose measured failure is
    transient. The caller's own per-turn cap is the bound in that case.
    """
    try:
        gate = for_client(base_url, model)
        if gate is None or not gate.enabled:
            return False
        dirpath = gate._dir()
        if dirpath is None:
            return False
        state = _read_state(dirpath)
        if not state:
            return False
        config = _config_limit()
        try:
            limit = int(state.get("limit", config))
        except (TypeError, ValueError):
            limit = config
        halved = 0 < limit < config
        try:
            last = float(state.get("last_congestion_ts", 0.0) or 0.0)
            stamped = True
        except (TypeError, ValueError):
            stamped = False
        if stamped and last > 0.0:
            age = time.monotonic() - last
            if age < _QUIET_RECOVER_S:
                return True                      # a signal this fresh congests at any limit
            # The stamp says WHEN, so it can also say "too long ago": decay
            # the halved limit out of congestion once no request has touched
            # the endpoint for the whole decay window (see above).
            return halved and age < _CONGESTION_DECAY_S
        # No usable stamp: a halved limit is itself the evidence of a
        # congestion signal, and with no stamp to prove it old the read stays
        # on the safe side (an extra held retry costs a round, adding one to
        # a congested endpoint is the failure this module exists to prevent).
        return halved
    except Exception:
        return False
