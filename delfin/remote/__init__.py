"""DELFIN on HPC clusters, driven from the user's PC through cluster-tunnel (ctun).

ctun keeps one logged-in ssh master per cluster: a person logs in once with
password and OTP, and every later command reuses that connection. The
master is the user's whole identity on the cluster, so only DELFIN's own
process drives it (``connection``), for the clusters the user named in
``~/.delfin_settings.json`` and only once ctun has their host key pinned
(``clusters``). A command an agent runs reaches none of it: ctun's
directories are masked in every cage and denied to every file tool
(``state_dirs``), and ``connection.connect`` refuses inside an agent session.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

__all__ = ["state_dirs"]

#: The XDG roots appdirs reads, and where the same directory sits in a home
#: that overrides nothing.  A redirected home maps a path under one of these
#: onto the default place inside it, which is the only mapping that keeps the
#: layout appdirs' rather than a second copy of it.  Only these two: they are
#: the roots ctun's own paths are built from (``config_dir``, ``cache_dir``).
_XDG_HOME_DEFAULTS = (
    ("XDG_CONFIG_HOME", Path(".config")),
    ("XDG_CACHE_HOME", Path(".cache")),
)


def _appdirs_home() -> Path:
    """The home ctun's own paths are built from: ``$HOME`` expanded.

    ``cluster_tunnel.paths`` asks appdirs, which expands ``~`` through
    ``os.path.expanduser`` -- ``$HOME``, never ``Path.home()``. That is the
    wrong anchor for this process: DELFIN's every other state sink follows
    ``Path.home()`` (``state_paths.state_root`` and the whole
    ``USER_STATE_SINKS`` table), and a test or a benchmark attempt that
    redirects its home does so by one of the two means -- setting ``$HOME``,
    or pointing ``Path.home`` at a directory of its own
    (``tests/conftest.py:_already_isolated``). The second one moves nothing
    appdirs sees, so the paths below came back at the real user's home and
    ``state_dirs`` created them there. Never raises.
    """
    try:
        return Path(os.path.expanduser("~"))
    except Exception:  # no apparent HOME: appdirs fell back the same way
        return Path.home()


def _reanchored(path: Path, home: Path, from_home: Path) -> Path:
    """``path`` rebuilt under ``home`` when it was built elsewhere.

    The identity for every process whose two homes agree, which is every
    real run: a person's ``Path.home()`` IS ``expanduser("~")``. Only a
    redirected home differs, and then this is the one mapping that lets the
    directories follow it without a second copy of ctun's layout -- the
    layout itself stays appdirs' and ctun's (``config_dir``, ``cache_dir``,
    the legacy author folder, WSL's paths).

    Two anchors, because appdirs is steered by two. ``$HOME`` is the first.
    The second is the XDG root the environment names: with
    ``XDG_CONFIG_HOME`` set, appdirs builds ctun's config directory under
    that root and not under ``$HOME`` at all, so a path there is inside
    neither home and the first anchor has nothing to say about it. Those are
    mapped onto where the same directory sits in a home that overrides
    nothing (``$XDG_CONFIG_HOME`` -> ``~/.config``): the state follows the
    home the process is using, which is the whole point, and the real user's
    XDG directory is not created by a process that left that home behind.
    """
    if home == from_home:
        return path
    try:
        return home / path.relative_to(from_home)
    except ValueError:
        pass
    for name, sits_at in _XDG_HOME_DEFAULTS:
        root = _xdg_root(name)
        if root is None:
            continue
        try:
            return home / sits_at / path.relative_to(root)
        except ValueError:
            continue
    return path  # inside neither home and no XDG root: nothing to re-anchor


def _xdg_root(name: str) -> Optional[Path]:
    """The absolute directory the environment names for *name*, else None.

    Read at CALL time, because the environment is how appdirs is steered and
    a caller may change it between two questions.

    Only an absolute value is an anchor.  appdirs joins the value as it
    stands -- ``~`` unexpanded, a relative one under whatever directory the
    process stands in -- and that is where ctun then reads its config from,
    so the cage has to mask exactly that place; it is inside no home, and a
    moved home is no reason to list a different one.  The XDG specification
    calls a relative value invalid for the same reason.
    """
    root = Path(os.environ.get(name, ""))
    return root if root.is_absolute() else None


def state_dirs() -> list[str]:
    """ctun's directories, created now and resolved: its config directory
    (config.yaml, the budget scripts, the pinned host keys), its cache
    directory (control sockets, sessions with their budget limit, the
    command log) and a socket directory configured elsewhere.

    Created so that a cage masks them from the start: an agent that could
    plant ~/.config/cluster-tunnel/config.yaml before the user writes one
    would choose the ssh options DELFIN's own process runs with. Never
    raises; an unusable location is left out.

    Resolved at CALL time against this process's ``Path.home()``: ctun's
    own layout (appdirs, i.e. ``$HOME``) is re-anchored onto it
    (``_appdirs_home``, ``_reanchored``), so a process that redirected its home
    gets the directories there instead of ctun's own appearing in the real
    user's home.
    """
    out: list[str] = []
    try:
        from cluster_tunnel import paths as ctun_paths
    except Exception:
        return out
    home = Path.home()
    from_home = _appdirs_home()
    dirs: list[Path] = []
    try:
        dirs += [_reanchored(ctun_paths.config_dir(), home, from_home),
                 _reanchored(ctun_paths.cache_dir(), home, from_home)]
    except Exception:
        return out
    try:
        from cluster_tunnel import api as ctun_api
        socket_dir = ctun_api.load_config().defaults.socket_dir
        if socket_dir:
            dirs.append(_reanchored(Path(socket_dir).expanduser(), home, from_home))
    except Exception:
        pass  # no config yet, or a broken one: the default locations stand
    # Masking one of these would hide far more than ctun's state.
    never = {Path("/"), Path("/tmp"), Path("/run"), home}
    try:
        never.add(home.resolve())
    except OSError:
        pass
    for d in dirs:
        try:
            d.mkdir(parents=True, exist_ok=True, mode=0o700)
            real = d.resolve()
        except OSError:
            continue
        if real in never or not real.is_dir():
            continue
        if any(real == Path(o) or Path(o) in real.parents for o in out):
            continue  # inside a directory already listed
        out.append(str(real))
    return out


def _inside_agent_session() -> bool:
    try:
        from delfin.agent.approval_guard import inside_agent_session
        return inside_agent_session()
    except Exception:
        return bool(os.environ.get("DELFIN_AGENT_SESSION"))
