"""Network tools in a locked folder, the web egress check and ``run_tests`` in
a locked folder (moved from ``_run_permission_gate``).
"""
from __future__ import annotations

from pathlib import Path

from .call import NEXT


def locked_network_tool(call):
    """A network tool in a locked folder: asked once per target and session."""
    (ac, ex, name, args, perms, mode) = (
        call.ac, call.ex, call.name, call.args, call.perms, call.mode)
    if (name in ac._NETWORK_TOOLS
            and getattr(perms, "scope_locked", False)
            and mode != "bypassPermissions"):
        # A locked session works on someone's real records. Sending them
        # somewhere is not a smaller act than writing them somewhere, and
        # nothing else in the stack sees it: the egress scanner reads
        # shell commands, and this is not a shell command.
        #
        # Bypass is exempt, and deliberately so. The ladder promises that
        # profile asks nothing; a gate that overrides it turns the
        # setting into a suggestion, and the first field report after
        # this shipped was a user asking why Bypass still prompted. The
        # protection belongs where the user has NOT opted out.
        target = str(args.get("url") or args.get("query")
                     or args.get("payload") or args.get("message") or "")
        if perms.action_denied_earlier(
                "tool", ac._tool_action_signature(name, args)):
            ac._record_security_event("denied_again", name, target[:120])
            return (
                f"the user already refused '{name}' with these arguments "
                "in this session. It stays refused and is not asked "
                "again — do not retry it or reach the same destination "
                "another way."
            )
        # One yes per target and session: the web search, or one host
        # for web_fetch. A research turn made 20 dialogs for one search
        # tool and one host (measured 2026-12-09); the person answered
        # each the same. What a query or URL carries is still checked
        # on every call (_web_egress_refusal), and a call the tainted
        # gate just asked about is not asked a second time.
        _sess_key = ac._network_session_key(name, args)
        _sess_ok = ac._network_session_approved(perms)
        _sig = ac._tool_action_signature(name, args)
        _named_host = False
        if _sess_key is not None and _sess_key.startswith("web_fetch:"):
            try:
                from .. import egress_proxy as _ep_named
                _named_host = _sess_key.split(":", 1)[1] in (
                    _ep_named.user_named_hosts(perms))
            except Exception:  # best-effort: an unreadable list asks, as before
                _named_host = False
        if _sess_key is not None and (
                _sess_key in _sess_ok
                or _named_host
                or _sig in (getattr(perms, "_tainted_approved", None)
                            or ())):
            _sess_ok.add(_sess_key)
            if name in ("web_fetch", "web_search"):
                _web_refusal = ac._web_egress_refusal(name, args, perms)
                if _web_refusal:
                    return _web_refusal
            return None
        if perms.confirm_callback is None:
            ac._record_security_event("egress", name, target[:120], blocked=True)
            return (
                f"'{name}' would send data out of {perms.workspace} and no "
                "approval dialog is configured, so it is refused. This "
                "session works on one folder of real records; anything "
                "leaving it is the user's decision."
            )
        preview = f"{name} -> {target[:400]}"
        try:
            ok = ac._ask_network_once(
                perms, _sess_key,
                lambda: ac._ask_confirm(perms, name, args, preview))
        except Exception as exc:
            return f"confirm_callback raised: {exc}"
        ac._record_security_event("egress", name, target[:120], blocked=not ok)
        if not ok:
            if ex._confirm_timed_out(perms):
                return (
                    f"approval for '{name}' TIMED OUT — the user is away, "
                    "this is NOT a denial. Do not try it again now, and "
                    "do not reach the same destination another way; say "
                    "what is waiting for them.")
            perms.record_denied_action(
                "tool", ac._tool_action_signature(name, args))
            return (f"user denied '{name}'. Do NOT retry it or reach the "
                    "same destination another way."
                    + ex._said_why(perms))
        if _sess_key is not None:
            _sess_ok.add(_sess_key)
        return None
    return NEXT


def web_egress(call):
    """Where a web request goes and what its URL carries."""
    (ac, name, args, perms) = (
        call.ac, call.name, call.args, call.perms)
    if name in ("web_fetch", "web_search"):
        # Where the request goes and what its URL carries, decided
        # before anything is resolved or sent (_web_egress_refusal).
        _web_refusal = ac._web_egress_refusal(name, args, perms)
        if _web_refusal:
            return _web_refusal
    return NEXT


def locked_run_tests(call):
    """A ``run_tests`` target outside a locked folder."""
    (ac, name, args, perms) = (
        call.ac, call.name, call.args, call.perms)
    if name == "run_tests" and getattr(perms, "scope_locked", False):
        # pytest imports conftest.py from wherever it is pointed, so a
        # target outside the folder is arbitrary code execution outside
        # the folder. The path gates never saw this tool.
        _t = str(args.get("target") or "").strip()
        if _t:
            try:
                from ..test_runner import split_target as _split_target
                _outside = None
                for _tok in _split_target(_t, perms.workspace) or [_t]:
                    _head = _tok.split("::", 1)[0]
                    _r = (Path(_head) if Path(_head).is_absolute()
                          else (perms.workspace / _head)).resolve()
                    if perms.find_readable_root_for(_r) is None:
                        _outside = _r
                        break
                _resolved = _outside
                if _outside is not None:
                    ac._record_security_event(
                        "locked_scope_exec", name, str(_resolved), blocked=True)
                    return (
                        f"run_tests target '{_t}' is outside "
                        f"{perms.workspace}. pytest executes conftest.py "
                        "from the directory it is pointed at, so this "
                        "would run code outside the folder this session "
                        "is limited to."
                    )
            except OSError:
                return f"run_tests target '{_t}' cannot be resolved."
    return NEXT
