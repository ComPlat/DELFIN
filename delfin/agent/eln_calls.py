"""ELN calls in the agent's process: where they run, and approved ones.

``api_client.execute_mcp_call`` asks these before its gates and in place of
the tool server. Each gate stays in ``api_client`` and is looked up there
when it is needed.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Optional

ELN_SEND = "mcp__delfin-ops__eln_send"
ELN_WRITES = ("eln_change", "eln_draft", "eln_attach")


def eln_in_process(name: str, arguments: dict, permissions, doc_executor,
                    registry) -> Optional[str]:
    """Answer an ELN call here when DELFIN's own ops server is contained.

    The derived containment gives that server an empty, temporary home. The
    ELN token is not readable there, and an approval request is written to a
    ledger that is gone when the server ends: the agent named a request id
    no person could find (the Pi, 2026-12-03). Binding the token store, the
    lab ledger and the signing key into the namespace would undo it, so
    these calls run in the agent's process, where the lab_* tools run.
    The gate has answered before this is reached.

    None means: not such a call, use the server. A server the person
    configured otherwise (own command, declared roots, isolation off) keeps
    its own route.
    """
    prefix = "mcp__delfin-ops__"
    base = name[len(prefix):] if name.startswith(prefix) else ""
    from delfin.lab import eln_tools
    if base not in eln_tools.TOOL_NAMES:
        return None
    from . import mcp_client as _mcp
    srv = registry.servers.get("delfin-ops")
    builtin = _mcp._BUILTIN_SERVERS["delfin-ops"]
    if (srv is None or srv.transport != "stdio"
            # A download writes into the workspace, so this session's own
            # write gate has to answer for it, contained server or not.
            or not (getattr(srv.isolation, "derived", False)
                    or base == "eln_download")
            or srv.command != builtin["command"]
            or list(srv.args) != list(builtin["args"])):
        return None
    args = dict(arguments or {})
    from delfin.ops_server import server as _ops
    named = _ops._list_argument(args["files"]) if args.get("files") else []
    named += [args["path"]] if str(args.get("path") or "").strip() else []
    opened = []
    for item in named:
        # This process can open files the namespace hid: the native read gate
        # decides, and the file it resolved is the file that is read.
        path = Path(permissions.workspace) / Path(str(item).strip()).expanduser()
        try:
            path = path.resolve()
        except (OSError, RuntimeError) as exc:
            return json.dumps({"error": f"cannot resolve the path: {exc}"})
        refused = doc_executor._check_read_access(permissions, path,
                                                  outward=True)
        if refused:
            return json.dumps({"error": refused, "code": "refused_path"})
        opened.append(str(path))
    if args.get("files"):
        args["files"] = opened
    elif opened:
        args.update(path=opened[0], filename=args.get("filename") or path.name)
    import inspect
    fn = getattr(_ops, f"tool_{base}")
    unknown = sorted(set(args) - set(inspect.signature(fn).parameters))
    if unknown:
        return json.dumps({"error": f"{base} has no argument "
                                    + ", ".join(map(repr, unknown))})
    if base == "eln_download":
        return _download(_ops._eln_download_args(**args), permissions,
                         doc_executor)
    from delfin.lab import eln_write
    token = eln_write.CURRENT_CALL.set((base, dict(arguments or {})))
    try:
        return fn(**args)
    finally:
        eln_write.CURRENT_CALL.reset(token)


def _download(args: dict, permissions, doc_executor) -> str:
    """Copies of notebook files into the workspace, each path asked first."""
    from . import api_client as _gates
    from delfin.lab import eln_tools
    if _gates.effective_mode(permissions) in ("plan", "diff_approval"):
        # The write gate says yes in diff_approval because the file tools
        # only stage there; this one writes at once.
        return json.dumps({"error": "this session's permission mode does not "
                                    "write files directly. Nothing was "
                                    "saved.", "code": "refused_mode"})
    return eln_tools.execute("eln_download", args, permissions, save=(
        permissions.workspace,
        lambda path: doc_executor._gate_write_path(
            path, permissions, "eln_download", args)))


def signed_eln_call(arguments: dict, permissions) -> tuple:
    """``(refusal, name, arguments)`` of the call an ``eln_send`` names.

    A rule, a role list or a session list that names ``eln_send`` itself is
    answered here; everything else is asked of the call it stands for.
    """
    from . import api_client as _gates
    from delfin.lab import eln_write
    given = dict(arguments or {})
    if (_gates._permission_rule_hit(permissions, ELN_SEND, given) is not None
            or _gates._mcp_refused_before_dialog(permissions, ELN_SEND)):
        refusal = _gates._mcp_call_refusal(ELN_SEND, given, permissions)
        if refusal is not None:
            return refusal, ELN_SEND, given
    if set(given) != {"approval"}:
        return json.dumps({"error": "eln_send takes approval (the request "
                                    "id) and nothing else. Nothing was sent."
                           }), ELN_SEND, given
    try:
        tool, args = eln_write.signed_call(given["approval"])
        if tool not in ELN_WRITES:
            raise eln_write.WriteRefused(f"{tool!r} is not sent this way")
    except Exception as exc:                            # noqa: BLE001
        return json.dumps({"error": str(exc),
                           "code": getattr(exc, "code", "refused_approval"),
                           "request_id": str(given["approval"])}), \
            ELN_SEND, given
    return None, f"mcp__delfin-ops__{tool}", args


def approved_call_without_its_id(name: str, args: dict
                                      ) -> Optional[str]:
    """The answer to a call a person approved, made without its id.

    Not sent on that ground, and not judged either: the answer names the id,
    so a forgotten argument does not count as a refused action.
    """
    prefix = "mcp__delfin-ops__"
    base = name[len(prefix):] if name.startswith(prefix) else ""
    if base not in ELN_WRITES or str(
            (args or {}).get("approval") or "").strip():
        return None
    try:
        from delfin.lab import eln_write
        rid = eln_write.approved_twin(base, args)
    except Exception:                                   # noqa: BLE001
        return None
    if not rid:
        return None
    return json.dumps({
        "error": f"a person approved exactly this call as {rid}; without "
                 f"its id nothing was sent. Call eln_send with approval="
                 f"{rid!r}.", "code": "approved_send_it", "request_id": rid})


#: Characters of a call the classifier's model is shown.
_JUDGED_CHARS = 4000


def judged_as(name: str, args: dict) -> dict:
    """What the action classifier is shown of an ELN call.

    ``content`` is the call as the agent wrote it (data), ``label`` its action
    and the name in it. ``effect`` is DELFIN's own statement, made only for
    its own ops server and only without an ``approval``: such a call files a
    request and sends nothing. Without these the model judged a bare tool
    name, and refused entries the person had asked for word by word.
    """
    given = {k: v for k, v in (args or {}).items()
             if v not in (None, "", 0, False, [], {})}
    fields = given.get("fields")
    if isinstance(fields, str):
        try:
            fields = given["fields"] = json.loads(fields)
        except ValueError:
            pass
    text = json.dumps(given, ensure_ascii=False, default=str)
    if len(text) > _JUDGED_CHARS:
        text = (f"{text[:_JUDGED_CHARS]} [cut: {len(text) - _JUDGED_CHARS} "
                "more characters are not shown]")
    named = fields.get("name") if isinstance(fields, dict) else None
    label = " ".join(" ".join(str(v) for v in (
        given.get("action") or name.rsplit("__", 1)[-1],
        named or given.get("name") or given.get("path")) if v).split())
    out = {"content": text, "label": label[:120],
           "path": str(given.get("path") or "")}
    if name in {f"mcp__delfin-ops__{t}" for t in ELN_WRITES} \
            and not str(given.get("approval") or "").strip():
        out["effect"] = (
            "this call only files a request in a list on this machine and "
            "sends nothing to the notebook. A person reads the full request "
            "and approves or leaves it with their own command, which no agent "
            "can run; only then can a separate call send it, once.")
    return out


def person_approved_eln_call(name: str, args: dict) -> bool:
    """A person signed a grant for exactly this ELN call (see
    :func:`delfin.lab.eln_write.person_approved_call`).

    The classifier's model is then not asked: the person saw the call. The user's rules and the claim guard still are.
    Only DELFIN's own ops server: a tool of the same name on another server
    is not the one that checks the grant again and uses it up.
    """
    prefix = "mcp__delfin-ops__"
    base = name[len(prefix):] if name.startswith(prefix) else ""
    if base not in ELN_WRITES:
        return False
    try:
        from delfin.lab import eln_write
        return eln_write.person_approved_call(base, args)
    except Exception:                                   # noqa: BLE001
        return False
