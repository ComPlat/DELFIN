"""``apply_patch``: every file its diff touches, through the write tiers
(moved from ``_run_permission_gate``).
"""
from __future__ import annotations

def apply_patch(call):
    """The verdict on an ``apply_patch`` call (it always decides)."""
    (ac, ex, args, perms) = (
        call.ac, call.ex, call.args, call.perms)
    # A real apply mutates every file the diff touches, so gate each
    # one with the same tiers as a direct write (deny-list, read-only
    # archive, self-mod guard, calc-confirm). Historically apply_patch
    # only ran the self-mod guard, so a diff could create .git/hooks/*,
    # .env, keys or credentials, or silently overwrite a stored calc —
    # everything write_file hard-denies. check_only is `git apply
    # --check` (read-only) → allowed; a real apply in plan mode is
    # already refused by the mode=="plan" guard above.
    if bool(args.get("check_only", False)):
        # A dry run writes nothing, but it READS the target and a
        # mismatch echoes the line it found: one check_only per line
        # read .env (review 2026-09-16). Secrets stay denied.
        try:
            from .. import patch_apply as _pa
            _dry_files = _pa._files_in_diff(args.get("diff", "") or "")
        except Exception:
            _dry_files = []
        for _rel in _dry_files:
            if ac._is_secret_path(perms, perms.workspace / str(_rel)):
                return (f"read denied: '{_rel}' matches a secret deny-glob; "
                        "a check_only patch against it is refused too.")
        return None
    diff = args.get("diff", "") or ""
    try:
        from .. import patch_apply as _pa
        files = _pa._files_in_diff(diff)
    except Exception:
        files = []
    for rel in files:
        err = ex._gate_write_path(rel, perms, "apply_patch", args)
        if err is not None:
            return err
    return None
