"""Which vendor family serves which model id -- ONE table for every gate.

Two gates ask the same question and must not disagree:

* the classifier gate (``model_capabilities.model_family``) refuses to let a
  model's family judge its own work, so it must know that ``alias-large``
  and ``alias-code`` are the SAME family while ``alias-fast`` is not;
* the landing review gate (``swarm.land.model_family``) refuses every
  reviewer whose family cannot be SHOWN to differ from the author's, so for
  it an id that is not in the table means "unknown -> refuse", never a
  guessed token.

The measured defect (2026-12-18/19 log): the family function in
``model_capabilities`` stripped the dotted gateway prefixes (``kit.``,
``azure.``, ``google.``) but the blablador ids are server-side aliases
spelled with a HYPHEN (``alias-fast``, ``alias-code``). None of the
strips matched, the regex then read the leading alphabetic run, and every
alias collapsed to the single family ``alias``: two vendors' models looked
like one, so the classifier gate refused independent judges it should have
accepted, and any roster of aliases looked like one family.

The table is the fix: what each alias points at is measured and recorded
(the mapping and its provenance sit beside the bench comments in
``model_capabilities``), so a family is a lookup, never a guess. The
heuristic remains as the fallback for ids the table has never seen, with
its old behaviour untouched -- a sane first token for an unrecognised
vendor, so "different family" stays a usable comparison.
"""
from __future__ import annotations

import re
import time

#: Which family serves a model id. Independence has to be mechanical, so this
#: is a lookup and not a guess: an id that is NOT here has an unknown family,
#: and then every reviewer is refused, because a reviewer cannot be shown to
#: differ from an author nobody can name.
#: The blablador ids are server-side aliases; what each points at is recorded
#: in delfin/agent/model_capabilities.py beside the measurement that ranked
#: them (alias-code -> Qwen3.8-27B, alias-huge -> MiMo-V2.6-Pro,
#: alias-fast -> GPT-OSS-120b, alias-large -> Qwen3.8-Flash).
MODEL_FAMILY: dict[str, str] = {
    "kit.glm-5.3-flash": "glm",
    "kit.glm-5.3": "glm",
    "kit.deepseek-v4-flash": "deepseek",
    "kit.mistral-small-4-119b-a8b": "mistral",
    "deepseek-v4.1-flash-at-hzdr": "deepseek",
    "alias-code": "qwen",
    "alias-large": "qwen",
    "alias-qwen3.8-flash-next": "qwen",
    "alias-huge": "mimo",
    "alias-mimo-v2.6-pro": "mimo",
    "alias-fast": "gpt-oss",
    "alias-glm-5.3-flash": "glm",
    "alias-kimi-k3-1m": "kimi",
    "alias-muse-spark": "muse",
    "alias-deepseek-v41-flash-booster": "deepseek",
    "alias-mistral-large": "mistral",
}

#: Server-side alias spellings: the name says nothing about what serves it.
_ALIAS_PREFIXES = ("alias-", "alias.")

#: Gateway prefixes that decorate an id without changing what serves it.
_PROVIDER_PREFIXES = ("kit.", "azure.", "google.")


def _base_name(model: str) -> str:
    """``model`` with a known gateway prefix removed (case-insensitive)."""
    low = (model or "").lower()
    for p in _PROVIDER_PREFIXES:
        if low.startswith(p):
            return model[len(p):]
    return model


#: How long one listing's word on an alias stays good. Per process, short:
#: an alias is a server-side name its operator may repoint at any time.
_ALIAS_CHECK_TTL_S = 600.0
#: alias id -> (when the listing was read, what the listing says serves it).
_alias_seen: dict[str, tuple[float, str]] = {}


def remember_listing(entries: list) -> None:
    """Record what a ``/v1/models`` answer says serves each alias it lists.

    Called by the one listing writer (``model_capabilities._remember_served``),
    so every fetch of a listing -- the classifier's, the roster gate's --
    refreshes the check. The evidence is what the entry says beside its id:
    ``root``/``parent`` (vLLM, the served weights), ``info.base_model_id``,
    ``info.name`` and ``info.meta.description`` (Open-WebUI). The id itself
    is never evidence: ``alias-glm-...`` naming GLM proves nothing.
    """
    now = time.time()
    for e in entries or ():
        if not isinstance(e, dict):
            continue
        info = e.get("info") if isinstance(e.get("info"), dict) else {}
        mid = str(info.get("id") or e.get("id") or "").strip()
        if not mid.lower().startswith(_ALIAS_PREFIXES):
            continue
        meta = info.get("meta") if isinstance(info.get("meta"), dict) else {}
        said = " ".join(str(x) for x in (
            e.get("root"), e.get("parent"), info.get("base_model_id"),
            info.get("name"), meta.get("description")) if x)
        _alias_seen[mid] = (now, said.lower().replace(mid.lower(), " "))


def checked_family(model: str) -> str:
    """The table's family of an alias, ONLY when a fresh listing agrees.

    "" (unknown) when the table does not know the alias, when no listing was
    read in this process within :data:`_ALIAS_CHECK_TTL_S`, or when the
    listing's own word on what serves it does not name the table's family
    (a repointed alias). Fail closed: unknown is never independent.
    """
    fam = lookup(model)
    hit = _alias_seen.get((model or "").strip())
    if not fam or not hit or time.time() - hit[0] >= _ALIAS_CHECK_TTL_S:
        return ""
    squash = lambda t: re.sub(r"[^a-z0-9]", "", t.lower())  # noqa: E731
    return fam if squash(fam) in squash(hit[1]) else ""


def lookup(model: str) -> str:
    """The curated family of ``model``, or "" when the table does not know it.

    The review gate's semantics: an empty return is not "no family", it is
    "unknown", and every caller treats it as a refusal -- a reviewer cannot
    be shown independent of an author whose family nobody can name.
    """
    return MODEL_FAMILY.get((model or "").strip(), "")


def family_of(model: str, *, checked: bool = False) -> str:
    """The vendor family of a served model id (lower-case), table first.

    A curated id returns its recorded family -- that is what makes two
    alias names of the same vendor agree and two of different vendors
    differ (the measured collapse pinned here). With ``checked`` (the
    classifier gate), an alias counts only through :func:`checked_family`:
    a fresh listing must agree with the table. An ``alias-*`` id the
    table has never seen is unknown (""), and every gate that compares
    families treats unknown as "not shown independent". Any other id falls
    back to the old heuristic: strip a known gateway prefix and the
    ``standard-`` spelling, then the leading alphabetic run, so an
    unrecognised vendor still returns a sane first token.
    """
    base = ((model or "").strip() or "").lower()
    if checked and base.startswith(_ALIAS_PREFIXES):
        return checked_family(model)
    known = lookup(model)
    if known:
        return known
    if not base:
        return ""
    if base.startswith(_ALIAS_PREFIXES):
        # An alias the table does not know is UNKNOWN, never the token
        # "alias": its spelling says nothing about what serves it, and a
        # pseudo-family "alias" would read as different from every real
        # family -- an unknown actor could then be judged by its own vendor.
        return ""
    base = _base_name(model).lower()
    if base.startswith("standard-"):
        base = base[len("standard-"):]
    m = re.match(r"[a-z]+", base)
    return m.group(0) if m else ""
