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


#: How long one listing's word on an alias stays good: the same hour the
#: served-model cache keeps the listing it came with
#: (``model_capabilities._SERVED_TTL_S``, pinned equal by a test), so an
#: expired check and an expired roster are refetched together.
_ALIAS_CHECK_TTL_S = 3600.0
#: (endpoint, alias id) -> (monotonic time the listing was read, the machine
#: fields that say what serves the alias). Per process.
_alias_seen: dict[tuple[str, str], tuple[float, str]] = {}


def _endpoint_key(base_url: str) -> str:
    return (base_url or "").strip().rstrip("/").lower()


def remember_listing(base_url: str, entries: list) -> None:
    """Record what one endpoint's ``/v1/models`` answer says serves each alias.

    Called by the one listing writer (``model_capabilities._remember_served``),
    so every fetch of a listing -- the classifier's, the roster gate's --
    refreshes the check. Only MACHINE fields are evidence: ``root`` and
    ``parent`` (the served weights, vLLM) and ``info.base_model_id``
    (Open-WebUI). Free text (``info.name``, a description) is never read: a
    repointed alias keeps its old human-written text. The id itself is never
    evidence either: ``alias-glm-...`` naming GLM proves nothing.
    """
    now, where = time.monotonic(), _endpoint_key(base_url)
    for e in entries or ():
        if not isinstance(e, dict):
            continue
        info = e.get("info") if isinstance(e.get("info"), dict) else {}
        mid = _base_name(str(info.get("id") or e.get("id") or "").strip()).strip()
        if not mid.lower().startswith(_ALIAS_PREFIXES):
            continue
        said = " ".join(str(x) for x in (
            e.get("root"), e.get("parent"), info.get("base_model_id")) if x)
        _alias_seen[(where, mid)] = (now, said.lower().replace(mid.lower(), " "))


def _names(family: str, text: str) -> bool:
    """``family`` as a whole token of ``text``: no letter or digit before it,
    no letter after it (``qwen3.8`` names qwen, ``biglm`` does not name glm)."""
    return re.search(r"(?<![a-z0-9])" + re.escape(family) + r"(?![a-z])",
                     text) is not None


def checked_family(model: str, base_url: str) -> str:
    """The table's family of an alias, ONLY when this endpoint's listing agrees.

    "" (unknown) when the table does not know the alias; when ``base_url``'s
    listing was not read in this process within :data:`_ALIAS_CHECK_TTL_S`;
    when its machine fields do not name the table's family as a whole token
    (a repointed alias, or a listing with no such field); or when they ALSO
    name another family of the table. Fail closed: unknown is never
    independent.
    """
    key = _base_name((model or "").strip()).strip()
    fam = lookup(key)
    hit = _alias_seen.get((_endpoint_key(base_url), key))
    if not fam or not hit or time.monotonic() - hit[0] >= _ALIAS_CHECK_TTL_S:
        return ""
    others = set(MODEL_FAMILY.values()) - {fam}
    if not _names(fam, hit[1]) or any(_names(o, hit[1]) for o in others):
        return ""
    return fam


def lookup(model: str) -> str:
    """The curated family of ``model``, or "" when the table does not know it.

    The review gate's semantics: an empty return is not "no family", it is
    "unknown", and every caller treats it as a refusal -- a reviewer cannot
    be shown independent of an author whose family nobody can name.
    """
    return MODEL_FAMILY.get((model or "").strip(), "")


def family_of(model: str, *, checked: str | None = None) -> str:
    """The vendor family of a served model id (lower-case), table first.

    A curated id returns its recorded family -- that is what makes two
    alias names of the same vendor agree and two of different vendors
    differ (the measured collapse pinned here). With ``checked`` (the
    endpoint the gate asks), an alias counts only through
    :func:`checked_family`: that endpoint's fresh listing must agree with the
    table. An ``alias-*`` id the
    table has never seen is unknown (""), and every gate that compares
    families treats unknown as "not shown independent". The alias rule is
    asked after a known gateway prefix is stripped too: ``kit.alias-code``
    is the same server-side alias as ``alias-code`` and must not fall into
    the heuristic, which would read the pseudo-family ``alias``. Any other
    id falls back to the old heuristic: strip a known gateway prefix and
    the ``standard-`` spelling, then the leading alphabetic run, so an
    unrecognised vendor still returns a sane first token.
    """
    base = ((model or "").strip() or "").lower()
    stripped = _base_name(model).strip()
    is_alias = (base.startswith(_ALIAS_PREFIXES)
                or stripped.lower().startswith(_ALIAS_PREFIXES))
    if checked is not None and is_alias:
        # The listing names the alias without the gateway prefix.
        return checked_family(stripped, checked)
    known = lookup(model) or (lookup(stripped) if stripped != model else "")
    if known:
        return known
    if not base:
        return ""
    if is_alias:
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
