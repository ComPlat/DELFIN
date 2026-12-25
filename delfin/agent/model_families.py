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


def lookup(model: str) -> str:
    """The curated family of ``model``, or "" when the table does not know it.

    The review gate's semantics: an empty return is not "no family", it is
    "unknown", and every caller treats it as a refusal -- a reviewer cannot
    be shown independent of an author whose family nobody can name.
    """
    return MODEL_FAMILY.get((model or "").strip(), "")


def family_of(model: str) -> str:
    """The vendor family of a served model id (lower-case), table first.

    A curated id returns its recorded family -- that is what makes two
    alias names of the same vendor agree and two of different vendors
    differ (the measured collapse pinned here). An ``alias-*`` id the
    table has never seen is unknown (""), and every gate that compares
    families treats unknown as "not shown independent". Any other id falls
    back to the old heuristic: strip a known gateway prefix and the
    ``standard-`` spelling, then the leading alphabetic run, so an
    unrecognised vendor still returns a sane first token.
    """
    known = lookup(model)
    if known:
        return known
    base = ((model or "").strip() or "").lower()
    if not base:
        return ""
    if base.startswith(_ALIAS_PREFIXES):
        # An alias the table does not know is UNKNOWN, never the token
        # "alias": its spelling says nothing about what serves it, and a
        # pseudo-family "alias" would read as different from every real
        # family -- an unknown actor could then be judged by its own vendor.
        return ""
    import re
    base = _base_name(model).lower()
    if base.startswith("standard-"):
        base = base[len("standard-"):]
    m = re.match(r"[a-z]+", base)
    return m.group(0) if m else ""
