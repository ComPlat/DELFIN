"""smiles_converter=AUTO: which constructors build a SMILES, and what replaces a missing one.

The measured rule (AUTO_BUILDER_1812, held-out, family-disjoint): no learned
per-class router beats the best single constructor, but a fixed pair judged by
WEDDELL does as well as the best single tool on the crystal isomer at a third
of its time, and far better on the metal-ligand shell.  So AUTO is

    MANTA2 + Molassembler build their full ensembles; WEDDELL picks;
    among frames WEDDELL rates equal, MANTA2 comes first.

With ``AUTO_THOROUGH=yes`` a coordination number of 7 or more, or a hapto
ligand, adds rxembed when it is installed (CN7+ 20.0 -> 28.6 %, n = 54, at
about 15x the time; not held-out validated, so it is opt-in).

A metal-free SMILES takes the organic route (``AUTO_ORGANIC_ROUTE``, on by
default since 31.12.2026): ETKDG builds first, MANTA2 and Molassembler stay as
comparison arms, and Molassembler is left out when the SMILES sets R/S or E/Z
(it enumerates every stereoisomer and does not keep the declared one).
``AUTO_ORGANIC_ROUTE=no`` in the CONTROL gives the route AUTO had before, tool
for tool.  The funnel passes the CONTROL's keys, so the process environment
does not reach the switch in a job: the freeze leg is the CONTROL line.

:func:`route_constructors` (also reachable as ``route``) is the one place that
names the tools; :data:`RULE_TABLE_VERSION` changes with it.  It is not
``delfin.ensemble_router.route``: that one picks a MANTA-internal class
specialist and is off by default; this one picks whole constructors.  The
fallback chain for a tool that is missing or fails on a molecule is
:data:`FALLBACK_ORDER`; every substitution is logged by the caller
(``delfin.workflows.constructor_funnel``) and recorded in the selection report.

Imported only when ``smiles_converter=AUTO`` (or a test) asks for it.
"""

from __future__ import annotations

import importlib.util
import os
import sys
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Sequence

from delfin.common.etkdg_builder import (conformer_override, etkdg_conformer_count,
                                         etkdg_refusal, etkdg_rotatable_bonds)

__all__ = [
    "RULE_TABLE_VERSION", "PAIR", "TOOL_PREFERENCE", "FALLBACK_ORDER",
    "route", "route_constructors", "smiles_features", "installed_tools", "substitute_for",
    "organic_left_out",
]

#: Version of the rule table in :func:`route_constructors`; bump it with any
#: change to the route a run with every switch at its default takes.  A rule
#: behind a switch (AUTO_ORGANIC_ROUTE) also names itself in the note.
#: auto-2026-12-31: the organic route is on by default and leaves Molassembler
#: out for a SMILES that sets R/S or E/Z (auto-2026-12-18: organic route off).
RULE_TABLE_VERSION = "auto-2026-12-31"

#: The organic route's switch, ON by default (user, 31.12.2026, measured on 200
#: COD organics: first frame <= 0.5 A from the crystal +8 points, 21 won / 5 lost;
#: hard picks 4 -> 0, stereo unchanged).  ``AUTO_ORGANIC_ROUTE=no`` gives every route AUTO
#: returned before the switch existed, tool for tool; with a metal nothing
#: changes either way.  On, a metal-free SMILES builds ETKDG first; the rest of
#: the route stays as comparison arms.
ORGANIC_ROUTE = "AUTO_ORGANIC_ROUTE"

#: Values of ORGANIC_ROUTE that switch the organic route off; anything else,
#: absent and empty included, leaves it on.
_ORGANIC_ROUTE_OFF = ("no", "false", "0", "off", "n")

#: The measured pair, MANTA2 first: it is also the tie preference.
PAIR = ("manta2", "molassembler")

#: Among frames WEDDELL rates equal, the earlier tool here comes first.
#: The organic route (AUTO_ORGANIC_ROUTE, on by default) puts "etkdg" first
#: for a metal-free SMILES; this table ranks it first among equals too, so the
#: organic route's ensemble leads the pool the same way (auto_builder.route
#: appends the measured pair behind it as the comparison arms).
TOOL_PREFERENCE = ("etkdg", "manta2", "molassembler", "rxembed", "normal")

#: What a tool that is missing or fails on a molecule hands over to, in order.
FALLBACK_ORDER = ("etkdg", "molassembler", "manta2", "rxembed", "normal")

#: Tools DELFIN always has: its own MANTA2 and the NORMAL converter.
_ALWAYS = ("manta2", "normal")


def smiles_features(smiles: str) -> Dict[str, object]:
    """The SMILES-only features the rule reads: the largest coordination number
    of any metal, and whether any metal binds two atoms that are bonded to each
    other (a hapto ligand).  ``{'cn': None, 'hapto': False}`` when the SMILES
    cannot be read or holds no metal."""
    out: Dict[str, object] = {"cn": None, "hapto": False, "n_metals": 0}
    try:
        from rdkit import Chem
        params = Chem.SmilesParserParams()
        params.sanitize = False
        params.removeHs = False
        mol = Chem.MolFromSmiles(str(smiles or "").strip(), params)
    except Exception:                               # noqa: BLE001
        mol = None
    if mol is None:
        return out
    from delfin.common.external_builders import _NON_METALS
    metals = [a for a in mol.GetAtoms() if a.GetSymbol() not in _NON_METALS]
    out["n_metals"] = len(metals)
    best_cn = None
    hapto = False
    for metal in metals:
        neighbours = [n.GetIdx() for n in metal.GetNeighbors()
                      if n.GetSymbol() in _NON_METALS]
        cn = len(neighbours)
        best_cn = cn if best_cn is None else max(best_cn, cn)
        for i, a in enumerate(neighbours):
            for b in neighbours[i + 1:]:
                if mol.GetBondBetweenAtoms(a, b) is not None:
                    hapto = True
    out["cn"] = best_cn
    out["hapto"] = hapto
    return out


def _tool_is_installed(tool: str, environ: Optional[Mapping[str, str]] = None) -> bool:
    if tool in _ALWAYS:
        return True
    try:
        from delfin.common import external_builders as eb
        info = eb.TOOLS[eb.tool_key(tool)]
        python = eb.tool_python(tool, dict(environ) if environ is not None else None)
    except Exception:                               # noqa: BLE001
        return False
    if python and python != sys.executable:
        return os.access(python, os.X_OK)
    return importlib.util.find_spec(info["module"]) is not None


def installed_tools(tools: Iterable[str] = ("manta2", "molassembler", "rxembed", "normal"),
                    environ: Optional[Mapping[str, str]] = None) -> List[str]:
    """Which of *tools* this machine can build with."""
    return [t for t in tools if _tool_is_installed(t, environ)]


def _organic_route_yes(environ: Optional[Mapping[str, str]] = None) -> bool:
    """Whether the organic route is on: unless ``AUTO_ORGANIC_ROUTE`` says no
    (absent and empty mean the default, on; any other value, also one the
    validator would refuse, reads as on).  The funnel passes the CONTROL's
    keys as *environ* (the process environment is then not read); without it
    the process environment is read."""
    env = os.environ if environ is None else environ
    return str(env.get(ORGANIC_ROUTE) or "").strip().lower() not in _ORGANIC_ROUTE_OFF


def _declares_stereo(smiles: str) -> bool:
    """Whether *smiles* sets R/S, E/Z or another chiral mark (the stereo
    gate's own reading of the SMILES)."""
    try:
        from delfin.common.stereo_gate import _stereo_gate_declared
        declared = _stereo_gate_declared(str(smiles or "").strip())
    except Exception:                               # noqa: BLE001
        return False
    if declared is None:
        return False
    _template, centres, bonds, uncovered = declared
    return bool(centres or bonds or uncovered)


def organic_left_out(smiles: str, environ: Optional[Mapping[str, str]] = None) -> tuple:
    """The tools the organic route leaves out for *smiles* -- in the route and
    as a fallback: ``("molassembler",)`` for a metal-free SMILES that sets R/S
    or E/Z while the organic route is on, else ``()``.

    Molassembler enumerates every stereoisomer and embeds each; it does not
    keep the stereo the SMILES declares.  On 200 COD organics 74.6 % of its
    frames had the wrong R/S or E/Z (RDKit from 3D and WEDDELL agree); WEDDELL
    sorted them out, so they cost build and judge time and gave nothing.
    """
    if not _organic_route_yes(environ):
        return ()
    if smiles_features(smiles).get("n_metals") != 0 or not _declares_stereo(smiles):
        return ()
    return ("molassembler",)


def route_constructors(smiles: str, installed: Sequence[str], thorough: bool = False,
                       *, note: Optional[Callable[[str], None]] = None,
                       environ: Optional[Mapping[str, str]] = None) -> List[str]:
    """The constructors that build *smiles* under AUTO, in their order.

    A metal complex, and every SMILES with the organic route off: MANTA2 +
    Molassembler, MANTA2 first.  ``thorough`` and CN >= 7 or a hapto
    ligand: rxembed as well, when installed.  A missing Molassembler is replaced
    by rxembed when that is installed (MANTA2 alone otherwise); *note* receives
    one sentence per substitution.

    The organic route (on unless ``AUTO_ORGANIC_ROUTE=no``) and a metal-free
    SMILES: ``etkdg`` builds first, the rest of the route stays as comparison
    arms, without Molassembler when the SMILES sets R/S or E/Z
    (:func:`organic_left_out`).  With a metal, and with the switch off,
    nothing changes.
    """
    have = set(installed) | set(_ALWAYS)
    tools: List[str] = []
    organic = _organic_route_yes(environ)
    left_out = organic_left_out(smiles, environ)
    if organic and "etkdg" not in tools:
        feats = smiles_features(smiles)
        try:
            refusal = etkdg_refusal(smiles) if feats.get("n_metals") == 0 else None
        except Exception as exc:                    # noqa: BLE001 -- no RDKit
            refusal = f"the SMILES cannot be checked ({type(exc).__name__})"
        if refusal is not None:
            # What ETKDG cannot build as written (unreadable, hypervalent,
            # atropisomer or cumulene stereo) keeps the rest of the route.
            if note is not None:
                note(f"{ORGANIC_ROUTE}: ETKDG not planned -- {refusal}")
        elif feats.get("n_metals") == 0:
            n_rot = etkdg_rotatable_bonds(smiles)
            tools.append("etkdg")
            if note is not None:
                rule = (f"min(300, 10 + 20 * {n_rot} rotatable bonds) = "
                        f"{etkdg_conformer_count(smiles, environ={})}")
                override = conformer_override(environ=environ)
                size = (f"{rule} conformers" if override is None else
                        f"ETKDG_CONFORMERS = {override} conformers in place of "
                        f"the size rule {rule}")
                note(f"{ORGANIC_ROUTE}: ETKDG builds first for a metal-free "
                     f"SMILES ({size})")
    for tool in PAIR:
        if tool in left_out:
            if note is not None:
                note(f"{ORGANIC_ROUTE}: {tool} left out -- the SMILES sets R/S or E/Z, "
                     f"and {tool} enumerates every stereoisomer instead of keeping it")
        elif tool in have:
            tools.append(tool)
        elif note is not None:
            note(f"{tool} is not installed")
    if "molassembler" not in tools and "molassembler" not in left_out:
        if "rxembed" in have:
            tools.append("rxembed")
            if note is not None:
                note("molassembler is missing: rxembed builds in its place")
        elif note is not None:
            note("molassembler is missing and rxembed is not installed: MANTA2 builds alone")
    if thorough and "rxembed" in have and "rxembed" not in tools:
        feats = smiles_features(smiles)
        cn = feats.get("cn")
        if feats.get("hapto") or (isinstance(cn, int) and cn >= 7):
            tools.append("rxembed")
            if note is not None:
                note(f"AUTO_THOROUGH: CN {cn}, hapto {bool(feats.get('hapto'))}: rxembed added")
    return tools


#: The name the design gives the entry ("auto" names
#: ``delfin.common.auto_builder.route(smiles, installed, thorough=False)``).
route = route_constructors


def substitute_for(failed: str, planned: Sequence[str], installed: Sequence[str],
                   left_out: Sequence[str] = ()) -> Optional[str]:
    """The tool that takes over from *failed*, or ``None``.

    The next tool after *failed* in :data:`FALLBACK_ORDER` that is installed,
    not already planned and not *left_out* (what the route left out for this
    SMILES, :func:`organic_left_out`).  NORMAL is not a substitute here: it is
    the last resort only when no tool built anything (the caller decides that).
    """
    have = set(installed) | set(_ALWAYS)
    order = list(FALLBACK_ORDER)
    start = order.index(failed) + 1 if failed in order else 0
    for tool in order[start:]:
        if tool == "normal":
            return None
        if tool in have and tool not in planned and tool not in left_out:
            return tool
    return None
