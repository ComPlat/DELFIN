"""Schema validation for CONTROL.txt configurations."""
from __future__ import annotations

from dataclasses import dataclass
import difflib
import math
import functools
import logging
import re
from typing import Any, Callable, Iterable, Mapping, MutableMapping, Optional

from delfin.common import relativity_table
from delfin.common.control_advisory_keys import ADVISORY_KEYS as _ADVISORY_KEYS
from delfin.common.tddft_settings import (
    coerce_additions as coerce_tddft_additions,
    coerce_bool as coerce_tddft_bool,
    coerce_maxdim as coerce_tddft_maxdim,
    coerce_maxiter as coerce_tddft_maxiter,
)


def _as_tddft_flag(key: str) -> Callable[[Any], str]:
    """true/false for a TDDFT_* switch, refusing typos instead of reading them as false."""
    return lambda value: "true" if coerce_tddft_bool(value, key) else "false"

logger = logging.getLogger(__name__)

ORCA_SOLVENTS = (
    "1,1,1-trichloroethane",
    "1,1,2-trichloroethane",
    "1,2,4-trimethylbenzene",
    "1,2-dibromoethane",
    "1,2-dichloroethane",
    "1,2-ethanediol",
    "1,4-dioxane",
    "dioxane",
    "1-bromo-2-methylpropane",
    "1-bromooctane",
    "bromooctane",
    "1-bromopentane",
    "1-bromopropane",
    "1-butanol",
    "butanol",
    "1-chlorohexane",
    "chlorohexane",
    "1-chloropentane",
    "1-chloropropane",
    "1-decanol",
    "decanol",
    "1-fluorooctane",
    "1-heptanol",
    "heptanol",
    "1-hexanol",
    "hexanol",
    "1-hexene",
    "1-hexyne",
    "1-iodobutane",
    "1-iodohexadecane",
    "hexadecyliodide",
    "1-iodopentane",
    "1-iodopropane",
    "1-nitropropane",
    "1-nonanol",
    "nonanol",
    "1-octanol",
    "octanol",
    "1-pentanol",
    "pentanol",
    "1-pentene",
    "1-propanol",
    "propanol",
    "2,2,2-trifluoroethanol",
    "2,2,4-trimethylpentane",
    "isooctane",
    "2,4-dimethylpentane",
    "2,4-dimethylpyridine",
    "2,6-dimethylpyridine",
    "2-bromopropane",
    "2-butanol",
    "secbutanol",
    "2-chlorobutane",
    "2-heptanone",
    "2-hexanone",
    "2-methoxyethanol",
    "methoxyethanol",
    "2-methyl-1-propanol",
    "isobutanol",
    "2-methyl-2-propanol",
    "2-methylpentane",
    "2-methylpyridine",
    "2methylpyridine",
    "2-nitropropane",
    "2-octanone",
    "2-pentanone",
    "2-propanol",
    "isopropanol",
    "2-propen-1-ol",
    "e-2-pentene",
    "3-methylpyridine",
    "3-pentanone",
    "4-heptanone",
    "4-methyl-2-pentanone",
    "4methyl2pentanone",
    "4-methylpyridine",
    "5-nonanone",
    "acetic acid",
    "aceticacid",
    "acetone",
    "acetonitrile",
    "mecn",
    "ch3cn",
    "acetophenone",
    "ammonia",
    "aniline",
    "anisole",
    "benzaldehyde",
    "benzene",
    "benzonitrile",
    "benzyl alcohol",
    "benzylalcohol",
    "bromobenzene",
    "bromoethane",
    "bromoform",
    "butanal",
    "butanoic acid",
    "butanone",
    "butanonitrile",
    "butyl ethanoate",
    "butyl acetate",
    "butylacetate",
    "butylamine",
    "n-butylbenzene",
    "butylbenzene",
    "sec-butylbenzene",
    "secbutylbenzene",
    "tert-butylbenzene",
    "tbutylbenzene",
    "carbon disulfide",
    "carbondisulfide",
    "cs2",
    "carbon tetrachloride",
    "ccl4",
    "chlorobenzene",
    "chloroform",
    "chcl3",
    "a-chlorotoluene",
    "o-chlorotoluene",
    "conductor",
    "m-cresol",
    "mcresol",
    "o-cresol",
    "cyclohexane",
    "cyclohexanone",
    "cyclopentane",
    "cyclopentanol",
    "cyclopentanone",
    "decalin",
    "cis-decalin",
    "n-decane",
    "decane",
    "dibromomethane",
    "dibutylether",
    "o-dichlorobenzene",
    "odichlorobenzene",
    "e-1,2-dichloroethene",
    "z-1,2-dichloroethene",
    "dichloromethane",
    "ch2cl2",
    "dcm",
    "diethyl ether",
    "diethylether",
    "diethyl sulfide",
    "diethylamine",
    "diiodomethane",
    "diisopropyl ether",
    "diisopropylether",
    "cis-1,2-dimethylcyclohexane",
    "dimethyl disulfide",
    "n,n-dimethylacetamide",
    "dimethylacetamide",
    "n,n-dimethylformamide",
    "dimethylformamide",
    "dmf",
    "dimethylsulfoxide",
    "dmso",
    "diphenylether",
    "dipropylamine",
    "n-dodecane",
    "dodecane",
    "ethanethiol",
    "ethanol",
    "ethyl acetate",
    "ethylacetate",
    "ethanoate",
    "ethyl methanoate",
    "ethyl phenyl ether",
    "ethoxybenzene",
    "ethylbenzene",
    "fluorobenzene",
    "formamide",
    "formic acid",
    "furan",
    "furane",
    "n-heptane",
    "heptane",
    "n-hexadecane",
    "hexadecane",
    "n-hexane",
    "hexane",
    "hexanoic acid",
    "iodobenzene",
    "iodoethane",
    "iodomethane",
    "isopropylbenzene",
    "p-isopropyltoluene",
    "isopropyltoluene",
    "mesitylene",
    "methanol",
    "methyl benzoate",
    "methyl butanoate",
    "methyl ethanoate",
    "methyl methanoate",
    "methyl propanoate",
    "n-methylaniline",
    "methylcyclohexane",
    "n-methylformamide",
    "methylformamide",
    "nitrobenzene",
    "phno2",
    "nitroethane",
    "nitromethane",
    "meno2",
    "o-nitrotoluene",
    "onitrotoluene",
    "n-nonane",
    "nonane",
    "n-octane",
    "octane",
    "n-pentadecane",
    "pentadecane",
    "octanol(wet)",
    "wetoctanol",
    "woctanol",
    "pentanal",
    "n-pentane",
    "pentane",
    "pentanoic acid",
    "pentyl ethanoate",
    "pentylamine",
    "perfluorobenzene",
    "hexafluorobenzene",
    "phenol",
    "propanal",
    "propanoic acid",
    "propanonitrile",
    "propyl ethanoate",
    "propylamine",
    "pyridine",
    "tetrachloroethene",
    "c2cl4",
    "tetrahydrofuran",
    "thf",
    "tetrahydrothiophene-s,s-dioxide",
    "tetrahydrothiophenedioxide",
    "sulfolane",
    "tetralin",
    "thiophene",
    "thiophenol",
    "toluene",
    "trans-decalin",
    "tributylphosphate",
    "trichloroethene",
    "triethylamine",
    "n-undecane",
    "undecane",
    "water",
    "h2o",
    "xylene",
    "m-xylene",
    "o-xylene",
    "p-xylene",
)

_SOLVENTS_LOWER = {name.lower(): name for name in ORCA_SOLVENTS}

# Named density functionals understood by ORCA's simple-input keyword line.
# This list drives both the CONTROL validator and the ORCA-builder dropdown.
# It is intentionally broad — ORCA also supports the full LibXC catalogue via
# ``LibXC(...)`` and user-defined functional blocks, so an unknown name here is
# passed through rather than rejected (see ``_as_functional``).
ORCA_FUNCTIONALS = (
    # --- Local density approximation (LDA) -------------------------------
    "HFS",
    "LSD",
    "LDA",
    "VWN",
    "VWN5",
    "VWN3",
    "PWLDA",
    # --- Generalized gradient approximation (GGA) ------------------------
    "BNULL",
    "BVWN",
    "BP",
    "BP86",
    "PW91",
    "mPWPW",
    "mPWLYP",
    "BLYP",
    "GP",
    "GLYP",
    "PBE",
    "PBEsol",
    "revPBE",
    "RPBE",
    "PWP",
    "OLYP",
    "OPBE",
    "XLYP",
    "BPBE",
    "BPW91",
    "B97-D",
    "B97-D3",
    "B97-D4",
    "PW86PBE",
    "RPW86PBE",
    # --- Meta-GGA --------------------------------------------------------
    "M06L",
    "TPSS",
    "revTPSS",
    "SCANfunc",
    "SCAN",
    "RSCAN",
    "R2SCAN",
    "B97M-V",
    "B97M-D3BJ",
    "B97M-D4",
    "MN12L",
    "MN15L",
    "TASKxc",
    # --- Hybrid GGA ------------------------------------------------------
    "B1LYP",
    "B1P",
    "G1LYP",
    "G1P",
    "B3LYP",
    "B3LYP/G",
    "B3P",
    "B3P86",
    "G3LYP",
    "G3P",
    "PBE0",
    "PWP1",
    "mPW1PW",
    "mPW1LYP",
    "PW91_0",
    "PW1PW",
    "O3LYP",
    "X3LYP",
    "B97",
    "B97-3c",
    "BHANDHLYP",
    "BHLYP",
    "B1PW91",
    "B3PW91",
    "revPBE0",
    "revPBE38",
    # --- Hybrid meta-GGA -------------------------------------------------
    "TPSSh",
    "TPSS0",
    "PW6B95",
    "B1B95",
    "mPW1B95",
    "M06",
    "M062X",
    "M06HF",
    "M08HX",
    "M08SO",
    "MN15",
    "PWB6K",
    "PW6B95",
    "r2SCANh",
    "r2SCAN0",
    "r2SCAN50",
    # --- Range-separated hybrids -----------------------------------------
    "wB97",
    "wB97X",
    "wB97X-D3",
    "wB97X-D3BJ",
    "wB97X-V",
    "wB97X-D4",
    "wB97X-D4rev",
    "wB97M-V",
    "wB97M-D3BJ",
    "wB97M-D4",
    "wB97M-D4rev",
    "CAM-B3LYP",
    "LC-BLYP",
    "LC-PBE",
    "LC-B3LYP",
    "LC-wPBE",
    "wr2SCAN",
    "wB97X-2",
    # --- Double hybrids --------------------------------------------------
    "B2PLYP",
    "RI-B2PLYP",
    "B2GP-PLYP",
    "B2K-PLYP",
    "B2T-PLYP",
    "mPW2PLYP",
    "PWPB95",
    "DSD-BLYP",
    "DSD-PBEP86",
    "DSD-PBEB95",
    "revDSD-PBEP86/2021",
    "revDOD-PBEP86/2021",
    "PBE-QIDH",
    "PBE0-DH",
    "PBE0-2",
    "RSX-QIDH",
    "RSX-0DH",
    "r2SCAN0-DH",
    "r2SCAN-CIDH",
    "r2SCAN-QIDH",
    "r2SCAN0-2",
    "Pr2SCAN50",
    "kPr2SCAN50",
    "wPr2SCAN50",
    "Pr2SCAN69",
    # --- Composite "3c" methods ------------------------------------------
    "HF-3c",
    "PBEh-3c",
    "r2SCAN-3c",
)

_FUNCTIONALS_LOWER = {name.lower(): name for name in ORCA_FUNCTIONALS}

# Separator-insensitive lookup so that LC-B3LYP / LC_B3LYP / "LC B3LYP" and
# M06-2X / M062X all resolve to the same canonical spelling.
_FUNCTIONALS_NOSEP: dict[str, str] = {}
for _func_name in ORCA_FUNCTIONALS:
    _FUNCTIONALS_NOSEP.setdefault(re.sub(r"[-_\s]", "", _func_name.lower()), _func_name)

ORCA_BASIS_SETS = (
    "STO-3G",
    "MINI",
    "MINIS",
    "MINIX",
    "MIDI",
    "3-21G",
    "3-21GSP",
    "4-22GSP",
    "6-31G",
    "6-31G*",
    "m6-31G",
    "m6-31G*",
    "6-31G**",
    "6-31G(d)",
    "6-31G(d,p)",
    "6-31G(2d)",
    "6-31G(2d,p)",
    "6-31G(2d,2p)",
    "6-31G(2df)",
    "6-31G(2df,2p)",
    "6-31G(2df,2pd)",
    "6-31+G*",
    "6-31+G**",
    "6-31+G(d)",
    "6-31+G(d,p)",
    "6-31+G(2d)",
    "6-31+G(2d,p)",
    "6-31+G(2d,2p)",
    "6-31+G(2df)",
    "6-31+G(2df,2p)",
    "6-31+G(2df,2pd)",
    "6-31++G**",
    "6-31++G(d,p)",
    "6-31++G(2d,p)",
    "6-31++G(2d,2p)",
    "6-31++G(2df,2p)",
    "6-31++G(2df,2pd)",
    "6-311G",
    "6-311G*",
    "6-311G**",
    "6-311G(d)",
    "6-311G(d,p)",
    "6-311G(2d)",
    "6-311G(2d,p)",
    "6-311G(2d,2p)",
    "6-311G(2df)",
    "6-311G(2df,2p)",
    "6-311G(2df,2pd)",
    "6-311G(3df)",
    "6-311G(3df,3pd)",
    "6-311+G*",
    "6-311+G**",
    "6-311+G(d)",
    "6-311+G(d,p)",
    "6-311+G(2d)",
    "6-311+G(2d,p)",
    "6-311+G(2d,2p)",
    "6-311+G(2df)",
    "6-311+G(2df,2p)",
    "6-311+G(2df,2pd)",
    "6-311+G(3df)",
    "6-311+G(3df,2p)",
    "6-311+G(3df,3pd)",
    "6-311++G**",
    "6-311++G(d,p)",
    "6-311++G(2d,p)",
    "6-311++G(2d,2p)",
    "6-311++G(2df,2p)",
    "6-311++G(2df,2pd)",
    "6-311++G(3df,3pd)",
    "SV",
    "SV(P)",
    "SVP",
    "TZV",
    "TZV(P)",
    "TZVP",
    "TZVPP",
    "QZVP",
    "QZVPP",
    "DKH-SV(P)",
    "DKH-SVP",
    "DKH-TZV(P)",
    "DKH-TZVP",
    "DKH-TZVPP",
    "DKH-QZVP",
    "DKH-QZVPP",
    "ZORA-SV(P)",
    "ZORA-SVP",
    "ZORA-TZV(P)",
    "ZORA-TZVP",
    "ZORA-TZVPP",
    "ZORA-QZVP",
    "ZORA-QZVPP",
    "def2-mSVP",
    "def2-mTZVP",
    "def2-mTZVPP",
    "def2-SV(P)",
    "def2-SVP",
    "def2-TZVP(-f)",
    "def2-TZVP",
    "def2-TZVPP",
    "def2-QZVP",
    "def2-QZVPP",
    "def2-SVPD",
    "def2-TZVPD",
    "def2-TZVPPD",
    "def2-QZVPD",
    "def2-QZVPPD",
    "dhf-SV(P)",
    "dhf-SVP",
    "dhf-TZVP",
    "dhf-TZVPP",
    "dhf-QZVP",
    "dhf-QZVPP",
    "dhf-SV(P)-2c",
    "dhf-SVP-2c",
    "dhf-TZVP-2c",
    "dhf-TZVPP-2c",
    "dhf-QZVP-2c",
    "dhf-QZVPP-2c",
    "DKH-def2-SV(P)",
    "DKH-def2-SVP",
    "DKH-def2-TZVP(-f)",
    "DKH-def2-TZVP",
    "DKH-def2-TZVPP",
    "DKH-def2-QZVPP",
    "ZORA-def2-SV(P)",
    "ZORA-def2-SVP",
    "ZORA-def2-TZVP(-f)",
    "ZORA-def2-TZVP",
    "ZORA-def2-TZVPP",
    "ZORA-def2-QZVPP",
    "ma-def2-mSVP",
    "ma-def2-SV(P)",
    "ma-def2-SVP",
    "ma-def2-TZVP(-f)",
    "ma-def2-TZVP",
    "ma-def2-TZVPP",
    "ma-def2-QZVP",
    "ma-def2-QZVPP",
    "ma-DKH-def2-SV(P)",
    "ma-DKH-def2-SVP",
    "ma-DKH-def2-TZVP(-f)",
    "ma-DKH-def2-TZVP",
    "ma-DKH-def2-TZVPP",
    "ma-DKH-def2-QZVPP",
    "ma-ZORA-def2-SV(P)",
    "ma-ZORA-def2-SVP",
    "ma-ZORA-def2-TZVP(-f)",
    "ma-ZORA-def2-TZVP",
    "ma-ZORA-def2-TZVPP",
    "ma-ZORA-def2-QZVPP",
    "old-SV",
    "old-SV(P)",
    "old-SVP",
    "old-TZV",
    "old-TZV(P)",
    "old-TZVP",
    "old-TZVPP",
    "old-DKH-SV(P)",
    "old-DKH-SVP",
    "old-DKH-TZV(P)",
    "old-DKH-TZVP",
    "old-DKH-TZVPP",
    "old-ZORA-SV(P)",
    "old-ZORA-SVP",
    "old-ZORA-TZV(P)",
    "old-ZORA-TZVP",
    "old-ZORA-TZVPP",
    "ANO-SZ",
    "ANO-pVDZ",
    "ANO-pVTZ",
    "ANO-pVQZ",
    "ANO-pV5Z",
    "ANO-pV6Z",
    "aug-ANO-pVDZ",
    "aug-ANO-pVTZ",
    "aug-ANO-pVQZ",
    "aug-ANO-pV5Z",
    "saug-ANO-pVDZ",
    "saug-ANO-pVTZ",
    "saug-ANO-pVQZ",
    "saug-ANO-pV5Z",
    "ANO-RCC-DZP",
    "ANO-RCC-TZP",
    "ANO-RCC-QZP",
    "ANO-RCC-Full",
    "pc-0",
    "pc-1",
    "pc-2",
    "pc-3",
    "pc-4",
    "aug-pc-0",
    "aug-pc-1",
    "aug-pc-2",
    "aug-pc-3",
    "aug-pc-4",
    "pcJ-0",
    "pcJ-1",
    "pcJ-2",
    "pcJ-3",
    "pcJ-4",
    "aug-pcJ-0",
    "aug-pcJ-1",
    "aug-pcJ-2",
    "aug-pcJ-3",
    "aug-pcJ-4",
    "pcseg-0",
    "pcseg-1",
    "pcseg-2",
    "pcseg-3",
    "pcseg-4",
    "aug-pcseg-0",
    "aug-pcseg-1",
    "aug-pcseg-2",
    "aug-pcseg-3",
    "aug-pcseg-4",
    "pcSseg-0",
    "pcSseg-1",
    "pcSseg-2",
    "pcSseg-3",
    "pcSseg-4",
    "aug-pcSseg-0",
    "aug-pcSseg-1",
    "aug-pcSseg-2",
    "aug-pcSseg-3",
    "aug-pcSseg-4",
    "W1-mtsmall",
    "W1-DZ",
    "W1-TZ",
    "W1-QZ",
    "W1-Opt",
    "Sapporo-DZP-2012",
    "Sapporo-TZP-2012",
    "Sapporo-QZP-2012",
    "Sapporo-DKH3-DZP-2012",
    "Sapporo-DKH3-TZP-2012",
    "Sapporo-DKH3-QZP-2012",
    "LANL08",
    "LANL08(f)",
    "LANL2DZ",
    "LANL2TZ",
    "LANL2TZ(f)",
    "vDZP",
    "def-TZVP",
    "ma-def-TZVP",
    "HGBS-5",
    "HGBS-7",
    "HGBS-9",
    "HGBSP1-5",
    "HGBSP1-7",
    "HGBSP1-9",
    "HGBSP2-5",
    "HGBSP2-7",
    "HGBSP2-9",
    "HGBSP3-5",
    "HGBSP3-7",
    "HGBSP3-9",
    "AHGBS-5",
    "AHGBS-7",
    "AHGBS-9",
    "AHGBSP1-5",
    "AHGBSP1-7",
    "AHGBSP1-9",
    "AHGBSP2-5",
    "AHGBSP2-7",
    "AHGBSP2-9",
    "AHGBSP3-5",
    "AHGBSP3-7",
    "AHGBSP3-9",
    "cc-pVDZ",
    "cc-pVTZ",
    "cc-pVQZ",
    "cc-pV5Z",
    "cc-pV6Z",
    "aug-cc-pVDZ",
    "aug-cc-pVTZ",
    "aug-cc-pVQZ",
    "aug-cc-pV5Z",
    "aug-cc-pV6Z",
    "cc-pVD(+d)Z",
    "cc-pVT(+d)Z",
    "cc-pVQ(+d)Z",
    "cc-pV5(+d)Z",
    "apr-cc-pV(Q+d)Z",
    "may-cc-pV(T+d)Z",
    "may-cc-pV(Q+d)Z",
    "jun-cc-pV(D+d)Z",
    "jun-cc-pV(T+d)Z",
    "jun-cc-pV(Q+d)Z",
    "jul-cc-pV(D+d)Z",
    "jul-cc-pV(T+d)Z",
    "jul-cc-pV(Q+d)Z",
    "maug-cc-pV(D+d)Z",
    "maug-cc-pV(T+d)Z",
    "maug-cc-pV(Q+d)Z",
    "aug-cc-pVD(+d)Z",
    "aug-cc-pVT(+d)Z",
    "aug-cc-pVQ(+d)Z",
    "aug-cc-pV5(+d)Z",
    "aug-cc-pV6(+d)Z",
    "aug-cc-pVTZ-J",
    "cc-pCVDZ",
    "cc-pCVTZ",
    "cc-pCVQZ",
    "cc-pCV5Z",
    "cc-pCV6Z",
    "aug-cc-pCVDZ",
    "aug-cc-pCVTZ",
    "aug-cc-pCVQZ",
    "aug-cc-pCV5Z",
    "aug-cc-pCV6Z",
    "cc-pwCVDZ",
    "cc-pwCVTZ",
    "cc-pwCVQZ",
    "cc-pwCV5Z",
    "aug-cc-pwCVDZ",
    "aug-cc-pwCVTZ",
    "aug-cc-pwCVQZ",
    "aug-cc-pwCV5Z",
    "cc-pVDZ-PP",
    "cc-pVTZ-PP",
    "cc-pVQZ-PP",
    "cc-pV5Z-PP",
    "aug-cc-pVDZ-PP",
    "aug-cc-pVTZ-PP",
    "aug-cc-pVQZ-PP",
    "aug-cc-pV5Z-PP",
    "cc-pCVDZ-PP",
    "cc-pCVTZ-PP",
    "cc-pCVQZ-PP",
    "cc-pCV5Z-PP",
    "aug-cc-pCVDZ-PP",
    "aug-cc-pCVTZ-PP",
    "aug-cc-pCVQZ-PP",
    "aug-cc-pCV5Z-PP",
    "cc-pwCVDZ-PP",
    "cc-pwCVTZ-PP",
    "cc-pwCVQZ-PP",
    "cc-pwCV5Z-PP",
    "aug-cc-pwCVDZ-PP",
    "aug-cc-pwCVTZ-PP",
    "aug-cc-pwCVQZ-PP",
    "aug-cc-pwCV5Z-PP",
    "cc-pVDZ-DK",
    "cc-pVTZ-DK",
    "cc-pVQZ-DK",
    "cc-pV5Z-DK",
    "cc-pVDZ-DK3",
    "cc-pVTZ-DK3",
    "cc-pVQZ-DK3",
    "aug-cc-pVDZ-DK",
    "aug-cc-pVTZ-DK",
    "aug-cc-pVQZ-DK",
    "aug-cc-pV5Z-DK",
    "cc-pwCVDZ-DK",
    "cc-pwCVTZ-DK",
    "cc-pwCVQZ-DK",
    "cc-pwCV5Z-DK",
    "cc-pwCVDZ-DK3",
    "cc-pwCVTZ-DK3",
    "cc-pwCVQZ-DK3",
    "aug-cc-pwCVDZ-DK",
    "aug-cc-pwCVTZ-DK",
    "aug-cc-pwCVQZ-DK",
    "aug-cc-pwCV5Z-DK",
    "cc-pVDZ-F12",
    "cc-pVTZ-F12",
    "cc-pVQZ-F12",
    "cc-pVDZ-PP-F12",
    "cc-pVTZ-PP-F12",
    "cc-pVQZ-PP-F12",
    "cc-pCVDZ-F12",
    "cc-pCVTZ-F12",
    "cc-pCVQZ-F12",
    "haV(T+d)Z",
    "haV(Q+d)Z",
    "haV(5+d)Z",
    "Partridge-1",
    "Partridge-2",
    "Partridge-3",
    "Partridge-4",
    "x2c-SV(P)all",
    "x2c-SVPall",
    "x2c-TZVPall",
    "x2c-TZVPPall",
    "x2c-QZVPall",
    "x2c-QZVPPall",
    "x2c-SV(P)all-2c",
    "x2c-SVPall-2c",
    "x2c-TZVPall-2c",
    "x2c-TZVPPall-2c",
    "x2c-QZVPall-2c",
    "x2c-QZVPPall-2c",
    "x2c-SV(P)all-s",
    "x2c-SVPall-s",
    "x2c-TZVPall-s",
    "x2c-TZVPPall-s",
    "x2c-QZVPall-s",
    "x2c-QZVPPall-s",
    "x2c-QZVPall-2c-s",
    "x2c-QZVPPall-2c-s",
    "SARC-DKH-SVP",
    "SARC-DKH-TZVP",
    "SARC-DKH-TZVPP",
    "SARC-ZORA-SVP",
    "SARC-ZORA-TZVP",
    "SARC-ZORA-TZVPP",
    "SARC2-DKH-QZV",
    "SARC2-DKH-QZVP",
    "SARC2-ZORA-QZV",
    "SARC2-ZORA-QZVP",
    "D95",
    "D95p",
    "EPR-II",
    "EPR-III",
    "IGLO-II",
    "IGLO-III",
    "UGBS",
    "CP",
    "CP(PPP)",
    "Wachters+f",
    "def2/J",
    "def2-mTZVP/J",
    "def2-mTZVPP/J",
    "x2c/J",
    "SARC/J",
    "def2/JK",
    "def2/JKsmall",
    "cc-pVTZ/JK",
    "cc-pVQZ/JK",
    "cc-pV5Z/JK",
    "aug-cc-pVTZ/JK",
    "aug-cc-pVQZ/JK",
    "aug-cc-pV5Z/JK",
    "SARC2-DKH-QZV/JK",
    "SARC2-DKH-QZVP/JK",
    "SARC2-ZORA-QZV/JK",
    "SARC2-ZORA-QZVP/JK",
    "def2-SVP/C",
    "def2-TZVP/C",
    "def2-TZVPP/C",
    "def2-QZVPP/C",
    "def2-SVPD/C",
    "def2-TZVPD/C",
    "def2-TZVPPD/C",
    "def2-QZVPPD/C",
    "cc-pVDZ/C",
    "cc-pVTZ/C",
    "cc-pVQZ/C",
    "cc-pV5Z/C",
    "cc-pV6Z/C",
    "aug-cc-pVDZ/C",
    "aug-cc-pVTZ/C",
    "aug-cc-pVQZ/C",
    "aug-cc-pV5Z/C",
    "aug-cc-pV6Z/C",
    "cc-pwCVDZ/C",
    "cc-pwCVTZ/C",
    "cc-pwCVQZ/C",
    "cc-pwCV5Z/C",
    "aug-cc-pwCVDZ/C",
    "aug-cc-pwCVTZ/C",
    "aug-cc-pwCVQZ/C",
    "aug-cc-pwCV5Z/C",
    "cc-pVDZ-PP/C",
    "cc-pVTZ-PP/C",
    "cc-pVQZ-PP/C",
    "aug-cc-pVDZ-PP/C",
    "aug-cc-pVTZ-PP/C",
    "aug-cc-pVQZ-PP/C",
    "cc-pwCVDZ-PP/C",
    "cc-pwCVTZ-PP/C",
    "cc-pwCVQZ-PP/C",
    "aug-cc-pwCVDZ-PP/C",
    "aug-cc-pwCVTZ-PP/C",
    "aug-cc-pwCVQZ-PP/C",
    "cc-pVDZ-F12-MP2Fit",
    "cc-pVTZ-F12-MP2Fit",
    "cc-pVQZ-F12-MP2Fit",
    "cc-pVDZ-PP-F12-MP2Fit",
    "cc-pVTZ-PP-F12-MP2Fit",
    "cc-pVQZ-PP-F12-MP2Fit",
    "cc-pCVDZ-F12-MP2Fit",
    "cc-pCVTZ-F12-MP2Fit",
    "cc-pCVQZ-F12-MP2Fit",
    "cc-pVDZ-F12-CABS",
    "cc-pVTZ-F12-CABS",
    "cc-pVQZ-F12-CABS",
    "cc-pVDZ-F12-OptRI",
    "cc-pVTZ-F12-OptRI",
    "cc-pVQZ-F12-OptRI",
    "cc-pVDZ-PP-F12-OptRI",
    "cc-pVTZ-PP-F12-OptRI",
    "cc-pVQZ-PP-F12-OptRI",
    "aug-cc-pVDZ-PP-OptRI",
    "aug-cc-pVTZ-PP-OptRI",
    "aug-cc-pVQZ-PP-OptRI",
    "aug-cc-pV5Z-PP-OptRI",
    "cc-pCVDZ-F12-OptRI",
    "cc-pCVTZ-F12-OptRI",
    "cc-pCVQZ-F12-OptRI",
    "aug-cc-pwCVDZ-PP-OptRI",
    "aug-cc-pwCVTZ-PP-OptRI",
    "aug-cc-pwCVQZ-PP-OptRI",
    "aug-cc-pwCV5Z-PP-OptRI",
    # The ORCA 6.1 catalog's basis sets this list lacked (the keyword catalog
    # of the pre-start input check, delfin/orca_knowledge/opi_keywords.json;
    # spelled as the ORCA 6.1.1 manual spells them where it names them):
    # Jensen's pcH sets, the older Ahlrichs def- sets, the 7Z Dunning sets,
    # and the small/projection sets.  Each one ran through ORCA 6.1.1 on
    # water.  Left out: pcX-n, aug-pcX-n and cc-pV8Z, which ORCA 6.1.1 has
    # no functions of for H and O ("not available for this element").
    "pcH-1", "pcH-2", "pcH-3", "pcH-4",
    "aug-pcH-1", "aug-pcH-2", "aug-pcH-3", "aug-pcH-4",
    "def-SV(P)", "def-SVP", "def-TZVPP",
    "cc-pV7Z", "aug-cc-pV7Z",
    "ANO-RCC-MB", "ano-pc-0", "ano-pc-0-pol", "ano-sz-dkh-small",
    "CRENBL", "MINAO", "MINAO-AUTO-PP", "gfn1basis", "gfn2basis",
)

#: Other spellings the catalog knows for sets of the list above (OPI writes
#: zora-ma-def2-svp for ma-ZORA-def2-SVP, havtz(+d) for haV(T+d)Z).  Accepted
#: as written, never offered in a dropdown.
_ORCA_BASIS_SET_SPELLINGS = frozenset({
    "zora-ma-def2-sv(p)", "zora-ma-def2-svp", "zora-ma-def2-tzvp", "zora-ma-def2-tzvp(-f)",
    "zora-ma-def2-tzvpp", "zora-ma-def2-qzvpp",
    "dkh-ma-def2-sv(p)", "dkh-ma-def2-svp", "dkh-ma-def2-tzvp", "dkh-ma-def2-tzvp(-f)",
    "dkh-ma-def2-tzvpp", "dkh-ma-def2-qzvpp",
    "havtz(+d)", "havqz(+d)", "hav5z(+d)",
})

_BASIS_SETS_LOWER = {name.lower(): name for name in ORCA_BASIS_SETS}


def _suggest_from_options(value: str, options: Iterable[str]) -> list[str]:
    matches = difflib.get_close_matches(value, list(options), n=3, cutoff=0.6)
    return matches


@dataclass(frozen=True)
class FieldSpec:
    name: str
    coerce: Callable[[Any], Any]
    required: bool = False
    default: Any = None
    allow_none: bool = False
    #: What the key does, in one or two sentences.  Writing ``KEY=?`` in
    #: CONTROL.txt prints this and then runs on the default, so a question can
    #: be asked without leaving the file and without stopping the run.
    help: str = ""
    #: What values the key accepts, in one line.  Enum keys say the exact
    #: tokens their coercer validates ("one of: ..."); free-text keys say what
    #: shape is expected.  Shown in the Help tab's "Allowed values" column and
    #: in ``KEY=?`` output.  Empty means "no simpler statement than the help
    #: text" -- do not leave it empty for a key that has a fixed value set.
    allowed: str = ""
    #: Check only (delfin/common/control_advisory_keys.py): ``coerce`` is
    #: asked, a value it refuses is a warning, the value stays as parsed, and
    #: an unset key is not filled with ``default`` (which only documents it).
    advisory: bool = False


def _as_int(value: Any) -> int:
    if value is None or value == "":
        raise ValueError("must be an integer")
    return int(value)


def _as_positive_int(value: Any) -> int:
    parsed = _as_int(value)
    if parsed <= 0:
        raise ValueError("must be > 0")
    return parsed


def _as_pal(value: Any) -> int:
    """PAL: the total CPU cores, a positive integer.

    0 stays accepted because a CONTROL file may rely on one path: the
    ``delfin`` CLI run calls delfin/cluster_utils.py
    auto_configure_resources, which replaces a falsy PAL with the detected
    CPU count (capped at the local-run limit outside a scheduler job) --
    but only when it detects available CPUs.  Every other path keeps
    PAL=0.  validate_control_config logs it once per process.  A negative
    PAL was never a core count: it went verbatim into ``%pal nprocs -4``.
    """
    parsed = _as_int(value)
    if parsed < 0:
        raise ValueError("must be a positive integer (total CPU cores)")
    return parsed


@functools.lru_cache(maxsize=1)
def _warn_pal_zero_once() -> None:
    """Log the PAL=0 note once per process, not on every validation."""
    logger.warning(
        "CONTROL validation: PAL=0 is not a core count. Only the delfin CLI "
        "run replaces it (auto_configure_resources), and only when it "
        "detects available CPUs; otherwise PAL stays 0. Set PAL to the "
        "cores the run may use.")


def _as_etkdg_conformer_count(value: Any) -> int:
    """ETKDG_CONFORMERS: 1 .. etkdg_builder.ETKDG_CONFORMERS_MAX (2000)."""
    from delfin.common.etkdg_builder import ETKDG_CONFORMERS_MAX
    parsed = _as_positive_int(value)
    if parsed > ETKDG_CONFORMERS_MAX:
        raise ValueError(f"must be at most {ETKDG_CONFORMERS_MAX}")
    return parsed


_GUPPY_START_STRATEGIES = {"isomers", "isomers+random", "full"}


def _as_guppy_start_strategy(value: Any) -> str:
    text = str(value or "isomers").strip().lower()
    if text not in _GUPPY_START_STRATEGIES:
        raise ValueError(
            f"must be one of {sorted(_GUPPY_START_STRATEGIES)}"
        )
    return text


#: How many of the ranked frames may be handed to GOAT.  The old ceiling was
#: three, which is below what a real screening run wants; ten is high enough
#: that the setting stops being the limit and low enough that a typo cannot
#: quietly queue a hundred global optimisations overnight.  What actually runs
#: is still bounded by how many frames survived the energy window and the
#: duplicate filter.
_GOAT_TOPK_CEILING = 10


def _as_guppy_goat_topk(value: Any) -> int:
    parsed = _as_int(value)
    if parsed < 0 or parsed > _GOAT_TOPK_CEILING:
        raise ValueError(f"must be between 0 and {_GOAT_TOPK_CEILING}")
    return parsed


def _as_float(value: Any) -> float:
    if value is None or value == "":
        raise ValueError("must be a float")
    return float(value)


def _as_float_or_empty(value: Any) -> str:
    """A float, or '' when empty (kept as '' so 'unset' survives the round
    trip and code can apply its own per-job-type default)."""
    if value is None or str(value).strip() == "":
        return ""
    float(value)
    return str(value).strip()


def _as_non_negative_float(value: Any) -> float:
    if value is None or value == "":
        return 0.0
    parsed = float(value)
    if parsed < 0:
        raise ValueError("must be >= 0")
    return parsed


def _as_non_positive_float(value: Any) -> float:
    if value is None or value == "":
        return 0.0
    parsed = float(value)
    if parsed > 0:
        raise ValueError("must be <= 0 (imaginary frequencies are negative)")
    return parsed


def _as_str(value: Any) -> str:
    if value is None:
        return ""
    return str(value)


def _as_sequence_profile(value: Any) -> Any:
    """An OCCUPIER sequence (even_seq/odd_seq) exactly as the parser read it.

    The parser turns ``even_seq = [ {...}, ... ]`` into a list of mappings, and
    every reader (delfin/occupier_sequences.py, delfin/thread_safe_helpers.py,
    delfin/occupier.py) iterates that list.  ``_as_str`` made it its ``str()``:
    the auto tree lost its baseline and a redox stage that fell back to the
    top-level sequence stopped on ``'str' object has no attribute 'get'``.
    The structure is checked once, in ``_validate_sequence_list`` of
    validate_control_config, which refuses anything but a list of mappings.
    """
    return value


def _as_comma_text(value: Any) -> str:
    """A comma-separated value as the text it was written as.

    The parser splits ``a,b`` into a list; ``str()`` of that list is
    ``"['a', 'b']"``, which the reader that splits on commas again cannot
    use (hyperpol_xTB_wavelengths=1064,532 died in float("['1064'")).
    """
    if isinstance(value, (list, tuple)):
        return ",".join(str(item).strip() for item in value)
    return _as_str(value)


def _as_yes_no(value: Any) -> str:
    text = str(value or "no").strip().lower()
    return "yes" if text in {"yes", "true", "1", "on"} else "no"


def _as_yes_no_default_yes(value: Any) -> str:
    """yes | no for a switch that is on by default: empty (or a [placeholder])
    is yes, so a CONTROL file that leaves the line open gets the default the
    code applies (auto_builder._organic_route_yes reads it the same way)."""
    text = str(value if value is not None else "").strip().lower()
    if not text or (text.startswith("[") and text.endswith("]")):
        return "yes"
    if text in {"yes", "true", "1", "on", "y"}:
        return "yes"
    if text in {"no", "false", "0", "off", "n"}:
        return "no"
    raise ValueError("must be yes or no")


def _as_on_off(value: Any) -> str:
    text = str(value or "off").strip().lower()
    if text in {"on", "yes", "true", "1", "enable", "enabled"}:
        return "on"
    if text in {"off", "no", "false", "0", "disable", "disabled"}:
        return "off"
    raise ValueError("must be on or off")


def _as_stereo_gate_mode(value: Any) -> str:
    """off | report | pick for global_opt_stereo_gate (default off = today)."""
    text = str(value or "off").strip().lower()
    if text.startswith("[") and text.endswith("]") and "|" in text:
        return "off"          # the template's choice list, nothing chosen
    if text in {"none", "no", "false", "0"}:
        return "off"
    if text in {"off", "report", "pick"}:
        return text
    raise ValueError("must be off, report, or pick")


def _as_freeze_cistrans(value: Any) -> str:
    """yes | no for goat_freeze_cistrans (default no)."""
    return _as_yes_no(value)


def _as_preopt_mode(value: Any) -> str:
    text = str(value or "none").strip().lower()
    if text == "[none|xtb|crest|goat]" or text == "[xtb|none|crest|goat]":
        return "xtb"
    if text in {"no", "false", "off", "0"}:
        text = "none"
    if text in {"none", "xtb", "crest", "goat"}:
        return text
    raise ValueError("must be none/no, xtb, crest, or goat")


def _as_mlp_preopt(value: Any) -> str:
    """The ML potential the start geometry is relaxed with before ORCA.

    ``none`` (default, the shipped behaviour: no MLP runs at all) or the
    canonical name of one of the backends delfin.mlp_tools.calculators
    knows; aliases are normalised (``mace`` -> ``mace_off``).
    """
    from delfin.mlp_tools.calculators import _BACKEND_ALIASES

    text = str(value or "none").strip().lower()
    if not text or text in {"no", "false", "off", "0", "none"}:
        return "none"
    canon = _BACKEND_ALIASES.get(text)
    if canon is None:
        raise ValueError(
            "mlp_preopt must be none or an MLP backend name ("
            + ", ".join(sorted(set(_BACKEND_ALIASES.values())))
            + "; aliases accepted, e.g. 'mace' = 'mace_off'), got "
            + repr(value))
    return canon


def _as_global_optimizer(value: Any) -> str:
    """GOAT, CREST, or nothing at all.

    Replaces the older pair of yes/no switches (XTB_GOAT, CREST). An untouched
    "[GOAT|CREST]" and an explicit none both mean no global search, which is
    what a template with both switches on "no" used to say.
    """
    text = str(value or "").strip()
    if not text or (text.startswith("[") and text.endswith("]") and "|" in text):
        # The template's list of choices ("[none|GOAT|CREST]", formerly
        # "[GOAT|CREST]"), nothing chosen: no global search.
        return ""
    upper = text.upper()
    if upper in {"NONE", "NO", "OFF", "FALSE", "0"}:
        return ""
    if upper in {"GOAT", "CREST"}:
        return upper
    raise ValueError("must be GOAT, CREST, or none")


#: orca-mlips plugins GOAT can run with (delfin/mlp_tools/orca_mlips.py).
_GLOBAL_OPT_MLIP_BACKENDS = ("uma", "mace", "orb", "aimnet2")
_GLOBAL_OPT_METHOD_HINT = (
    "must be empty (GOAT with the xTB_method), an xTB keyword (XTB2, XTB1, XTB0, "
    "XTBFF, GXTB), mlip:uma, mlip:mace, mlip:orb "
    "or mlip:aimnet2 (an orca-mlips MLIP through ORCA's ExtOpt)"
)
_GLOBAL_OPT_XTB_KEYWORDS = ("XTB2", "XTB1", "XTB0", "XTBFF", "GXTB")
_MLIP_MODEL_TOKEN = re.compile(r"^[A-Za-z0-9_.+\-]{1,80}$")


def _as_global_opt_method(value: Any) -> str:
    """The method GOAT optimises with: "" (the xTB_method) or mlip:<plugin>.

    Empty, none and xtb all keep the classic xTB GOAT, whose input stays
    byte-identical.  ``mlip:<plugin>`` names an orca-mlips plugin; the
    value comes back lower-case without spaces (``MLIP: UMA`` ->
    ``mlip:uma``).
    """
    text = str(value or "").strip()
    if not text or text.lower() in {"none", "no", "off", "false", "0", "xtb"}:
        return ""
    if text.startswith("[") and text.endswith("]") and "|" in text:
        # The template's list of choices, nothing chosen yet: the xTB GOAT.
        return ""
    low = text.lower().replace(" ", "")
    head, sep, plugin = low.partition(":")
    if head == "mlip" and sep and plugin in _GLOBAL_OPT_MLIP_BACKENDS:
        return f"mlip:{plugin}"
    if text.upper() in _GLOBAL_OPT_XTB_KEYWORDS:
        return text.upper()
    raise ValueError(_GLOBAL_OPT_METHOD_HINT)


def _as_global_opt_mlip_model(value: Any) -> str:
    """Optional model name for the orca-mlips plugin (``--model``); "" = its default.

    A single token of letters, digits and ``_ . + -`` (it is written into
    the ORCA input's Ext_Params string, so no spaces or quotes).
    """
    text = str(value or "").strip()
    if not text:
        return ""
    if not _MLIP_MODEL_TOKEN.match(text):
        raise ValueError(
            "model must be one token of letters, digits, '_', '.', '+', '-' "
            "(at most 80 characters), e.g. uma-s-1p1"
        )
    return text


def _as_global_opt_mlip_device(value: Any) -> str:
    """cuda (default: the node running the workflow has the GPU) or cpu."""
    text = str(value or "").strip().lower()
    if not text:
        return "cuda"
    if text in {"cuda", "cpu"}:
        return text
    raise ValueError("must be cuda or cpu")


def _as_global_opt_mlip_provider(value: Any) -> str:
    """Which ExtOpt provider runs an MLIP GOAT: auto (default), oet or orca-mlips.

    auto takes orca-external-tools when it is installed with the backend
    (one model server per job), else orca-mlips
    (delfin/mlp_tools/mlip_goat.py).
    """
    text = str(value or "").strip().lower().replace("_", "-")
    if not text:
        return "auto"
    if text in {"orca-external-tools", "oet"}:
        return "oet"
    if text in {"auto", "orca-mlips"}:
        return text
    raise ValueError("must be auto, oet (orca-external-tools) or orca-mlips")


def _as_goat_max_workers(value: Any) -> "int | None":
    """GOAT workers of an MLIP GOAT: empty = DELFIN's choice, else a positive multiple of 4."""
    text = str(value or "").strip()
    if not text:
        return None
    try:
        number = int(text)
    except ValueError:
        raise ValueError("must be a positive multiple of 4") from None
    if number <= 0 or number % 4:
        raise ValueError("must be a positive multiple of 4 (ORCA: one worker per GOAT temperature)")
    return number


def _as_global_opt_gpu_stage(value: Any) -> str:
    """yes (default): an MLIP GOAT runs in a GPU job of its own, the rest on CPUs; no: one GPU job."""
    text = str(value or "").strip().lower()
    if text in {"", "yes", "true", "1", "on"}:
        return "yes"
    if text in {"no", "false", "0", "off"}:
        return "no"
    raise ValueError("must be yes or no")


def _as_global_opt_time_limit(value: Any) -> str:
    """Time limit of an MLIP GOAT's GPU job; "" = 30 min (gpu_stage.DEFAULT_STAGE_TIME)."""
    text = str(value or "").strip()
    if not text:
        return ""
    from delfin.slurm_submit import normalize_time_limit

    return normalize_time_limit(text)


def _as_mlip_fast_client(value: Any) -> "bool | None":
    """orca-external-tools client: auto (DELFIN's measured default), yes (curl), no (oet_client)."""
    text = str(value or "").strip().lower()
    if text in {"", "auto"}:
        return None
    if text in {"yes", "true", "1", "on"}:
        return True
    if text in {"no", "false", "0", "off"}:
        return False
    raise ValueError("must be auto, yes or no")


def _valid_global_opt_mlip(validated: Mapping[str, Any]) -> str:
    """``mlip:<plugin>`` when the value passed its field check, else ""."""
    try:
        method = _as_global_opt_method(validated.get("global_opt_method"))
    except ValueError:
        return ""  # the field check reports it
    return method if method.startswith("mlip:") else ""


def _global_opt_method_errors(validated: Mapping[str, Any]) -> list[str]:
    """Cross-key errors of the GOAT method choice (empty when none applies).

    An MLIP method with CREST is refused: CREST runs xTB only.  An MLIP
    whose weights are non-commercially licensed is refused when
    refuse_noncommercial_weights=yes (LICENSE_GUARD.md family 4).
    """
    method = _valid_global_opt_mlip(validated)
    if not method:
        return []
    errors: list[str] = []
    optimizer = str(validated.get("global_optimizer") or "").upper()
    crest_on = optimizer == "CREST" or (
        not optimizer and str(validated.get("CREST", "no")).lower() == "yes")
    if crest_on:
        errors.append(
            f"global_opt_method={method} applies to GOAT only: CREST runs "
            "xTB only -- set global_optimizer=GOAT or clear global_opt_method"
        )
    plugin = method.split(":", 1)[1]
    if str(validated.get("refuse_noncommercial_weights", "no")).lower() == "yes":
        from delfin.mlp_tools.orca_mlips import mlips_weight_licence

        lic = mlips_weight_licence(plugin)
        if lic.get("non_commercial"):
            errors.append(
                f"global_opt_method={method} uses non-commercial model weights "
                f"({lic['name']}); refuse_noncommercial_weights=yes refuses them "
                "-- choose mlip:orb, mlip:aimnet2 or mlip:uma"
            )
    return errors


def _as_response_engine(value: Any) -> str:
    text = str(value or "std2").strip().lower()
    if text in {"std2", "stda"}:
        return text
    raise ValueError("must be std2 or stda")


def _as_stability_constant_mode(value: Any) -> str:
    text = str(value or "auto").strip().lower()
    if text == "[auto|reaction]":
        return "auto"
    if text in {"auto", "reaction"}:
        return text
    raise ValueError("must be auto or reaction")


def _as_charge(value: Any) -> int:
    if value is None or value == "":
        raise ValueError("must be an integer like -2, 0, or +3")
    text = str(value).strip()
    if not re.match(r"^[+-]?\d+$", text):
        raise ValueError("must be an integer like -2, 0, or +3")
    return int(text)


def _as_xtb_method(value: Any) -> str:
    text = str(value or "").strip().upper()
    if text in {"XTB0", "XTB1", "XTB2", "XTBFF"}:
        return text
    raise ValueError("must be XTB0, XTB1, XTB2, or XTBFF")


def _as_implicit_solvation_model(value: Any) -> str:
    text = str(value or "").strip().upper()
    if text == "":
        return ""
    if text == "C-PCM":
        return "CPCM"
    if text in {"CPCM", "SMD"}:
        return text
    raise ValueError("must be CPCM or SMD")


def _as_solvent(value: Any) -> str:
    if isinstance(value, (list, tuple)):
        if not value:
            return ""
        text = ",".join(str(item).strip() for item in value if str(item).strip()).strip()
    else:
        text = str(value or "").strip()
    if text == "":
        return ""
    key = text.lower()
    if key in _SOLVENTS_LOWER:
        return _SOLVENTS_LOWER[key]
    if _catalog_knows_solvent(text):
        # A solvent of the ORCA 6.1 catalog (or the manual's Table 2.56)
        # this list does not carry, spelled as the catalog spells it (case-
        # blind, every space kept) and not one ORCA 6.1.1 refuses: with this
        # catalog these are ethyl ethanoate, ocresol and phenylether, each one
        # run through ORCA 6.1.1 with CPCM and SMD.  Written as given.
        return text
    suggestions = _suggest_from_options(key, _SOLVENTS_LOWER.keys())
    if suggestions:
        formatted = ", ".join(_SOLVENTS_LOWER[s] for s in suggestions)
        raise ValueError(f"unknown solvent '{text}'. Did you mean: {formatted}")
    raise ValueError(f"unknown solvent '{text}'")


def _catalog_knows_solvent(name: str) -> bool:
    """The ORCA 6.1 catalog's answer (delfin.common.orca_input_checks); False when it cannot be read."""
    try:
        from delfin.common.orca_input_checks import known_orca_solvent
        return known_orca_solvent(name)
    except Exception:  # noqa: BLE001 - no catalog: the curated list alone decides
        return False


def _catalog_knows_aux_basis(name: str) -> bool:
    """Whether ``name`` is an auxiliary basis of the ORCA 6.1 catalog.

    Only what ORCA 6.1.1 takes as the AuxJ basis of DELFIN's ``!`` line
    (_aux_basis_kind is "j" or "jk").
    """
    return bool(_aux_basis_kind(name))


#: Catalog words of an AuxJ shape that are no AuxJ basis for DELFIN's line:
#: def/J, which ORCA 6.1.1 refuses (UNRECOGNIZED), and RI-BUPO/J, an RI
#: approximation keyword.
_NOT_AN_AUX_J = frozenset({"def/j", "ri-bupo/j"})


def _aux_basis_kind(name: str) -> str:
    """What kind of auxiliary basis of the ORCA 6.1 catalog ``name`` is, as ORCA 6.1.1 uses it.

    "j": a Coulomb fitting set ``<basis>/J`` or AutoAux and its variants,
    which ORCA 6.1.1 takes as the AuxJ basis with any RI method.  "jk": a
    ``/JK`` or ``/JKsmall`` set, which it takes only with RIJK (with RIJCOSX
    it stops: "no AuxJ basis set").  "" for everything else, among it the
    ``/C`` and ``-MP2Fit`` correlation sets (ORCA 6.1.1 does not use them as
    AuxJ and runs on its default instead), the SARC2 ``/JK`` sets (they have
    no functions for H to Ba, so as the one aux basis of the line they stop
    the run), and words the catalog does not know.  Measured: one water (and
    one AgH) input per set through ORCA 6.1.1 with RIJCOSX and with RIJK.
    """
    low = str(name or "").strip().lower()
    if not low or low in _NOT_AN_AUX_J:
        return ""
    if low.endswith("/j") or low.startswith("autoaux"):
        kind = "j"
    elif low.endswith(("/jk", "/jksmall")) and not low.startswith("sarc2-"):
        kind = "jk"
    else:
        return ""
    try:
        from delfin.common.orca_input_checks import known_orca_keyword
        return kind if known_orca_keyword(low) else ""
    except Exception:  # noqa: BLE001 - no catalog: the curated values alone decide
        return ""


def _resolve_functional_name(text: str) -> str | None:
    """Return the canonical ORCA spelling for ``text`` or ``None`` if unknown.

    Matching is case-insensitive and ignores ``-``/``_``/space separators so
    that e.g. LC-B3LYP, LC_B3LYP and "LC B3LYP" all resolve to the same name.
    """
    key = text.lower()
    if key in _FUNCTIONALS_LOWER:
        return _FUNCTIONALS_LOWER[key]
    nosep = re.sub(r"[-_\s]", "", key)
    return _FUNCTIONALS_NOSEP.get(nosep)


def _as_functional(value: Any) -> str:
    text = str(value or "").strip()
    if text == "":
        raise ValueError("must be one of the ORCA functionals list")
    libxc_match = re.match(r"(?i)^libxc\((.+)\)$", text)
    if libxc_match:
        inner = libxc_match.group(1).strip()
        if not inner:
            raise ValueError("LibXC(...) requires a functional name inside parentheses")
        canonical = _resolve_functional_name(inner)
        return f"LibXC({canonical or inner})"
    canonical = _resolve_functional_name(text)
    if canonical is not None:
        return canonical
    # Unknown to our curated list. ORCA supports far more functionals than we
    # enumerate (the full LibXC catalogue, composite methods, user-defined
    # functional blocks), so do NOT block the job here — ORCA validates the
    # functional itself and fails fast on a genuine typo. Pass the value
    # through unchanged so submission is never refused over the functional name.
    return text


def _as_basis_set_optional(value: Any) -> str:
    text = str(value or "").strip()
    if text == "":
        return ""
    key = text.lower()
    if key in _BASIS_SETS_LOWER:
        return _BASIS_SETS_LOWER[key]
    if key in _ORCA_BASIS_SET_SPELLINGS:
        return text
    suggestions = _suggest_from_options(key, _BASIS_SETS_LOWER.keys())
    if suggestions:
        formatted = ", ".join(_BASIS_SETS_LOWER[s] for s in suggestions)
        raise ValueError(f"unknown basis set '{text}'. Did you mean: {formatted}")
    raise ValueError(f"unknown basis set '{text}'")


def _as_basis_set_required(value: Any) -> str:
    text = str(value or "").strip()
    if text == "":
        raise ValueError("must be a valid ORCA basis set")
    return _as_basis_set_optional(text)


def _as_list(value: Any) -> list[Any]:
    """Coerce a list-valued CONTROL key into a list.

    A single value means the one-element list. The parser splits a value on a
    comma and nothing else, so `oxidation_steps=1` arrives here as the bare
    int 1 rather than `['1']` -- while the guide (docs/USER_MANUAL.md) and four
    of the shipped paper calculations write exactly that, and every consumer
    downstream (_parse_step_list, _parse_override_step_list, _parse_step_set,
    _normalize_tokens) already reads a scalar. Rejecting the int made a valid
    CONTROL die at validation or, where the caller swallows the error, plan no
    redox stage at all. That is the same meaning the string form already has:
    `_parse_step_list('1')` and `_parse_step_list('1')`-from-`[1]` both give
    `[1]`. The str branch is unchanged, so "1" -> ["1"] and "1,2" -> ["1","2"].
    bool is excluded, so `oxidation_steps=true` keeps raising instead of
    becoming [True]; a float is kept as given, as _as_int does.
    """
    if value is None:
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, str):
        return [item.strip() for item in value.split(',') if item.strip()]
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return [value]
    raise ValueError("must be a list or comma-separated string")

def _as_parallel_strategy(value: Any) -> str:
    """Coerce user value into a known ORCA parallel strategy token."""
    text = str(value or "auto").strip().lower()
    if text in {"threads", "serial", "auto"}:
        return text
    if text in {"mpi", "default"}:
        return "auto"
    raise ValueError("must be one of: auto, threads, serial")

def _as_imag_scope(value: Any) -> str:
    """Coerce user value into a known IMAG scope."""
    text = str(value or "all").strip().lower()
    if text in {"initial", "all"}:
        return text
    raise ValueError("must be one of: initial, all")

#: Imaginary frequencies smaller in magnitude than this (cm-1) are numerical
#: noise.  Measured on the 71 archived structures the previous IMAG worked on:
#: 60 had a mode between -1 and -50 cm-1 -- phthalocyanines of 117 atoms,
#: salen complexes, SubPc -- where displaced single points sat within +-1 mEh
#: of the saddle, and the remaining ones were saddles from -66 to -971 cm-1.
#: The ESD guard reads the same number; a TADF emitter's S0 at -3.74 cm-1 must
#: not cost its rates.
_IMAG_NOISE_FLOOR = -50.0
_imag_floor_migration_logged = False


def _as_imag_noise_floor(value: Any) -> float:
    """allow_imaginary_freq: <= 0, and the old template value 0 read as the new default.

    0 meant "every imaginary mode is a saddle" while IMAG almost never managed
    to remove one; now that it does, and the ESD rates refuse a saddle, 0
    would spend frequency calculations on noise and withhold rates for it.
    Nearly every CONTROL file carries the 0 the template used to write.
    """
    global _imag_floor_migration_logged
    parsed = _as_non_positive_float(value)
    if parsed == 0.0:
        if not _imag_floor_migration_logged:
            logger.info("allow_imaginary_freq=0 is the old template value; read as %g", _IMAG_NOISE_FLOOR)
            _imag_floor_migration_logged = True
        return _IMAG_NOISE_FLOOR
    return parsed


_IMAG_OLD_WINDOW = 1e-3
_IMAG_WINDOW = 1e-5
_imag_window_migration_logged = False


def _as_imag_sp_energy_window(value: Any) -> float:
    """How far (Eh) a displaced single point must lie below the saddle's.

    1e-3 was the template's value while IMAG compared against the
    optimisation's last energy.  IMAG now measures the saddle with a single
    point of its own, and at 1e-3 it refuses real saddles: formaldehyde's S1
    has a well 1.5 mEh deep.  So the old default -- which nearly every CONTROL
    file carries, copied from the template -- is read as the new one.
    """
    global _imag_window_migration_logged
    try:
        window = float(value)
    except (TypeError, ValueError):
        raise ValueError("must be a positive number in Hartree, e.g. 1e-5") from None
    if window <= 0:
        raise ValueError("must be a positive number in Hartree, e.g. 1e-5")
    if math.isclose(window, _IMAG_OLD_WINDOW, rel_tol=1e-9):
        if not _imag_window_migration_logged:
            logger.info("IMAG_sp_energy_window=1e-3 is the old template value; read as %g", _IMAG_WINDOW)
            _imag_window_migration_logged = True
        return _IMAG_WINDOW
    return window


def _as_imag_option(value: Any) -> int:
    """Coerce IMAG scheduler behaviour selector."""
    if value is None or value == "":
        return 2
    try:
        option = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError("must be 1 or 2") from exc
    if option not in (1, 2):
        raise ValueError("must be 1 or 2")
    return option


def _as_calc_potential_method(value: Any) -> int:
    """Coerce calc_potential_method: accepts 1, 2, or 3."""
    if value is None or value == "":
        return 2
    try:
        val = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError("must be 1, 2, or 3") from exc
    if val not in (1, 2, 3):
        raise ValueError("must be 1, 2, or 3")
    return val


def _as_soscfhessup(value: Any) -> str:
    """Coerce deltaSCF_SOSCFHESSUP: accepts LSR1, LBFGS, LPOWELL, LBOFILL."""
    if value is None or value == "":
        return "LSR1"
    text = str(value).strip().upper()
    if text in {"LSR1", "LBFGS", "LPOWELL", "LBOFILL"}:
        return text
    raise ValueError("must be LSR1, LBFGS, LPOWELL, or LBOFILL")


# The Hamiltonians ORCA 6.1.1 offers, from the one table
# (delfin/common/relativity_table.py).
_RELATIVITY_VALUES = set(relativity_table.HAMILTONIANS)


def _as_relativity(value: Any) -> str:
    """Coerce relativity: ZORA, IORA, DKH (DKH2), DKH1, X2C, DLU-X2C, or empty/none.

    A value ORCA 6.1.1 does not run (DKH3, IORAMM, NESC, the removed /RI
    variants, ...) is refused with the reason (relativity_table.REFUSED).
    """
    return relativity_table.canonical_relativity(value)


def _as_relativity_basis(value: Any) -> str:
    """Coerce relativity_basis: auto (default) or as_given."""
    return relativity_table.canonical_relativity_basis(value)


def _as_relativity_one_center(value: Any) -> str:
    """Coerce relativity_one_center: on, off, or empty (ORCA's choice)."""
    return relativity_table.canonical_one_center(value)


def _as_soc_operator(value: Any) -> str:
    """Coerce soc_operator: an ORCA spin-orbit operator keyword, or empty."""
    return relativity_table.canonical_soc_operator(value)


def _as_aux_jk(value: Any) -> str:
    """Coerce aux_jk: accepts def2/J, def2/JK, AutoAux, or empty."""
    if value is None or value == "":
        return ""
    text = str(value).strip()
    if not text:
        return ""
    upper = text.upper()
    if upper == "DEF2/J":
        return "def2/J"
    if upper == "DEF2/JK":
        return "def2/JK"
    if upper == "AUTOAUX":
        return "AutoAux"
    if _catalog_knows_aux_basis(text):
        return text
    raise ValueError("must be def2/J, def2/JK, AutoAux, a Coulomb fitting set ORCA 6.1.1 uses as "
                     "AuxJ (e.g. def2-mTZVP/J; a /JK set with ri_jkx=RIJK), or empty")


def _as_aux_jk_rel(value: Any) -> str:
    """Coerce aux_jk_rel: accepts SARC/J, x2c/J, cc-pVTZ/C, AutoAux, or empty."""
    if value is None or value == "":
        return ""
    text = str(value).strip()
    if not text:
        return ""
    upper = text.upper()
    if upper == "SARC/J":
        return "SARC/J"
    if upper == "X2C/J":
        return "x2c/J"
    if upper == "CC-PVTZ/C":
        return "cc-pVTZ/C"
    if upper == "AUTOAUX":
        return "AutoAux"
    if _catalog_knows_aux_basis(text):
        return text
    raise ValueError("must be SARC/J, x2c/J, cc-pVTZ/C, AutoAux, a Coulomb fitting set ORCA 6.1.1 "
                     "uses as AuxJ (e.g. def2/J; a /JK set with ri_jkx=RIJK), or empty")


_GEOM_OPT_BASES = {
    "OPT",
    "OPTTS",
    "TIGHTOPT",
    "VERYTIGHTOPT",
}


def _as_geom_opt(value: Any) -> str:
    """Coerce geom_opt tokens to allowed ORCA geometry optimization keywords."""
    if value is None or value == "":
        return "OPT"
    text = str(value).strip()
    if not text:
        return "OPT"
    normalized = " ".join(text.split()).upper()
    tokens = normalized.split()
    if tokens and tokens[0] in _GEOM_OPT_BASES:
        # Allow additional ORCA keywords like NOTRAH, NODIIS, etc.
        return normalized
    raise ValueError(
        "must start with OPT, OPTTS, TIGHTOPT, or VERYTIGHTOPT (additional keywords allowed)"
    )


def _as_freq_type(value: Any) -> str:
    """Coerce freq_type: accepts FREQ or numFREQ."""
    if value is None or value == "":
        return "FREQ"
    text = str(value).strip()
    if not text:
        return "FREQ"
    upper = text.upper()
    if upper in {"FREQ", "NUMFREQ"}:
        return "numFREQ" if upper == "NUMFREQ" else "FREQ"
    raise ValueError("must be FREQ or numFREQ")


def _as_initial_guess(value: Any) -> str:
    """Coerce initial_guess: accepts PAtom, PModel, Hueckel, or HCore."""
    if value is None or value == "":
        return "PModel"
    text = str(value).strip()
    if not text:
        return "PModel"
    upper = text.upper()
    if upper in {"PATOM", "PMODEL", "HUECKEL", "HCORE"}:
        if upper == "PATOM":
            return "PAtom"
        if upper == "PMODEL":
            return "PModel"
        if upper == "HUECKEL":
            return "Hueckel"
        return "HCore"
    raise ValueError("must be PAtom, PModel, Hueckel, or HCore")


_RI_JKX_KEYWORDS = {
    "RI",
    "NORI",
    "SPLITRIJ",
    "NOSPLITRIJ",
    "RIJONX",
    "RIJDX",
    "RIJCOSX",
    "NORIJCOSX",
    "NOCOSX",
    "RIJK",
    "NOSFITTING",
}
# NOSPLITRIJK, listed in Table 2.44 of the ORCA 6.1.1 manual, is not here:
# ORCA 6.1.1 stops on it ("UNRECOGNIZED OR DUPLICATED KEYWORD",
# delfin/orca_knowledge/cards/ri.json), alone and with RIJK.


def _as_ri_jkx(value: Any) -> str:
    """Coerce ri_jkx: accepts ORCA RI/SplitRIJ/RIJCOSX/RIJK style keywords or empty."""
    if value is None or value == "":
        return ""
    text = str(value).strip()
    if text.upper().replace("-", "").replace("_", "") == "NOSPLITRIJK":
        raise ValueError("NoSplitRIJK is a keyword ORCA 6.1.1 stops on (UNRECOGNIZED); "
                         "write NoSplitRIJ, which it reads")
    # Case blind, '-' and '_' out: RI-JK, rijcosx, Split-RI-J.  A space
    # inside the word is not removed: ORCA reads "RIJ COSX" as two words and
    # stops.  The pattern used to be r"[-_\\s]", which in a raw string
    # removes '-', '_', a backslash and the LETTER s; a candidate built with
    # it let words that are no keyword through (sri, rijks, nosri -> RI,
    # RIJK, NORI), and the value goes verbatim into the ORCA '!' line
    # (delfin/xyz_io.py _build_bang_line), where ORCA stops on it.
    if not re.search(r"\s", text) and re.sub(r"[-_]", "", text).upper() in _RI_JKX_KEYWORDS:
        return text
    raise ValueError(
        "must be one of: RI, NORI, SplitRIJ, NoSplitRIJ, RIJONX, RIJDX, "
        "RIJCOSX, NORIJCOSX, NOCOSX, RIJK/RI-JK, NoSFitting"
    )


# Dispersion correction: valid values and functional compatibility.  NL and
# SCNL (the VV10 non-local correction, post-SCF / self-consistent) are the
# dispersion keywords of the ORCA 6.1 catalog this list lacked; D30 and
# NOVDW are manual keywords the catalog lacks
# (delfin/common/orca_input_checks.py _MANUAL_KEYWORDS).
DISP_CORR_VALUES ={"D2", "D3", "D3BJ", "D3ZERO", "D30", "D3TZ", "D4", "ABC", "ATM", "NOVDW", "NL", "SCNL", ""}

# Functionals compatible with D4
D4_FUNCTIONALS = {
    "HF", "BLYP", "BPBE", "BP86", "BPW91", "GLYP", "LB94", "MPWLYP", "MPWPW", "OLYP",
    "OPBE", "PBE", "RPBE", "REVPBE", "PW86PBE", "RPW86PBE", "PW91", "PW91P86", "XLYP",
    "B97BECKE", "TPSS", "REVTPSS", "SCAN", "B1LYP", "B3LYP", "BHANDHLYP", "B1P", "B3P86",
    "B1PW91", "B3PW91", "O3LYP", "REVPBE0", "REVPBE38", "PBE0", "PWP1", "PW1PW", "MPW1PW",
    "MPW1LYP", "PW6B95", "TPSSH", "TPSS0", "X3LYP", "M06L", "M06", "WB97", "WB97X",
    "B97M-D4", "CAM-B3LYP", "LC-BLYP", "B2PLYP", "B2GP-PLYP", "MPW2PLYP", "PWPB95",
    "B97-D", "RSCAN", "R2SCAN", "R2SCANH", "R2SCAN0", "R2SCAN50", "WB97X-D4REV",
    "WB97M-D4REV", "WR2SCAN", "R2SCAN0-DH", "R2SCAN-CIDH", "R2SCAN-QIDH", "R2SCAN0-2",
    "PR2SCAN50", "KPR2SCAN50", "WPR2SCAN50", "PR2SCAN69", "REVDSD-PBEP86/2021",
    "REVDOD-PBEP86/2021", "LRC-PBE",
}

# Functionals compatible with D3BJ
D3BJ_FUNCTIONALS = {
    "HF", "BP86", "BLYP", "REVPBE", "B97-D", "PBE", "RPBE", "RPW86PBE", "B3LYP",
    "BHANDHLYP", "TPSS", "TPSS0", "PBE0", "REVPBE38", "PW6B95", "B2PLYP", "MPWLYP",
    "OLYP", "BPBE", "OPBE", "B3PW91", "REVPBE0", "TPSSH", "CAM-B3LYP", "B2GP-PLYP",
    "PWPB95", "SCAN", "RSCAN", "R2SCAN", "R2SCANH", "R2SCAN0", "R2SCAN50", "WR2SCAN",
    "R2SCAN0-DH", "R2SCAN-CIDH", "R2SCAN-QIDH", "R2SCAN0-2", "PR2SCAN50", "KPR2SCAN50",
    "WPR2SCAN50", "PR2SCAN69", "REVDSD-PBEP86/2021", "REVDOD-PBEP86/2021", "DSD-BLYP",
    "DSD-BLYP/2013", "DSD-PBEB95", "DSD-PBEP86", "DSD-PBEP86/2013", "B97M-D3BJ",
    "WB97X-D3BJ", "WB97M-D3BJ", "WB97X-2", "PBE0DH", "PBE02", "PBE-QIDH",
}

# Functionals compatible with D3ZERO (D3(0), D3)
D3ZERO_FUNCTIONALS = {
    "HF", "BLYP", "BP86", "B97-D", "REVPBE", "PBE", "RPBE", "TPSS", "B3LYP", "PBE0",
    "PW6B95", "TPSS0", "B2PLYP", "B2GP-PLYP", "PWPB95", "MPWLYP", "BPBE", "BHANDHLYP",
    "TPSSH", "REVPBE0", "REVPBE38", "RPW86PBE", "B3PW91", "M06L", "M06", "M062X",
    "WB97X-D3", "CAM-B3LYP", "SCAN", "WB97X-2", "PBE0DH", "PBE02", "PBE-QIDH",
}


def _as_disp_corr(value: Any) -> str:
    """Coerce disp_corr: accepts D2, D3, D3BJ, D3ZERO, D30, D3TZ, D4, ABC, ATM, NOVDW, NL, SCNL or empty."""
    if value is None or value == "":
        return ""
    text = str(value).strip().upper()
    if text in DISP_CORR_VALUES:
        return text
    raise ValueError("must be D2, D3, D3BJ, D3ZERO, D30, D3TZ, D4, ABC, ATM, NOVDW, NL, SCNL (VV10), or empty")


def validate_disp_corr_functional_combo(disp_corr: str, functional: str) -> list[str]:
    """Validate dispersion correction and functional combination. Returns list of warnings."""
    warnings = []
    if not disp_corr:
        return warnings

    func_text = functional.strip()
    libxc_match = re.match(r"(?i)^libxc\((.+)\)$", func_text)
    if libxc_match:
        func_text = libxc_match.group(1).strip()
    func_upper = func_text.upper().replace("_", "-")
    disp_upper = disp_corr.upper()

    # Skip the advisory when the functional name already encodes a dispersion
    # correction (e.g. wB97X-D4, B97-D3, wB97M-D4): the parametrization is part
    # of the method itself, so a "may not be parametrized" hint is misleading.
    if re.search(r"-D[0-9]", func_upper):
        return warnings

    if disp_upper == "D4":
        if func_upper not in D4_FUNCTIONALS:
            warnings.append(f"D4 dispersion may not be parametrized for functional '{functional}'")
    elif disp_upper in {"D3BJ", "D3"}:
        if func_upper not in D3BJ_FUNCTIONALS:
            warnings.append(f"D3BJ dispersion may not be parametrized for functional '{functional}'")
    elif disp_upper in {"D3ZERO", "D30"}:
        if func_upper not in D3ZERO_FUNCTIONALS:
            warnings.append(f"D3ZERO dispersion may not be parametrized for functional '{functional}'")

    return warnings


def _as_method(value: Any) -> str:
    text = str(value or "").strip().lower()
    if text in {"classic", "manually", "occupier"}:
        return text
    if text == "none":
        # A calculation that runs one independent module only (hyperpol_xTB,
        # tadf_xTB): no OCCUPIER/classic/manually chain. cli.py's method gate
        # reads 'none' and skips the DFT phases (cli.py method_lower in
        # {'', 'none', 'esd'} -> method_token None).
        return "none"
    raise ValueError("must be one of: classic, manually, OCCUPIER, none")


def _as_esd_modus(value: Any) -> str:
    text = str(value or "").strip().lower()
    if text in {"tddft", "deltascf", "hybrid1"}:
        return text
    raise ValueError("must be one of: TDDFT, deltaSCF, hybrid1")


def _as_esd_t1_opt(value: Any) -> str:
    text = str(value or "").strip().lower()
    if text in {"uks", "tddft"}:
        return text
    raise ValueError("must be one of: uks, tddft")


def _as_properties_of_interest(value: Any) -> list[str] | str:
    if value is None or value == "":
        return ""
    if isinstance(value, (list, tuple)):
        items = [str(item).strip() for item in value if str(item).strip()]
    else:
        text = str(value).strip()
        if not text:
            return ""
        text = text.strip("[]").replace("'", "").replace('"', '')
        items = [item.strip() for item in text.split(",") if item.strip()]
    normalized: list[str] = []
    for item in (item.upper() for item in items):
        # "both" is what the help and the error message name: IP and EA.
        normalized.extend(("IP", "EA") if item == "BOTH" else (item,))
    for item in normalized:
        if item not in {"IP", "EA"}:
            raise ValueError("must be IP, EA, both, or empty")
    seen = set()
    unique = []
    for item in normalized:
        if item in seen:
            continue
        seen.add(item)
        unique.append(item)
    return unique


def _as_reorganisation_energy(value: Any) -> list[str] | str:
    if value is None or value == "":
        return ""
    if isinstance(value, (list, tuple)):
        items = [str(item).strip() for item in value if str(item).strip()]
    else:
        text = str(value).strip()
        if not text:
            return ""
        text = text.strip("[]").replace("'", "").replace('"', '')
        items = [item.strip() for item in text.split(",") if item.strip()]

    aliases = {
        "LAMDA_P": "LAMBDA_P",
        "LAMDA_M": "LAMBDA_M",
        "LAMBDA+": "LAMBDA_P",
        "LAMBDA-": "LAMBDA_M",
        "LAMDA+": "LAMBDA_P",
        "LAMDA-": "LAMBDA_M",
    }
    normalized: list[str] = []
    for item in (aliases.get(item.upper(), item.upper()) for item in items):
        # "both" is what the help and the error message name.
        normalized.extend(("LAMBDA_P", "LAMBDA_M") if item == "BOTH" else (item,))
    for item in normalized:
        if item not in {"LAMBDA_P", "LAMBDA_M"}:
            raise ValueError("must be lambda_p, lambda_m, both, or empty")
    seen = set()
    unique = []
    for item in normalized:
        if item in seen:
            continue
        seen.add(item)
        unique.append(item)
    return unique


def unsupported_ic_reason(transition: str) -> str | None:
    """Why ORCA's ESD(IC) cannot compute ``transition``, or None if it can.

    An ESD(IC) rate runs from root IRoot into the reference state of the
    calculation, and "the final state is always S0 and this cannot be
    changed" (ORCA 6.1.1 manual, 5.5.5).  With the closed-shell reference
    that is S0, so singlets go Sn>S0; with the UKS triplet reference DELFIN
    uses for triplets it is T1, so triplets go Tn>T1.  Sn>S1 has no reference
    that is S1: what was computed under that name was the S2->S0 coupling on
    the S1 geometry, with the S1 Hessian standing in for the ground state.
    """
    match = re.match(r"^([ST])(\d+)>([ST])(\d+)$", str(transition).strip().upper())
    if not match:
        return f"{transition!r} is not a transition like S1>S0 or T2>T1"
    init_spin, init_root, final_spin, final_root = match.groups()
    if init_spin != final_spin:
        return f"{transition} changes spin; that is an ISC (ISCs=), not an IC"
    final_ok = (final_spin == "S" and final_root == "0") or (final_spin == "T" and final_root == "1")
    if not final_ok:
        reference = "S0" if final_spin == "S" else "T1"
        return (
            f"{transition} cannot be computed: ORCA's ESD(IC) always ends in the reference "
            f"state, {reference} for {'singlets' if final_spin == 'S' else 'triplets'} "
            f"(did you mean {init_spin}{init_root}>{reference}?)"
        )
    if int(init_root) <= int(final_root):
        return f"{transition} does not start above the state it ends in"
    return None


def esd_list_items(value: Any) -> list[str]:
    """The entries of an ESD list the way a CONTROL file may write it.

    ``S1>T1,T1>S1``, ``[S1>T1,T1>S1]``, ``['S1>T1', 'T1>S1']`` and an
    already parsed list all mean the same.  The template shows the lists in
    brackets; read without stripping them, ``[S1>T1`` and ``T1>S1]`` were not
    transitions and the ISC and emission jobs were left out without a word,
    while the same brackets around ``states`` and ``ICs`` were read.
    """
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        raw = [str(item) for item in value]
    else:
        text = str(value).strip()
        if text.startswith("[") and text.endswith("]"):
            text = text[1:-1]
        raw = re.split(r"[,;]", text)
    items = []
    for item in raw:
        cleaned = item.strip().strip("[]").strip().strip("'\"").strip()
        if cleaned:
            items.append(cleaned)
    return items


def isc_problem(transition: str) -> str | None:
    """Why ``transition`` is not an ISC ORCA's ESD(ISC) computes, or None.

    ESD(ISC) couples states of different multiplicity through spin-orbit
    coupling; S1>S2 has no spin-orbit coupling to compute.
    """
    match = re.match(r"^([ST])(\d+)\s*>\s*([ST])(\d+)$", str(transition).strip().upper())
    if not match:
        return f"{transition!r} is not a transition like S1>T1 or T1>S1"
    if match.group(1) == match.group(3):
        return f"{transition} keeps its spin; that is an IC (ICs=), not an ISC"
    return None


def normalized_transition(transition: str) -> str:
    return re.sub(r"\s+", "", str(transition).strip().upper())


def _as_iscs(value: Any) -> list[str] | str:
    items = esd_list_items(value)
    if not items:
        return ""
    for item in items:
        # Only the spelling is refused, as for ICs: a transition that keeps
        # its spin is skipped by the ESD module with its reason and named on
        # the Submit tab, so a file that ran before still runs.
        if not re.match(r"^[ST]\d+>[ST]\d+$", normalized_transition(item)):
            raise ValueError(f"ISCs: {item!r} is not a transition like S1>T1 or T1>S1")
    return [normalized_transition(item) for item in items]


def _as_emission_rates(value: Any) -> list[str] | str:
    tokens = [t for item in esd_list_items(value) for t in item.split()]
    if not tokens:
        return ""
    rates = []
    for token in tokens:
        if token.lower() not in ("f", "p"):
            raise ValueError(f"emission_rates: {token!r} is neither f (fluorescence) nor p (phosphorescence)")
        if token.lower() not in rates:
            rates.append(token.lower())
    return rates


def _as_ics(value: Any) -> list[str] | str:
    if value is None or value == "":
        return ""
    items = esd_list_items(value)
    if not items:
        return ""
    normalized = []
    for item in items:
        # Only the spelling is refused here.  A transition ORCA cannot compute
        # (S2>S1, which the old template suggested) must not stop an old
        # CONTROL file from running: the ESD module skips it with its reason,
        # and the dashboard names it before submission (config.get_esd_hints).
        if not re.match(r"^[ST]\d+>[ST]\d+$", normalized_transition(item)):
            raise ValueError(f"ICs: {item!r} is not a transition like S1>S0 or T2>T1")
        normalized.append(normalized_transition(item))
    return normalized


def _as_states(value: Any) -> list[str] | str:
    if value is None or value == "":
        return ""
    # S0 is computed whenever ESD is on; the template's own help line listed
    # it ("states: ... (S0, S1, T1, T2)"), and 254 archived files say S0,S1,...
    items = [item.upper() for item in esd_list_items(value) if item.strip().upper() != "S0"]
    if not items:
        return ""
    normalized = []
    for item in items:
        match = re.match(r"^([ST])(\d+)$", item)
        if not match:
            raise ValueError("states must be S1..S6 or T1..T6")
        idx = int(match.group(2))
        if idx < 1 or idx > 6:
            raise ValueError("states must be S1..S6 or T1..T6")
        normalized.append(f"{match.group(1)}{idx}")
    return normalized


def _states_include_t1(value: Any) -> bool:
    """Return True if states contain T1; tolerate unset/invalid inputs."""
    if value is None or value == "":
        return False
    try:
        parsed = _as_states(value)
    except Exception:  # noqa: BLE001
        return False
    if not isinstance(parsed, list):
        return False
    return any(str(item).upper() == "T1" for item in parsed)


def _as_occupier_compare(value: Any) -> str:
    """Which energy OCCUPIER ranks its candidate configurations by.

    FSPE is the electronic energy ORCA prints as FINAL SINGLE POINT ENERGY. G
    is the Gibbs free energy, which exists only once a frequency calculation
    has run — so asking for G is also asking for a frequency calculation on
    every candidate, and DELFIN adds it. That is the point of naming the key
    after the decision instead of after the machinery: you say what should be
    compared, not what should be executed to make the comparison possible.

    The distinction is not cosmetic. Configurations within a few kJ/mol are
    ordered differently by electronic energy than by free energy, and the
    Boltzmann weights that decide which configurations seed the next redox
    step are derived from whichever of the two this selects.
    """
    text = str(value or "").strip().lower()
    if text in {"", "fspe", "spe", "electronic", "e"}:
        return "FSPE"
    if text in {"g", "gibbs", "free", "free_energy", "gibbs_free_energy"}:
        return "G"
    raise ValueError("must be FSPE or G")


def occupier_compare_from_legacy_key(config) -> str | None:
    """OCCUPIER_compare as a file without the key says it through the older one.

    None when the file names OCCUPIER_compare itself or carries no value for
    frequency_calculation_OCCUPIER; otherwise G for yes (true, 1, on) and FSPE
    for anything else, the reading resolve_occupier_compare gives it.
    """
    if "OCCUPIER_compare" in config:
        return None
    legacy = str(config.get("frequency_calculation_OCCUPIER", "") or "").strip()
    if not legacy:
        return None
    return "G" if legacy.lower() in ("yes", "true", "1", "on") else "FSPE"


def resolve_occupier_compare(config) -> str:
    """The energy OCCUPIER compares by, honouring the key that was set.

    OCCUPIER_compare replaced frequency_calculation_OCCUPIER, which named the
    machinery (run frequencies) rather than the decision it drove (compare
    Gibbs free energies). The old key keeps working: CONTROL files are kept for
    years and a run from 2024 has to reproduce. Where both are present and
    disagree, the explicit new key wins and the run says so, because silently
    picking one would leave a report claiming a comparison that did not happen.
    """
    explicit = str(config.get("OCCUPIER_compare", "") or "").strip()
    legacy_raw = config.get("frequency_calculation_OCCUPIER")
    legacy_set = str(legacy_raw or "").strip() != ""
    legacy = "G" if str(legacy_raw or "no").strip().lower() in ("yes", "true", "1", "on") else "FSPE"

    if not explicit:
        return legacy

    try:
        resolved = _as_occupier_compare(explicit)
    except ValueError:
        return legacy

    if legacy_set and legacy != resolved:
        logger.warning(
            "CONTROL sets OCCUPIER_compare=%s and frequency_calculation_OCCUPIER=%s, "
            "which disagree. Using OCCUPIER_compare=%s; drop the older key to "
            "settle it.",
            resolved, legacy_raw, resolved,
        )
    return resolved


#: The occupier_selection words the OCCUPIER selection knows, per mode
#: (delfin/reporting/occupier_reports.py, generate_summary_report_OCCUPIER).
_OCCUPIER_SELECTION_WORDS = {
    "rounding": frozenset({"rounding", "round", "gerundet", "runden"}),
    "tolerance": frozenset({"tolerance", "toleranz", "toleranzband", "epsilon"}),
    "truncation": frozenset({"truncation", "truncate"}),
}


def resolve_occupier_selection(value: Any) -> tuple[str, bool]:
    """The selection mode an occupier_selection value runs, and whether the word is known.

    Only the text before the first ``|`` is read, so the old template list
    ``tolerance|truncation|rounding`` runs as tolerance. Every word that is not
    a rounding or tolerance word has always run as truncation, and still does:
    an old CONTROL file has to reproduce. A word that is not a truncation word
    either (a typo such as ``tolerence``) returns ``known=False`` so the caller
    can say that the run fell back to truncation.
    """
    word = str(value).lower().split("|")[0].strip()
    for method, words in _OCCUPIER_SELECTION_WORDS.items():
        if word in words:
            return method, True
    return "truncation", False


def occupier_selection_note(value: Any) -> str:
    """The warning for an occupier_selection word the selection does not know, else ""."""
    if value is None or str(value).strip() == "":
        return ""
    _method, known = resolve_occupier_selection(value)
    if known:
        return ""
    return (
        f"occupier_selection={value} is not a known mode (tolerance, rounding, "
        f"truncation): the OCCUPIER selection falls back to truncation at "
        f"occupier_precision decimals, as it always has. Write tolerance for the "
        f"default tie band."
    )


def _as_occupier_method(value: Any) -> str:
    text = str(value or "auto").strip().lower()
    if "|" in text:
        # An older template shipped the choice itself, "auto|manually"; the
        # template reader takes the first option, and 75 archived CONTROL
        # files carry it unchanged.
        options = [t.strip() for t in text.split("|") if t.strip()]
        if options and all(o in {"auto", "manual", "manually"} for o in options):
            text = options[0]
    if text in {"manual", "manually"}:
        return "manually"
    if text == "auto":
        return "auto"
    raise ValueError("must be auto or manually")

OCCUPIER_CANDIDATES_HELP = (
    "Where OCCUPIER's spin candidates come from; one switch, four modes. "
    "auto (default): the start takes the CONTROL's own ladder (OCCUPIER_sequence_profiles; without "
    "one, the template's), each oxidation and "
    "reduction follows the winner rules. "
    "custom: the CONTROL ladder for every step (manually is read as custom). "
    "dcount: the start takes the full d-count list (the spin ladder of the metal's d count read "
    "from the SMILES, metal- and ligand-centred states, see OCCUPIER_initial_bs), each oxidation "
    "and reduction keeps every pure m of the d-count list, the metal spin coupled to one ligand radical "
    "in broken symmetry (at an oxidation only after an open-shell winner), the ligand radicals a "
    "closed-shell drawing hides, and the other broken-symmetry states the winner rules give around the "
    "preceding winner (OWN_TREE_PURE_WINDOW and OWN_BS_IN_OXIDATION shape only these); OCCUPIER.txt "
    "names what was left out (the full list where no winner is recorded). "
    "dcount_all: the full d-count list at every step. "
    "Both d-count modes need no ladder of their own and fall back to it, with the reason in "
    "OCCUPIER.txt, without a SMILES (and without metal_oxidation_state), with several metals, an "
    "implausible oxidation state or a high one without an oxo, imido, nitrido or fluoride donor. "
    "The older key OCCUPIER_method=auto|manually (manually = custom) is still read; where both are set and disagree, "
    "OCCUPIER_candidates wins. A bracket with one mode ([dcount]) is that mode; a list of several "
    "runs as auto (with a warning unless it is the template's four). An unknown value warns, says so "
    "in OCCUPIER.txt and runs as auto."
)
METAL_OXIDATION_STATE_HELP = (
    "With OCCUPIER_candidates=dcount or dcount_all: the oxidation state of the metal in the starting structure "
    "(e.g. +3), used instead of the one read from the SMILES. Empty reads it from the SMILES. With a "
    "start geometry and no SMILES, setting it lets dcount run (the metal is taken from the geometry)."
)
OCCUPIER_INITIAL_BS_HELP = (
    "Expert key, read only with OCCUPIER_candidates=dcount or dcount_all: whether the starting structure (initial "
    "stage, no charge change) also gets ligand-radical and broken-symmetry candidates. auto (default, "
    "nothing to set): only with redox-active ligand units on the metal (catecholate, iminosemiquinone, "
    "phenylenediamide, dithiolene, formazanate, an N^N diimine such as bpy, phen, terpy, bipyrimidine, "
    "pyridyl-imine, pyridyl-triazole or pyrazolylpyridine, porphyrin, phthalocyanine, corrole), one ligand "
    "radical per unit (two chelating units in one molecule count twice, terpy or a porphyrin once) and "
    "three in all, the ligand-to-ligand states with two or three units only; a complex without one (aqua, "
    "ammine, halide, phosphine, CO, acac) gets its metal spins only. yes: one, two and three ligand "
    "radicals for every complex. no: metal spins "
    "only. The log and OCCUPIER.txt say in one line what auto chose and why."
)
_INITIAL_BS_WARNED: set = set()


def _as_occupier_initial_bs(value: Any) -> str:
    """auto, yes or no; an unknown value warns and runs as auto (a typo never stops a run)."""
    text = str(value if value is not None else "").strip().lower()
    if text in ("", "auto"):
        return "auto"
    if text in ("yes", "true", "on", "1"):
        return "yes"
    if text in ("no", "false", "off", "0"):
        return "no"
    if text not in _INITIAL_BS_WARNED:
        _INITIAL_BS_WARNED.add(text)
        logger.warning("OCCUPIER_initial_bs=%s is not auto, yes or no; running as auto", value)
    return "auto"


#: The two d-count sub-modes (user decision 30.12.2026): dcount derives each
#: oxidation and reduction from the preceding step's winner, dcount_all takes
#: the full d-count list at every step.
DCOUNT_CANDIDATES = ("dcount", "dcount_all")
#: The four modes the template's choice list offers, in its order.
TEMPLATE_CANDIDATE_CHOICES = ("auto", "custom", *DCOUNT_CANDIDATES)
#: Where validation keeps an unknown OCCUPIER_candidates value that runs as
#: auto, so OCCUPIER.txt can name it (review N4).
UNKNOWN_CANDIDATES_KEY = "_occupier_candidates_unknown"


def unknown_candidates_note(config) -> str:
    """The OCCUPIER.txt line for an unknown OCCUPIER_candidates value that ran as auto, else ""."""
    written = str((config or {}).get(UNKNOWN_CANDIDATES_KEY) or "").strip()
    if not written:
        return ""
    return (f"Sequence source: OCCUPIER_candidates={written} is not auto, custom, dcount or dcount_all; "
            f"ran as {resolve_occupier_candidates(config)} (see the log for a did-you-mean)")


def _choice_list_options(text: str):
    """The modes a bracket [a|b|...] names, or None when one is not a mode (or none is named)."""
    options = [t.strip() for t in str(text).strip()[1:-1].lower().split("|") if t.strip()]
    if options and all(o in {"auto", "custom", "manually", *DCOUNT_CANDIDATES} for o in options):
        return options
    return None


def occupier_candidates_choice_list(value: Any) -> bool:
    """Whether a written OCCUPIER_candidates is a choice list (two or more modes, or no mode), so not set.

    The template's untouched [auto|custom|dcount|dcount_all] and any other
    list of two or more modes are not a choice; a bracket with exactly one
    mode is (review I2).  An empty value is not set either.
    """
    text = str(value if value is not None else "").strip()
    if not text:
        return True
    if not (text.startswith("[") and text.endswith("]")):
        return False
    options = _choice_list_options(text)
    return options is None or len(options) != 1


def _note_choice_list(value: Any) -> None:
    """Warn once when a bracket is not the template's four modes (a narrowed list, or no mode in it)."""
    text = str(value).strip()
    options = _choice_list_options(text)
    if options is not None and set(options) == set(TEMPLATE_CANDIDATE_CHOICES) and len(options) == 4:
        return
    if text.lower() in _CANDIDATES_WARNED:
        return
    _CANDIDATES_WARNED.add(text.lower())
    what = "a list of several modes, not one" if options is not None else "not a list of the four modes"
    logger.warning("OCCUPIER_candidates=%s is %s; running as the untouched choice list (auto, or what "
                   "OCCUPIER_method says). Write one of auto, custom, dcount, dcount_all to choose.",
                   value, what)


def _occupier_candidates_token(value: Any) -> str:
    """auto, custom, dcount or dcount_all for a written value, "" for anything else.

    manually (the older name, as in OCCUPIER_method=manually) is custom, read
    without a warning (user decision 30.12.2026: "manually" already names a
    method=[classic|manually|OCCUPIER] value).

    The template's untouched choice list ([auto|custom|dcount|dcount_all],
    NEW_TEMPLATE since 30.12.2026) is auto, read without a warning; so is any
    list of two or more modes (with a warning, :func:`_note_choice_list`).  A
    bracket with exactly one mode is that mode ([dcount] is dcount: a user who
    picks by deleting the other options, review I2).
    """
    text = str(value or "auto").strip().lower() or "auto"
    if text.startswith("[") and text.endswith("]"):
        options = _choice_list_options(text)
        if options is None:
            return ""
        if len(options) >= 2:
            return "auto"
        text = options[0]
    if text in {"custom", "manually"}:
        return "custom"
    if text in {"auto", *DCOUNT_CANDIDATES}:
        return text
    return ""


def _as_occupier_candidates(value: Any) -> str:
    """One of the four modes; an unknown value warns (with a did-you-mean) and runs as auto."""
    token = _occupier_candidates_token(value)
    if token:
        return token
    text = str(value).strip().lower()
    near = text.replace("-", "_").replace(" ", "_")
    if near in {"dcount_all", "dcountall", "dcount_full", "dcountfull", "dcount_every"}:
        guess = ["dcount_all"]
    elif near in {"manual", "own"}:
        guess = ["custom"]
    else:
        guess = difflib.get_close_matches(near, ["auto", "custom", *DCOUNT_CANDIDATES], n=1, cutoff=0.6)
    if text not in _CANDIDATES_WARNED:
        _CANDIDATES_WARNED.add(text)
        logger.warning("OCCUPIER_candidates=%s is not auto, custom, dcount or dcount_all%s; running as auto",
                       value, f" (did you mean {guess[0]}?)" if guess else "")
    return "auto"


_CANDIDATES_WARNED: set = set()


def _from_method(method: str) -> str:
    """The mode the older OCCUPIER_method names: manually is custom, anything else auto."""
    return "custom" if method == "manually" else "auto"


def resolve_occupier_candidates(config) -> str:
    """auto, custom, dcount or dcount_all: OCCUPIER_candidates, else the older OCCUPIER_method.

    OCCUPIER_candidates replaced OCCUPIER_method (auto|manually; manually is custom) and adds
    dcount.  A CONTROL with only the older key reads as before.  Where both
    are set and disagree, the new key wins and the run says so (dcount and
    auto agree: dcount builds on the auto workflow).
    """
    method_raw = str(config.get("OCCUPIER_method", "") or "").strip()
    try:
        method = _as_occupier_method(method_raw) if method_raw else ""
    except ValueError:
        method = ""
    explicit = str(config.get("OCCUPIER_candidates", "") or "").strip()
    if occupier_candidates_choice_list(explicit):   # empty, or a choice list (review I2): not set
        if explicit:
            _note_choice_list(explicit)
        return _from_method(method)
    resolved = _occupier_candidates_token(explicit)
    if not resolved:
        return _from_method(method)
    implied = "manually" if resolved == "custom" else "auto"
    if method and method != implied and (resolved, method_raw) not in _CANDIDATES_WARNED:
        _CANDIDATES_WARNED.add((resolved, method_raw))
        logger.warning(
            "CONTROL sets OCCUPIER_candidates=%s and OCCUPIER_method=%s, which disagree. "
            "Using OCCUPIER_candidates=%s; drop OCCUPIER_method to settle it.",
            resolved, method_raw, resolved,
        )
    return resolved


def _as_metal_oxidation_state(value: Any) -> str:
    from delfin.occupier_dcount import parse_oxidation_state

    text = str(value if value is not None else "").strip()
    if not text:
        return ""
    try:
        parse_oxidation_state(text)
    except ValueError as exc:
        raise ValueError(f"must be {exc}") from None
    return text


def _as_ap_method(value: Any) -> int | None:
    """Coerce APMethod tokens into ORCA-compatible integers."""
    if value is None:
        return None

    text = str(value).strip()
    lowered = text.lower()

    if not text:
        return None
    if lowered in {"none", "off", "disable", "disabled", "false"}:
        return None
    if lowered == "apbs":
        return 2
    candidate = text
    if lowered.startswith("ap") and lowered[2:].isdigit():
        candidate = lowered[2:]

    try:
        parsed = int(candidate)
    except Exception as exc:  # noqa: BLE001
        raise ValueError("must be 1, 2, 3, or none") from exc

    if parsed <= 0:
        return None
    if parsed not in {1, 2, 3}:
        raise ValueError("must be 1, 2, 3, or none")
    return parsed


#: The placeholders a shipped template may still carry.  Both spellings are
#: accepted because a CONTROL file written before the rename is still a valid
#: CONTROL file, and the run it describes has not changed.
_SMILES_CONVERTER_PLACEHOLDERS = (
    "[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN|MECOBI]",
    "[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN]",
    "[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE]",
    "[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY]",
    "[QUICK|NORMAL|MANTA|ARCHITECTOR]",
    "[QUICK|NORMAL|GUPPY|ARCHITECTOR]",
    # The new template head names the routes first (AUTO/BEST), then the
    # builders: same "not set" meaning, the PRESET=STANDARD fill is AUTO.
    "[AUTO|BEST|MANTA|RXEMBED|MOLASSEMBLER|ARCHITECTOR|MOLSIMPLIFY|MACE|METALLOGEN|MECOBI|QUICK|NORMAL]",
    # The new template tail's thdy line: NORMAL first (the code default),
    # same "not set" meaning as the old spelling -- see thdy_preopt.
    "[NORMAL|QUICK|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN|MECOBI]",
)

#: ``GUPPY`` is kept as an accepted spelling of ``MANTA``.  It never named a
#: different builder: since MANTA v1 the GUPPY path has called
#: ``smiles_to_xyz_isomers`` -- MANTA's own entry point -- and added an energy
#: ranking on top.  The rename says what it was already doing.
#: One source of truth for the converter modes, shared by every place that
#: offers a choice of builder: the CONTROL key, the Submit Job tab, the
#: construction batch and the pipeline block.  ``GUPPY`` is not a mode on
#: its own; it is an accepted spelling of ``MANTA`` (see the alias map).
#: ``ETKDG`` is the metal-free organic conformer ensemble
#: (delfin.common.etkdg_builder): the same build as the editor's ETKDG button,
#: so a job sent with it builds what the preview showed.  It refuses a metal.
SMILES_CONVERTER_MODES = ("QUICK", "NORMAL", "MANTA", "ARCHITECTOR", "MOLSIMPLIFY", "MACE",
                          "RXEMBED", "MOLASSEMBLER", "METALLOGEN", "MECOBI", "ETKDG")

#: One source of truth for the accepted alias spellings of a mode.
SMILES_CONVERTER_ALIASES = {"GUPPY": "MANTA"}

#: Values of the CONTROL key smiles_converter that name no single builder but
#: a choice of builders (delfin.workflows.constructor_funnel): AUTO, the
#: measured MANTA2 + Molassembler pair that WEDDELL picks from, and BEST, what
#: the best-version resolver names.  Kept apart from SMILES_CONVERTER_MODES on
#: purpose: that tuple is the list of constructors every builder menu and
#: batch offers, and these two are not constructors.
SMILES_CONVERTER_ROUTES = ("AUTO", "BEST")

# The private spellings stay as aliases; the validator and every CONTROL
# reader below keep using them.
_SMILES_CONVERTER_MODES = SMILES_CONVERTER_MODES
_SMILES_CONVERTER_ALIASES = SMILES_CONVERTER_ALIASES

#: The modes as one sentence for messages: "QUICK, NORMAL, ..., or MECOBI".
SMILES_CONVERTER_CHOICES_TEXT = ", ".join(SMILES_CONVERTER_MODES[:-1]) + ", or " + SMILES_CONVERTER_MODES[-1]


def _as_manta_quality(value: Any) -> str:
    """One of the builder's four conformer-depth presets.

    The seed counts behind them are 12 / 20 / 40 / 60.  ``extreme`` is what the
    command line uses by default and the only one the convergence study finds
    reliable on multi-isomer systems; the pipeline used to pass nothing, which
    is the library default of 20.
    """
    text = str(value or "").strip().lower()
    if not text:
        return "extreme"
    if text not in ("fast", "normal", "max", "extreme"):
        raise ValueError("must be fast, normal, max, or extreme")
    return text


def _as_manta_construction(value: Any) -> str:
    """Which construction preset the builder runs under."""
    text = str(value or "").strip().lower()
    if not text:
        return "champion"
    if text not in ("champion", "builder", "default"):
        raise ValueError("must be champion, builder, or default")
    return text


def _as_manta_hapto(value: Any) -> str:
    """Whether eta-coordination is approximated, forced, or refused."""
    text = str(value or "").strip().lower()
    if not text:
        return "auto"
    if text not in ("auto", "on", "off"):
        raise ValueError("must be auto, on, or off")
    return text


def _as_manta_rank(value: Any) -> str:
    """The Hamiltonian the selection stage ranks the frames with.

    ``clash`` is the builder's own steric ordering and needs no binary; the
    rest need xtb, and ``gxtb`` needs the separate g-xTB build -- an ordinary
    xtb accepts ``--gxtb`` and silently runs GFN2, so it is not reachable by
    flag alone.
    """
    text = str(value or "").strip().lower()
    if not text:
        return "gfn2"
    if text not in ("none", "clash", "gfnff", "gfn0", "gfn1", "gfn2", "gxtb"):
        raise ValueError(
            "must be none, clash, gfnff, gfn0, gfn1, gfn2, or gxtb")
    return text


def _as_manta_multiplicity(value: Any) -> str:
    """``auto`` or a positive integer."""
    text = str(value or "").strip().lower()
    if not text or text == "auto":
        return "auto"
    try:
        number = int(float(text))
    except (TypeError, ValueError):
        raise ValueError("must be auto or a positive integer") from None
    if number < 1:
        raise ValueError("must be auto or a positive integer")
    return str(number)


def _as_manta_parallel_jobs(value: Any) -> str:
    """``auto`` or how many frames run at once."""
    text = str(value or "").strip().lower()
    if not text or text in ("auto", "default"):
        return "auto"
    try:
        number = int(float(text))
    except (TypeError, ValueError):
        raise ValueError("must be auto or a positive integer") from None
    if number < 1:
        raise ValueError("must be auto or a positive integer")
    return str(number)


def _as_manta_opt(value: Any) -> str:
    """Whether the surviving frames get a real geometry optimisation.

    ``none`` means the screen is the whole ranking: one single point per
    (frame, multiplicity) pair and nothing is optimised.  That is a deliberate
    mode -- a cheap look at a large manifold -- not a way to skip work by
    accident, so it is spelled out rather than inferred from a zero somewhere.
    """
    text = str(value or "").strip().lower()
    if not text:
        return "xtb"
    if text in ("no", "off", "false"):
        return "none"
    if text in ("yes", "on", "true"):
        return "xtb"
    if text not in ("none", "xtb", "xtb_held_shell"):
        raise ValueError("must be none, xtb or xtb_held_shell")
    return text


_GUPPY_METHOD_KEYWORDS = {
    "XTB2": "gfn2",
    "XTB1": "gfn1",
    "XTB0": "gfn0",
    "XTBFF": "gfnff",
    "GXTB": "gxtb",
}


def _as_guppy_method(value):
    text = str(value or "").strip()
    if not text:
        return "gfn2"
    if _unset_control_value(text):
        return "gfn2"
    if text.upper() in _GUPPY_METHOD_KEYWORDS:
                            return _GUPPY_METHOD_KEYWORDS[text.upper()]
    return _as_manta_rank(text)


_GUPPY_OPT_MAP = {"held_shell": "xtb_held_shell", "free": "xtb"}


def _as_guppy_opt(value):
    text = str(value or "").strip().lower()
    if not text or _unset_control_value(text):
        return "xtb"
    if text in _GUPPY_OPT_MAP:
        return _GUPPY_OPT_MAP[text]
    if text in ("xtb", "xtb_held_shell", "none"):
        return text
    raise ValueError("must be held_shell, free or none")


def _as_manta_refine(value: Any) -> str:
    """What the best of the optimised frames is handed to.

    GOAT searches for the global minimum, CREST for the conformer ensemble.
    Which one a given complex wants is a chemistry question, so CONTROL asks
    it; ``none`` stops after the optimisation.
    """
    text = str(value or "").strip().lower()
    if not text:
        return "goat"
    if text in ("no", "off", "false"):
        return "none"
    if text not in ("none", "goat", "crest"):
        raise ValueError("must be none, goat, or crest")
    return text


def _as_manta_multiplicities(value: Any) -> str:
    """``auto``, or the spin states the frames are tried at.

    Unset, this is DELFIN's existing rule and nothing more: an even electron
    count is a singlet, an odd one a doublet.  Named -- ``1,3,5`` -- every
    frame is built at every one of them and they compete in a single ranking,
    because which coordination isomer lies lowest and which spin state lies
    lowest are not separable questions for a metal complex.
    """
    text = str(value or "").strip().lower()
    if not text or text in ("auto", "default"):
        return "auto"
    found = []
    for token in text.replace(",", " ").split():
        try:
            number = int(float(token))
        except (TypeError, ValueError):
            raise ValueError(
                "must be auto or a comma-separated list of positive integers, "
                f"got {token!r}") from None
        if number < 1:
            raise ValueError("multiplicities must be 1 or greater")
        if number not in found:
            found.append(number)
    if not found:
        return "auto"
    return ",".join(str(n) for n in sorted(found))


def _as_manta_keep(value: Any) -> str:
    """``all`` or how many frames reach the ranking stage."""
    text = str(value or "").strip().lower()
    if not text or text in ("all", "0"):
        return "all"
    try:
        number = int(float(text))
    except (TypeError, ValueError):
        raise ValueError("must be all or a positive integer") from None
    if number < 1:
        raise ValueError("must be all or a positive integer")
    return str(number)


def _as_optional_positive_int(value: Any) -> Any:
    """A positive int (returned as int), or '' meaning "let the builder
    decide".  Callers do arithmetic on these (PAL * maxcore), so the value
    must survive as a number, not a str."""
    text = str(value if value is not None else "").strip()
    if not text:
        return ""
    try:
        number = int(float(text))
    except (TypeError, ValueError):
        raise ValueError("must be a positive integer or empty") from None
    if number < 1:
        raise ValueError("must be a positive integer or empty")
    return number


def _as_smiles_converter(value: Any) -> str:
    """Coerce smiles_converter into one of the supported modes, or AUTO / BEST.

    AUTO and BEST are accepted here, for the CONTROL key, and nowhere else:
    ``normalize_smiles_converter_mode`` (the builder menus, the thermodynamics
    converter, the connectivity switch) keeps its constructor list unchanged.
    """
    text = str(value or "").strip()
    if text.upper() in SMILES_CONVERTER_ROUTES:
        return text.upper()
    try:
        return normalize_smiles_converter_mode(value)
    except ValueError:
        raise ValueError("must be " + ", ".join(SMILES_CONVERTER_MODES) + ", "
                         + " or ".join(SMILES_CONVERTER_ROUTES)) from None


def normalize_smiles_converter_mode(value: Any) -> str:
    """Public normalisation of one converter spelling: '' passes through.

    The one shared coercion for every reader of ``smiles_converter`` --
    CONTROL validation, the Submit tab, the connectivity switch, the
    pipeline dispatch and the adapter parameter all accept the same
    spellings and reject the same wrong ones.
    """
    text = str(value or "").strip()
    if not text:
        return ""
    if text in _SMILES_CONVERTER_PLACEHOLDERS:
        return "NORMAL"

    normalized = _SMILES_CONVERTER_ALIASES.get(text.upper(), text.upper())
    if normalized not in _SMILES_CONVERTER_MODES:
        raise ValueError("must be " + SMILES_CONVERTER_CHOICES_TEXT)
    return normalized


def _as_upper_choice(value: Any, choices: tuple, name: str) -> str:
    text = str(value or "").strip().upper()
    if not text or _unset_control_value(text):
        return ""
    if text not in choices:
        raise ValueError(f"{name} must be " + ", ".join(choices))
    return text


def _as_selection(value: Any) -> str:
    """NONE (the old path) or WEDDELL (judge, rank, gate and keep the frames)."""
    return _as_upper_choice(value, ("NONE", "WEDDELL"), "SELECTION")


def _as_selection_ranking(value: Any) -> str:
    """CRYSTAL (WEDDELL's crystal-frequency order, R2) or CLEAN (judge only)."""
    return _as_upper_choice(value, ("CRYSTAL", "CLEAN"), "SELECTION_RANKING")


def _as_selection_scope(value: Any) -> str:
    """Which of the ranked frames go on."""
    return _as_upper_choice(value, ("ONE", "BEST_ISOMER", "ALL_ISOMERS",
                                    "ISOMERS_CONFORMERS", "ALL"), "SELECTION_SCOPE")


def _as_selection_energy(value: Any) -> str:
    """none (WEDDELL's order), gfnff, gfn2 or gxtb (case-insensitive)."""
    return _as_upper_choice(value, ("NONE", "GFNFF", "GFN2", "GXTB"), "SELECTION_ENERGY")


def _as_selection_energy_mode(value: Any) -> str:
    """sp (single point on the built frame) or opt (held-shell optimisation's energy)."""
    return _as_upper_choice(value, ("SP", "OPT"), "SELECTION_ENERGY_MODE")


def _as_screen_order(value: Any) -> str:
    """ENERGY (today) or WEDDELL (energy orders conformers inside an isomer only)."""
    return _as_upper_choice(value, ("ENERGY", "WEDDELL"), "MANTA_SCREEN_ORDER")


def _as_preset(value: Any) -> str:
    """FAST, STANDARD or THOROUGH; fills only the keys a CONTROL file leaves unset."""
    return _as_upper_choice(value, tuple(FUNNEL_PRESETS), "PRESET")


def _bounded_count(lo: int, hi: int, name: str):
    def _coerce_bounded_count(value: Any) -> Any:
        text = str(value if value is not None else "").strip()
        if not text:
            return ""
        try:
            number = int(float(text))
        except (TypeError, ValueError):
            raise ValueError(f"{name} must be an integer from {lo} to {hi}") from None
        if not lo <= number <= hi:
            raise ValueError(f"{name} must be an integer from {lo} to {hi}")
        return number
    _coerce_bounded_count.__name__ = f"_as_{name.lower()}"
    return _coerce_bounded_count


#: PRESET=FAST|STANDARD|THOROUGH: the values a preset writes into every key the
#: CONTROL file leaves unset (absent, empty or a [placeholder]).  A key the file
#: sets keeps the file's value.  STANDARD is the agreed default funnel; it goes
#: into new templates only after the acceptance test on a fresh set.  THOROUGH
#: is STANDARD with the larger numbers below.  No preset starts GOAT (measured, see STANDARD).
FUNNEL_PRESETS = {
    "FAST": {
        "smiles_converter": "AUTO",
        "SELECTION": "WEDDELL", "SELECTION_SCOPE": "ONE",
        "MANTA_SCREEN": "none", "MANTA_OPT": "none", "MANTA_BRANCHES": "1",
    },
    "STANDARD": {
        "smiles_converter": "AUTO",
        "SELECTION": "WEDDELL", "SELECTION_RANKING": "CRYSTAL",
        "SELECTION_SCOPE": "ISOMERS_CONFORMERS", "SELECTION_TOP_K": "10",
        "SELECTION_CONFORMERS_PER_ISOMER": "1",
        "MANTA_SCREEN": "gfn2", "MANTA_SCREEN_ORDER": "WEDDELL", "MANTA_SCREEN_KEEP": "10",
        "MANTA_MULTIPLICITIES": "auto", "MANTA_OPT": "xtb_held_shell",
        "MANTA_ENERGY_WINDOW": "15", "MANTA_SPIN_WINDOW": "25",
        "MANTA_BRANCHES": "1",
        # GOAT is a choice, not the default: ranker study part B (23.12.2026,
        # n 53) measured GOAT on the funnel winner at +4 pt crystal isomer
        # [-4; +12], p 0.62, for 14.4 core-hours per run (9 of 53 runs hit the
        # 6 h limit).  A CONTROL file that names global_optimizer keeps it.
        "global_optimizer": "none", "global_opt_method": "XTB2",
    },
}
FUNNEL_PRESETS["THOROUGH"] = dict(
    FUNNEL_PRESETS["STANDARD"],
    AUTO_THOROUGH="yes", SELECTION_TOP_K="20", SELECTION_CONFORMERS_PER_ISOMER="3",
    MANTA_SCREEN_KEEP="20", MANTA_ENERGY_WINDOW="20", MANTA_SPIN_WINDOW="30",
    MANTA_BRANCHES="2")


GUPPY_ALIAS_KEYS = {
    "GUPPY_METHOD": "MANTA_SCREEN",
    "GUPPY_OPT": "MANTA_OPT",
    "GUPPY_KEEP": "MANTA_SCREEN_KEEP",
}


GUPPY_ALIAS_COERCERS = {
    "GUPPY_METHOD": _as_guppy_method,
    "GUPPY_OPT": _as_guppy_opt,
    "GUPPY_KEEP": _as_manta_keep,
}


def resolve_manta_aliases(config, preset_filled_keys=None):
    resolved = dict(config)
    warnings = []
    fills = {}
    preset_filled_keys = preset_filled_keys or set()
    for new_key, old_key in GUPPY_ALIAS_KEYS.items():
        new_set = not _unset_control_value(config.get(new_key))
        old_set = not _unset_control_value(config.get(old_key))
        if new_set:
            resolved[old_key] = GUPPY_ALIAS_COERCERS[new_key](config.get(new_key))
            if old_set and old_key not in (preset_filled_keys or ()):
                warnings.append(f"{new_key} wins over {old_key}: both set")
            else:
                fills[old_key] = resolved[old_key]
        elif old_set:
            resolved[old_key] = config.get(old_key)
    if fills:
        resolved["_alias_fills"] = fills
    if warnings:
           resolved["manta_alias_warnings"] = warnings
    return resolved


def _unset_control_value(value: Any) -> bool:
    if value is None:
        return True
    text = str(value).strip()
    return not text or (text.startswith("[") and text.endswith("]"))


def preset_fills(config: Mapping[str, Any]) -> dict:
    """What PRESET writes: its value for every key *config* leaves unset.

    Empty when there is no (valid) PRESET.  A preset never overrides a key the
    CONTROL file sets.
    """
    name = str(config.get("PRESET") or "").strip().upper()
    table = FUNNEL_PRESETS.get(name)
    if not table:
        return {}
    return {key: value for key, value in table.items()
            if _unset_control_value(config.get(key))}


def _is_placeholder_literal(value: Any, literal: str) -> bool:
    return str(value or "").strip() == literal


#: What every multiplicity_oxN / multiplicity_redN help says about who reads it.
_REDOX_MULTIPLICITY_HELP = (
    "Ignored with method=OCCUPIER: OCCUPIER picks multiplicity and broken symmetry "
    "per charge itself from its sequence. (It falls back to this key only when the "
    "OCCUPIER.txt of the state is missing; IMAG reads BrokenSym_* with any method.) "
    "Needed only for method=manually, where you set it yourself: an empty slot of a "
    "switched-on step is refused (the message suggests the parent's neighbours "
    "M-1 / M+1), never filled; a recalc of a folder that already ran only warns. "
    "A set value that does not fit the "
    "electron count of this charge is refused with the allowed neighbours M-1 / M+1 "
    "when the run uses it (method=manually with this step switched on), otherwise "
    "it is a warning; DELFIN never changes it. Counted on a SMILES that names a metal "
    "(RDKit's hydrogens) a misfit is a warning too, and the run checks on the built "
    "structure.")


CONTROL_FIELD_SPECS: Iterable[FieldSpec] = (
    FieldSpec("NAME", _as_str, default="",
             help="Project name, used in file names and reports. Optional."),
    FieldSpec("SMILES", _as_str, default="",
             help="Optional SMILES string, an alternative to input.txt. DELFIN builds 3D coordinates from it with the converter named in smiles_converter."),
    FieldSpec("charge", _as_charge, required=True,
             help="System charge, required: an integer like -2, 0, or +3. In OCCUPIER workflows it is the redox state the walk starts from."),
    FieldSpec("multiplicity_global_opt", _as_int, allow_none=True,
             help="Override the multiplicity used for the pre-optimisation / global-optimisation stage; every method starts its geometry from it (the structure build from a SMILES, xTB pre-optimisation, GOAT, CREST, solvator). method=classic computes its DFT states with the lowest parity spin (1 or 2) whatever is set here, and says so; for another spin state use OCCUPIER or manually. A set value must fit the electron count at charge (odd multiplicity for an even count): otherwise validation refuses it with the allowed neighbours M-1 / M+1 and never changes it."),
    FieldSpec("PAL", _as_pal, default=6,
             help="Total CPU cores for ORCA across the whole run. One pool hands them out: a job that can use more gets more when nothing else is waiting. pal_jobs caps how many jobs run at once."),
    FieldSpec("maxcore", _as_optional_positive_int, default=4500,
             help="Memory per core in MB that each ORCA process gets.  Total memory is roughly PAL x maxcore, and the SLURM --mem line is derived from it.  Defaults follow the job type when empty: the manual table says 4500; Fukui-style CLI runs fall back to 3000, ESD input generation to 6000.  Keep below the node's per-core share so PAL x maxcore fits in the allocation.",
             allowed="positive integer, MB per core (e.g. 1000-6000; must satisfy PAL x maxcore <= node memory)"),
    FieldSpec("smiles_converter", _as_smiles_converter, default="",
             help="How a SMILES input becomes 3D coordinates: QUICK (one embedding, fast), NORMAL (multi-seed embedding with force-field refinement), MANTA (isomer-conformer ensemble of a metal complex), or the external constructors " + ", ".join(SMILES_CONVERTER_MODES[3:]) + " (ETKDG builds metal-free SMILES only and refuses a metal). AUTO builds with MANTA2 and Molassembler and lets WEDDELL pick (the measured pair; AUTO_THOROUGH adds rxembed for CN 7+ and hapto; a metal-free SMILES builds ETKDG first, AUTO_ORGANIC_ROUTE); BEST builds what the best-version resolver names (today MANTA2). Both run the selection and funnel (docs/CONSTRUCTOR_FUNNEL.md). Required for a SMILES run.",
             allowed="one of: " + ", ".join(SMILES_CONVERTER_MODES + SMILES_CONVERTER_ROUTES) + " (empty = no SMILES input)"),
    FieldSpec("MECOBI_RELAX", _as_yes_no, default="yes",
             help="smiles_converter=MECOBI only: yes (default) delivers MeCoBi's end product as shipped, every structure relaxed with its own GFN2-xTB; no builds without that relaxation, for construction-only comparisons.",
             allowed="yes or no"),
    # Legacy GUPPY keys.  Kept so an archived CONTROL file still validates --
    # 62 of the 126 archived GUPPY runs were configured through GUPPY=yes -- and
    # each is read as a fallback by its MANTA successor below.
    FieldSpec("GUPPY", _as_yes_no, default="no",
             help="Legacy spelling: GUPPY=yes means smiles_converter=MANTA. Every MANTA_* key falls back to its GUPPY_* predecessor when the successor is unset.",
             allowed="yes or no"),
    FieldSpec("GUPPY_RUNS", _as_positive_int, default=20,
             help="Legacy GUPPY key, read as a fallback by MANTA_SEEDS."),
    FieldSpec("GUPPY_GOAT", _as_guppy_goat_topk, default=0,
             help="Legacy GUPPY key, read as a fallback by MANTA_REFINE_TOPK (the refinement top-k, not a number of runs)."),
    FieldSpec("GUPPY_PARALLEL_JOBS", _as_positive_int, default=4,
             help="Legacy GUPPY key, read as a fallback by MANTA_PARALLEL_JOBS."),
    FieldSpec("GUPPY_SEED", _as_int, default=31,
             help="Legacy GUPPY key, read as a fallback by MANTA_SEEDS."),
    FieldSpec("GUPPY_START_STRATEGY", _as_guppy_start_strategy, default="isomers",
             help="Legacy GUPPY key, read as a fallback by MANTA_START_STRATEGY."),
    FieldSpec("GUPPY_MAX_ISOMERS", _as_positive_int, default=100,
             help="Legacy GUPPY key, read as a fallback by MANTA_MAX_ISOMERS."),
    FieldSpec("GUPPY_RMSD_CUTOFF", _as_non_negative_float, default=0.3,
             help="Legacy GUPPY key, read as a fallback by MANTA_RMSD_CUTOFF."),
    FieldSpec("GUPPY_ENERGY_WINDOW_KCAL", _as_non_negative_float, default=25.0,
             help="Legacy GUPPY key, read as a fallback by MANTA_ENERGY_WINDOW."),
    # The new GUPPY spellings of the screen keys: aliases of the MANTA
    # keys, resolved by resolve_manta_aliases (new wins, warns).
    FieldSpec("GUPPY_METHOD", _as_guppy_method, default="",
              help="New spelling of MANTA_SCREEN; ORCA keywords allowed.",
              allowed="none, clash, gfnff, gfn0, gfn1, gfn2, gxtb, XTB2, XTB1, XTB0, XTBFF, GXTB"),
    FieldSpec("GUPPY_OPT", _as_guppy_opt, default="",
              help="New spelling of MANTA_OPT: how GUPPY relaxes the kept frames "
                   "(held_shell = xTB with the metal shell held, free = plain xTB).",
              allowed="held_shell, free, none (empty = xtb)"),
    FieldSpec("GUPPY_KEEP", _as_manta_keep, default="",
              help="New spelling of MANTA_SCREEN_KEEP.",
              allowed="all, or a positive integer (empty = all)"),
    # MANTA: the builder.
    FieldSpec("MANTA_QUALITY", _as_manta_quality, default="extreme",
             help="How hard the builder searches: fast (12 seeds), normal (20), max (40), extreme (60). Seeds are independent placement attempts per coordination geometry; more of them find isomers the smaller counts miss, at close to linear cost. extreme is what the delfin-manta command line uses by default.",
             allowed="one of: fast, normal, max, extreme (seed counts 12/20/40/60; default extreme)"),
    FieldSpec("MANTA_SEEDS", _as_optional_positive_int, default="",
             help="Override the seed count from MANTA_QUALITY with an explicit number. Empty means the profile decides."),
    FieldSpec("MANTA_NUM_CONFS", _as_optional_positive_int, default="",
             help="How many conformers per isomer the builder generates. Empty means the quality profile decides."),
    FieldSpec("MANTA_CONSTRUCTION", _as_manta_construction, default="champion",
             help="Which construction path: champion (all strategies, best result wins), builder (the direct path only), default (the library default)."),
    FieldSpec("MANTA_MAX_ISOMERS", _as_int, default=0,
             help="Cap on the isomers built. This shrinks the search, not just the answer: the pre-UFF candidate budget is MANTA_MAX_ISOMERS x cap_mult, so a small number means fewer candidates were ever considered. 0 means no cap: every isomer the builder realises is kept."),
    FieldSpec("MANTA_BINDING_MODES", _as_yes_no, default="yes",
             help="Enumerate the ways a ligand can bind (which donor atoms face the metal), not only where the ligands sit.",
             allowed="yes or no"),
    FieldSpec("MANTA_HAPTO", _as_manta_hapto, default="auto",
             help="Hapticity handling for pi-bound ligands: auto, on, or off."),
    FieldSpec("MANTA_UFF", _as_yes_no, default="yes",
             help="Run the UFF pre-relaxation on each built frame. Off gives raw geometric placements, which are faster and worse."),
    FieldSpec("MANTA_DETERMINISTIC", _as_yes_no, default="yes",
             help="Fix the random seeds so the same SMILES gives the same frames in the same order on every run. Turning this off makes results irreproducible for no gain."),
    FieldSpec("MANTA_COLLAPSE_VARIANTS", _as_yes_no, default="no",
             help="Merge isomers that differ only in atom labelling. On, the ensemble is smaller and duplicates are gone; off, label variants are kept as separate frames."),
    FieldSpec("MANTA_ENV", _as_str, default="",
             help="Extra MANTA environment variables as KEY=VALUE pairs, semicolon separated. An escape hatch for builder options that have no CONTROL key yet."),
    # MANTA: the gates.  All never-worse -- asked to empty the list they return
    # it unchanged -- so switching them on cannot cost a structure.  They are the
    # one deliberate difference from delfin-manta and the dashboard, which build
    # without them (see manta_settings.apply_construction_env).
    FieldSpec("MANTA_CLEAN_GATE", _as_yes_no, default="yes",
             help="Reject frames with atom clashes before they cost anything downstream. "
                  "The gates (CLEAN_GATE, TOPOLOGY_GATE, DEDUP) are on for a pipeline run "
                  "only, because a torn frame costs a whole DFT chain; delfin-manta and the "
                  "dashboard return the full ensemble without them."),
    FieldSpec("MANTA_TOPOLOGY_GATE", _as_yes_no, default="yes",
             help="Reject frames whose bonding does not match the SMILES that was asked for."),
    FieldSpec("MANTA_DEDUP", _as_yes_no, default="yes",
             help="Remove frames that are the same structure under rotation and relabelling."),
    FieldSpec("MANTA_COORD_INTEGRITY", _as_yes_no, default="no",
             help="Additionally check that every donor atom named in the SMILES really reaches the metal."),
    FieldSpec("MANTA_CONF_COMPLETE", _as_yes_no, default="no",
             help="Require the conformer search to finish rather than accepting a partial ensemble."),
    # MANTA: reducing the frames to the one geometry the pipeline takes.
    # The funnel: screen -> optimise -> refine.  Each stage is switchable on
    # its own because they cost three different amounts.
    FieldSpec("MANTA_SCREEN", _as_manta_rank, default="",
               help="The single point that puts the frames in an energy order: none, clash, gfnff, gfn0, gfn1, gfn2, gxtb. This is the cheap stage -- one energy per (frame, multiplicity) pair, no geometry change -- and it exists so the expensive stage can be pointed at the frames worth optimising. none leaves the builder's own order, which is least-steric-clash and largely tied. gxtb runs through the separate g-xTB build in gas phase -- no solvent model, no CPCM -- and DELFIN verifies the binary before using it; an ordinary xtb accepts the flag and silently runs GFN2."),
    FieldSpec("MANTA_SCREEN_ABOVE", _as_int, default="",
             help="Frame count above which the single-point screen runs even though MANTA_SCREEN is unset. Measured over 5810 builds at champion/extreme with max_isomers=0, the ensemble is p50 14 frames, p75 33, p90 64, p95 90, p99 190, max 399 -- so optimising everything is right for the median system and wrong for its tail, where every extra frame is an ORCA optimisation. Above this many, the run screens with gfn2 and optimises the best this many instead. An explicit MANTA_SCREEN always wins over it. 0 switches the rule off and optimises whatever the builder returned."),
    FieldSpec("MANTA_SCREEN_KEEP", _as_manta_keep, default="",
             help="How many (frame, multiplicity) pairs survive the screen and get optimised. With several MANTA_MULTIPLICITIES they take turns -- the lowest frame of each multiplicity, then the second lowest of each, and so on -- so the screen never prunes one spin state in favour of another. all optimises everything, which makes the screen pointless -- set a number here and the screen decides which ones deserve the cost. 10 is a reasonable starting point for a large ensemble."),
    FieldSpec("MANTA_OPT", _as_manta_opt, default="",
             help="Whether the surviving frames get a real geometry optimisation (xtb), one with the metal and its donor atoms held in place (xtb_held_shell: every metal-donor distance stays as built; a free GFN2 optimisation measured MANTA2 frames with all M-L within 0.05 A drop from 20.9 to 12.6 %), or none at all. With none, the screen is the entire ranking: nothing is optimised and the winner is the lowest single point. That is a deliberate mode for a cheap first look at a large ensemble, not a way to skip work by accident."),
    FieldSpec("MANTA_OPT_METHOD", _as_str, default="",
             help="Override the xtb Hamiltonian for the optimisation stage. Empty follows xTB_method. gxtb runs the separate g-xTB build in gas phase -- no solvent model, no CPCM -- and DELFIN verifies the binary before using it; an ordinary xtb accepts the flag and silently runs GFN2."),
    FieldSpec("MANTA_MULTIPLICITIES", _as_manta_multiplicities, default="",
             help="The spin states every frame is built and ranked at, e.g. 1,3,5. Left at auto this is DELFIN's existing rule and nothing more: an even electron count is a singlet, an odd one a doublet. Naming several builds and optimises every frame at each of them, but frames are ranked only within one multiplicity, never across: plain GFN2 puts a too-low spin state first in about half of all metal complexes. The job continues with the best frame at the auto multiplicity (or MANTA_RANK_MULTIPLICITY) when it is listed, else at the lowest listed one; the best frame of every multiplicity is written as GUPPY/best_coordniation_M<m>.xyz, and a refinement runs each frame at its own multiplicity. GUPPY hands on geometry only; OCCUPIER decides the spin."),
    FieldSpec("MANTA_REFINE", _as_manta_refine, default="",
             help="What the best optimised frames are handed to: goat (search for the global minimum), crest (conformer ensemble), or none (stop after the optimisation). CREST runs in the CONTROL solvent via GBSA; GOAT does not use it."),
    FieldSpec("MANTA_REFINE_TOPK", _as_guppy_goat_topk, default="",
             help="How many of the ranked candidates go into GOAT or CREST *inside* MANTA. Leave at 0 for the usual case: the winner is written to start.txt and global_optimizer=[GOAT|CREST] then refines that one structure downstream, which is the same work without doing it twice. Set this above 0 only to refine several candidates and let the refinement pick the winner. The winner of this stage is what the pipeline writes to start.txt and everything downstream uses."),
    # The spellings these replaced.  Kept so a CONTROL.txt written before the
    # rename still validates and still means what it said.
    FieldSpec("MANTA_RANK", _as_manta_rank, default="",
             help="Old spelling of MANTA_SCREEN. Still honoured; write MANTA_SCREEN in new files."),
    FieldSpec("MANTA_RANK_OPT", _as_yes_no, default="",
             help="Old spelling of MANTA_OPT as a yes/no. Still honoured; write MANTA_OPT=xtb or MANTA_OPT=none in new files."),
    FieldSpec("MANTA_RANK_MULTIPLICITY", _as_manta_multiplicity, default="",
             help="Old spelling for a single multiplicity. Still honoured; MANTA_MULTIPLICITIES takes a list."),
    FieldSpec("MANTA_KEEP", _as_manta_keep, default="",
             help="Old spelling of MANTA_SCREEN_KEEP. Still honoured."),
    FieldSpec("MANTA_START_STRATEGY", _as_guppy_start_strategy, default="isomers",
             help="Where start geometries come from: isomers (enumeration only), isomers+random (plus seeded conformers), full (both, unrestricted)."),
    FieldSpec("MANTA_RMSD_CUTOFF", _as_non_negative_float, default=0.3,
             help="Frames closer than this RMSD (Angstrom) to one already kept are dropped before the refinement, so GOAT is not run twice on the same structure."),
    FieldSpec("MANTA_ENERGY_WINDOW", _as_non_negative_float, default=25.0,
             help="Frames more than this many kcal/mol above the best are dropped before the refinement."),
    FieldSpec("MANTA_GOAT", _as_guppy_goat_topk, default="",
             help="Old spelling of MANTA_REFINE_TOPK. Still honoured."),
    FieldSpec("MANTA_PARALLEL_JOBS", _as_manta_parallel_jobs, default="",
             help="How many frames are worked on at once. auto follows PAL at about 4 cores per frame -- 8 jobs on PAL=32, 112 on PAL=450 -- which is where an xtb optimisation of a 40-100 atom complex stops scaling. Bounded at run time by the number of frames that exist. Total memory is PAL x maxcore however the split falls, so a wider split does not ask for more RAM. The pre-screen ignores this and uses the whole node, because its single points are one core each."),
    FieldSpec("MANTA_TIME_BUDGET", _as_non_negative_float, default=1800.0,
             help="Wall-clock budget in seconds for building one complex. It is enforced: the construction runs in an isolated subprocess and that subprocess is killed, together with the UFF workers it spawned. A cut build returns nothing at all, not a smaller answer, so this is a real decision -- measured over 2000 systems, 1800 s cut 9.6 percent of 51-80 atom complexes and 39.6 percent of those above 80 atoms, which is the band holding porphyrins, terpyridines and cyclams. 3600 costs 2.5 and 15.6 percent; nothing in that sample exceeded 7200. Set 0 for no limit, which is right for a full ensemble on a heavy macrocycle: that is a long deterministic construction, not a hang."),
    # The constructor funnel (delfin.workflows.constructor_funnel,
    # docs/CONSTRUCTOR_FUNNEL.md).  Every key below is new; absent, each one
    # means what the run did before it existed.
    FieldSpec("PRESET", _as_preset, default="",
             help="FAST, STANDARD or THOROUGH: writes its values into every funnel key this file leaves unset (a key you set keeps your value). FAST: AUTO, WEDDELL picks one frame, nothing is screened, optimised or refined inside MANTA. STANDARD: AUTO, WEDDELL ranks against the crystal statistics and keeps the best 10 isomers (1 conformer each), gfn2 screen in WEDDELL order keeping 10, held-shell xTB optimisation, one spin state (MANTA_MULTIPLICITIES=auto), no GOAT (global_optimizer=none; GOAT on the funnel winner measured +4 pt crystal isomer, p 0.62, for about 14 core-hours per run). THOROUGH: STANDARD with AUTO_THOROUGH, 20 isomers x 3 conformers, keep 20, 2 branches. smiles_converter stays a required key for a SMILES run.",
             allowed="FAST, STANDARD or THOROUGH (empty = no preset)"),
    FieldSpec("AUTO_THOROUGH", _as_yes_no, default="",
             help="smiles_converter=AUTO only: yes adds rxembed (when installed) for a metal with coordination number 7 or more or a hapto ligand. Measured CN7+ 20.0 -> 28.6 % first frame = crystal isomer on n = 54, at about 15x the build time; not validated on held-out data yet.",
             allowed="yes or no (empty = no)"),
    FieldSpec("AUTO_ORGANIC_ROUTE", _as_yes_no_default_yes, default="yes",
             help="smiles_converter=AUTO only, on by default: yes builds a metal-free SMILES's first frame with the ETKDG ensemble (RDKit ETKDGv3 + MMFF94s, seed-fixed, delfin/common/etkdg_builder.py) before the measured MANTA2 + Molassembler pair, which stays as the comparison arm; Molassembler is left out when the SMILES sets R/S or E/Z (it enumerates every stereoisomer instead of keeping the declared one). A metal builds exactly as before. no gives AUTO's route from before the switch, tool for tool; it is read from this CONTROL line only (the process environment does not reach it in a job), so the CONTROL line is the way to switch it off. The ensemble size is min(300, 10 + 20 * rotatable bonds); ETKDG_CONFORMERS overrides it.",
             allowed="yes or no (empty = yes)"),
    FieldSpec("ETKDG_CONFORMERS", _as_etkdg_conformer_count, default="",
              help="smiles_converter=ETKDG or AUTO_ORGANIC_ROUTE=yes (the default) only: embeds this many ETKDG conformers instead of the size rule min(300, 10 + 20 * rotatable bonds), at most 2000. The built ensemble is stereo-checked, ordered by MMFF94s energy and pruned by heavy-atom RMSD before anything is ranked.",
              allowed="integer 1 to 2000 (empty = the size rule)"),
    FieldSpec("SELECTION", _as_selection, default="",
             help="WEDDELL judges every built frame, puts them in WEDDELL's order, drops frames with a hard finding (never all of them) and keeps the frames SELECTION_SCOPE asks for; that is the ensemble MANTA_SCREEN sees. Every decision is written to SELECT/selection_report.json. NONE (or empty) keeps the old path. AUTO and BEST select with WEDDELL unless this says NONE.",
             allowed="NONE or WEDDELL (empty = NONE; WEDDELL under AUTO/BEST)"),
    FieldSpec("SELECTION_RANKING", _as_selection_ranking, default="",
             help="CRYSTAL: frames without a hard finding first, then WEDDELL's crystal-frequency order of the arrangements (R2), then clean frames first -- about 10 points more first-frame crystal isomers than the judge alone with the shipped COD table (MANTA2 + Molassembler 45.7 -> 55.8 %), about 15 with a CSD table. The table is the crystal-tables folder's, else the shipped COD table; a coordination pattern without a row keeps the CLEAN order, and only without any table does the run use CLEAN (the report says so). CLEAN: clean frames first, then the builder's order, MANTA2 first among equals.",
             allowed="CRYSTAL or CLEAN (empty = CRYSTAL)"),
    FieldSpec("SELECTION_SCOPE", _as_selection_scope, default="",
             help="Which ranked frames go on: ONE (the best frame), BEST_ISOMER (the best isomer, up to SELECTION_CONFORMERS_PER_ISOMER conformers), ALL_ISOMERS (the best frame of every isomer), ISOMERS_CONFORMERS (the best SELECTION_TOP_K isomers x SELECTION_CONFORMERS_PER_ISOMER conformers, isomer-stratified), ALL (every frame, up to SELECTION_MAX_FRAMES).",
             allowed="ONE, BEST_ISOMER, ALL_ISOMERS, ISOMERS_CONFORMERS or ALL (empty = ISOMERS_CONFORMERS)"),
    FieldSpec("SELECTION_TOP_K", _bounded_count(1, 200, "SELECTION_TOP_K"), default="",
             help="How many isomers go on under ISOMERS_CONFORMERS, isomer-stratified (the best frame of each isomer before any second conformer). Measured for the MANTA2 + Molassembler pair: the crystal isomer is among the first 10 stratified frames in 85.7 % of systems (plain order: 79.1 %).",
             allowed="1-200 (empty = 10)"),
    FieldSpec("SELECTION_CONFORMERS_PER_ISOMER", _bounded_count(1, 50, "SELECTION_CONFORMERS_PER_ISOMER"), default="",
             help="Conformers kept per isomer under ISOMERS_CONFORMERS and BEST_ISOMER.",
             allowed="1-50 (empty = 1)"),
    FieldSpec("SELECTION_KEEP_HARD", _as_yes_no, default="",
             help="yes keeps frames with a hard WEDDELL finding. no (default) drops them -- but never all: when every frame has one, all are kept, and the report says so. Every dropped frame is listed in SELECT/selection_report.json.",
             allowed="yes or no (empty = no)"),
    FieldSpec("SELECTION_MAX_FRAMES", _bounded_count(1, 100000, "SELECTION_MAX_FRAMES"), default="",
             help="Upper bound on the frames the selection hands on (SELECTION_SCOPE=ALL and ALL_ISOMERS).",
             allowed="positive integer (empty = 200)"),
    FieldSpec("SELECTION_ENERGY", _as_selection_energy, default="",
             help="SELECTION=WEDDELL only: the first SELECTION_ENERGY_K clean frames of WEDDELL's order (no hard finding, judged) go in energy order, WEDDELL's order breaking ties; a clean frame that gets no energy keeps its place; the other clean frames follow, the unjudged and hard ones stay behind every clean one. When no frame gets an energy, WEDDELL's order stands whole. On raw builder frames neither energy picks the crystal isomer more often than WEDDELL's order (gfn2 is then the cheap choice, a fifth of g-xTB's cost); on relaxed ensembles gxtb picks the lowest-DFT frame far more often than WEDDELL's order or GFN2. A frame g-xTB cannot answer is computed with GFN2, that multiplicity is then ordered by GFN2 throughout, and the report says so per frame. GFN2 and GFN-FF single points run in the screen's solvent (ALPB), g-xTB and opt in the gas phase. Energies use the funnel's charge and every multiplicity its screen ranks the frames at (never chosen here, never compared across), each keyed by its multiplicity, so the screen reuses them where it keys by multiplicity too. Written to SELECT/selection_report.json (selection_energy). none or empty: WEDDELL's order, unchanged.",
             allowed="none, gfnff, gfn2 or gxtb (empty = none)"),
    FieldSpec("SELECTION_ENERGY_MODE", _as_selection_energy_mode, default="",
             help="SELECTION_ENERGY only. sp: a single point on the frame as built. opt: the energy after an optimisation with the metal and its donors held (the MANTA_OPT held-shell runner, gas phase); the frame handed on stays the built one.",
             allowed="sp or opt (empty = sp)"),
    FieldSpec("SELECTION_ENERGY_K", _bounded_count(1, 200, "SELECTION_ENERGY_K"), default="",
             help="SELECTION_ENERGY only: how many clean frames, in WEDDELL's order, get an energy and may move by it.",
             allowed="1-200 (empty = 10)"),
    FieldSpec("SELECTION_ENERGY_TIE", _as_non_negative_float, default="",
             help="SELECTION_ENERGY only: energies this close (kcal/mol, counted from the lowest in bins of this width) count as tied and WEDDELL's order decides between them. 0 or empty: only exact ties.",
             allowed="non-negative number in kcal/mol (empty = 0)"),
    FieldSpec("SELECTION_ENERGY_TIMEOUT", _bounded_count(10, 86400, "SELECTION_ENERGY_TIMEOUT"), default="",
             help="SELECTION_ENERGY_MODE=opt only: seconds one held-shell optimisation may run; a frame that takes longer gets no energy and keeps WEDDELL's place.",
             allowed="10-86400 (empty = 600)"),
    FieldSpec("MANTA_SCREEN_ORDER", _as_screen_order, default="",
               help="ENERGY: the screen orders the (frame, multiplicity) pairs by single-point energy. WEDDELL: WEDDELL's isomer order stays; the energy orders only the conformers inside one isomer and one multiplicity (several multiplicities take turns), and a pair the screen could not score is dropped. Empty: WEDDELL under SELECTION=WEDDELL, ENERGY otherwise -- the selection decides, because GFN2 does not pick the crystal isomer (lowest GFN2 58.8 % vs WEDDELL top-1 60.4 %). An explicit value always wins.",
               allowed="ENERGY or WEDDELL (empty = WEDDELL under SELECTION=WEDDELL, else ENERGY)"),
    FieldSpec("MANTA_SPIN_CARRY", _bounded_count(1, 6, "MANTA_SPIN_CARRY"), default="",
             help="Advisory, OCCUPIER does not read it. How many spin states of the winning structure the report lists: the lowest ones under GFN2 within MANTA_SPIN_WINDOW among the multiplicities the funnel tried (MANTA_MULTIPLICITIES). Written to GUPPY/spin_carry.json only; nothing is handed on and OCCUPIER keeps its own spin sequences and selection rules (GUPPY = geometry, OCCUPIER = spin). Plain GFN2 orders spin states badly, so read the list as a hint, not a decision. With MANTA_MULTIPLICITIES=auto only one state is tried, so only one can be listed.",
             allowed="1-6 (empty = no spin_carry.json); advisory, OCCUPIER does not read it"),
    FieldSpec("MANTA_SPIN_WINDOW", _as_non_negative_float, default="",
             help="Advisory, OCCUPIER does not read it. kcal/mol above the lowest spin state within which MANTA_SPIN_CARRY lists a state in GUPPY/spin_carry.json. Separate from MANTA_ENERGY_WINDOW, which drops frames.",
             allowed="non-negative number (empty = 25)"),
    FieldSpec("MANTA_BRANCHES", _bounded_count(1, 50, "MANTA_BRANCHES"), default="",
             help="How many of the best survivors become branches. Above 1, each gets a ready-to-run job folder BRANCH_NN_isoX_cY[_HARD]/ (the same CONTROL, charge unchanged, its geometry as input.txt); the job folder itself continues with branch 01, as with one branch.",
             allowed="1-50 (empty = 1)"),
    FieldSpec("number_explicit_solv_molecules", _as_int, default=0,
             help="Number of explicit solvent molecules the xTB solvator (XTB_SOLVATOR=yes) adds."),
    FieldSpec("method", _as_method, required=True,
             help="The redox workflow method: classic (plain SPE/OPT/FREQ chain), manually (chain defined by your oxidation_steps/reduction_steps), or OCCUPIER (automatic occupancy search across redox states)."),
    FieldSpec("frequency_calculation", _as_yes_no, default="no",
             help="Run a frequency calculation after every optimisation (thermochemistry, Gibbs energies, and the check for imaginary modes)."),
    FieldSpec("frequency_calculation_OCCUPIER", _as_yes_no, default="no",
             help="Legacy spelling of the OCCUPIER comparison energy: yes maps to OCCUPIER_compare=G, no to FSPE. Prefer the new key."),
    FieldSpec("OCCUPIER_compare", _as_occupier_compare, default="FSPE",
             help="Which energy OCCUPIER ranks its candidate configurations by: FSPE (electronic energy) or G (Gibbs free energy, which asks for a frequency run per candidate and is added automatically). Configurations within a few kJ/mol can order differently between the two."),
    FieldSpec("xTB_method", _as_xtb_method, default="XTB2",
             help="The xTB Hamiltonian used for pre-optimisation and other xTB work: XTB0, XTB1, XTB2 (GFN2, the usual), or XTBFF."),
    # The global-optimiser trio. XTB_OPT (written XTB_preOPT in the CONTROL
    # file) and the two program switches used to pass through untouched, so a
    # value of True or 1 read as "off" at every call site that compares to the
    # string "yes"; _as_yes_no normalises those instead of rejecting them.
    FieldSpec("global_optimizer", _as_global_optimizer, default="",
             help="Global conformer search on the input structure: GOAT or CREST. Replaces the older yes/no pair XTB_GOAT / CREST; none (or empty) means no global search.",
             allowed="one of: GOAT, CREST, none (empty / no / off / 0 = no global search)"),
    FieldSpec("XTB_OPT", _as_yes_no, default="no",
             help="Run an xTB geometry optimisation before DFT. Written XTB_preOPT in the CONTROL file; the older spelling is still accepted."),
    FieldSpec("XTB_GOAT", _as_yes_no, default="no",
             help="Legacy yes/no switch; the modern spelling is global_optimizer=GOAT."),
    FieldSpec("CREST", _as_yes_no, default="no",
             help="Legacy yes/no switch; the modern spelling is global_optimizer=CREST."),
    FieldSpec("implicit_solvation_model", _as_implicit_solvation_model, default="",
             help="Implicit solvation model for the DFT jobs: CPCM (also spelled C-PCM) or SMD."),
    FieldSpec("solvent", _as_solvent, default="",
             help="Solvent name, e.g. acetonitrile, dmf, dcm, thf, dmso, acetone. Empty falls back to gas phase."),
    FieldSpec("functional", _as_functional, default="PBE0",
             help="Exchange-correlation functional, e.g. PBE0, B3LYP, TPSSh, wB97X-D3."),
    FieldSpec("ri_jkx", _as_ri_jkx, default="RIJCOSX",
             help="RI approximation for the Coulomb/exchange terms: RIJCOSX (default, fast) or NORI."),
    FieldSpec("aux_jk", _as_aux_jk, default="def2/J",
             help="Auxiliary basis set for the RI/RIJCOSX treatment (non-relativistic part)."),
    FieldSpec("aux_jk_rel", _as_aux_jk_rel, default="SARC/J",
             help="Auxiliary basis set for the relativistic treatment (used with ZORA/X2C/DKH)."),
    FieldSpec("main_basisset", _as_basis_set_required, default="def2-SVP",
             help="Main basis set for every atom the metal basis does not cover, e.g. def2-SVP, def2-TZVP."),
    FieldSpec("main_basisset_rel", _as_basis_set_optional, default="",
             help="Main basis set used instead when a relativistic method is active, e.g. ZORA-def2-SVP. Empty follows main_basisset."),
    FieldSpec("metal_basisset", _as_basis_set_optional, default="",
             help="Basis set for metal atoms, overriding main_basisset for them, e.g. def2-TZVP."),
    FieldSpec("metal_basisset_rel", _as_basis_set_optional, default="",
             help="Metal basis set used instead when a relativistic method is active, e.g. SARC-ZORA-TZVP."),
    FieldSpec("initial_guess", _as_initial_guess, default="PModel",
             help="SCF initial guess, e.g. PModel (default), Hcore, or a reader."),
    FieldSpec("relativity", _as_relativity, default="none",
             help="Scalar-relativistic Hamiltonian for a 4d/5d/4f/5f metal: ZORA, IORA, DKH (= DKH2), DKH1, X2C, DLU-X2C, or none. Switches the basis to the _rel variants; under DKH and X2C a *_rel basis left at the template follows the Hamiltonian (relativity_basis). With none a 4d/5d/4f metal gets the def2 bases with the def2-ECP and def2/J instead. X2C is ORCA's recommended Hamiltonian; IORA uses the ZORA bases (ORCA has no IORA-contracted sets)."),
    FieldSpec("relativity_basis", _as_relativity_basis, default="auto",
             help="auto: under DKH/DKH1/DKH2 and X2C/DLU-X2C, a main_basisset_rel, metal_basisset_rel or aux_jk_rel left at the template value (ZORA-def2-SVP, SARC-ZORA-TZVP, SARC/J) follows the Hamiltonian (DKH-def2-SVP, SARC-DKH-TZVP, SARC/J; x2c-SVPall, x2c-TZVPall, x2c/J). as_given: write the *_rel keys exactly as they are. ZORA and IORA are not affected.",
             allowed="auto (default) or as_given"),
    FieldSpec("relativity_one_center", _as_relativity_one_center, default="",
             help="One-centre approximation of the relativistic Hamiltonian: on writes Rel1C, off writes RelFull, empty leaves ORCA's choice (one-centre for ZORA/IORA/DKH gradients and Hessians, the full treatment for single points). on is refused with X2C/DLU-X2C (ORCA 6.1.1 stops).",
             allowed="on, off, or empty"),
    FieldSpec("soc_operator", _as_soc_operator, default="",
             help="Spin-orbit operator of the ESD ISC and phosphorescence jobs: RI-SOMF(1X), SOMF(1X), RI-SOMF, SOMF, RI-SOMF(4X), SOMF(4X), RI-SOMF(4XS), SOMF(4XS), VEFF-SOC, VEFF(-2X)-SOC or ZEFF-SOC. Empty: ORCA's default, RI-SOMF(1X). Spin-orbit jobs need an all-electron basis on every atom: with an ECP atom the run is refused.",
             allowed="an ORCA spin-orbit operator keyword, or empty"),
    FieldSpec("geom_opt", _as_geom_opt, default="OPT",
             help="ORCA geometry-optimisation keyword, e.g. OPT, OPTTS, LOPT; extra ORCA flags may follow."),
    FieldSpec("geom_opt_OCCUPIER", _as_geom_opt, default="OPT",
             help="Geometry-optimisation keyword inside the OCCUPIER stages, same form as geom_opt."),
    FieldSpec("freq_type", _as_freq_type, default="FREQ",
             help="ORCA frequency keyword the frequency jobs get: FREQ (analytic) or numFREQ (numerical)."),
    FieldSpec("orca_parallel_strategy", _as_parallel_strategy, default="auto",
             help="How ORCA is started on the node: auto (MPI, ORCA's own choice), threads (OpenMP only), or serial (one core)."),
    FieldSpec("IMAG_scope", _as_imag_scope, default="all",
             help="Which structures IMAG takes off a saddle: all (initial structure and every redox step) or initial (the initial structure only). Excited states of the ESD module are always treated when IMAG=yes."),
    FieldSpec("IMAG_sp_energy_window", _as_imag_sp_energy_window, default=1e-5,
             help="How far (Hartree) a displaced single point must lie below a single point at the saddle to be taken: a noise floor. Which imaginary modes are worth removing at all is allow_imaginary_freq's question. The old template value 1e-3 is read as 1e-5."),
    FieldSpec("IMAG_option", _as_imag_option, default=2,
             help="How OCCUPIER schedules its IMAG jobs: 1 (loose) or 2 (default, the OCCUPIER stage waits for the IMAG refinement it relies on).",
             allowed="1 or 2 (1 = displacement only, 2 = full round schedule; default 2)"),
    FieldSpec("IMAG_max_rounds", _as_positive_int, default=2,
             help="Most IMAG rounds per structure. One round: single points on both sides of the imaginary mode, then one re-optimisation with frequencies from the lower side -- a frequency calculation each. A structure still at a saddle afterwards is reported, and an ESD rate that would need it is not computed."),
    FieldSpec("allow_imaginary_freq", _as_imag_noise_floor, default=_IMAG_NOISE_FLOOR,
             help="Imaginary frequencies smaller in magnitude than this (cm-1, written negative, e.g. -50) are numerical noise: IMAG leaves them and ESD rates are computed. Larger ones make a saddle: IMAG takes the structure off it, and an ESD rate that needs it is not computed. The old template value 0 is read as -50; to treat every imaginary mode, write e.g. -0.1."),
    FieldSpec("calc_potential_method", _as_calc_potential_method, default=2,
             help="How the redox potentials are derived from the Gibbs energies: 1 (averages over multi-electron steps), 2 (step-wise, 1e steps; the default), or 3 (mean of 1 and 2). Several may be listed, separated by spaces or commas.",
             allowed="1, 2 or 3, several separated by spaces/commas"),
    FieldSpec("calc_initial", _as_yes_no, default="yes",
             help="Whether the workflow also runs the neutral state (the charge as given) before the redox steps. Set no only when that calculation exists already -- the potentials need its Gibbs energy. Stability-constant runs force this back on.",
             allowed="yes or no"),
    # _as_list, not _as_str: the parser already turns "1,2" into
    # ["1", "2"], and the OCCUPIER job-builders iterate that list to
    # create red_step_1, red_step_2. Coercing it to a string handed
    # them the literal "['1', '2']" and the steps were silently lost.
    FieldSpec("oxidation_steps", _as_list, default="",
             help="Redox steps to compute, as charge deltas from the neutral state: e.g. 1,2 oxidises by +1 then +2 electrons; a leading minus sign reduces. Empty means every step the workflow derives from method and the multiplicity keys.",
             allowed="comma- or semicolon-separated integers, e.g. 1,2 or -1 (empty = all steps)"),
    FieldSpec("reduction_steps", _as_list, default="",
             help="Reduction steps to compute, same format as oxidation_steps: e.g. -1,-2 removes one and then two electrons. Empty means every reduction step the workflow derives.",
             allowed="comma- or semicolon-separated integers, e.g. -1,-2 (empty = all steps)"),
    FieldSpec("E_ref", _as_str, default="",
             help="Reference-electrode potential in volts, subtracted from the computed redox potentials (e.g. a measured value against the electrode used). Empty leaves the potentials against vacuum.",
             allowed="number in volts, or empty (vacuum reference)"),
    FieldSpec("deltaSCF_SOSCFHESSUP", _as_soscfhessup, default="LSR1",
             help="Hessian update for the SOSCF optimiser in deltaSCF excited-state jobs: LSR1 (default), LBFGS, LPOWELL, or LBOFILL."),
    FieldSpec("OCCUPIER_method", _as_occupier_method, default="auto",
             help="Older name of OCCUPIER_candidates, still read: auto, or manually (OCCUPIER_candidates=custom: the CONTROL ladder for every step). OCCUPIER_candidates wins where both are set."),
    FieldSpec("OCCUPIER_candidates", _as_occupier_candidates, default="auto",
             help=OCCUPIER_CANDIDATES_HELP,
             allowed="one of: auto, custom, dcount, dcount_all (empty or a choice list of several modes = auto, or what OCCUPIER_method says; a bracket with one mode = that mode; manually = custom)"),
    FieldSpec("metal_oxidation_state", _as_metal_oxidation_state, default="",
             help=METAL_OXIDATION_STATE_HELP,
             allowed="oxidation state of the metal in the starting structure, e.g. +3, 3 or III (empty = read from the SMILES)"),
    FieldSpec("OCCUPIER_initial_bs", _as_occupier_initial_bs, default="auto",
             help=OCCUPIER_INITIAL_BS_HELP,
             allowed="one of: auto, yes, no (empty = auto; anything else warns and runs as auto)"),
    FieldSpec("multiplicity_0", _as_int, default=None, allow_none=True,
             help="MANUALLY mode: multiplicity of the state at charge (the CONTROL's own charge). Empty lets the starting multiplicity stand (multiplicity_global_opt, else the parity of the electron count). With method=OCCUPIER the initial OCCUPIER run picks multiplicity and broken symmetry of this state itself from its sequence and reads multiplicity_0 only for the reorganisation-energy single point (as a fallback when OCCUPIER has no result) or when OCCUPIER.txt is missing; method=classic computes its DFT states with the lowest parity spin (1 or 2) and reads it only for the ESD S0 IP/EA job. With any method, the structure build from a SMILES reads it when multiplicity_global_opt is empty (the constructor funnel does; QUICK, NORMAL and legacy MANTA do not, but the check treats every SMILES build alike on purpose: it does not follow the converter routing, and a value of the wrong parity is wrong for the state whoever reads it). With co2_coordination=on and a method other than OCCUPIER the CO2 module always reads the key of co2_species_delta. A set value must fit the electron count (odd multiplicity for an even count): otherwise validation names the allowed neighbours M-1 / M+1 and never changes the value. The ox/red families below follow the same naming (multiplicity_ox1 .. ox3, multiplicity_red1 .. red3).",
             allowed="integer 1, 2, 3, ... (1 = singlet, 2 = doublet, ...)"),
    FieldSpec("BrokenSym_0", _as_str, default="",
             help="MANUALLY mode: broken-symmetry orbital pairing for the neutral state, e.g. 1,1 means occupy alpha orbital 1 and beta orbital 1 in exchange. Empty = plain multiplicity calculation without BS.",
             allowed="comma-separated orbital indices like 1,1 or 2,1 (empty = no BS)"),
    FieldSpec("multiplicity_ox1", _as_int, default=None, allow_none=True,
             help="Multiplicity of the +1 redox state (charge + 1); further oxidation steps follow as multiplicity_ox2, multiplicity_ox3. " + _REDOX_MULTIPLICITY_HELP,
             allowed="integer of the parity the state's electron count allows (method=manually refuses it empty for a switched-on step)"),
    FieldSpec("BrokenSym_ox1", _as_str, default="",
             help="MANUALLY mode: broken-symmetry pairing of the +1 state, same format as BrokenSym_0; further steps ox2, ox3.",
             allowed="comma-separated orbital indices (empty = no BS)"),
    FieldSpec("multiplicity_ox2", _as_int, default=None, allow_none=True,
             help="Multiplicity of the +2 redox state (charge + 2). " + _REDOX_MULTIPLICITY_HELP,
             allowed="integer of the parity the state's electron count allows (method=manually refuses it empty for a switched-on step)"),
    FieldSpec("BrokenSym_ox2", _as_str, default="",
             help="MANUALLY mode: broken-symmetry pairing of the +2 state.",
             allowed="comma-separated orbital indices (empty = no BS)"),
    FieldSpec("multiplicity_ox3", _as_int, default=None, allow_none=True,
             help="Multiplicity of the +3 redox state (charge + 3). " + _REDOX_MULTIPLICITY_HELP,
             allowed="integer of the parity the state's electron count allows (method=manually refuses it empty for a switched-on step)"),
    FieldSpec("BrokenSym_ox3", _as_str, default="",
             help="MANUALLY mode: broken-symmetry pairing of the +3 state.",
             allowed="comma-separated orbital indices (empty = no BS)"),
    FieldSpec("multiplicity_red1", _as_int, default=None, allow_none=True,
             help="Multiplicity of the -1 redox state (charge - 1); further reduction steps as multiplicity_red2, multiplicity_red3. " + _REDOX_MULTIPLICITY_HELP,
             allowed="integer of the parity the state's electron count allows (method=manually refuses it empty for a switched-on step)"),
    FieldSpec("BrokenSym_red1", _as_str, default="",
             help="MANUALLY mode: broken-symmetry pairing of the -1 state, same format as BrokenSym_0; further steps red2, red3.",
             allowed="comma-separated orbital indices (empty = no BS)"),
    FieldSpec("multiplicity_red2", _as_int, default=None, allow_none=True,
             help="Multiplicity of the -2 redox state (charge - 2). " + _REDOX_MULTIPLICITY_HELP,
             allowed="integer of the parity the state's electron count allows (method=manually refuses it empty for a switched-on step)"),
    FieldSpec("BrokenSym_red2", _as_str, default="",
             help="MANUALLY mode: broken-symmetry pairing of the -2 state.",
             allowed="comma-separated orbital indices (empty = no BS)"),
    FieldSpec("multiplicity_red3", _as_int, default=None, allow_none=True,
             help="Multiplicity of the -3 redox state (charge - 3). " + _REDOX_MULTIPLICITY_HELP,
             allowed="integer of the parity the state's electron count allows (method=manually refuses it empty for a switched-on step)"),
    FieldSpec("BrokenSym_red3", _as_str, default="",
             help="MANUALLY mode: broken-symmetry pairing of the -3 state.",
             allowed="comma-separated orbital indices (empty = no BS)"),
    FieldSpec("fob_equal_weights", _as_yes_no, default="no",
             help="OCCUPIER FoB extraction: weight the frontier-orbital contributions equally across all configurations instead of by multiplicity-derived weights.",
             allowed="yes or no"),
    FieldSpec("occupier_selection", _as_str, default="tolerance",
             help="How OCCUPIER decides whether two configurations count as different: rounding (occupations are rounded to occupier_precision digits), tolerance (occupations within occupier_epsilon are equal), or truncation (occupations are cut to occupier_precision digits). A pipe-separated suffix overrides occupier_precision, e.g. tolerance|4.",
             allowed="rounding | tolerance | truncation, optional |precision suffix"),
    FieldSpec("occupier_precision", _as_int, default=3,
             help="Number of digits used by the rounding/truncation selection methods; clamped to 0-10. Also the fallback for occupier_epsilon when that is not positive.",
             allowed="integer 0-10"),
    FieldSpec("occupier_epsilon", _as_float_or_empty, default=5e-4,
             help="Tolerance band of the tolerance selection method: two occupations closer than this count as equal. Non-positive values fall back to 10^-occupier_precision.",
             allowed="positive number, or empty (uses occupier_precision)"),
    FieldSpec("clean_override_window_h", _as_float_or_empty, default=0.002,
             help="OCCUPIER clean pass: a user-specified configuration is preferred over the winner when the energy gap is within this window (in Hartree).",
             allowed="number in Hartree"),
    FieldSpec("clean_quality_improvement", _as_float_or_empty, default=0.05,
             help="OCCUPIER clean pass: how much lower the candidate's occupation deviation must be (fraction) for the candidate to replace the winner.",
             allowed="fraction 0-1"),
    FieldSpec("clean_quality_good", _as_float_or_empty, default=0.05,
             help="OCCUPIER clean pass: a configuration whose occupation deviation is below this fraction counts as good and is kept as-is.",
             allowed="fraction 0-1"),
    FieldSpec("maxiter_occupier", _as_int, default=125,
             help="SCF iteration limit inside the OCCUPIER stage jobs (%scf maxiter). An empty value previously wrote a broken ORCA input; it now falls back to the default.",
             allowed="positive integer"),
    FieldSpec("pass_wavefunction", _as_yes_no, default="no",
             help="OCCUPIER: hand the converged wavefunction of each stage on to the next (moinp/moinp-like restart) instead of starting every job from scratch.",
             allowed="yes or no"),
    # Check only (advisory): the list stays the list the parser read and an
    # unset key stays unset, as before these two keys had a spec.  The
    # structure is refused in _validate_sequence_list, not here.
    FieldSpec("even_seq", _as_sequence_profile, default="", advisory=True,
             help="OCCUPIER sequence profile for even-electron systems: a JSON list of mappings, each {\"index\": n, \"m\": multiplicity, \"BS\": \"a,b\" or \"\", \"from\": index} -- the configuration ladder OCCUPIER walks for even electron counts. Shipped template shows the standard 7-step ladder.",
             allowed="JSON list of mappings {index, m, BS, from}"),
    FieldSpec("odd_seq", _as_sequence_profile, default="", advisory=True,
             help="OCCUPIER sequence profile for odd-electron systems: same format as even_seq.",
             allowed="JSON list of mappings {index, m, BS, from}"),
    FieldSpec("OWN_progressive_from", _as_yes_no, default="no",
             help="OCCUPIER auto mode: build the candidate tree progressively from the previous winner (yes) instead of the full enumeration per redox step (no)."),
    FieldSpec("OWN_TREE_PURE_WINDOW", _as_int, default=None, allow_none=True,
             help="OCCUPIER auto mode: width of the pure-spin-state window around the previous winner's m value when generating candidates."),
    FieldSpec("approximate_spin_projection_APMethod", _as_ap_method, default=2,
             help="Spin-projection method for the broken-symmetry (BS) energies (ORCA APMethod): 1 (Noodleman), 2 (Ruiz), 3 (Yamaguchi), or none (no projection)."),
    FieldSpec("co2_coordination", _as_on_off, default="off",
             help="Turn on the CO2 coordination workflow: candidates for how CO2 coordinates to the substrate are built and ranked across the redox states."),
    FieldSpec("co2_species_delta", _as_int, default=0,
             help="Which redox state the CO2 workflow works from, as a delta to the input charge: 0 (initial), +1 (ox_step_1), -2 (red_step_2), ..."),
    # CO2 placement (chain_setup.py CO2_PLACE defaults; consumed by
    # CO2_Coordinator6.place_co2_general).  The plain key is read from the
    # stage CONTROL; the co2_ prefix in the main CONTROL takes precedence.
    FieldSpec("place_axis", _as_str, default="z",
             help="Axis the CO2 is attached along, from the metal centre: z, x, y, -z, -x or -y. A positive axis optimises the approach direction over the full sphere around that axis (default). A NEGATIVE axis (e.g. -z) means: approach from the sterically hindered hemisphere -- both half-shells are optimised and the unfavourable side is used, which is what you want when the free side is blocked and the reaction should reach the shielded face.",
             allowed="one of: z, x, y, -z, -x, -y (empty = z)"),
    FieldSpec("mode", _as_str, default="side-on",
             help="CO2 coordination geometry relative to the metal-substrate bond: side-on or end-on.",
             allowed="one of: side-on, end-on (empty = side-on)"),
    FieldSpec("perp_axis", _as_str, default="y",
             help="Second axis of the placement frame: the perpendicular axis the CO2's plane is built against. Same value set as place_axis.",
             allowed="one of: z, x, y, -z, -x, -y (empty = y)"),
    FieldSpec("place_optimize", _as_on_off, default="true",
             help="Optimise the CO2 approach direction (orientation scan over place_samples directions) instead of placing at a fixed geometry."),
    FieldSpec("place_samples", _as_positive_int, default=800,
             help="How many candidate directions the orientation scan tests before ranking. Fewer is faster and coarser."),
    FieldSpec("place_clearance_scale", _as_float, default=1.0,
             help="Scale factor on the clearance check that keeps CO2 from overlapping existing atoms during placement; >1 is stricter, <1 laxer."),
    FieldSpec("no_place_co2", _as_on_off, default="false",
             help="Skip the automatic CO2 placement entirely (the structure must then already contain a coordinated CO2)."),
    FieldSpec("ESD_modus", _as_esd_modus, default="tddft",
             help="Method of the excited-state dynamics module (ESD_modul=yes): TDDFT, deltaSCF, or hybrid1.",
             allowed="one of: TDDFT, deltaSCF, hybrid1"),
    FieldSpec("ESD_T1_opt", _as_esd_t1_opt, default="uks",
             help="How the T1 state is optimised in the ESD module: uks (broken-symmetry DFT) or tddft.",
             allowed="one of: uks, tddft"),
    # TD-DFT: every %tddft block DELFIN writes reads these through
    # delfin.common.tddft_settings.  ESD_nroots, ESD_maxdim, ESD_SOC and
    # TDDFT_TDDFT_maxiter are aliases of the names below (delfin.config).
    FieldSpec("TDDFT_nroots", _as_positive_int, default=15,
             help="How many excited states ORCA computes in every TD-DFT job (NRoots). It must reach the highest root a job asks for: S3 needs at least 3."),
    FieldSpec("TDDFT_maxdim", coerce_tddft_maxdim, default="auto",
             help="Davidson expansion space in units of nroots: ORCA holds MaxDim x NRoots vectors. auto writes ORCA's own default of 10, the upper end of the 5-10 the ORCA manual recommends. Below 5 ORCA has to rebuild the space more often; above 10 costs memory without saving iterations in the cases measured."),
    FieldSpec("TDDFT_maxiter", coerce_tddft_maxiter, default=500,
             help="Most Davidson iterations per TD-DFT job (MaxIter). auto leaves ORCA's own limit (100 in ORCA 6). A normal run converges in 5-10."),
    FieldSpec("TDDFT_TDA", _as_tddft_flag("TDDFT_TDA"), default="true",
             help="true: Tamm-Dancoff approximation (ORCA's default, stable on triplet-unstable references). false: full TD-DFT (RPA). Applies to every TD-DFT job, the rate jobs included, so states and rates are computed at one level."),
    FieldSpec("TDDFT_followiroot", _as_tddft_flag("TDDFT_followiroot"), default="true",
             help="In excited-state optimisations, follow the state by overlap when roots change order, instead of taking whatever root has the number IRoot."),
    FieldSpec("TDDFT_SOC", _as_tddft_flag("TDDFT_SOC"), default="false",
             help="Spin-orbit coupling (DoSOC) in the state and check jobs. The ISC and phosphorescence jobs switch it on themselves; they cannot work without it."),
    FieldSpec("TDDFT_additions", coerce_tddft_additions, default="",
             help="Any other ORCA %tddft keywords, written verbatim into every TD-DFT job, separated by ';'. Example: DoNTO true; NTOThresh 1e-4; ETol 1e-7. Keywords with a key of their own (nroots, maxdim, maxiter, tda, followiroot, dosoc) or set per job (iroot, irootmult, triplets, sroot, troot, trootssl, nacme, etf) are refused."),
    FieldSpec("properties_of_interest", _as_properties_of_interest, default="",
             help="Which redox properties the potential module reports: IP, EA, or both (comma-separated). Empty: none beyond the potentials themselves."),
    FieldSpec("reorganisation_energy", _as_reorganisation_energy, default="",
             help="Which reorganisation energies the potential module reports: lambda_p, lambda_m, or both (aliases lamda_p/lamda_m accepted)."),
    FieldSpec("ICs", _as_ics, default="",
             help="Internal-conversion rates to compute, as transitions: e.g. S1>S0, S2>S1, T2>T1. ORCA's ESD(IC) ends in the reference state, so singlets go Sn>S0 and triplets Tn>T1; a transition ORCA cannot compute is skipped with its reason, not an error."),
    FieldSpec("ISCs", _as_iscs, default="",
             help="Intersystem-crossing rates to compute, as spin-changing transitions: e.g. S1>T1, T1>S1."),
    FieldSpec("emission_rates", _as_emission_rates, default="",
             help="Which emission rates to compute: f (fluorescence), p (phosphorescence), or f,p.",
             allowed="one or both of: f (fluorescence), p (phosphorescence), space or comma separated"),
    FieldSpec("states", _as_states, default="",
             help="Electronic states the ESD module computes, e.g. S1,T1,S2,T2 (S1-S6, T1-T6). A listed S0 is dropped: S0 is always computed."),
    # xTB Hyperpolarizability
    FieldSpec("hyperpol_xTB", _as_yes_no, default="no",
             help="Enable the xTB hyperpolarizability workflow (first hyperpolarizability beta with the sTD2/sTDA xTB response engine)."),
    FieldSpec("hyperpol_xTB_xyz", _as_str, default="start.txt",
             help="Input geometry for the hyperpolarizability workflow. Default start.txt, DELFIN's working geometry."),
    FieldSpec("hyperpol_xTB_preopt", _as_preopt_mode, default="none",
             help="Pre-optimisation before the response calculation: none (default), xtb, crest, or goat."),
    FieldSpec("hyperpol_xTB_engine", _as_response_engine, default="std2",
             help="xTB response engine: std2 (sTD2, default) or stda (sTDA).",
             allowed="one of: std2, stda (default std2)"),
    FieldSpec("hyperpol_xTB_bfw", _as_yes_no, default="no",
             help="Bandwidth-filtered weights (-BFW) for the xTB response calculation."),
    FieldSpec("hyperpol_xTB_wavelengths", _as_comma_text, default="1064",
             help="Wavelengths in nm for the frequency-dependent hyperpolarizability, comma-separated (1064,532); none or static for the static tensor only."),
    FieldSpec("hyperpol_xTB_energy_window", _as_non_negative_float, default=15.0,
             help="Energy window (eV) for the excited states the response engine includes."),
    # xTB TADF Screening
    FieldSpec("tadf_xTB", _as_yes_no, default="no",
             help="Enable the xTB TADF screening workflow: singlet/triplet excited states with xTB response methods, ranked for thermally activated delayed fluorescence."),
    FieldSpec("tadf_xTB_xyz", _as_str, default="start.txt",
             help="Input geometry for the TADF screening. Default start.txt, DELFIN's working geometry."),
    FieldSpec("tadf_xTB_preopt", _as_preopt_mode, default="none",
             help="Pre-optimisation before the TADF screening: none (default), xtb, crest, or goat."),
    FieldSpec("tadf_xTB_excited_method", _as_response_engine, default="stda",
             help="Excited-state method of the TADF screening: stda (default) or std2."),
    FieldSpec("tadf_xTB_bfw", _as_yes_no, default="no",
             help="Bandwidth-filtered weights (-BFW) for the xTB response calculation."),
    FieldSpec("tadf_xTB_energy_window", _as_non_negative_float, default=10.0,
             help="Energy window (eV) for the excited states the TADF screening includes."),
    FieldSpec("tadf_xTB_run_t1_opt", _as_yes_no, default="yes",
             help="Optimise the T1 state before the screening (yes, default) or screen on the input geometry (no)."),
    # Stability Constant
    FieldSpec("stability_constant", _as_yes_no, default="no",
             help="Enable the thermodynamics workflow: a Born-Haber cycle computes the stability constant log K of the complex formation."),
    FieldSpec("stability_constant_mode", _as_stability_constant_mode, default="auto",
             help="How the reaction is defined: auto (derived from the complex SMILES) or reaction (the explicit stability_reaction line)."),
    FieldSpec("stability_reaction", _as_str, default="",
             help="Explicit formation reaction for reaction mode, as SMILES with stoichiometry: a*{SMILES}+b*{SMILES}...>>>c*{SMILES}+d*{SMILES}... "
                  "The charge of a species is the sum of the formal charges in its SMILES. Its spin can be chosen per species after the SMILES: "
                  "{SMILES|m=3} sets the multiplicity by hand, {SMILES|occ=yes} lets OCCUPIER find it (also without a metal), "
                  "{SMILES|m=1|bs=1,1} adds broken symmetry. Without options a species with a metal gets OCCUPIER and one without is a singlet; "
                  "a radical without an option is reported before the run. "
                  "Example (high-spin complex + O2 >>> peroxo adduct): {[Fe+2](N)(N)(N)(N)|m=5} + {[O][O]|m=3} >>> {[Fe+2]1(N)(N)(N)(N)OO1|occ=yes}"),
    FieldSpec("n_explicit_solvent", _as_positive_int, default=6,
             help="Number of explicit solvent molecules in the thermodynamic cycle."),
    FieldSpec("logK_exp", _as_str, default="",
             help="Experimental log K, for comparison against the computed value in the report."),
    FieldSpec("thdy_smiles_converter", _as_smiles_converter, default="NORMAL",
             help="Converter that builds the structures of the thermodynamics workflow: " + SMILES_CONVERTER_CHOICES_TEXT + "."),
    FieldSpec("thdy_preopt", _as_preopt_mode, default="xtb",
             help="Pre-optimisation for the thermodynamics structures: none, xtb (default), crest, or goat."),

    # Restored 2026-11-19: these eight reached main on 2026-11-03
    # (dea0bcca0) and were lost when this table was rebuilt to add
    # the redox/OCCUPIER keys. Everything that reads the schema --
    # control_key_notes.json, the MLIP/GOAT providers, the help
    # lookup -- went looking for them. The allowed= lines are new:
    # each is read off the key's own coercion function.
    # GOAT method choice (opt-in; absent = GOAT with the xTB_method, the
    # input unchanged). Not in the shipped template, like mlp_preopt.
    FieldSpec("global_opt_method", _as_global_opt_method, default="",
              help="Method GOAT optimises with: empty = the xTB_method "
                   "(default), an xTB keyword XTB2 | XTB1 | XTB0 | XTBFF | GXTB, "
                   "or mlip:uma | mlip:mace | mlip:orb | "
                   "mlip:aimnet2 -- an orca-mlips machine-learned potential "
                   "through ORCA's ExtOpt, run inside the workflow's job (the "
                   "node needs the GPU for device=cuda). A screen: the "
                   "ensemble's MLIP energies are not final numbers. CREST "
                   "stays xTB-only. Weights: UMA gated (own HF login), MACE "
                   "non-commercial (Academic Software License).",
              allowed="empty, or xtb/none/off for GOAT with the xTB method, an xTB keyword (XTB2, XTB1, XTB0, XTBFF, GXTB), or mlip:BACKEND with BACKEND one of aimnet2, mace, orb, uma"),
    # Stereo gate after the global optimisation (opt-in; off = today's
    # behaviour, byte-identical). Report warns and records stereo_gate.json;
    # pick uses the lowest-energy stereo-matching frame instead of the
    # swapped minimum (delfin/common/stereo_gate.py).
    FieldSpec("global_opt_stereo_gate", _as_stereo_gate_mode, default="off",
              help="Stereo gate on the result of the global-optimisation stage "
                   "(GOAT, MLIP GOAT, CREST): off (default) = the global "
                   "minimum is used as-is; report = warn loudly when its E/Z "
                   "or R/S is not the one the SMILES orders, and write "
                   "stereo_gate.json; pick = use the lowest ensemble frame "
                   "that is the ordered molecule instead; when no frame is, "
                   "the start structure if its stereo is confirmed, else the "
                   "minimum with a warning. A result the gate cannot judge "
                   "(no graph mapping onto the SMILES, e.g. many metal "
                   "complexes, or the SMILES of another species) is left "
                   "as it is. GUPPY's own GOAT refinement is not gated.",
              allowed="one of: off, report, pick"),
    FieldSpec("goat_freeze_cistrans", _as_freeze_cistrans, default="no",
              help="Write ORCA's %goat block option freezecistrans so the "
                   "GOAT optimiser keeps the input cis/trans "
                   "configuration instead of exploring E/Z flips. "
                   "no (default) = the GOAT input is unchanged. Applies to "
                   "the global-optimisation stage (classic and MLIP GOAT); "
                   "GUPPY's GOAT refinement and the OPI GOAT tool take the "
                   "option through their own settings.",
              allowed="yes or no"),
    FieldSpec("global_opt_mlip_provider", _as_global_opt_mlip_provider, default="auto",
              help="auto (default): orca-external-tools when installed with the "
                   "backend (one model server for the job), else orca-mlips; "
                   "oet or orca-mlips forces one.",
              allowed="auto (default), orca-external-tools (or oet), or orca-mlips"),
    FieldSpec("global_opt_mlip_model", _as_global_opt_mlip_model, default="",
              help="Model name passed to the orca-mlips plugin as --model; "
                   "empty = the plugin's default.",
              allowed="one token of letters, digits, '_', '.', '+' and '-', at most 80 characters, e.g. uma-s-1p1 (empty = the plugin's own default)"),
    FieldSpec("global_opt_mlip_device", _as_global_opt_mlip_device, default="cuda",
              help="cuda (default) or cpu. cuda without a visible GPU stops "
                   "the GOAT step; there is no silent CPU fallback.",
              allowed="cuda (default) or cpu"),
    FieldSpec("refuse_noncommercial_weights", _as_yes_no, default="no",
              help="yes refuses an MLIP whose weights are non-commercially "
                   "licensed (global_opt_method=mlip:mace).",
              allowed="yes or no (also true/false, on/off, 1/0)"),
    FieldSpec("goat_max_workers", _as_goat_max_workers, default=None, allow_none=True,
              help="GOAT workers of an MLIP GOAT (a multiple of 4). Empty: "
                   "DELFIN's measured default -- orca-mlips capped at 8 (one "
                   "model per worker), orca-external-tools W workers on one "
                   "server with W model processes (%pal nprocs W).",
              allowed="a positive multiple of 4, since ORCA runs one worker per GOAT temperature; empty = DELFIN's measured default"),
    FieldSpec("global_opt_gpu_stage", _as_global_opt_gpu_stage, default="yes",
              help="yes (default): a cluster run with an MLIP GOAT on cuda is sent "
                   "as two jobs, GOAT alone on a GPU and the rest of the workflow "
                   "on CPU partitions after it (--dependency=afterok); the GPU is "
                   "held only while GOAT runs. no: one job on a GPU node runs it all.",
              allowed="yes (default) or no (also true/false, on/off, 1/0)"),
    FieldSpec("global_opt_time_limit", _as_global_opt_time_limit, default="",
              help="Time limit of that GPU job (HH:MM:SS, D-HH:MM:SS, or 45min, 2h). "
                   "Empty: 30 min (or the workflow's limit when shorter), which the "
                   "short GPU partitions start soonest. GOAT is not restartable, so it "
                   "must hold the whole GOAT; a larger molecule needs a longer one.",
              allowed="empty (30 min), or a time SLURM understands: HH:MM:SS, D-HH:MM:SS, or a duration such as 45min or 2h"),
    FieldSpec("mlip_fast_client", _as_mlip_fast_client, default=None, allow_none=True,
              help="orca-external-tools client of an MLIP GOAT: auto (DELFIN's "
                   "measured default), yes (the same request sent with curl, no "
                   "Python start-up per call) or no (the documented oet_client).",
              allowed="auto (default), yes or no (also true/false, on/off, 1/0)"),
    # MLP pre-optimisation (wave19 m4): opt-in. The default keeps the
    # shipped behaviour -- the ORCA steps run on the geometry as built.
    FieldSpec("mlp_preopt", _as_mlp_preopt, default="none",
              help="ML potential the start geometry is relaxed with before "
                   "the ORCA steps: none (default) or ani2x, aimnet2, "
                   "mace_off, chgnet, m3gnet. A screening step only: the "
                   "geometry is a starting guess, every final energy comes "
                   "from DFT.",
              allowed="none (default), ani2x, aimnet2, mace_off, chgnet or m3gnet (also no/false/off/0 = none)"),
    # Keys the templates write and the ORCA writers read that had no spec:
    # checked, never changed (delfin/common/control_advisory_keys.py).
    *(FieldSpec(_name, _check, default=_default, help=_help, allowed=_allowed, advisory=True)
      for _name, _check, _default, _help, _allowed in _ADVISORY_KEYS),
)


def _metals_in_smiles(smiles: str) -> list[str]:
    """Transition-metal element symbols named in a SMILES string.

    delfin.utils.smiles_transition_metals: the element of every bracket
    atom, so [Pd], [Pd+2], [Pd-2], [PdH], [Gd+3], [U] all resolve, while
    out-of-bracket organic-subset text never does ("CSc1ccccc1" is
    thioanisole, not scandium; "Cn1ccnc1" holds no copernicium).  Answers
    "would the auto-relativity policy apply to this system?" -- the exact
    question delfin/utils.py (_should_use_rel) answers from a geometry file.
    """
    from delfin.utils import smiles_transition_metals

    return smiles_transition_metals(smiles)


def cross_key_consistency_notes(config: Mapping[str, Any]) -> list[str]:
    """Cross-key consistency findings, advisory only.

    Each finding fires ONLY when a key is explicitly present and its
    meaning is CONTRADICTED by the companions or the chosen mode.  A key a
    workflow merely does not read is not a finding: those keys were written
    knowingly or carry defaults, and warning about them would be noise
    (QS ruling, CT1 wave 24).

    The five findings, each traced to where its contradiction bites:

    1. ``solvent`` without ``implicit_solvation_model`` -- the solvation
       keyword builder returns "" with no word (delfin/common/solvation.py:31-32)
       and the run goes gas phase, while the reverse case (model without
       solvent) IS warned at :34-44.  The user asked for a solvent and
       silently does not get one.
    2. A relativistic ``relativity`` value on a light-element system --
       delfin/cli.py:1989-1994 overwrites it to ``none`` with an info log,
       so the CONTROL file's value is not what runs.  The auto policy
       (delfin/utils.py:203-217, classify_tm_presence :152-170) decides
       relativity from the metals; the value on a heavy-metal system is
       consistent and never warns, and a MISSING value never warns: that
       direction is the policy's job, not a contradiction.
    3. OCCUPIER-specific keys with an explicit non-OCCUPIER ``method`` --
       those keys are read by the OCCUPIER workflow only, so with
       method=classic/manually they are inert in a way the writer probably
       did not intend.
    5. ``OCCUPIER_initial_bs`` set to yes or no without
       OCCUPIER_candidates=dcount -- only the d-count candidates read it
       (delfin/occupier_dcount_source.py, initial_ligand_radicals).
    """
    notes: list[str] = []

    # 1. solvent asked for, no solvation model -> silently gas phase.
    solvent = str(config.get("solvent", "") or "").strip()
    model = str(config.get("implicit_solvation_model", "") or "").strip()
    if solvent and not model:
        notes.append(
            f"solvent={solvent} is set but implicit_solvation_model is not: "
            f"the run goes gas phase (no CPCM/SMD keyword is written, "
            f"delfin/common/solvation.py:31-32). Set implicit_solvation_model=CPCM or SMD, "
            f"or clear solvent for an intentional gas-phase run."
        )

    # 2. relativity contradicted by the system's metals.  Only a SMILES in
    # the CONTROL file is evidence: without one the structure lives in
    # input_file (or the file is the define.py TEMPLATE, which
    # config._load_template_defaults validates on every run with SMILES=
    # empty and relativity=ZORA), and "no SMILES" is not "no metals" -- the
    # run itself decides from the real geometry (cli.py, search_transition_metals).
    relativity = str(config.get("relativity", "") or "").strip().lower()
    smiles = str(config.get("SMILES", "") or "").strip()
    if relativity and relativity not in ("none", "") and smiles:
        metals = _metals_in_smiles(smiles)
        if metals:
            from delfin.utils import classify_tm_presence

            tm_class = classify_tm_presence(metals)
            use_rel = tm_class in ("4d5d", "4f5f", "mixed")
        else:
            # No transition metals at all: cli.py forces relativity=none
            # for every metal-free system, so an explicitly relativistic
            # value is contradicted here too.
            use_rel = False
            tm_class = "none"
        if not use_rel:
            description = (f"metals: {', '.join(metals)}, class {tm_class}"
                           if metals else "no transition metals in the SMILES")
            notes.append(
                f"relativity={relativity} on a light-element system "
                f"({description}): the run "
                f"deactivates it and continues with relativity=none "
                f"(delfin/cli.py:1989-1994, delfin/utils.py:203-217). "
                f"The file's value will not run as written."
            )

    # 3. OCCUPIER keys inert under an explicit non-OCCUPIER method -- but only
    # for a NON-DEFAULT value. The template ships OCCUPIER_compare=FSPE and
    # OCCUPIER_method=auto, so a default-valued OCCUPIER key under
    # method=classic is a normal file, not a contradiction (pinned by
    # tests/test_occupier_compare_names_what_it_compares.py:201-210: a valid
    # field is left alone -- that test pins OCCUPIER_compare explicitly, so
    # OCCUPIER_compare is NOT watched here; its value decision is always the
    # user's). A deliberately chosen OCCUPIER setting (a manual method, a
    # sequence) under method=classic IS a finding.
    method = str(config.get("method", "") or "").strip().lower()
    if method and method != "occupier":
        schema_defaults = {spec.name: spec.default for spec in CONTROL_FIELD_SPECS}
        # Compare the COERCED value, not the raw one: a raw spelling that the
        # key's own coercer maps to the default ("false"/"0"/" off " -> "no"
        # for _as_yes_no, control_validator.py:1041-1043) is NOT a non-default
        # setting. The production caller passes the coerced config
        # (validate_control_config wires cross_key_consistency_notes(validated)
        # after coercion), but the function also accepts a raw mapping.
        coercer_by_key = {
            "OCCUPIER_method": _as_occupier_method,
            "frequency_calculation_OCCUPIER": _as_yes_no,
            "geom_opt_OCCUPIER": _as_geom_opt,
        }
        occupier_keys = []
        for key in ("OCCUPIER_method", "frequency_calculation_OCCUPIER",
                    "geom_opt_OCCUPIER"):
            if key not in config:
                continue
            default = schema_defaults.get(key)
            try:
                value = coercer_by_key[key](config.get(key))
            except ValueError:
                # An invalid value is the validator's error to raise elsewhere
                # (the coercers run on the full config during validation); the
                # consistency note only speaks about values that would run.
                continue
            if value and value.lower() != str(default or "").strip().lower():
                occupier_keys.append(key)
        for key in ("even_seq", "odd_seq"):
            if config.get(key):
                occupier_keys.append(key)
        if occupier_keys:
            notes.append(
                f"OCCUPIER keys {', '.join(occupier_keys)} are set (non-default) but "
                f"method={method}: "
                f"they are read by the OCCUPIER workflow only and are inert here "
                f"(method is what selects the workflow, delfin/common/control_validator.py:2188)."
            )

    # 4. co2_coordination=on under an explicit non-OCCUPIER method -- the CO2
    # setup reads spin and geometry artifacts only the OCCUPIER phase writes
    # (.delfin_occ_auto_state.json from delfin/occupier_auto.py:135,
    # <species>_OCCUPIER/OCCUPIER.txt from delfin/co2/chain_setup.py:83-92,
    # job_dir/<species>.xyz copied inside run_occuper_phase only,
    # delfin/workflows/pipeline.py:327-331). A classic or manually run
    # writes neither, so the CO2 setup falls through to the CONTROL keys of
    # co2_species_delta (multiplicity_0, or multiplicity_oxN / _redN, with
    # its BrokenSym_*; delfin/co2/chain_setup.py:358-369). Only when that
    # multiplicity is empty does it abort with "Could not determine
    # multiplicity for species ..." (delfin/co2/chain_setup.py:371-375),
    # after the whole DFT chain. A set value is used as written (the parity
    # check refuses one that cannot fit, spin_parity.redox_keys_the_run_reads).
    co2 = str(config.get("co2_coordination", "") or "").strip().lower()
    if method and method != "occupier" and co2 == "on":
        notes.append(
            f"co2_coordination=on but method={method}: without the OCCUPIER phase "
            f"the CO2 setup finds no spin artifacts and takes the multiplicity and "
            f"BrokenSym of co2_species_delta from CONTROL.txt (multiplicity_0, or "
            f"multiplicity_oxN / multiplicity_redN). If that multiplicity is empty it "
            f"aborts with \"Could not determine multiplicity\" after the DFT chain "
            f"(delfin/co2/chain_setup.py:358-375, delfin/occupier_auto.py:135, "
            f"delfin/workflows/pipeline.py:327-331). Set it, or use method=OCCUPIER "
            f"to feed the CO2 setup."
        )

    # 5. OCCUPIER_initial_bs only shapes the d-count candidates.
    initial_bs = str(config.get("OCCUPIER_initial_bs", "") or "").strip().lower()
    if initial_bs in ("yes", "no") and resolve_occupier_candidates(config) not in DCOUNT_CANDIDATES:
        notes.append(
            f"OCCUPIER_initial_bs={initial_bs} is read only with OCCUPIER_candidates=dcount or dcount_all; "
            f"ignored here (OCCUPIER_candidates={resolve_occupier_candidates(config)})."
        )

    return notes


def _manta_funnel_notes(validated: Mapping[str, Any]) -> list[str]:
    """Say so when the funnel cannot actually name a winner.

    The pipeline takes exactly one geometry out of MANTA, so something has to
    put the frames in an order.  There are only two things that can: a single
    point on every frame (``MANTA_SCREEN``), or a geometry optimisation of
    every frame (``MANTA_OPT=xtb`` with ``MANTA_SCREEN_KEEP=all``).

    Switch both off and the run still produces a structure -- the builder's
    first frame -- but that structure was never compared to anything.  It is
    not a wrong answer so much as an unmeasured one, and it looks exactly like
    a measured one everywhere downstream.  That is worth a sentence in the log.

    These are advisory.  Refusing the run would be wrong: building frames
    without ranking them is a legitimate thing to ask for.  It just has to be
    asked for knowingly.

    The settings are read through ``selection_options`` rather than off the
    keys, so this warns about what the run will actually do instead of about
    what the file appears to say.
    """
    try:
        from delfin.common.manta_settings import selection_options
        funnel = selection_options(validated)
    except Exception:                              # noqa: BLE001
        return []

    screen = funnel['screen']
    optimise = funnel['optimise']
    keep = funnel['screen_keep']
    notes: list[str] = []

    screens_nothing = screen in ('none', 'clash')
    optimises_everything = optimise in ('xtb', 'xtb_held_shell') and keep is None
    # With a WEDDELL selection (SELECTION=WEDDELL, or AUTO/BEST without
    # SELECTION=NONE) the frames are ranked before the screen: WEDDELL's first
    # frame is a measured choice, not the builder's first frame.
    selection = str(validated.get('SELECTION') or '').strip().upper()
    converter = str(validated.get('smiles_converter') or '').strip().upper()
    weddell_ranks = selection == 'WEDDELL' or (
        converter in SMILES_CONVERTER_ROUTES and selection != 'NONE')

    if screens_nothing and optimise == 'none' and weddell_ranks:
        notes.append(
            "MANTA_SCREEN=none and MANTA_OPT=none: no energy is computed; "
            "WEDDELL's first frame (SELECT/selection_report.json) goes on as "
            "the structure. It is ranked by WEDDELL, not by any energy.")
    elif screens_nothing and optimise == 'none':
        notes.append(
            "MANTA ranks nothing: MANTA_SCREEN=none means no single point and "
            "MANTA_OPT=none means no optimisation, so there is no energy to "
            "order the frames by. The run will hand the pipeline the builder's "
            "first frame -- a structure, but not a winner, and nothing "
            "downstream can tell the difference. Set MANTA_SCREEN=gfn2 to rank "
            "by single point, or MANTA_OPT=xtb to let the optimisation rank.")
    elif screens_nothing and not optimises_everything:
        notes.append(
            f"MANTA_SCREEN=none with MANTA_SCREEN_KEEP={keep} keeps the first "
            f"{keep} frames in builder order. That order is least-steric-clash "
            "and largely tied, so nothing measured which frames those should "
            "be. Set MANTA_SCREEN=gfn2 so the kept frames are the lowest ones.")

    # MANTA refines only with MANTA_REFINE_TOPK > 0 (default 0: the winner
    # goes to start.txt and global_optimizer refines it downstream).
    if optimise == 'none' and funnel['refine'] != 'none' and funnel['refine_topk'] > 0:
        notes.append(
            "MANTA_OPT=none hands unoptimised builder geometries straight to "
            f"{funnel['refine'].upper()}. That is allowed, but the frames "
            "reaching it have only ever been seen by a single point.")

    return notes


def _advisory_note(spec: FieldSpec, raw: Any) -> str:
    """The warning for an advisory key whose value its reader would not take as meant; "" if it fits."""
    if raw is None or (isinstance(raw, str) and raw.strip() in ("", "?", "??", "help")):
        return ""
    try:
        spec.coerce(raw)
    except Exception as exc:  # noqa: BLE001 - every refusal is the same warning
        shown = ",".join(str(v) for v in raw) if isinstance(raw, (list, tuple)) else raw
        return f"{spec.name}={shown}: {exc}; the value is used as written"
    return ""


def _orca_value_notes(config: Mapping[str, Any]) -> list[str]:
    """The words of ``config`` ORCA 6.1 would not know (delfin/common/control_orca_names.py)."""
    try:
        from delfin.common.control_orca_names import orca_name_notes
        return orca_name_notes(config)
    except Exception:  # noqa: BLE001 - a note never breaks validation
        logger.debug("ORCA name notes unavailable", exc_info=True)
        return []


def _aux_ri_findings(config: Mapping[str, Any]) -> tuple[list[str], list[str]]:
    """(errors, notes) for an auxiliary basis ORCA 6.1.1 stops on.

    ORCA 6.1.1 takes a /JK set as the AuxJK basis of RIJK only; with any
    other RI keyword, and with none, it has no AuxJ basis and stops ("no
    AuxJ basis set", measured for def2/JK with RIJCOSX, RIJONX, RI,
    NoSplitRIJ and without an RI keyword, and for every /JK set of the
    catalog with RIJCOSX).  def2/JK has always been accepted in aux_jk, so
    there it is a warning; every other /JK set is accepted only with
    ri_jkx=RIJK.  aux_jk_rel=cc-pVTZ/C, also accepted since before, is a
    warning too: DELFIN writes aux_jk_rel only for a 4d/5d/4f/5f metal under
    relativity=ZORA, X2C or DKH (with relativity=none it writes aux_jk), and
    there ORCA 6.1.1 stops on it ("There are no AuxC basis functions on
    atom ... (Ag)", with PBE and with B2PLYP).
    """
    ri = re.sub(r"[-_\s]", "", str(config.get("ri_jkx") or "")).upper()
    errors: list[str] = []
    notes: list[str] = []
    if str(config.get("aux_jk_rel") or "").strip().upper() == "CC-PVTZ/C":
        notes.append("aux_jk_rel=cc-pVTZ/C: DELFIN writes aux_jk_rel for a 4d/5d/4f/5f metal under "
                     "relativity=ZORA, X2C or DKH, and "
                     "with one ORCA 6.1.1 stops on it ('There are no AuxC basis functions on "
                     "atom ...'); write aux_jk_rel=SARC/J")
    if ri == "RIJK":
        return errors, notes
    shown = config.get("ri_jkx") or "(no RI keyword)"
    for key in ("aux_jk", "aux_jk_rel"):
        value = str(config.get(key) or "").strip()
        if value.upper() == "DEF2/JK" and key == "aux_jk":
            notes.append(f"aux_jk=def2/JK with ri_jkx={shown}: ORCA 6.1.1 stops on this "
                         f"('no AuxJ basis set'): a /JK set is the AuxJK basis of RIJK; "
                         f"write aux_jk=def2/J, or ri_jkx=RIJK")
        elif _aux_basis_kind(value) == "jk":
            errors.append(f"Invalid value for {key}: {value} is a /JK set, which ORCA 6.1.1 uses "
                          f"only with ri_jkx=RIJK (with ri_jkx={shown} it has no AuxJ basis "
                          f"and stops); write a /J set such as def2/J, or set ri_jkx=RIJK")
    return errors, notes


# --- consistency checks between keys: warnings only, the run is unchanged ---

def brokensym_ladder_multiplicity(na: int, nb: int) -> int:
    """The multiplicity DELFIN's ladder pairs with ``BrokenSym NA,NB``: m = NA - NB + 1.

    The convention lives in delfin.common.spin_parity.brokensym_ladder_multiplicity,
    next to the three rules every BrokenSym check asks (broken_symmetry_misfits).
    """
    from delfin.common import spin_parity

    return spin_parity.brokensym_ladder_multiplicity(na, nb)


def brokensym_pair_problems(m: Any, bs: Any, parity: str | None = None) -> list[str]:
    """What contradicts itself in a multiplicity / BrokenSym pair; [] when nothing does.

    ``parity`` ("even"/"odd", the electron count) adds the check that NA+NB
    unpaired electrons fit the electron count; without it that is not checked.
    The rules are spin_parity.broken_symmetry_misfits, which the manual
    slots are checked with too (spin_parity.redox_broken_sym_findings).
    """
    from delfin.common import spin_parity

    text = _pair_text(bs)
    if not text:
        return []
    pair = spin_parity.parse_broken_sym_pair(text)
    if pair is None:
        return [f"BS {text!r} is not two numbers NA,NB"]
    na, nb = pair
    try:
        m_val = int(m)
    except (TypeError, ValueError):
        m_val = None
    return [problem for _rule, problem in spin_parity.brokensym_pair_texts(na, nb, m_val, parity)]


def _pair_text(bs: Any) -> str:
    """A BrokenSym value as text: the CONTROL parser reads "3,1" as the list [3, 1]."""
    if isinstance(bs, (list, tuple)):
        return ",".join(str(x).strip() for x in bs)
    return str(bs or "").strip()


def manual_spin_pair_notes(config: Mapping[str, Any]) -> list[str]:
    """The warnings on the MANUALLY slots whose multiplicity and BrokenSym pair contradict each other.

    One message per contradiction, from the one check of the slots
    (spin_parity.redox_broken_sym_findings; slots 0, ox1-ox3, red1-red3):
    a multiplicity other than the ladder's m=NA-NB+1 (naming the high-spin
    spelling NA+NB+1, which runs the same in ORCA) and a pair with NA < NB.
    A pair whose parity contradicts the multiplicity set with it is an error
    there for a slot whose two keys the run both reads (ORCA stops such a run or
    computes a wrong number of electrons), and a warning
    here for one it does not. The Submit tab shows these under Multiplicity
    (config.get_multiplicity_hints) and validate_control_config logs them, so
    control_value_notes leaves them out.
    """
    from delfin.common import spin_parity

    return spin_parity.redox_broken_sym_findings(config)[1]


def _is_placeholder_text(value: Any) -> bool:
    text = str(value).strip()
    return text.startswith("[") and text.endswith("]")


def esd_list_notes(config: Mapping[str, Any]) -> list[str]:
    """ESD lists that contradict each other (ESD_modul=yes only); warnings, nothing is changed.

    An ISC couples states of different spin through spin-orbit coupling, an
    IC two states of the same spin (ORCA 7.0 manual, ESD module). Both start
    from the optimised geometry and Hessian of their two states, which only a
    state named in ``states`` (or S0, always computed) gets.
    """
    if str(config.get("ESD_modul", "no")).strip().lower() != "yes":
        return []
    states = {"S0"} | {s.strip().upper() for s in esd_list_items(config.get("states"))}
    notes: list[str] = []
    for key, must_change in (("ISCs", True), ("ICs", False)):
        for item in esd_list_items(config.get(key)):
            match = re.match(r"^([ST])(\d+)>([ST])(\d+)$", normalized_transition(item))
            if not match:
                continue
            a, b = f"{match.group(1)}{match.group(2)}", f"{match.group(3)}{match.group(4)}"
            changes = match.group(1) != match.group(3)
            if must_change and not changes:
                notes.append(f"ISCs={item}: keeps its spin; an ISC changes it (S<->T), "
                             f"did you mean ICs={item}?")
            elif not must_change and changes:
                notes.append(f"ICs={item}: changes its spin; an IC keeps it (S->S, T->T), "
                             f"did you mean ISCs={item}?")
            missing = [s for s in (a, b) if s not in states]
            if missing:
                notes.append(
                    f"{key}={item}: {', '.join(missing)} not in states; the {key[:-1]} needs "
                    f"the optimised geometry and Hessian of both states, which only a state "
                    f"in states= gets"
                )
    return list(dict.fromkeys(notes))


def eref_precedence_note(written: Mapping[str, Any]) -> str | None:
    """A note when E_ref is a number and potential_reference is written as well.

    A number in E_ref is subtracted as it stands, and potential_reference is
    then not applied; the file says two things and one is ignored without a
    word. ``written`` are the lines the CONTROL itself writes, before any
    default is filled: a default potential_reference says nothing.
    """
    raw_ref = str(written.get("potential_reference", "") or "").strip()
    raw_eref = str(written.get("E_ref", "") or "").strip()
    if not raw_ref or not raw_eref or _is_placeholder_text(raw_ref):
        return None
    try:
        value = float(raw_eref.replace(",", "."))
    except ValueError:
        return None
    return (f"E_ref={raw_eref} and potential_reference={raw_ref} are both set: the number "
            f"{value:g} V is subtracted and potential_reference is not applied. Clear E_ref "
            f"to report against {raw_ref}, or drop potential_reference.")


def control_value_notes(config: Mapping[str, Any]) -> list[str]:
    """The warnings validate_control_config logs about values it does not refuse.

    The advisory keys' misfits (delfin/common/control_advisory_keys.py),
    def2/JK without RIJK, and the words ORCA 6.1 would not know
    (delfin/common/control_orca_names.py), for a CONTROL as parsed or as
    validated: the Submit tab and the agent show them as hints
    (delfin.config.get_orca_name_hints); a run logs them at its start.
    Keys of a module this CONTROL leaves off (ESD, deltaSCF) get no note.
    The multiplicity / BrokenSym slot notes are not here: they come once,
    from spin_parity.redox_broken_sym_findings (manual_spin_pair_notes).
    """
    from delfin.common.control_advisory_keys import inert_keys

    inert = inert_keys(config)
    notes = [_advisory_note(spec, config.get(spec.name)) for spec in CONTROL_FIELD_SPECS
             if spec.advisory and spec.name not in inert]
    notes.append(occupier_selection_note(config.get("occupier_selection")))
    return [n for n in notes if n] + _aux_ri_findings(config)[1] + _orca_value_notes(config)


#: Notes this process has logged: a run validates its CONTROL more than once
#: (CLI, OCCUPIER, ESD readers), and a note is said once.
_LOGGED_NOTES: set[str] = set()


def validate_control_config(config: MutableMapping[str, Any], *,
                            recalc: Optional[bool] = None) -> dict[str, Any]:
    """Validate and coerce CONTROL configuration values.

    ``recalc``: the CONTROL is read for a recalc of a folder that already
    ran (the dashboard's Recalc tab, the agent's verdict on delfin --recalc).
    None means the run's own mode (spin_parity.this_run_is_a_recalc, which
    cli.py sets), so read_control_file in a recalc run needs no argument.
    """
    if "sc_smiles_converter" in config and "thdy_smiles_converter" not in config:
        config["thdy_smiles_converter"] = config["sc_smiles_converter"]
    if "sc_preopt" in config and "thdy_preopt" not in config:
        config["thdy_preopt"] = config["sc_preopt"]

    errors: list[str] = []
    explanations: list[tuple[str, str]] = []
    # PRESET fills only what the file leaves unset; recorded as _preset_fills
    # so the pipeline can restore it after the template defaults are merged.
    filled_by_preset = preset_fills(config)
    for key, value in filled_by_preset.items():
        config[key] = value
    config = resolve_manta_aliases(config, preset_filled_keys=set(filled_by_preset))
    validated: dict[str, Any] = dict(config)

    if "OCCUPIER_method" in config and str(config.get("OCCUPIER_method", "")).strip() == "":
        errors.append("OCCUPIER_method must be auto or manually")

    # Check if ESD_modul is enabled
    esd_modul_raw = config.get("ESD_modul", "no")
    esd_modul_enabled = str(esd_modul_raw).strip().lower() == "yes"
    esd_states_have_t1 = _states_include_t1(config.get("states", ""))

    for spec in CONTROL_FIELD_SPECS:
        # Skip ESD mode selection when ESD is disabled.
        if spec.name == "ESD_modus" and not esd_modul_enabled:
            validated[spec.name] = spec.default
            continue

        # Only require/validate ESD_T1_opt when ESD is enabled and T1 is requested.
        if spec.name == "ESD_T1_opt" and (not esd_modul_enabled or not esd_states_have_t1):
            validated[spec.name] = spec.default
            continue

        # The transition lists only exist inside the ESD module; with ESD off
        # the lines are inert.
        if spec.name in ("ICs", "ISCs", "emission_rates", "states") and not esd_modul_enabled:
            validated[spec.name] = spec.default
            continue

        raw = config.get(spec.name, None)
        # ``KEY=?`` is a question, not a value.  Answer it and fall through to
        # the default, so asking what a key does never changes what the run
        # does and never blocks it.
        if isinstance(raw, str) and raw.strip() in ("?", "??", "help"):
            explanations.append((spec.name, spec.help or
                                 "no explanation has been written for this key yet"))
            if spec.advisory:
                # Answered, and otherwise left exactly as it was before the
                # key had a spec: the value "?" stays in the configuration.
                continue
            raw = None
            config[spec.name] = ""
        if spec.advisory:
            # Checked, never changed (control_advisory_keys): the parsed value
            # stays, an unset key stays unset; a misfit is a warning only
            # (control_value_notes, after the loop).
            continue
        if raw is None or raw == "":
            if spec.required and spec.default is None:
                errors.append(f"Missing required key: {spec.name}")
                continue
            if spec.default is not None:
                validated[spec.name] = spec.default
                continue
            if spec.allow_none:
                validated[spec.name] = None
                continue
        try:
            validated[spec.name] = spec.coerce(raw)
        except Exception as exc:  # noqa: BLE001
            errors.append(f"Invalid value for {spec.name}: {exc}")

    def _validate_sequence_list(seq_value: Any, label: str) -> None:
        if not isinstance(seq_value, list):
            errors.append(f"{label} must be a list of mappings")
            return
        seen_indices: dict[int, int] = {}  # index value -> first 1-based position
        valid_indices: set[int] = set()    # all well-formed index values present
        parsed_entries: list[tuple[int, Mapping, int]] = []  # (pos, item, index)
        for idx, item in enumerate(seq_value, start=1):
            if not isinstance(item, Mapping):
                errors.append(f"{label}[{idx}] must be a mapping")
                continue
            if "index" not in item or "m" not in item:
                errors.append(f"{label}[{idx}] must define 'index' and 'm'")
                continue
            try:
                index_value = int(item["index"])
                int(item["m"])
            except Exception:  # noqa: BLE001
                errors.append(f"{label}[{idx}] has non-integer 'index' or 'm'")
                continue
            # 'index' becomes the FoB job id (initial_fob_<index>); duplicates
            # collide at runtime ("Duplicate workflow job id"). Reject upfront.
            if index_value in seen_indices:
                errors.append(
                    f"{label}[{idx}] has duplicate 'index' {index_value} "
                    f"(already used by {label}[{seen_indices[index_value]}]); "
                    f"each entry needs a unique index"
                )
            else:
                seen_indices[index_value] = idx
            valid_indices.add(index_value)
            parsed_entries.append((idx, item, index_value))

        # 'from' wires each FoB to its parent geometry. A reference to a missing
        # index is silently dropped at runtime (the FoB then starts without its
        # parent geometry); a self-reference deadlocks the job. 0/empty means
        # root (no parent). Catch typos here before the run starts.
        for idx, item, index_value in parsed_entries:
            if "from" not in item:
                continue
            raw_from = item["from"]
            if raw_from in (None, "", 0, "0"):
                continue  # root entry — no parent
            if isinstance(raw_from, (list, tuple, set)):
                tokens = list(raw_from)
            else:
                tokens = [t for t in re.split(r"[;,|]", str(raw_from)) if t.strip()]
            for token in tokens:
                try:
                    ref = int(str(token).strip())
                except (TypeError, ValueError):
                    errors.append(f"{label}[{idx}] has non-integer 'from' value {token!r}")
                    continue
                if ref <= 0:
                    continue  # 0/negative is the root sentinel, ignored at runtime
                if ref == index_value:
                    errors.append(f"{label}[{idx}] 'from' {ref} refers to itself")
                elif ref not in valid_indices:
                    errors.append(
                        f"{label}[{idx}] 'from' {ref} refers to an unknown index "
                        f"(no entry with index {ref} in {label})"
                    )

    # ensure electron sequences have expected structure if present
    for seq_key in ("even_seq", "odd_seq"):
        if seq_key in config:
            _validate_sequence_list(config[seq_key], seq_key)

    blocks = config.get("_occupier_sequence_blocks")
    if blocks is not None:
        if not isinstance(blocks, list):
            errors.append("_occupier_sequence_blocks must be a list")
        else:
            for block_idx, block in enumerate(blocks, start=1):
                if not isinstance(block, Mapping):
                    errors.append(f"sequence block #{block_idx} must be a mapping")
                    continue
                deltas = block.get("deltas")
                if not isinstance(deltas, list) or not all(isinstance(d, int) for d in deltas):
                    errors.append(f"sequence block #{block_idx} has invalid 'deltas'")
                if "even_seq" in block:
                    _validate_sequence_list(block["even_seq"], f"sequence block #{block_idx} even_seq")
                if "odd_seq" in block:
                    _validate_sequence_list(block["odd_seq"], f"sequence block #{block_idx} odd_seq")

    # Cross-field: a BrokenSym_* pair set for a redox state against the
    # multiplicity set for it, by the rules occupier_sequence_problems applies
    # to the OCCUPIER sequences (delfin.common.spin_parity). No electron count
    # is needed for these; the multiplicities against the electron count are
    # checked where the structure is known (config.validate_control_text with
    # the Submit geometry or the CONTROL's SMILES, and cli.py at the run start).
    from delfin.common.spin_parity import manual_empty_slot_errors, redox_broken_sym_findings

    bs_errors, bs_warnings = redox_broken_sym_findings(validated)
    errors.extend(bs_errors)
    # method=manually: every switched-on redox step needs the multiplicity
    # the person chose (user decision 28.12.); an empty slot is refused here,
    # at Submit and at the run start (read_control_file), never filled.
    # A recalc re-reads a folder that already ran, possibly before this
    # rule: there it is a warning on every recalc path (``recalc``: the
    # Recalc tab, the agent's verdict on delfin --recalc; None: the run's
    # own mode, which cli.py records), and the manual job keeps the value
    # it ran with.
    from delfin.common.spin_parity import recalc_empty_slot_notes, this_run_is_a_recalc

    empty_slots = manual_empty_slot_errors(validated)
    in_recalc = this_run_is_a_recalc() if recalc is None else bool(recalc)
    if empty_slots and in_recalc:
        for note in recalc_empty_slot_notes(validated):
            if note not in _LOGGED_NOTES:
                _LOGGED_NOTES.add(note)
                logger.warning("CONTROL validation: %s", note)
    else:
        errors.extend(empty_slots)
    for note in bs_warnings:
        if note not in _LOGGED_NOTES:
            _LOGGED_NOTES.add(note)
            logger.warning("CONTROL validation: %s", note)

    # Also report dispersion/functional compatibility if both fields parse.
    disp_raw = config.get("disp_corr", "")
    func_raw = config.get("functional", "")
    disp_val = None
    func_val = None
    try:
        disp_val = _as_disp_corr(disp_raw)
    except Exception as exc:  # noqa: BLE001
        errors.append(f"disp_corr invalid: {disp_raw!r} ({exc})")
    try:
        func_val = _as_functional(func_raw)
    except Exception:  # noqa: BLE001
        func_val = None
    if disp_val is not None and func_val is not None:
        # Dispersion/functional compatibility is advisory only ("may not be
        # parametrized"). ORCA decides what is actually available, and our
        # curated tables lag behind it, so do NOT block submission here — log
        # the hint instead of adding it to the blocking error list.
        for warning in validate_disp_corr_functional_combo(disp_val, func_val):
            logger.warning("CONTROL validation: %s", warning)

    thermodynamics_enabled = str(validated.get("stability_constant", config.get("stability_constant", "no"))).strip().lower() == "yes"
    stability_mode = str(validated.get("stability_constant_mode", config.get("stability_constant_mode", "auto"))).strip().lower() or "auto"
    if thermodynamics_enabled:
        if (
            "stability_constant_mode" not in config
            or str(config.get("stability_constant_mode", "")).strip() == ""
            or _is_placeholder_literal(config.get("stability_constant_mode"), "[auto|reaction]")
        ):
            errors.append(
                "thermodynamics=yes requires thermodynamics_mode / stability_constant_mode to be set to auto or reaction."
            )
        if (
            "thdy_smiles_converter" not in config
            or str(config.get("thdy_smiles_converter", "")).strip() == ""
            or any(_is_placeholder_literal(config.get("thdy_smiles_converter"), text)
                    for text in _SMILES_CONVERTER_PLACEHOLDERS)
        ):
            errors.append(
                "thermodynamics=yes requires thdy_smiles_converter to be set to "
                + SMILES_CONVERTER_CHOICES_TEXT + "."
            )
        if (
            "thdy_preopt" not in config
            or str(config.get("thdy_preopt", "")).strip() == ""
            or _is_placeholder_literal(config.get("thdy_preopt"), "[none|xtb|crest|goat]")
        ):
            errors.append(
                "thermodynamics=yes requires thdy_preopt to be set to none, xtb, crest, or goat."
            )
        if stability_mode == "reaction":
            raw_reaction = str(config.get("stability_reaction", "") or "").strip()
            try:
                from delfin.stability_constant import is_stability_reaction_template
            except Exception:  # noqa: BLE001
                is_stability_reaction_template = None
            if not raw_reaction or (
                callable(is_stability_reaction_template) and is_stability_reaction_template(raw_reaction)
            ):
                errors.append(
                    "thermodynamics_mode=reaction requires thermodynamics_reaction / stability_reaction to be set."
                )

    stability_reaction = str(config.get("stability_reaction", "") or "").strip()
    if stability_reaction:
        try:
            from delfin.stability_constant import validate_stability_reaction_syntax

            validate_stability_reaction_syntax(
                stability_reaction,
                input_smiles=str(validated.get("SMILES", config.get("SMILES", "")) or "").strip(),
            )
        except Exception as exc:  # noqa: BLE001
            errors.append(f"Invalid value for stability_reaction: {exc}")

    # OCCUPIER_compare decides which energy the candidate configurations are
    # ranked by, and the answer changes which one a run calls preferred. Two
    # cases have to stay apart.
    #
    # Present but emptied: the field is in the template with a value, so an
    # empty one is somebody having cleared it. Say what belongs there instead
    # of quietly picking, the way OCCUPIER_method does.
    #
    # Absent altogether: a CONTROL file written before this key existed. Those
    # carry frequency_calculation_OCCUPIER, and the field loop above has by now
    # filled OCCUPIER_compare with its default — indistinguishable from a user
    # asking for FSPE. Left at that, a legacy file saying yes would move from
    # Gibbs free energies to electronic ones with nothing to show for it, so
    # the value is derived from the old key instead.
    #
    # The derived value is the file's own setting, spelled the old way, so it
    # is recorded in _alias_fills like a GUPPY_* alias fill: read_control_file
    # and OCCUPIER_parser then count OCCUPIER_compare as set by the user and
    # do not overwrite it with the template's FSPE.
    if "OCCUPIER_compare" in config and not str(config.get("OCCUPIER_compare") or "").strip():
        # No semicolon in here: the errors are joined with "; " for display.
        errors.append(
            "OCCUPIER_compare is empty — set it to FSPE (electronic energy, "
            "FINAL SINGLE POINT ENERGY) or G (Gibbs free energy, adds a "
            "frequency run per candidate)"
        )
    else:
        derived = occupier_compare_from_legacy_key(config)
        if derived is not None:
            validated["OCCUPIER_compare"] = derived
            fills = dict(validated.get("_alias_fills") or {})
            fills["OCCUPIER_compare"] = derived
            validated["_alias_fills"] = fills

    # OCCUPIER_candidates replaced OCCUPIER_method.  Without the new key the
    # older one decides, as before, and OCCUPIER_candidates mirrors it; with
    # it, OCCUPIER_method follows (dcount builds on the auto workflow), so
    # every reader of OCCUPIER_method sees the same choice.
    # The derived key is an alias fill: the template defaults merged in by
    # read_control_file / OCCUPIER_parser must not put "auto" back over it.
    candidates = resolve_occupier_candidates(config)
    derived: dict[str, Any] = {}
    written = config.get("OCCUPIER_candidates")
    if not occupier_candidates_choice_list(written) and not _occupier_candidates_token(written):
        # an unknown value runs as auto; OCCUPIER.txt says so as well as the log (review N4)
        validated[UNKNOWN_CANDIDATES_KEY] = str(written).strip()
    if not occupier_candidates_choice_list(written):
        validated["OCCUPIER_candidates"] = candidates
        method = "manually" if candidates == "custom" else "auto"
        validated["OCCUPIER_method"] = method
        if _unset_control_value(config.get("OCCUPIER_method")) and method != "auto":
            derived["OCCUPIER_method"] = method
    else:
        validated["OCCUPIER_candidates"] = candidates
        if candidates != "auto":
            derived["OCCUPIER_candidates"] = candidates
    if derived:
        fills = dict(validated.get("_alias_fills") or {})
        fills.update(derived)
        validated["_alias_fills"] = fills

    errors.extend(_global_opt_method_errors(validated))
    _method = _valid_global_opt_mlip(validated)
    if _method and not _global_opt_method_errors(validated):
        from delfin.mlp_tools.orca_mlips import mlips_weight_licence

        _lic = mlips_weight_licence(_method.split(":", 1)[1])
        if _lic.get("non_commercial") or _lic.get("gated"):
            logger.warning(
                "CONTROL global_opt_method=%s: model weights %s (%s)%s",
                _method, _lic["name"], _lic["url"],
                " -- non-commercial use only" if _lic.get("non_commercial")
                else " -- gated: needs the user's own access")

    for name, text in explanations:
        logger.warning("CONTROL %s=? -> %s", name, text)

    for note in _manta_funnel_notes(validated):
        logger.warning("CONTROL validation: %s", note)

    if validated.get("PAL") == 0:
        _warn_pal_zero_once()

    for w in validated.get("manta_alias_warnings", []):
        logger.warning("CONTROL validation: %s", w)

    for note in cross_key_consistency_notes(validated):
        logger.warning("CONTROL validation: %s", note)

    errors.extend(_aux_ri_findings(validated)[0])
    # How the relativity keys combine (relativity_table.control_findings);
    # what depends on the elements is checked at the run's start.
    rel_errors, rel_warnings = relativity_table.control_findings(validated)
    errors.extend(rel_errors)
    for note in rel_warnings:
        if note not in _LOGGED_NOTES:
            _LOGGED_NOTES.add(note)
            logger.warning("CONTROL validation: %s", note)
    # Values the checks above do not refuse but a reader or ORCA would not
    # take as meant: warnings, each one once per process.
    # The ESD list checks show on the Submit tab under ESD (config.get_esd_hints);
    # the E_ref note reads the lines as written, before defaults are filled.
    run_start_notes = control_value_notes(validated) + esd_list_notes(validated)
    eref_note = eref_precedence_note(config)
    if eref_note:
        run_start_notes.append(eref_note)
    for note in run_start_notes:
        if note not in _LOGGED_NOTES:
            _LOGGED_NOTES.add(note)
            logger.warning("CONTROL validation: %s", note)

    if errors:
        raise ValueError("; ".join(errors))

    if filled_by_preset:
        validated["_preset_fills"] = {key: validated.get(key) for key in filled_by_preset}
        logger.info("CONTROL PRESET=%s filled %d unset key(s): %s", validated.get("PRESET"),
                    len(filled_by_preset), ", ".join(sorted(filled_by_preset)))

    return validated
