"""Combined DELFIN Word report assembled from DELFIN_Data.json and generated plots."""

from __future__ import annotations

from dataclasses import dataclass
import re
import os
import shutil
from pathlib import Path
from typing import Any, Dict, Iterable, Optional
import json

from delfin.common.logging import get_logger
from delfin.common.units import HARTREE_TO_EV
from delfin.orca_plot_menu import mo_plot_settings, run_plot

logger = get_logger(__name__)

try:
    from docx import Document
    from docx.shared import Inches, RGBColor, Pt
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    DOCX_AVAILABLE = True
except ImportError:  # pragma: no cover - optional dependency
    DOCX_AVAILABLE = False


def _orca_plot_binary() -> Optional[str]:
    """Return a usable orca_plot executable if present."""
    direct = shutil.which("orca_plot")
    if direct:
        return direct
    env_candidates = (
        os.getenv("ORCA_PLOT"),
        os.getenv("ORCA_DIR"),
        os.getenv("ORCA_PATH"),
        os.getenv("ORCA_ROOT"),
        os.getenv("ORCA_HOME"),
    )
    for candidate in env_candidates:
        if not candidate:
            continue
        base = Path(candidate).expanduser()
        path = base if base.name == "orca_plot" else base / "orca_plot"
        if path.exists():
            return str(path)
    fallback = Path("/opt/orca/orca_plot")
    if fallback.exists():
        return str(fallback)
    return None


def _translate_state(orca_state: str) -> str:
    """Translate ORCA notation (0-1A/1-3A) to S0/S1/T1 for readability."""
    match = re.match(r'(\d+)-([13])A', str(orca_state))
    if not match:
        return str(orca_state)

    root_number = int(match.group(1))
    multiplicity = match.group(2)
    if multiplicity == "1":
        return f"S{root_number}"
    if multiplicity == "3":
        return f"T{root_number}"
    return str(orca_state)


def _wavelength_to_rgb(wavelength: float) -> tuple[int, int, int]:
    """Map wavelength (nm) to approximate RGB (copied from AFP plotting logic)."""
    if wavelength < 380:
        r, g, b = 0.5, 0.0, 0.5
    elif wavelength < 440:
        r = -(wavelength - 440) / (440 - 380)
        g = 0.0
        b = 1.0
    elif wavelength < 490:
        r = 0.0
        g = (wavelength - 440) / (490 - 440)
        b = 1.0
    elif wavelength < 510:
        r = 0.0
        g = 1.0
        b = -(wavelength - 510) / (510 - 490)
    elif wavelength < 580:
        r = (wavelength - 510) / (580 - 510)
        g = 1.0
        b = 0.0
    elif wavelength < 645:
        r = 1.0
        g = -(wavelength - 645) / (645 - 580)
        b = 0.0
    elif wavelength < 781:
        r, g, b = 1.0, 0.0, 0.0
    else:
        r, g, b = 0.5, 0.0, 0.0

    if wavelength < 420:
        factor = 0.3 + 0.7 * (wavelength - 380) / (420 - 380)
    elif wavelength > 700:
        factor = 0.3 + 0.7 * (780 - wavelength) / (780 - 700)
    else:
        factor = 1.0

    r = int(max(0, min(1, r * factor)) * 255)
    g = int(max(0, min(1, g * factor)) * 255)
    b = int(max(0, min(1, b * factor)) * 255)
    return r, g, b


@dataclass
class ReportAssets:
    """Container for optional plot assets referenced in the final report."""

    afp_png: Optional[Path] = None
    smiles_png: Optional[Path] = None
    uv_vis_pngs: Dict[str, Path] | None = None  # keyed by state name, e.g., "S0", "S1", "T1"
    ir_png: Optional[Path] = None
    energy_level_png: Optional[Path] = None
    vertical_excitation_png: Optional[Path] = None
    correlation_png: Optional[Path] = None
    dipole_moment_png: Optional[Path] = None
    mo_pngs: Dict[str, Path] | None = None  # keyed by orbital name, e.g., "HOMO", "LUMO+1"
    esp_png: Optional[Path] = None
    esp_pngs: Dict[str, Path] | None = None  # keyed by state name, e.g., "S0", "S1", "T1"


def _prevent_row_splits(table) -> None:
    """Prevent individual table rows from splitting across pages."""
    try:
        from docx.oxml import OxmlElement

        # Set cantSplit property on each row to prevent splitting
        for i, row in enumerate(table.rows):
            tr = row._element
            tr_pr = tr.xpath('./w:trPr')
            if tr_pr:
                tr_pr = tr_pr[0]
            else:
                tr_pr = OxmlElement('w:trPr')
                tr.insert(0, tr_pr)

            # Set cantSplit to prevent this row from splitting across pages
            cant_split = OxmlElement('w:cantSplit')
            tr_pr.append(cant_split)

            # Keep first 5 rows together with heading using keepNext
            if i < 5:
                keep_next = OxmlElement('w:keepNext')
                tr_pr.append(keep_next)
    except Exception as exc:
        logger.warning(f"Failed to set table row properties: {exc}")


def _keep_heading_with_table(heading_paragraph) -> None:
    """Keep heading with the following table."""
    try:
        heading_paragraph.paragraph_format.keep_with_next = True
    except Exception as exc:
        logger.warning(f"Failed to set heading keep_with_next: {exc}")


def _add_key_value_table(doc: Document, title: str, rows: Iterable[tuple[str, str]]) -> None:
    """Render a simple two-column table."""
    heading = doc.add_heading(title, level=2)
    _keep_heading_with_table(heading)
    table = doc.add_table(rows=0, cols=2)
    table.autofit = True
    table.style = "Light Grid Accent 1"
    for key, value in rows:
        row_cells = table.add_row().cells
        row_cells[0].text = str(key)
        row_cells[1].text = str(value)
    _prevent_row_splits(table)


def _add_plot_if_exists(doc: Document, title: str, image_path: Optional[Path]) -> None:
    if not image_path:
        return
    if not image_path.exists():
        logger.warning("Plot '%s' not found at %s", title, image_path)
        return
    doc.add_heading(title, level=2)
    doc.add_picture(str(image_path), width=Inches(6.5))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER


def _xyz_body_to_mol(xyz_lines: list[str]):
    """Convert XYZ body (no header lines) to RDKit Mol via bond perception."""
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdDetermineBonds
        from rdkit.Geometry import Point3D

        RDLogger.DisableLog("rdApp.*")
    except Exception:
        return None

    atoms = []
    coords = []
    for line in xyz_lines:
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 4:
            return None
        symbol = parts[0]
        try:
            x, y, z = map(float, parts[1:4])
        except Exception:
            return None
        atoms.append(symbol)
        coords.append(Point3D(x, y, z))

    if not atoms:
        return None

    try:
        mol = Chem.RWMol()
        for sym in atoms:
            mol.AddAtom(Chem.Atom(sym))
        conf = Chem.Conformer(len(atoms))
        for idx, pt in enumerate(coords):
            conf.SetAtomPosition(idx, pt)
        mol.AddConformer(conf)
        rdDetermineBonds.DetermineBonds(mol)
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return None


def _mol_to_smiles(mol):
    try:
        from rdkit import Chem
        smi = Chem.MolToSmiles(mol)
        return smi
    except Exception:
        return None


def _generate_smiles_image(project_dir: Path, input_data: Dict[str, Any]) -> Optional[Path]:
    """Render SMILES or XYZ body from JSON input data to a PNG using RDKit."""
    smiles = (input_data.get("smiles") or "").strip()
    xyz_body = input_data.get("xyz_body") or []
    mol_from_xyz = _xyz_body_to_mol(xyz_body) if xyz_body else None

    if mol_from_xyz:
        smiles = _mol_to_smiles(mol_from_xyz) or smiles
    if not smiles and not mol_from_xyz:
        logger.warning("No SMILES or XYZ data available in JSON input")
        return None

    if not smiles:
        logger.warning("No SMILES available for RDKit rendering")
        return None

    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem, Draw

        RDLogger.DisableLog("rdApp.*")
    except Exception as exc:  # noqa: BLE001
        logger.warning("RDKit not available for SMILES rendering: %s", exc)
        return None

    mol = Chem.MolFromSmiles(smiles) if mol_from_xyz is None else mol_from_xyz
    if mol is None:
        logger.warning("Invalid SMILES in JSON input: %s", smiles)
        return None

    try:
        # Hide hydrogens in the depiction for a cleaner schematic
        mol_no_h = Chem.RemoveHs(mol, updateExplicitCount=True)

        # Normalize the molecule (standardize functional groups)
        try:
            from rdkit.Chem.MolStandardize import rdMolStandardize
            normalizer = rdMolStandardize.Normalizer()
            mol_no_h = normalizer.normalize(mol_no_h)
        except Exception:
            pass

        # Try to use CoordGen for better 2D coordinates (if available)
        # CoordGen produces publication-quality layouts
        coordgen_success = False
        try:
            from rdkit.Chem import rdCoordGen
            params = rdCoordGen.CoordGenParams()
            params.SetCoordgenScaling(1.5)  # Slightly larger structure
            params.SetMinimizerPrecision(1e-4)  # Higher precision
            coordgen_success = rdCoordGen.AddCoords(mol_no_h, params)
        except Exception:
            pass

        # If CoordGen failed or not available, use optimized Compute2DCoords
        if not coordgen_success:
            # Use AllChem with optimized parameters and ring templates
            AllChem.Compute2DCoords(mol_no_h,
                                   canonOrient=True,
                                   clearConfs=True,
                                   coordMap={},
                                   nFlipsPerSample=3,
                                   nSample=100,
                                   sampleSeed=42,
                                   permuteDeg4Nodes=True,
                                   bondLength=1.5)

            # Try to straighten the depiction for cleaner appearance
            try:
                from rdkit.Chem import rdDepictor
                rdDepictor.StraightenDepiction(mol_no_h)
            except Exception:
                pass

        # Use high-resolution rendering with better options
        drawer_options = Draw.MolDrawOptions()
        drawer_options.clearBackground = True
        drawer_options.bondLineWidth = 3
        drawer_options.multipleBondOffset = 0.15
        drawer_options.addStereoAnnotation = True
        drawer_options.addAtomIndices = False

        # Use larger canvas with more detail
        img = Draw.MolToImage(mol_no_h, size=(500, 400), options=drawer_options, kekulize=True)
        out_path = project_dir / "SMILES.png"
        img.save(out_path)
        return out_path
    except Exception as exc:  # noqa: BLE001
        logger.warning("Failed to render SMILES to image: %s", exc)
        return None


def _render_color_chip(rgb: tuple[int, int, int], project_dir: Path, label: str) -> Optional[Path]:
    """Create a small PNG color chip for Word compatibility."""
    try:
        from PIL import Image
    except Exception:
        return None

    try:
        chip = Image.new("RGB", (60, 40), rgb)
        safe_label = (
            label.replace("→", "-")
            .replace("₀", "0")
            .replace("₁", "1")
            .replace("₂", "2")
            .replace("₃", "3")
            .replace("₄", "4")
            .replace("₅", "5")
            .replace("₆", "6")
        )
        out_path = project_dir / f"color_chip_{safe_label}.png"
        chip.save(out_path)
        return out_path
    except Exception as exc:  # noqa: BLE001
        logger.warning("Failed to create color chip: %s", exc)
        return None


def _format_energy_block(optimization: Dict[str, Any]) -> str:
    def _fmt(value, fmt: str) -> Optional[str]:
        try:
            return fmt.format(float(value))
        except Exception:
            return None

    parts: list[str] = []
    hartree = _fmt(optimization.get("hartree"), "{:.6f}")
    if hartree:
        parts.append(f"{hartree} Eh")
    ev = _fmt(optimization.get("eV"), "{:.3f}")
    if ev:
        parts.append(f"{ev} eV")
    kj = _fmt(optimization.get("kJ_mol"), "{:.2f}")
    if kj:
        parts.append(f"{kj} kJ/mol")
    return ", ".join(parts) if parts else "n/a"


def _energy_ev(optimization: Dict[str, Any]) -> Optional[float]:
    if not optimization:
        return None
    if optimization.get("eV") is not None:
        try:
            return float(optimization["eV"])
        except Exception:
            return None
    if optimization.get("hartree") is not None:
        try:
            return float(optimization["hartree"]) * HARTREE_TO_EV
        except Exception:
            return None
    return None


#: orca-mlips plugin -> the model family named in the report.
_MLIP_REPORT_NAMES = {"uma": "UMA", "mace": "MACE", "orb": "ORB", "aimnet2": "AIMNet2"}


def _global_opt_method_label(control: Dict[str, Any]) -> str:
    """The method the GOAT step used, as the report names it.

    ``global_opt_method=mlip:<plugin>`` -> "the <MODEL> machine-learned
    potential (orca-mlips, ORCA ExtOpt)"; otherwise the xTB_method as
    before (GFN2-xTB, GFN1-xTB, GFN-xTB).
    """
    method = str(control.get("global_opt_method") or "").strip().lower().replace(" ", "")
    if method.startswith("mlip:"):
        plugin = method.split(":", 1)[1]
        name = _MLIP_REPORT_NAMES.get(plugin, plugin)
        return f"the {name} machine-learned potential (orca-mlips, ORCA ExtOpt)"
    # global_opt_method can itself name an ORCA xTB keyword (XTB2/XTB1/
    # XTB0/XTBFF/GXTB) — the GOAT input writes that keyword instead of
    # xTB_method, so the label reads it before falling back to xTB_method.
    method_upper = str(control.get("global_opt_method") or "").strip().upper()
    if method_upper == "XTB2":
        return "GFN2-xTB"
    if method_upper == "XTB1":
        return "GFN1-xTB"
    if method_upper == "XTB0":
        return "GFN0-xTB"
    if method_upper == "XTBFF":
        return "GFN-FF"
    if method_upper == "GXTB":
        return "g-xTB"
    xtb_method_raw = str(control.get("xTB_method", "")).strip().upper()
    if xtb_method_raw == "XTB2":
        return "GFN2-xTB"
    if xtb_method_raw == "XTB1":
        return "GFN1-xTB"
    return "GFN-xTB"


def _build_summary_text(data: Dict[str, Any], project_dir: Path) -> tuple[Optional[str], list[tuple[str, float, tuple[int, int, int]]], list[tuple[str, float, tuple[int, int, int]]]]:
    meta = data.get("metadata", {}) or {}
    control = (data.get("control", {}) or {}).get("validated", {}) or {}
    input_data = data.get("input", {}) or {}
    name = meta.get("NAME") or meta.get("name") or project_dir.name
    functional = control.get("functional") or meta.get("functional") or "unknown functional"
    basis = control.get("main_basisset") or meta.get("basis_set") or "unknown basis"
    aux_basis = control.get("aux_basis") or meta.get("auxiliary_basis")
    ri_method = control.get("ri_jkx") or meta.get("ri_method")
    solvent_model = control.get("implicit_solvation_model") or meta.get("implicit_solvation")
    solvent = control.get("solvent") or meta.get("solvent")
    dispersion = control.get("disp_corr") or meta.get("dispersion_correction")

    gs = data.get("ground_state_S0", {}) or {}
    gs_opt = gs.get("optimization", {}) or {}
    gs_orb = gs.get("orbitals", {}) or {}
    gs_dip = gs.get("dipole_moment", {}) or {}
    s0_e = _energy_ev(gs_opt)

    homo = gs_orb.get("homo_eV")
    lumo = gs_orb.get("lumo_eV")
    gap = gs_orb.get("gap_eV")

    # Vibrational highlights from JSON if available
    vib_frequencies: list[float] = []
    negative_freqs = 0
    ir_data = data.get("vibrational_frequencies", {}) or {}
    modes = ir_data.get("modes", []) or []
    if modes:
        negative_freqs = sum(1 for m in modes if (m.get("frequency_cm1") or 0) < 0)
        modes_sorted = sorted(
            modes,
            key=lambda m: float(m.get("intensity_km_mol", 0.0) or 0.0),
            reverse=True,
        )
        vib_frequencies = [m.get("frequency_cm1") for m in modes_sorted[:5] if m.get("frequency_cm1") is not None]

    excited = data.get("excited_states", {}) or {}
    excited_count = len(excited)
    s1_e = _energy_ev((excited.get("S1") or {}).get("optimization", {}) or {})
    t1_e = _energy_ev((excited.get("T1") or {}).get("optimization", {}) or {})

    # Extract dipole moments from excited states
    s1_dip = ((excited.get("S1") or {}).get("dipole_moment", {}) or {})
    t1_dip = ((excited.get("T1") or {}).get("dipole_moment", {}) or {})

    def rel_energy(ref, val):
        if ref is None or val is None:
            return None
        return val - ref

    s1_gap = rel_energy(s0_e, s1_e)
    t1_gap = rel_energy(s0_e, t1_e)
    est = None
    if s1_gap is not None and t1_gap is not None:
        est = abs(s1_gap - t1_gap)

    # Absorption highlights from S0 transitions
    s0_abs = (gs.get("tddft_absorption") or {}).get("transitions", []) or []
    if s0_abs:
        top_abs = sorted(
            s0_abs,
            key=lambda t: t.get("oscillator_strength", 0.0) or 0.0,
            reverse=True,
        )[:2]
        abs_peaks = [t.get("wavelength_nm") for t in top_abs if t.get("wavelength_nm")]
    else:
        abs_peaks = []

    def _pick_transition(transitions: list[Dict[str, Any]], state_a: str, state_b: str) -> Optional[tuple[float, float]]:
        """Pick strongest transition between two states (order-agnostic). Returns (fosc, wavelength_nm)."""
        best: tuple[float, float] | None = None
        target_set = {state_a, state_b}
        for t in transitions or []:
            from_state = _translate_state(t.get("from_state", ""))
            to_state = _translate_state(t.get("to_state", ""))
            if {from_state, to_state} != target_set:
                continue
            try:
                fosc = float(t.get("oscillator_strength", 0.0) or 0.0)
            except Exception:
                fosc = 0.0
            wl = t.get("wavelength_nm")
            if wl is None:
                continue
            if best is None or fosc > best[0]:
                best = (fosc, wl)
        return best

    # Key transitions for AFP plot: S0↔S1, S1↔S0, T1↔S0 (order-agnostic)
    s0_to_s1 = _pick_transition(s0_abs, "S0", "S1")

    s1_transitions = (excited.get("S1", {}) or {}).get("tddft_from_geometry", {}).get("transitions", [])
    s1_to_s0 = _pick_transition(s1_transitions, "S0", "S1")

    t1_transitions = (excited.get("T1", {}) or {}).get("tddft_from_geometry", {}).get("transitions", [])
    t1_to_s0 = _pick_transition(t1_transitions, "S0", "T1")

    s0_to_s1_nm = s0_to_s1[1] if s0_to_s1 else None
    s1_to_s0_nm = s1_to_s0[1] if s1_to_s0 else None
    t1_to_s0_nm = t1_to_s0[1] if t1_to_s0 else None

    # Redox potentials from DELFIN.txt and OCCUPIER data
    delfin_summary = data.get("delfin_summary", {}) or {}
    redox_potentials_fc = delfin_summary.get("redox_potentials_vs_fc", {})
    computed_redox = (data.get("computed", {}) or {}).get("redox_potentials", {}) or {}
    computed_final = computed_redox.get("final", {}) or {}
    oxidized_states = data.get("oxidized_states", {}) or {}
    reduced_states = data.get("reduced_states", {}) or {}
    occupier_data = data.get("occupier", {}) or {}
    control_flags = data.get("control_flags", {}) or {}

    def fmt(val, suffix=""):
        if val is None:
            return "n/a"
        try:
            return f"{float(val):.2f}{suffix}"
        except Exception:
            return str(val) + suffix

    # GOAT conformer count from JSON (if available)
    goat_conformer_count = meta.get("goat_conformer_count")
    xtb_goat_enabled = str(control.get("XTB_GOAT", "")).strip().lower() in {"yes", "true", "1", "on"}
    xtb_method_label = _global_opt_method_label(control)

    # Build summary
    parts = []

    # Opening statement about workflow
    opening_parts = []
    if input_data.get("smiles"):
        opening_parts.append("The SMILES of the target system were converted into 3D coordinates using RDKit.")
    if xtb_goat_enabled:
        if goat_conformer_count is not None:
            opening_parts.append(
                f"A global geometry optimization with the GOAT algorithm and {xtb_method_label} in ORCA "
                f"identified {goat_conformer_count} conformer{'s' if goat_conformer_count != 1 else ''}. "
                "The energetically lowest conformer provided the starting structure for subsequent high-level DFT calculations using ORCA."
            )
        else:
            opening_parts.append(
                f"A global geometry optimization with the GOAT algorithm and {xtb_method_label} in ORCA "
                "provided the starting structure for subsequent high-level DFT calculations using ORCA."
            )
    opening_parts.append(
        "The entire workflow, from initial structure generation to high-level DFT calculations, was automated by DELFIN."
    )
    parts.append(" ".join(opening_parts))

    # Theory level with all details
    theory_parts = [f"{functional}/{basis}"]
    if ri_method:
        theory_parts.append(ri_method)
    if aux_basis:
        theory_parts.append(aux_basis)
    if dispersion:
        theory_parts.append(dispersion)
    if solvent_model and solvent:
        theory_parts.append(f"{solvent_model}({solvent})")
    elif solvent_model:
        theory_parts.append(solvent_model)

    parts.append(f"The calculations were performed at the {' '.join(theory_parts)} level of theory.")

    # Ground state properties (NO SCF energy)
    parts.append(f"HOMO/LUMO energies are {fmt(homo, ' eV')} and {fmt(lumo, ' eV')}, yielding a gap of {fmt(gap, ' eV')}.")
    if gs_orb.get("gap_alpha_eV") is not None or gs_orb.get("gap_beta_eV") is not None:
        # Spin-polarized (UKS) orbitals: the gap above spans both spin channels; the
        # spin-conserving gap of each channel is stated as well.
        parts.append(
            "For these spin-polarized (UKS) orbitals the gap above is taken across both spin channels; "
            f"within each channel the gap is {fmt(gs_orb.get('gap_alpha_eV'), ' eV')} (alpha: "
            f"HOMO {fmt(gs_orb.get('homo_alpha_eV'), ' eV')}, LUMO {fmt(gs_orb.get('lumo_alpha_eV'), ' eV')}) "
            f"and {fmt(gs_orb.get('gap_beta_eV'), ' eV')} (beta: HOMO {fmt(gs_orb.get('homo_beta_eV'), ' eV')}, "
            f"LUMO {fmt(gs_orb.get('lumo_beta_eV'), ' eV')})."
        )

    # Dipole moments for S0, S1, T1
    dipole_parts = []
    s0_dipole = gs_dip.get('magnitude_debye')
    s1_dipole = s1_dip.get('magnitude_debye')
    t1_dipole = t1_dip.get('magnitude_debye')

    if s0_dipole is not None:
        dipole_parts.append(f"S₀: {fmt(s0_dipole, ' D')}")
    if s1_dipole is not None:
        dipole_parts.append(f"S₁: {fmt(s1_dipole, ' D')}")
    if t1_dipole is not None:
        dipole_parts.append(f"T₁: {fmt(t1_dipole, ' D')}")

    if dipole_parts:
        parts.append(f"The permanent dipole moments μ are {', '.join(dipole_parts)}.")

    # Polarizability (if available)
    polarizability = gs.get("polarizability", {}) or {}
    if polarizability:
        alpha_iso_au = polarizability.get("isotropic_au")
        alpha_iso_a3 = polarizability.get("isotropic_angstrom3")
        if alpha_iso_au is not None and alpha_iso_a3 is not None:
            parts.append(f"The isotropic polarizability α is {alpha_iso_au:.2f} a.u. ({alpha_iso_a3:.2f} Å³).")

    # Hyperpolarizability (if available) - values in 10^-30 esu
    hyperpol = gs.get("hyperpolarizability", {}) or {}
    if hyperpol:
        beta_tot_esu = hyperpol.get("beta_tot_esu")
        beta_mu_esu = hyperpol.get("beta_mu_esu")
        kleinman_score = hyperpol.get("kleinman_score")
        kleinman_applied = hyperpol.get("kleinman_applied")

        if beta_tot_esu is not None:
            beta_tot_30 = beta_tot_esu * 1e30
            parts.append(f"The static hyperpolarizability β{{sub:tot}} is {beta_tot_30:.2f} × 10⁻³⁰ esu.")
        if beta_mu_esu is not None:
            beta_mu_30 = beta_mu_esu * 1e30
            parts.append(f"The dipole-projected hyperpolarizability β{{sub:μ}} is {beta_mu_30:.2f} × 10⁻³⁰ esu.")

        # β'_zzz with Kleinman info and both conventions
        sym_T = hyperpol.get("beta_zzz_aligned_sym_T_esu_30")
        sym_B = hyperpol.get("beta_zzz_aligned_sym_B_esu_30")
        if sym_T is not None and sym_B is not None:
            score_info = ""
            if kleinman_score is not None:
                applied_str = "applied" if kleinman_applied else "not applied"
                score_info = f", Kleinman score ε = {kleinman_score:.3f}, {applied_str}"
            parts.append(
                f"The dipole-aligned hyperpolarizability β'{{sub:zzz}} "
                f"(Kleinman-symmetrised{score_info}): "
                f"{sym_T:.2f} × 10⁻³⁰ esu (T convention) / "
                f"{sym_B:.2f} × 10⁻³⁰ esu (B convention). "
                f"Following Willets et al. (J. Chem. Phys. 97, 7590, 1992): "
                f"the T convention defines μ = μ⁰ + αE + ½β{{sup:T}}E² + … (used by ORCA and most QC codes); "
                f"the B convention defines μ = μ⁰ + αE + β{{sup:B}}E² + … (common in SHG/HRS papers), "
                f"giving β{{sup:B}} = β{{sup:T}}/2. "
                f"Please verify the convention of the experimental reference before comparing."
            )

        # β_HRS with both conventions
        hrs_T = hyperpol.get("beta_HRS_T_esu_30")
        hrs_B = hyperpol.get("beta_HRS_B_esu_30")
        if hrs_T is not None and hrs_B is not None:
            parts.append(
                f"The Hyper-Rayleigh scattering hyperpolarizability β{{sub:HRS}} is "
                f"{hrs_T:.2f} × 10⁻³⁰ esu (T convention) / "
                f"{hrs_B:.2f} × 10⁻³⁰ esu (B convention)."
            )

    if vib_frequencies:
        vib_list = ", ".join(f"{freq:.0f}" for freq in vib_frequencies)
        parts.append(f"The most intense vibrational frequencies are approximately {vib_list} cm⁻¹.")
    if modes:
        parts.append(f"Negative frequencies detected: {negative_freqs}.")

    # Excited states + TDDFT settings from S1
    tddft_settings = (excited.get("S1", {}) or {}).get("tddft_settings", {})
    if tddft_settings:
        tokens = []
        for key in ["nroots", "maxdim", "followiroot"]:
            if key in tddft_settings:
                tokens.append(f"{key.capitalize()}={tddft_settings[key]}")
        settings_str = f" using TDDFT ({', '.join(tokens)})" if tokens else " using TDDFT"
    else:
        settings_str = ""
    if excited:
        state_list = ", ".join(sorted(excited.keys()))
        parts.append(f"In total, {excited_count} excited states were calculated{settings_str}: {state_list}.")
    else:
        parts.append(f"In total, {excited_count} excited states were calculated{settings_str}.")
    if est is not None:
        parts.append(f"The singlet–triplet energy gap ΔEₛₜ(S₁–T₁) is {fmt(est, ' eV')} (absolute difference).")

    # Absorption peaks
    if abs_peaks:
        peak_str = " and ".join(f"{w:.0f} nm" for w in abs_peaks if isinstance(w, (int, float)))
        if peak_str:
            parts.append(f"The most intense absorption peaks (S₀→Sₙ) are at {peak_str}.")

    # Calculate Δ0-0 transitions from optimized state energies (E0 = Energy + ZPE)
    delta00_color_boxes: list[tuple[str, float, tuple[int, int, int]]] = []

    # Extract E0 values (Energy + ZPE) for S0, S1, T1
    s0_energy_eh = gs_opt.get("hartree")
    s0_zpe_eh = (gs.get("thermochemistry", {}) or {}).get("zero_point_energy_hartree")
    s0_e0_eh = (s0_energy_eh + s0_zpe_eh) if (s0_energy_eh is not None and s0_zpe_eh is not None) else None

    s1_opt = (excited.get("S1", {}) or {}).get("optimization", {}) or {}
    s1_thermo = (excited.get("S1", {}) or {}).get("thermochemistry", {}) or {}
    s1_energy_eh = s1_opt.get("hartree")
    s1_zpe_eh = s1_thermo.get("zero_point_energy_hartree")
    s1_e0_eh = (s1_energy_eh + s1_zpe_eh) if (s1_energy_eh is not None and s1_zpe_eh is not None) else None

    t1_opt = (excited.get("T1", {}) or {}).get("optimization", {}) or {}
    t1_thermo = (excited.get("T1", {}) or {}).get("thermochemistry", {}) or {}
    t1_energy_eh = t1_opt.get("hartree")
    t1_zpe_eh = t1_thermo.get("zero_point_energy_hartree")
    t1_e0_eh = (t1_energy_eh + t1_zpe_eh) if (t1_energy_eh is not None and t1_zpe_eh is not None) else None

    # Calculate Δ0-0 transitions in nm (emission: S₁→S₀ fluorescence, T₁→S₀ phosphorescence)
    if s0_e0_eh is not None and s1_e0_eh is not None:
        delta_e_ev = (s1_e0_eh - s0_e0_eh) * HARTREE_TO_EV
        if delta_e_ev > 0:
            wavelength_nm = 1239.84 / delta_e_ev  # eV to nm conversion
            delta00_color_boxes.append(("S₁→S₀", wavelength_nm, _wavelength_to_rgb(wavelength_nm)))

    if s0_e0_eh is not None and t1_e0_eh is not None:
        delta_e_ev = (t1_e0_eh - s0_e0_eh) * HARTREE_TO_EV
        if delta_e_ev > 0:
            wavelength_nm = 1239.84 / delta_e_ev
            delta00_color_boxes.append(("T₁→S₀", wavelength_nm, _wavelength_to_rgb(wavelength_nm)))

    # AFP spectrum wavelengths (absorption/fluorescence/phosphorescence) - TDDFT vertical transitions
    color_boxes: list[tuple[str, float, tuple[int, int, int]]] = []
    if any(v is not None for v in (s0_to_s1_nm, s1_to_s0_nm, t1_to_s0_nm)):
        def fmt_nm(val):
            try:
                return f"{float(val):.0f} nm"
            except Exception:
                return "n/a"

        def fmt_fosc(val):
            try:
                return f"{float(val):.4f}"
            except Exception:
                return "n/a"

        s0_to_s1_fosc = s0_to_s1[0] if s0_to_s1 else None
        s1_to_s0_fosc = s1_to_s0[0] if s1_to_s0 else None
        t1_to_s0_fosc = t1_to_s0[0] if t1_to_s0 else None

        afp_parts = [
            f"S₀→S₁ (absorption): {fmt_nm(s0_to_s1_nm)} (fosc = {fmt_fosc(s0_to_s1_fosc)})",
            f"S₁→S₀ (fluorescence): {fmt_nm(s1_to_s0_nm)} (fosc = {fmt_fosc(s1_to_s0_fosc)})",
            f"T₁→S₀ (phosphorescence): {fmt_nm(t1_to_s0_nm)} (fosc = {fmt_fosc(t1_to_s0_fosc)})",
        ]
        parts.append(f"Transitions (fosc = oscillator strength, transition intensity, dimensionless): {', '.join(afp_parts)}.")

        # Collect color chips for these wavelengths
        for label, wl in [
            ("S₀→S₁", s0_to_s1_nm),
            ("S₁→S₀", s1_to_s0_nm),
            ("T₁→S₀", t1_to_s0_nm),
        ]:
            if wl:
                color_boxes.append((label, wl, _wavelength_to_rgb(float(wl))))

    # Redox potentials / oxidation-reduction context
    if oxidized_states or reduced_states:
        redox_parts = []
        def _step_label(name: str) -> str:
            match = re.search(r"_step_(\d+)", name)
            return f" step {match.group(1)}" if match else ""

        for state_name, state_data in oxidized_states.items():
            opt = state_data.get("optimization", {}) or {}
            charge = opt.get("charge")
            mult = opt.get("multiplicity")
            energy = opt.get("hartree")
            if charge is not None and energy is not None:
                step_info = _step_label(state_name)
                # Try to get OCCUPIER info for this state
                occ_info = occupier_data.get(state_name, {})
                if not occ_info:
                    occ_key = state_name.replace("_step_", "")
                    occ_info = occupier_data.get(occ_key, {})
                preferred_idx = occ_info.get("preferred_index")
                if preferred_idx is not None and occ_info.get("entries"):
                    preferred_entry = next((e for e in occ_info["entries"] if e.get("index") == preferred_idx), None)
                    if preferred_entry:
                        mult = preferred_entry.get("multiplicity", mult)
                        bs_val = preferred_entry.get("BS", "")
                        unpaired_alpha = preferred_entry.get("unpaired_alpha")
                        unpaired_beta = preferred_entry.get("unpaired_beta")
                        spin_cont = preferred_entry.get("spin_contamination")
                        info = f"oxidation{step_info} (charge {charge:+d}, multiplicity {mult}"
                        if bs_val:
                            info += f", BS {bs_val}"
                        if unpaired_alpha is not None and unpaired_beta is not None:
                            info += f", α/β electrons: {unpaired_alpha}/{unpaired_beta}"
                        if spin_cont is not None:
                            info += f", spin contamination: {spin_cont:.3f}"
                        info += ")"
                        redox_parts.append(info)
                    else:
                        redox_parts.append(f"oxidation{step_info} (charge {charge:+d}, multiplicity {mult})")
                else:
                    redox_parts.append(f"oxidation{step_info} (charge {charge:+d}, multiplicity {mult})")

        for state_name, state_data in reduced_states.items():
            opt = state_data.get("optimization", {}) or {}
            charge = opt.get("charge")
            mult = opt.get("multiplicity")
            energy = opt.get("hartree")
            if charge is not None and energy is not None:
                step_info = _step_label(state_name)
                occ_info = occupier_data.get(state_name, {})
                if not occ_info:
                    occ_key = state_name.replace("_step_", "")
                    occ_info = occupier_data.get(occ_key, {})
                preferred_idx = occ_info.get("preferred_index")
                if preferred_idx is not None and occ_info.get("entries"):
                    preferred_entry = next((e for e in occ_info["entries"] if e.get("index") == preferred_idx), None)
                    if preferred_entry:
                        mult = preferred_entry.get("multiplicity", mult)
                        bs_val = preferred_entry.get("BS", "")
                        unpaired_alpha = preferred_entry.get("unpaired_alpha")
                        unpaired_beta = preferred_entry.get("unpaired_beta")
                        spin_cont = preferred_entry.get("spin_contamination")
                        info = f"reduction{step_info} (charge {charge:+d}, multiplicity {mult}"
                        if bs_val:
                            info += f", BS {bs_val}"
                        if unpaired_alpha is not None and unpaired_beta is not None:
                            info += f", α/β electrons: {unpaired_alpha}/{unpaired_beta}"
                        if spin_cont is not None:
                            info += f", spin contamination: {spin_cont:.3f}"
                        info += ")"
                        redox_parts.append(info)
                    else:
                        redox_parts.append(f"reduction{step_info} (charge {charge:+d}, multiplicity {mult})")
                else:
                    redox_parts.append(f"reduction{step_info} (charge {charge:+d}, multiplicity {mult})")

        if redox_parts:
            parts.append(f"Redox calculations were performed for {', '.join(redox_parts)}.")

    if not computed_final and (not redox_potentials_fc or (len(redox_potentials_fc) == 1 and 'E_ref' in redox_potentials_fc)):
        pass

    if not occupier_data:
        pass

    if control_flags.get("imag"):
        # Say what the final structure shows, not what IMAG was asked to do.
        if modes and negative_freqs:
            parts.append(
                f"IMAG was enabled, but {negative_freqs} imaginary "
                f"{'frequency remains' if negative_freqs == 1 else 'frequencies remain'} in the final structure."
            )
        elif modes:
            parts.append("IMAG was enabled; the final structure has no imaginary frequencies.")
        else:
            parts.append("IMAG was enabled.")

    # Add redox potentials (prefer computed values, fallback to DELFIN.txt)
    computed_values = [computed_final.get(k) for k in ["E_red", "E_red_2", "E_red_3", "E_ox", "E_ox_2", "E_ox_3"]]
    has_computed_redox = any(val is not None for val in computed_values)
    if has_computed_redox:
        redox_strs = []
        label_map = {
            "E_red": "E_red1",
            "E_red_2": "E_red2",
            "E_red_3": "E_red3",
            "E_ox": "E_ox1",
            "E_ox_2": "E_ox2",
            "E_ox_3": "E_ox3",
        }
        for key in ['E_red', 'E_red_2', 'E_red_3', 'E_ox', 'E_ox_2', 'E_ox_3']:
            if computed_final.get(key) is not None:
                label = label_map.get(key, key)
                redox_strs.append(f"{label}: {computed_final[key]:.3f} V")
        e_ref = computed_redox.get("E_ref")
        if e_ref is not None and redox_strs:
            redox_strs.append(f"E_ref: {e_ref:.3f} V")
        if redox_strs:
            parts.append(f"Redox potentials (vs. Fc⁺/Fc): {', '.join(redox_strs)}.")
    elif redox_potentials_fc and len(redox_potentials_fc) > 1:
        redox_strs = []
        label_map = {
            "E_red": "E_red1",
            "E_red_2": "E_red2",
            "E_red_3": "E_red3",
            "E_ox": "E_ox1",
            "E_ox_2": "E_ox2",
            "E_ox_3": "E_ox3",
        }
        # Reductions
        for key in ['E_red', 'E_red_2', 'E_red_3']:
            if key in redox_potentials_fc:
                val = redox_potentials_fc[key]
                label = label_map.get(key, key)
                redox_strs.append(f"{label}: {val:.3f} V")
        # Oxidations
        for key in ['E_ox', 'E_ox_2', 'E_ox_3']:
            if key in redox_potentials_fc:
                val = redox_potentials_fc[key]
                label = label_map.get(key, key)
                redox_strs.append(f"{label}: {val:.3f} V")
        # Reference
        if 'E_ref' in redox_potentials_fc:
            redox_strs.append(f"E_ref: {redox_potentials_fc['E_ref']:.3f} V")

        if redox_strs:
            parts.append(f"Redox potentials (vs. Fc⁺/Fc): {', '.join(redox_strs)}.")

    # Calculate ΔFSPE transitions WITHOUT ZPE (electronic energies only)
    delta_fspe_eh = None
    delta_fspe_ev = None
    delta_fspe_color_boxes: list[tuple[str, float, tuple[int, int, int]]] = []

    if s1_e0_eh is not None and t1_e0_eh is not None:
        delta_fspe_eh = s1_e0_eh - t1_e0_eh
        delta_fspe_ev = delta_fspe_eh * HARTREE_TO_EV

    # Calculate ΔFSPE transitions WITHOUT ZPE for visualization
    if s0_energy_eh is not None and s1_energy_eh is not None:
        delta_e_ev = (s1_energy_eh - s0_energy_eh) * HARTREE_TO_EV
        if delta_e_ev > 0:
            wavelength_nm = 1239.84 / delta_e_ev
            delta_fspe_color_boxes.append(("S₁→S₀", wavelength_nm, _wavelength_to_rgb(wavelength_nm)))

    if s0_energy_eh is not None and t1_energy_eh is not None:
        delta_e_ev = (t1_energy_eh - s0_energy_eh) * HARTREE_TO_EV
        if delta_e_ev > 0:
            wavelength_nm = 1239.84 / delta_e_ev
            delta_fspe_color_boxes.append(("T₁→S₀", wavelength_nm, _wavelength_to_rgb(wavelength_nm)))

    return " ".join(parts), color_boxes, delta00_color_boxes, (delta_fspe_eh, delta_fspe_ev, delta_fspe_color_boxes)


def _style_header_row(row) -> None:
    for cell in row.cells:
        for run in cell.paragraphs[0].runs:
            run.font.bold = True


def _format_state_with_subscript(paragraph, state_text: str) -> None:
    """Format state text with subscript numbers (e.g., S₀, S₁, T₁)."""
    import re
    # Match patterns like S0, S1, T1, T2, etc.
    match = re.match(r'([ST])(\d+)', state_text)
    if match:
        letter = match.group(1)
        number = match.group(2)
        # Add letter without bold
        run1 = paragraph.add_run(letter)
        run1.font.bold = False
        # Add number as subscript
        run2 = paragraph.add_run(number)
        run2.font.subscript = True
        run2.font.bold = False
    else:
        # Fallback for non-standard formats
        run = paragraph.add_run(state_text)
        run.font.bold = False


def _format_charge_step_label(paragraph, state_text: str) -> bool:
    """Format redox step labels like ox_step_1/red_step_2 as M^{+1}/M^{-2}."""
    match = re.match(r'^(ox|red)_step_(\d+)$', state_text)
    if not match:
        return False
    sign = "+" if match.group(1) == "ox" else "-"
    step = match.group(2)
    run1 = paragraph.add_run("M")
    run1.font.bold = False
    run2 = paragraph.add_run(f"{sign}{step}")
    run2.font.superscript = True
    run2.font.bold = False
    return True


def _format_m_charge_label(paragraph, charge: Any) -> bool:
    """Format a charge label as M^{+n}/M^{-n}/M^{0}."""
    if charge is None or charge == "":
        return False
    try:
        charge_val = int(charge)
    except Exception:
        return False
    sign = "+" if charge_val > 0 else ""
    run1 = paragraph.add_run("M")
    run1.font.bold = False
    run2 = paragraph.add_run(f"{sign}{charge_val}")
    run2.font.superscript = True
    run2.font.bold = False
    return True


def _add_paragraph_with_subscript(doc: Document, text: str) -> None:
    """Add a paragraph with sub- and superscript formatting.

    Supported markers:
        {sub:text}  →  text rendered as subscript
        {sup:text}  →  text rendered as superscript

    Example: "β{sub:zzz} = β{sup:T}/2" → β with subscript zzz, then = β, then T as superscript, /2 normal.
    """
    import re

    para = doc.add_paragraph()
    # Split by {sub:...} or {sup:...} markers, capturing type and content
    parts = re.split(r'\{(sub|sup):([^}]+)\}', text)
    # parts cycles as: [normal, type, content, normal, type, content, ...]

    script_type = None
    for i, part in enumerate(parts):
        remainder = i % 3
        if remainder == 0:
            if part:
                para.add_run(part)
        elif remainder == 1:
            script_type = part          # 'sub' or 'sup'
        else:
            run = para.add_run(part)
            if script_type == 'sub':
                run.font.subscript = True
            else:
                run.font.superscript = True

    return para


def _add_heading_with_subscript(doc: Document, title: str, level: int = 2) -> None:
    """Add a heading with subscript formatting for state labels (e.g., S₀, T₁)."""
    import re

    heading = doc.add_heading(level=level)

    # Split title by state patterns (S0, S1, T1, etc.)
    parts = re.split(r'([ST]\d+)', title)

    for part in parts:
        if re.match(r'[ST]\d+', part):
            # This is a state label - format with subscript
            match = re.match(r'([ST])(\d+)', part)
            if match:
                letter = match.group(1)
                number = match.group(2)
                run1 = heading.add_run(letter)
                run2 = heading.add_run(number)
                run2.font.subscript = True
        else:
            # Regular text
            heading.add_run(part)


def _format_significant_figures(value, sig_figs: int = 3) -> str:
    """Format a number to specified significant figures."""
    try:
        val = float(value)
        if val == 0:
            return "0.00"
        from math import log10, floor
        return f"{val:.{sig_figs - 1 - int(floor(log10(abs(val))))}f}"
    except (ValueError, TypeError):
        return str(value)


def _format_fixed_decimals(value: Any, decimals: int) -> str:
    """Format a numeric value with a fixed number of decimal places."""
    if value is None:
        return ""
    try:
        return f"{float(value):.{decimals}f}"
    except (TypeError, ValueError):
        return str(value)


def _add_state_table(doc: Document, title: str, states: Dict[str, Any]) -> None:
    if not states:
        return
    heading = doc.add_heading(title, level=2)
    _keep_heading_with_table(heading)
    table = doc.add_table(rows=1, cols=7)
    table.style = "Light Grid Accent 1"
    table.autofit = True
    headers = ["State", "Type", "Charge", "Multiplicity", "Energy (Eh)", "ZPE (Eh)", "E₀ (Eh)"]
    for idx, text in enumerate(headers):
        cell = table.rows[0].cells[idx]
        cell.text = text
    _style_header_row(table.rows[0])

    for state_name, entry in sorted(states.items()):
        opt = entry.get("optimization", {}) or {}
        thermo = entry.get("thermochemistry", {}) or {}
        row = table.add_row().cells

        # Format State with subscript or redox charge notation
        row[0].text = ""
        spin_polarized = bool((entry.get("orbitals") or {}).get("spin_polarized"))
        if state_name == "S0" and spin_polarized and _format_m_charge_label(row[0].paragraphs[0], opt.get("charge")):
            pass
        elif not _format_charge_step_label(row[0].paragraphs[0], state_name):
            _format_state_with_subscript(row[0].paragraphs[0], state_name)

        row[1].text = str(entry.get("_type", ""))
        row[2].text = str(opt.get("charge", ""))
        mult_text = str(opt.get("multiplicity", ""))
        bs_val = entry.get("_bs")
        if bs_val:
            mult_text = f"{mult_text} (BS {bs_val})" if mult_text else f"BS {bs_val}"
        row[3].text = mult_text

        # Energetics overview: show energies with fixed decimals for comparability
        hartree = opt.get("hartree")
        row[4].text = _format_fixed_decimals(hartree, decimals=5) if hartree is not None else ""

        zpe = thermo.get('zero_point_energy_hartree')
        row[5].text = (
            _format_fixed_decimals(zpe, decimals=5)
            if "zero_point_energy_hartree" in thermo
            else ""
        )

        # E₀ = Energy + ZPE (for FSPE calculation)
        if hartree is not None and zpe is not None:
            e0 = hartree + zpe
            row[6].text = _format_fixed_decimals(e0, decimals=5)
        else:
            row[6].text = ""

    _prevent_row_splits(table)


def _format_dominant_orbital_transition(trans: Dict[str, Any]) -> str:
    """Extract and format dominant orbital transition from TDDFT excitations.

    Returns string like "HOMO → LUMO (85%)" or empty string if not available.
    """
    try:
        excitations = trans.get("excitations", [])
        if not excitations:
            return ""

        # Find dominant excitation (highest weight)
        dominant = max(excitations, key=lambda x: x.get("weight", 0))
        weight = dominant.get("weight", 0)
        from_orb = dominant.get("from_orbital")
        to_orb = dominant.get("to_orbital")
        homo_number = trans.get("homo_number")

        if from_orb is None or to_orb is None or homo_number is None:
            return ""

        # Calculate HOMO-n and LUMO+m notation
        # HOMO has index homo_number, LUMO has index homo_number + 1
        from_offset = homo_number - from_orb
        to_offset = to_orb - (homo_number + 1)

        # Format orbital names
        if from_offset == 0:
            from_label = "HOMO"
        elif from_offset > 0:
            from_label = f"HOMO-{from_offset}"
        else:
            from_label = f"LUMO+{-from_offset-1}"

        if to_offset == 0:
            to_label = "LUMO"
        elif to_offset > 0:
            to_label = f"LUMO+{to_offset}"
        else:
            to_label = f"HOMO{to_offset}"

        # Format percentage
        percentage = int(round(weight * 100))

        return f"{from_label} → {to_label} ({percentage}%)"
    except Exception:
        return ""


def _add_transition_table(
    doc: Document,
    title: str,
    transitions: list[Dict[str, Any]],
    limit: int | None = None,
) -> None:
    if not transitions:
        return
    _add_heading_with_subscript(doc, title, level=3)
    table = doc.add_table(rows=1, cols=5)
    table.autofit = True
    table.style = "Light Grid Accent 1"
    headers = ["Transition", "Energy (eV)", "Wavelength (nm)", "fosc", "Dominant Excitation"]
    for idx, text in enumerate(headers):
        cell = table.rows[0].cells[idx]
        cell.text = text
    _style_header_row(table.rows[0])

    def _wl_nm(entry: Dict[str, Any]) -> float:
        try:
            return float(entry.get("wavelength_nm", float("inf")))
        except Exception:
            return float("inf")

    # Sort by wavelength (nm) descending - longest wavelength (lowest energy) first
    sorted_transitions = sorted(transitions, key=_wl_nm, reverse=True)
    max_items = len(sorted_transitions) if limit is None else limit
    for trans in sorted_transitions[:max_items]:
        row = table.add_row().cells

        # Format transition with arrow: "S₀ → T₁"
        from_state = _translate_state(trans.get("from_state", ""))
        to_state = _translate_state(trans.get("to_state", ""))
        row[0].text = ""  # Clear default text
        para = row[0].paragraphs[0]
        _format_state_with_subscript(para, from_state)
        para.add_run(" → ")
        _format_state_with_subscript(para, to_state)

        # Format numeric values with 3 significant figures
        energy = trans.get('energy_eV', '')
        row[1].text = _format_significant_figures(energy) if energy != '' else ''

        wavelength = trans.get('wavelength_nm', '')
        row[2].text = _format_significant_figures(wavelength) if wavelength != '' else ''

        fosc = trans.get('oscillator_strength', '')
        row[3].text = _format_significant_figures(fosc) if fosc != '' else ''

        # Add dominant orbital transition
        orbital_trans = _format_dominant_orbital_transition(trans)
        row[4].text = orbital_trans

    _prevent_row_splits(table)


def _add_rate_table(doc: Document, title: str, entries: Dict[str, Any], project_dir: Optional[Path] = None, show_color_chips: bool = False, show_isc_columns: bool = False) -> None:
    if not entries:
        return
    heading = doc.add_heading(title, level=2)
    _keep_heading_with_table(heading)

    # Determine columns: ISC needs SOC/FC/HT, radiative processes need color chips
    if show_isc_columns:
        # ISC table: include SOC, FC, HT
        headers = ["Transition", "Rate (s⁻¹)", "Temperature (K)", "Δ0-0 (cm⁻¹)", "SOC (cm⁻¹)", "FC (%)", "HT (%)"]
        num_cols = 7
    elif show_color_chips:
        # Fluorescence/Phosphorescence: include wavelength color, no SOC/FC/HT
        headers = ["Transition", "Rate (s⁻¹)", "Temperature (K)", "Δ0-0 (cm⁻¹)", "Δ0-0 (nm)"]
        num_cols = 5
    else:
        # Internal conversion: minimal columns
        headers = ["Transition", "Rate (s⁻¹)", "Temperature (K)", "Δ0-0 (cm⁻¹)"]
        num_cols = 4

    table = doc.add_table(rows=1, cols=num_cols)
    table.autofit = True
    table.style = "Light Grid Accent 1"

    for idx, text in enumerate(headers):
        cell = table.rows[0].cells[idx]
        cell.text = text
    _style_header_row(table.rows[0])

    def _fmt_sci(val) -> str:
        try:
            return f"{float(val):.3e}"
        except Exception:
            return str(val) if val is not None else ""

    def _format_soc(rec: Dict[str, Any]) -> str:
        re_part = rec.get("soc_re_cm1")
        im_part = rec.get("soc_im_cm1")
        if re_part is None and im_part is None:
            return ""
        if re_part is not None and im_part is not None:
            return f"{_fmt_sci(re_part)}+i{_fmt_sci(im_part)}"
        if re_part is not None:
            return _fmt_sci(re_part)
        return f"i{_fmt_sci(im_part)}"

    not_results: list[tuple[str, str]] = []

    def _add_row(label: str, rec: Dict[str, Any]) -> None:
        row = table.add_row().cells
        row[0].text = label
        rate_val = rec.get("rate_s1") or rec.get("total_rate_s1") or rec.get("rate")
        row[1].text = _fmt_sci(rate_val) if rate_val is not None else ""
        if rec.get("problem"):
            # the number stays visible, but not as a result
            row[1].text = (row[1].text + " (not a result*)").strip()
            not_results.append((label, str(rec["problem"])))
        row[2].text = str(rec.get("temperature_K", ""))

        # Δ0-0 column
        delta_E_cm1 = rec.get("delta_E_cm1")
        row[3].text = str(delta_E_cm1) if delta_E_cm1 is not None else ""

        if show_isc_columns:
            # ISC table: show SOC, FC, HT
            row[4].text = _format_soc(rec)
            row[5].text = str(rec.get("fc_percent", ""))
            row[6].text = str(rec.get("ht_percent", ""))
        elif show_color_chips:
            # Fluorescence/Phosphorescence: show wavelength with color
            if delta_E_cm1 is not None:
                try:
                    wavelength_nm = 1e7 / float(delta_E_cm1)  # Convert cm⁻¹ to nm
                    r, g, b = _wavelength_to_rgb(wavelength_nm)

                    paragraph = row[4].paragraphs[0]

                    # Try to render color chip image (like transition colors)
                    if project_dir:
                        chip_path = _render_color_chip((r, g, b), project_dir, f"{label}_{wavelength_nm:.0f}nm")
                        if chip_path and chip_path.exists():
                            run_img = paragraph.add_run()
                            run_img.add_picture(str(chip_path), width=Inches(0.25))
                        else:
                            # Fallback: colored box symbol
                            run_box = paragraph.add_run("■")
                            run_box.font.color.rgb = RGBColor(r, g, b)
                            run_box.font.bold = True
                    else:
                        # No project_dir: use colored symbol
                        run_box = paragraph.add_run("■")
                        run_box.font.color.rgb = RGBColor(r, g, b)
                        run_box.font.bold = True

                    # Add wavelength text after the image/symbol
                    run_nm = paragraph.add_run(f" {wavelength_nm:.1f} nm")
                except (ValueError, ZeroDivisionError, TypeError):
                    row[4].text = ""
            else:
                row[4].text = ""
        # else: Internal conversion - no additional columns

    for name, record in sorted(entries.items()):
        ms_comps = record.get("ms_components", {})
        if ms_comps:
            ms_rec_list = []
            for ms_key, ms_rec in sorted(ms_comps.items()):
                pretty = {
                    "ms_0": "Ms=0",
                    "ms_p1": "Ms=+1",
                    "ms_m1": "Ms=-1",
                }.get(ms_key, ms_key.replace("_", "="))
                _add_row(f"{name} ({pretty})", ms_rec)
                ms_rec_list.append(ms_rec)
            # Add total if available
            total_rate = record.get("total_rate_s1") or record.get("rate_s1")
            if total_rate is not None:
                total_rec = {"total_rate_s1": total_rate}
                if record.get("problem") or any(r.get("problem") for r in ms_rec_list):
                    total_rec["problem"] = record.get("problem") or next(
                        r["problem"] for r in ms_rec_list if r.get("problem"))
                if ms_rec_list:
                    sample = ms_rec_list[0]
                    for key in ["temperature_K", "delta_E_cm1"]:
                        if sample.get(key) is not None:
                            total_rec[key] = sample.get(key)
                _add_row(f"{name} (total)", total_rec)
        else:
            _add_row(name, record)

    _prevent_row_splits(table)
    for label, problem in dict(not_results).items():
        note = doc.add_paragraph()
        note.add_run(f"* {label}: ").bold = True
        note.add_run(problem)


def _extract_frontier_orbitals(orbital_data: Optional[Dict[str, Any]]) -> list[tuple[str, str, str, str]]:
    """Extract MO window around SOMO/HOMO from orbital data.

    Returns:
        List of tuples (MO, Occupancy, Energy, Orbital).
    """
    if not orbital_data:
        return []

    window = orbital_data.get("mo_window") or []
    if not window:
        return []

    rows = []
    for entry in window:
        idx = entry.get("index")
        spin = entry.get("spin")
        label = entry.get("label")
        occ = entry.get("occupancy")
        energy_ev = entry.get("energy_eV")
        if idx is None:
            continue
        if label:
            mo_label = label
        else:
            mo_label = f"MO {idx}"
            if spin:
                mo_label = f"{mo_label} ({spin})"
        occ_str = "n/a" if occ is None else f"{occ:.2f}"
        energy_str = "n/a" if energy_ev is None else f"{energy_ev:.4f}"
        rows.append((mo_label, occ_str, energy_str, ""))

    return rows


def _add_frontier_orbital_table(doc: Document, orbital_data: Optional[Dict[str, Any]], mo_pngs: Dict[str, Path] | None = None) -> None:
    """Add table showing MO energies around SOMO/HOMO with MO visualizations."""
    rows = _extract_frontier_orbitals(orbital_data)
    if not rows:
        return

    heading = doc.add_heading("Frontier Orbital Energies", level=2)
    _keep_heading_with_table(heading)
    table = doc.add_table(rows=1, cols=4)
    table.style = "Light Grid Accent 1"
    table.autofit = True

    # Header row
    headers = ["MO", "Occupancy", "Energy (eV)", "Orbital"]
    for idx, text in enumerate(headers):
        cell = table.rows[0].cells[idx]
        cell.text = text
    _style_header_row(table.rows[0])

    # Data rows
    for label, occupancy, energy, orbital in rows:
        row_cells = table.add_row().cells
        row_cells[0].text = label
        row_cells[1].text = occupancy
        row_cells[2].text = energy

        # Add MO image if available
        if mo_pngs and label in mo_pngs:
            mo_png = mo_pngs[label]
            if mo_png.exists():
                paragraph = row_cells[3].paragraphs[0]
                run = paragraph.add_run()
                run.add_picture(str(mo_png), width=Inches(2.0))
            else:
                row_cells[3].text = orbital
        else:
            row_cells[3].text = orbital

    _prevent_row_splits(table)


def _create_energy_level_plot(data: Dict[str, Any], output_path: Path) -> Optional[Path]:
    """Create energy level diagram for S, T, oxidized and reduced states.

    Args:
        data: DELFIN data dictionary
        output_path: Path to save the PNG plot

    Returns:
        Path to saved plot or None if creation failed
    """
    # ========== SWITCH FOR E0 AND U DISPLAY ==========
    # True: Shows E0 (FSPE+ZPE) and U (Total thermal energy) in addition to S/T
    # False: Shows only S and T with ISC/rISC/IC rates
    SHOW_E0_AND_U = False
    # =================================================

    # ========== SWITCH FOR BIDIRECTIONAL ARROW OFFSET ==========
    # Vertical offset between forward and reverse arrows for bidirectional transitions
    # (e.g., S1→T1 and T1→S1). Default was 0.003. Smaller values bring arrows closer.
    BIDIRECTIONAL_ARROW_OFFSET = 0.0015
    # ===========================================================

    try:
        import matplotlib.pyplot as plt
        import matplotlib
        matplotlib.use('Agg')  # Non-interactive backend
    except ImportError:
        logger.warning("matplotlib not available; skipping energy level plot")
        return None

    # Extract S and T states with their energies (FSPE) and optionally E0 and U.
    # Transitions (ISC/rISC/IC) are drawn using FSPE to keep a consistent reference.
    # E0 = E_el + ZPE (0 K internal energy); U = ORCA "Total thermal energy" (includes ZPE + thermal corrections).
    s_states = []  # (name, fspe, e0_or_none, u_or_none)
    t_states = []
    state_energy_map = {}  # For transition drawing: {state_name: fspe}

    # Ground state S0
    gs = data.get("ground_state_S0", {}) or {}
    if gs:
        opt = gs.get("optimization", {}) or {}
        thermo = gs.get("thermochemistry", {}) or {}
        hartree = opt.get("hartree")
        zpe = thermo.get("zero_point_energy_hartree")
        total_u = thermo.get("total_thermal_energy_hartree")
        if hartree is not None:
            fspe = float(hartree)
            e0 = fspe + zpe if zpe is not None else None
            u_val = float(total_u) if total_u is not None else None
            s_states.append(("S0", fspe, e0, u_val))
            state_energy_map["S0"] = fspe

    # Excited states
    excited = data.get("excited_states", {}) or {}
    for state_name, entry in excited.items():
        if not (state_name.startswith("S") or state_name.startswith("T")):
            continue
        opt = entry.get("optimization", {}) or {}
        thermo = entry.get("thermochemistry", {}) or {}
        hartree = opt.get("hartree")
        zpe = thermo.get("zero_point_energy_hartree")
        total_u = thermo.get("total_thermal_energy_hartree")
        if hartree is not None:
            fspe = float(hartree)
            e0 = fspe + zpe if zpe is not None else None
            u_val = float(total_u) if total_u is not None else None
            if state_name.startswith("S"):
                s_states.append((state_name, fspe, e0, u_val))
            elif state_name.startswith("T"):
                t_states.append((state_name, fspe, e0, u_val))
            state_energy_map[state_name] = fspe

    if not s_states and not t_states:
        logger.warning("No S or T states found for energy level plot")
        return None

    # Sort by energy
    s_states.sort(key=lambda x: x[1])
    t_states.sort(key=lambda x: x[1])

    # Create plot with variable width based on number of lanes
    num_lanes = sum([1 if s_states else 0, 1 if t_states else 0])
    fig_width = 4 + num_lanes * 2
    fig, ax = plt.subplots(figsize=(fig_width, 6))

    # Define x positions for the lanes
    lane_spacing = 1.2
    current_x = 1.0
    lane_positions = {}
    lane_labels = {}

    if s_states:
        lane_positions['S'] = current_x
        lane_labels['S'] = "Singlet States"
        current_x += lane_spacing
    if t_states:
        lane_positions['T'] = current_x
        lane_labels['T'] = "Triplet States"

    line_width = 0.3

    def _format_state_math(state_name: str) -> str:
        """Format 'S0'/'T1' into LaTeX math like 'S_{0}'/'T_{1}'."""
        state = str(state_name).strip().upper()
        if not state:
            return state
        head = state[0]
        tail = state[1:]
        if head in ("S", "T") and tail.isdigit():
            return f"{head}_{{{tail}}}"
        return state

    def _avoid_label_overlap(states_list, x_pos):
        """Adjust label positions to avoid overlap by placing them side-by-side.

        states_list now contains tuples of (name, fspe, e0_or_none, u_or_none).
        Returns: (x_offsets, y_offsets) tuples for each state
        """
        # Group states that are very close in energy (within 0.005 Eh ~0.14 eV)
        overlap_threshold = 0.005
        x_offsets = []
        y_offsets = []
        overlap_groups = []
        current_group = []

        # Group overlapping states - use FSPE (index 1) for comparison
        for i, state_tuple in enumerate(states_list):
            energy = state_tuple[1]  # FSPE is at index 1
            if not current_group:
                current_group = [i]
            else:
                # Check if this state overlaps with the last one in current group
                prev_idx = current_group[-1]
                prev_energy = states_list[prev_idx][1]
                if abs(energy - prev_energy) < overlap_threshold:
                    current_group.append(i)
                else:
                    # Start a new group
                    overlap_groups.append(current_group)
                    current_group = [i]

        if current_group:
            overlap_groups.append(current_group)

        # Assign offsets: for groups with multiple states, stagger them horizontally
        for group in overlap_groups:
            if len(group) == 1:
                x_offsets.append(0)
                y_offsets.append(0)
            else:
                # Stagger labels horizontally for overlapping states
                # All offsets positive so labels move away from energy lines
                for j, idx in enumerate(group):
                    # Horizontal offset: spread them progressively further away
                    x_offset = j * 0.08  # All positive = move away from line
                    x_offsets.append(x_offset)
                    y_offsets.append(0)  # No vertical offset

        return x_offsets, y_offsets

    # Plot S states
    if s_states:
        s_x = lane_positions['S']
        x_offsets, y_offsets = _avoid_label_overlap(s_states, s_x)
        for idx, (state_name, fspe, e0, u_val) in enumerate(s_states):
            # Plot FSPE (dark)
            ax.plot(
                [s_x - line_width, s_x + line_width],
                [fspe, fspe],
                'b-',
                linewidth=2,
                label='FSPE' if idx == 0 else "",
            )
            # Plot E0 (FSPE+ZPE) as a light line (labeled) - only if SHOW_E0_AND_U is enabled
            if SHOW_E0_AND_U and e0 is not None:
                ax.plot(
                    [s_x - line_width, s_x + line_width],
                    [e0, e0],
                    'b-',
                    linewidth=2,
                    alpha=0.35,
                )
                ax.text(
                    s_x - line_width - 0.05,
                    e0,
                    f"$E_0({_format_state_math(state_name)})$",
                    va='center',
                    fontsize=7,
                    ha='right',
                    alpha=0.65,
                )
            # Plot U (ORCA total thermal energy at 298 K) as a very light dotted line - only if SHOW_E0_AND_U is enabled
            if SHOW_E0_AND_U and u_val is not None:
                ax.plot(
                    [s_x - line_width, s_x + line_width],
                    [u_val, u_val],
                    color='b',
                    linewidth=1.6,
                    alpha=0.25,
                    linestyle=':',
                )
                ax.text(
                    s_x - line_width - 0.05,
                    u_val,
                    f"$U({_format_state_math(state_name)})$",
                    va='center',
                    fontsize=7,
                    ha='right',
                    alpha=0.55,
                )
            # Format FSPE label with subscript
            label = state_name.replace("S", "$S_").replace("0", "{0}") \
                              .replace("1", "{1}").replace("2", "{2}") \
                              .replace("3", "{3}").replace("4", "{4}") \
                              .replace("5", "{5}").replace("6", "{6}") + "$"
            # Place FSPE state labels close to the line (left side) with horizontal offset if overlapping
            x_label = s_x - line_width - 0.05 - x_offsets[idx]
            y_label = fspe
            ax.text(x_label, y_label, label, va='center', fontsize=10, ha='right')

    # Plot T states
    if t_states:
        t_x = lane_positions['T']
        x_offsets, y_offsets = _avoid_label_overlap(t_states, t_x)
        for idx, (state_name, fspe, e0, u_val) in enumerate(t_states):
            # Plot FSPE (dark)
            ax.plot([t_x - line_width, t_x + line_width], [fspe, fspe], 'r-', linewidth=2)
            # Plot E0 (FSPE+ZPE) as a light line (labeled) - only if SHOW_E0_AND_U is enabled
            if SHOW_E0_AND_U and e0 is not None:
                ax.plot(
                    [t_x - line_width, t_x + line_width],
                    [e0, e0],
                    'r-',
                    linewidth=2,
                    alpha=0.35,
                )
                ax.text(
                    t_x - line_width - 0.05,
                    e0,
                    f"$E_0({_format_state_math(state_name)})$",
                    va='center',
                    fontsize=7,
                    ha='right',
                    alpha=0.65,
                )
            # Plot U (ORCA total thermal energy at 298 K) as a very light dotted line - only if SHOW_E0_AND_U is enabled
            if SHOW_E0_AND_U and u_val is not None:
                ax.plot(
                    [t_x - line_width, t_x + line_width],
                    [u_val, u_val],
                    color='r',
                    linewidth=1.6,
                    alpha=0.25,
                    linestyle=':',
                )
                ax.text(
                    t_x - line_width - 0.05,
                    u_val,
                    f"$U({_format_state_math(state_name)})$",
                    va='center',
                    fontsize=7,
                    ha='right',
                    alpha=0.55,
                )
            # Format FSPE label with subscript
            label = state_name.replace("T", "$T_").replace("1", "{1}") \
                              .replace("2", "{2}").replace("3", "{3}") \
                              .replace("4", "{4}").replace("5", "{5}") \
                              .replace("6", "{6}") + "$"
            # Place FSPE state labels close to the line (right side) with horizontal offset if overlapping
            x_label = t_x + line_width + 0.05 + x_offsets[idx]
            y_label = fspe
            ax.text(x_label, y_label, label, va='center', fontsize=10, ha='left')

    # Plot ISC and rISC arrows
    isc_data = data.get("intersystem_crossing", {}) or {}
    ic_data = data.get("internal_conversion", {}) or {}
    fluor_data = data.get("fluorescence_rates", {}) or {}
    phosp_data = data.get("phosphorescence_rates", {}) or {}

    def _parse_transition(key: str):
        """Parse transition key like 'S1_T1', 'S1>T1', or 'S1>T1(Ms=0)'."""
        # Remove Ms specification if present
        base_key = key.split('(')[0] if '(' in key else key
        # Try both '_' and '>' as separators
        if '_' in base_key:
            parts = base_key.split('_')
        elif '>' in base_key:
            parts = base_key.split('>')
        else:
            return None, None
        if len(parts) != 2:
            return None, None
        return parts[0].strip(), parts[1].strip()

    def _get_rate_value(rec: Dict[str, Any]) -> Optional[float]:
        """Best-effort extraction of a transition rate for labeling."""
        for k in ("total_rate_s1", "rate_s1", "rate_mean_s1", "rate"):
            val = rec.get(k)
            if val is not None:
                try:
                    return float(val)
                except Exception:
                    return None
        return None

    # Different colors for each transition
    transition_colors = ['green', 'purple', 'orange', 'brown', 'olive', 'cyan', 'magenta', 'pink']

    # Detect bidirectional transitions to offset them
    bidirectional = set()
    for trans_key in isc_data.keys():
        init_s, final_s = _parse_transition(trans_key)
        if init_s and final_s:
            reverse_key = f"{final_s}_{init_s}"
            if reverse_key in isc_data:
                # Store as sorted tuple to avoid duplicates
                pair = tuple(sorted([trans_key, reverse_key]))
                bidirectional.add(pair)

    drawn_arrows = set()  # Avoid duplicate arrows
    color_idx = 0
    rate_labels = []  # Collect rate labels for top-right display

    for trans_key, trans_data in isc_data.items():
        init_state, final_state = _parse_transition(trans_key)
        if not init_state or not final_state:
            continue

        rate = _get_rate_value(trans_data)
        if rate is None:
            continue

        # IMPORTANT: Only draw arrows between states that actually exist in the diagram
        init_energy = state_energy_map.get(init_state)
        final_energy = state_energy_map.get(final_state)
        if init_energy is None or final_energy is None:
            logger.warning(
                "Skipping %s: state not in diagram (init=%s exists=%s, final=%s exists=%s)",
                trans_key,
                init_state,
                init_energy is not None,
                final_state,
                final_energy is not None,
            )
            continue

        # Determine if ISC (S>T) or rISC (T>S)
        is_risc = init_state.startswith('T') and final_state.startswith('S')
        trans_type = 'rISC' if is_risc else 'ISC'

        # Get lane positions - always connect singlet (right) to triplet (left)
        init_lane = 'S' if init_state.startswith('S') else 'T'
        final_lane = 'S' if final_state.startswith('S') else 'T'

        if init_lane not in lane_positions or final_lane not in lane_positions:
            continue

        # Always draw from singlet (right side) to triplet (left side)
        if 'S' in lane_positions and 'T' in lane_positions:
            x1 = lane_positions['S'] + line_width  # Right side of singlet
            x2 = lane_positions['T'] - line_width  # Left side of triplet
        else:
            x1 = lane_positions[init_lane] + line_width
            x2 = lane_positions[final_lane] - line_width

        # Avoid duplicate arrows
        arrow_key = f"{init_state}_{final_state}"
        if arrow_key in drawn_arrows:
            continue
        drawn_arrows.add(arrow_key)

        # Assign unique color to each transition
        color = transition_colors[color_idx % len(transition_colors)]
        color_idx += 1

        # Check if this is part of a bidirectional pair and apply offset
        reverse_key = f"{final_state}_{init_state}"
        is_bidirectional = any(trans_key in pair and reverse_key in pair for pair in bidirectional)

        # Apply vertical offset for bidirectional arrows
        y_offset = 0.0
        if is_bidirectional:
            # Offset one direction up, the other down
            if trans_key < reverse_key:  # Consistent ordering
                y_offset = BIDIRECTIONAL_ARROW_OFFSET  # Offset up
            else:
                y_offset = -BIDIRECTIONAL_ARROW_OFFSET  # Offset down

        # Draw arrow with correct energy positions
        if is_risc:
            # rISC: T->S, arrow from triplet state to singlet state
            # x2 = triplet side, x1 = singlet side
            # Start at init_state (T) energy on triplet side, end at final_state (S) energy on singlet side
            ax.annotate('', xy=(x1, final_energy + y_offset), xytext=(x2, init_energy + y_offset),
                       arrowprops=dict(arrowstyle='->', color=color, lw=1.5, alpha=0.6))
        else:
            # ISC: S->T, arrow from singlet state to triplet state
            # x1 = singlet side, x2 = triplet side
            # Start at init_state (S) energy on singlet side, end at final_state (T) energy on triplet side
            ax.annotate('', xy=(x2, final_energy + y_offset), xytext=(x1, init_energy + y_offset),
                       arrowprops=dict(arrowstyle='->', color=color, lw=1.5, alpha=0.6))

        # Collect rate label for top-right display
        # Format: k(ISC, S1→T1) = 5.2e+06 s⁻¹
        label_text = f"$k$({trans_type}, ${init_state}$→${final_state}$) = {rate:.1e} s$^{{-1}}$"
        rate_labels.append((label_text, color))

    # Plot IC (internal conversion) connectors within the same multiplicity lane (S->S, T->T)
    ic_bidirectional = set()
    for trans_key in ic_data.keys():
        init_s, final_s = _parse_transition(trans_key)
        if init_s and final_s:
            reverse_key = f"{final_s}_{init_s}"
            if reverse_key in ic_data:
                pair = tuple(sorted([trans_key, reverse_key]))
                ic_bidirectional.add(pair)

    for trans_key, trans_data in ic_data.items():
        init_state, final_state = _parse_transition(trans_key)
        if not init_state or not final_state:
            continue

        rate = _get_rate_value(trans_data)
        if rate is None:
            continue

        # Only draw arrows between states that exist in the diagram
        init_energy = state_energy_map.get(init_state)
        final_energy = state_energy_map.get(final_state)
        if init_energy is None or final_energy is None:
            logger.warning(
                "Skipping IC %s: state not in diagram (init=%s exists=%s, final=%s exists=%s)",
                trans_key,
                init_state,
                init_energy is not None,
                final_state,
                final_energy is not None,
            )
            continue

        # IC should stay within the same lane; skip cross-lane pairs just in case
        init_lane = 'S' if init_state.startswith('S') else 'T' if init_state.startswith('T') else None
        final_lane = 'S' if final_state.startswith('S') else 'T' if final_state.startswith('T') else None
        if init_lane is None or final_lane is None or init_lane != final_lane:
            continue
        if init_lane not in lane_positions:
            continue

        # Avoid duplicate arrows
        arrow_key = f"IC_{init_state}_{final_state}"
        if arrow_key in drawn_arrows:
            continue
        drawn_arrows.add(arrow_key)

        # Assign unique color to each IC transition
        color = transition_colors[color_idx % len(transition_colors)]
        color_idx += 1

        # If bidirectional, offset slightly in x so both are visible, but keep them centered on the lane
        reverse_key = f"{final_state}_{init_state}"
        is_bidirectional = any(trans_key in pair and reverse_key in pair for pair in ic_bidirectional)
        x_offset = 0.0
        if is_bidirectional:
            x_offset = 0.04 if trans_key < reverse_key else -0.04

        # Connect the two level bars in the middle of the lane
        x_mid = lane_positions[init_lane] + x_offset
        ax.annotate(
            '',
            xy=(x_mid, final_energy),
            xytext=(x_mid, init_energy),
            arrowprops=dict(arrowstyle='->', color=color, lw=1.5, alpha=0.6, linestyle='--'),
        )

        # Collect rate label for top-right display (append under ISC/rISC)
        label_text = f"$k$(IC, ${init_state}$→${final_state}$) = {rate:.1e} s$^{{-1}}$"
        rate_labels.append((label_text, color))

    # Plot fluorescence (radiative) as dashed arrows within the singlet lane.
    for trans_key, trans_data in fluor_data.items():
        init_state, final_state = _parse_transition(trans_key)
        if not init_state or not final_state:
            continue

        rate = _get_rate_value(trans_data)
        if rate is None:
            continue

        init_energy = state_energy_map.get(init_state)
        final_energy = state_energy_map.get(final_state)
        if init_energy is None or final_energy is None:
            logger.warning(
                "Skipping fluorescence %s: state not in diagram (init=%s exists=%s, final=%s exists=%s)",
                trans_key,
                init_state,
                init_energy is not None,
                final_state,
                final_energy is not None,
            )
            continue

        if not (init_state.startswith("S") and final_state.startswith("S")):
            continue
        if "S" not in lane_positions:
            continue

        arrow_key = f"FLUOR_{init_state}_{final_state}"
        if arrow_key in drawn_arrows:
            continue
        drawn_arrows.add(arrow_key)

        color = transition_colors[color_idx % len(transition_colors)]
        color_idx += 1

        x_mid = lane_positions["S"]
        ax.annotate(
            '',
            xy=(x_mid, final_energy),
            xytext=(x_mid, init_energy),
            arrowprops=dict(arrowstyle='->', color=color, lw=1.7, alpha=0.7, linestyle='--'),
        )

        label_text = f"$k$(Fluor, ${init_state}$→${final_state}$) = {rate:.1e} s$^{{-1}}$"
        rate_labels.append((label_text, color))

    # Plot phosphorescence (radiative) as dashed arrows from triplet to singlet.
    for trans_key, trans_data in phosp_data.items():
        init_state, final_state = _parse_transition(trans_key)
        if not init_state or not final_state:
            continue

        rate = _get_rate_value(trans_data)
        if rate is None:
            continue

        init_energy = state_energy_map.get(init_state)
        final_energy = state_energy_map.get(final_state)
        if init_energy is None or final_energy is None:
            logger.warning(
                "Skipping phosphorescence %s: state not in diagram (init=%s exists=%s, final=%s exists=%s)",
                trans_key,
                init_state,
                init_energy is not None,
                final_state,
                final_energy is not None,
            )
            continue

        if not (init_state.startswith("T") and final_state.startswith("S")):
            continue
        if "S" not in lane_positions or "T" not in lane_positions:
            continue

        arrow_key = f"PHOSP_{init_state}_{final_state}"
        if arrow_key in drawn_arrows:
            continue
        drawn_arrows.add(arrow_key)

        color = transition_colors[color_idx % len(transition_colors)]
        color_idx += 1

        x_s = lane_positions["S"] + line_width
        x_t = lane_positions["T"] - line_width
        ax.annotate(
            '',
            xy=(x_s, final_energy),
            xytext=(x_t, init_energy),
            arrowprops=dict(arrowstyle='->', color=color, lw=1.7, alpha=0.7, linestyle='--'),
        )

        label_text = f"$k$(Phosp, ${init_state}$→${final_state}$) = {rate:.1e} s$^{{-1}}$"
        rate_labels.append((label_text, color))

    # Display rate constants in top-right corner (in axes coordinates to avoid overlap)
    if rate_labels:
        y_start = 0.95  # Start at 95% from bottom (near top)

        for i, (label_text, color) in enumerate(rate_labels):
            y_pos = y_start - i * 0.08  # Stack vertically
            ax.text(1.15, y_pos, label_text, transform=ax.transAxes,
                   fontsize=7, ha='right', va='top',
                   bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.85, edgecolor=color))

    # Styling
    ax.set_xlim(0.3, current_x + 0.8)
    ax.set_ylabel("Energy (Eh)", fontsize=12)

    # Set x-ticks for all lanes
    xtick_positions = [lane_positions[k] for k in sorted(lane_positions.keys(),
                                                          key=lambda x: lane_positions[x])]
    xtick_labels = [lane_labels[k] for k in sorted(lane_positions.keys(),
                                                     key=lambda x: lane_positions[x])]
    ax.set_xticks(xtick_positions)
    ax.set_xticklabels(xtick_labels, fontsize=11)
    ax.tick_params(axis='both', labelsize=11)

    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # Legend removed - each ISC/rISC transition has its own color and label

    ax.set_title(
        "Energy Level Diagram (Optimized State Energies with ISC/rISC/IC/radiative rates)",
        fontsize=14,
        fontweight='bold',
        pad=24,
    )
    plt.tight_layout(pad=2.5)  # Add padding to prevent title overlap with y-axis labels

    # Save plot
    try:
        plt.savefig(str(output_path), dpi=300, bbox_inches='tight')
        plt.close(fig)
        logger.info(f"Energy level plot saved to {output_path}")
        return output_path
    except Exception as exc:
        logger.error(f"Failed to save energy level plot: {exc}")
        plt.close(fig)
        return None


def _create_vertical_excitation_plot(data: Dict[str, Any], output_path: Path) -> Optional[Path]:
    """Create vertical excitation energy diagram with separate lanes for S0, S1, T1.

    This shows all vertical excitation energies (from TDDFT) for each state on its own axis.

    Args:
        data: DELFIN data dictionary
        output_path: Path to save the PNG plot

    Returns:
        Path to saved plot or None if creation failed
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib
        matplotlib.use('Agg')  # Non-interactive backend
    except ImportError:
        logger.warning("matplotlib not available; skipping vertical excitation plot")
        return None

    # Collect transitions for S0, S1, T1
    # Structure: state_name -> list of (from_state, to_state, energy_eV)
    transitions_data = {}

    # S0 absorption transitions
    gs = data.get("ground_state_S0", {}) or {}
    s0_abs = (gs.get("tddft_absorption") or {}).get("transitions", []) or []
    s0_transitions = []
    for t in s0_abs:
        from_state = _translate_state(t.get("from_state", ""))
        to_state = _translate_state(t.get("to_state", ""))
        energy_ev = t.get("energy_eV")
        if energy_ev is not None:
            s0_transitions.append((from_state, to_state, float(energy_ev)))
    if s0_transitions:
        transitions_data["S0"] = s0_transitions

    # S1 and T1 transitions
    excited = data.get("excited_states", {}) or {}
    for state_name in ["S1", "T1"]:
        state_data = excited.get(state_name, {}) or {}
        transitions = (state_data.get("tddft_from_geometry") or {}).get("transitions", []) or []
        state_transitions = []
        for t in transitions:
            from_state = _translate_state(t.get("from_state", ""))
            to_state = _translate_state(t.get("to_state", ""))
            energy_ev = t.get("energy_eV")
            if energy_ev is not None:
                state_transitions.append((from_state, to_state, float(energy_ev)))
        if state_transitions:
            transitions_data[state_name] = state_transitions

    if not transitions_data:
        logger.warning("No vertical excitation data found for S0, S1, or T1")
        return None

    # Create plot with lanes for each state
    num_lanes = len(transitions_data)
    fig_width = 4 + num_lanes * 2.5
    fig, ax = plt.subplots(figsize=(fig_width, 6))

    # Define x positions for lanes
    lane_spacing = 1.5
    current_x = 1.0
    lane_positions = {}
    lane_labels = {}
    lane_colors = {
        "S0": "blue",
        "S1": "green",
        "T1": "red"
    }

    for state in ["S0", "S1", "T1"]:
        if state in transitions_data:
            lane_positions[state] = current_x
            lane_labels[state] = f"{state} Geometry"
            current_x += lane_spacing

    line_width = 0.3

    # Plot transitions for each state
    min_energy = None
    max_energy = None
    max_label_y = None
    for state, x_pos in lane_positions.items():
        transitions = transitions_data[state]
        # Sort by energy
        transitions.sort(key=lambda x: x[2])
        color = lane_colors.get(state, "gray")

        label_gap = 0.15  # eV gap to avoid overlapping labels
        label_items = []

        for idx, (from_state, to_state, energy) in enumerate(transitions):
            if min_energy is None or energy < min_energy:
                min_energy = energy
            if max_energy is None or energy > max_energy:
                max_energy = energy
            # Plot horizontal line for this transition
            ax.plot([x_pos - line_width, x_pos + line_width], [energy, energy],
                    color=color, linewidth=2, solid_capstyle='butt')
            # Add label only for first 3 transitions
            if idx < 3:
                label_items.append((from_state, to_state, energy))

        if label_items:
            label_ys = []
            for _, _, energy in label_items:
                if not label_ys:
                    label_ys.append(energy)
                    continue
                y_pos = energy
                if y_pos - label_ys[-1] < label_gap:
                    y_pos = label_ys[-1] + label_gap
                label_ys.append(y_pos)

            for (from_state, to_state, energy), y_pos in zip(label_items, label_ys):
                if max_label_y is None or y_pos > max_label_y:
                    max_label_y = y_pos
                label = f"{from_state}→{to_state}"
                ax.annotate(
                    f"{label} ({energy:.2f} eV)",
                    xy=(x_pos + line_width, energy),
                    xytext=(x_pos + line_width + 0.05, y_pos),
                    textcoords="data",
                    va='center',
                    fontsize=8,
                    ha='left',
                    arrowprops=dict(arrowstyle='-', lw=0.5, color=color, alpha=0.6),
                )

    # Styling
    if min_energy is not None and max_energy is not None:
        top = max_energy
        if max_label_y is not None and max_label_y > top:
            top = max_label_y
        ypad = 0.2
        ax.set_ylim(min_energy - ypad, top + ypad)
    ax.set_xlim(0.3, current_x + 0.8)
    ax.set_ylabel("Vertical Excitation Energy (eV)", fontsize=12)

    # Set x-ticks for all lanes
    xtick_positions = [lane_positions[k] for k in sorted(lane_positions.keys(),
                                                          key=lambda x: ["S0", "S1", "T1"].index(x))]
    xtick_labels = [lane_labels[k] for k in sorted(lane_positions.keys(),
                                                     key=lambda x: ["S0", "S1", "T1"].index(x))]
    ax.set_xticks(xtick_positions)
    ax.set_xticklabels(xtick_labels, fontsize=11)
    ax.tick_params(axis='both', labelsize=11)

    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.title("Vertical Excitation Energies (TDDFT)", fontsize=14, fontweight='bold')
    plt.tight_layout()

    # Save plot
    try:
        plt.savefig(str(output_path), dpi=300, bbox_inches='tight')
        plt.close(fig)
        logger.info(f"Vertical excitation plot saved to {output_path}")
        return output_path
    except Exception as exc:
        logger.error(f"Failed to save vertical excitation plot: {exc}")
        plt.close(fig)
        return None


def _format_state_label(state_name: str) -> str:
    """Format state name with subscript notation for matplotlib.

    Examples: S0 -> $S_0$, S1 -> $S_1$, T1 -> $T_1$
    """
    import re
    match = re.match(r'([ST])(\d+)', state_name)
    if match:
        letter = match.group(1)
        number = match.group(2)
        return f"${letter}_{{{number}}}$"
    return state_name


def _create_dipole_moment_plot(project_dir: Path, data: Dict[str, Any], output_path: Path) -> Optional[Path]:
    """Create 3D visualization of S0 geometry with dipole moment vector using PyMOL.

    Args:
        project_dir: Project directory containing S0.xyz
        data: DELFIN data dictionary
        output_path: Path to save the PNG plot

    Returns:
        Path to saved plot or None if creation failed
    """
    def _autocrop_white(im, threshold: int = 10, pad: int = 8):
        try:
            from PIL import Image, ImageChops
        except Exception:
            return im

        bg = Image.new("RGB", im.size, "white")
        diff = ImageChops.difference(im.convert("RGB"), bg).convert("L")
        diff = diff.point(lambda p: 255 if p > threshold else 0)
        bbox = diff.getbbox()
        if not bbox:
            return im
        left, upper, right, lower = bbox
        left = max(0, left - pad)
        upper = max(0, upper - pad)
        right = min(im.width, right + pad)
        lower = min(im.height, lower + pad)
        return im.crop((left, upper, right, lower))

    def _montage(png_paths: list[Path], out_png: Path, cols: int = 3, pad_px: int = 10) -> Optional[Path]:
        try:
            from PIL import Image
        except Exception:
            return None

        imgs = []
        for p in png_paths:
            if not p.exists():
                continue
            im = Image.open(p).convert("RGB")
            im = _autocrop_white(im, threshold=10, pad=8)
            imgs.append(im)
        if not imgs:
            return None

        cols = max(1, int(cols))
        rows = (len(imgs) + cols - 1) // cols
        pad_px = max(0, int(pad_px))

        tile_w = min(im.width for im in imgs)
        tile_h = min(im.height for im in imgs)
        imgs = [im.resize((tile_w, tile_h), Image.Resampling.LANCZOS) for im in imgs]

        out = Image.new("RGB", (cols * tile_w + (cols - 1) * pad_px, rows * tile_h + (rows - 1) * pad_px), "white")
        for idx, im in enumerate(imgs):
            r = idx // cols
            c = idx % cols
            out.paste(im, (c * (tile_w + pad_px), r * (tile_h + pad_px)))

        out_png.parent.mkdir(parents=True, exist_ok=True)
        out.save(out_png)
        return out_png if out_png.exists() else None

    try:
        import pymol
        from pymol import cmd
        import numpy as np
        from ase.io import read, write
    except ImportError as e:
        from delfin.reporting.esp_report import PYMOL_MISSING_NOTICE

        logger.warning("Dipole moment plot: %s (%s)", PYMOL_MISSING_NOTICE, e)
        return None

    # Get dipole moment from data
    gs = data.get("ground_state_S0", {}) or {}
    dipole = gs.get("dipole_moment", {}) or {}
    dipole_x = dipole.get("x_au")
    dipole_y = dipole.get("y_au")
    dipole_z = dipole.get("z_au")
    dipole_mag = dipole.get("magnitude_debye")

    if dipole_x is None or dipole_y is None or dipole_z is None:
        logger.warning("Dipole moment components not found in data")
        return None

    # Read S0.xyz file
    xyz_file = project_dir / "ESD" / "S0.xyz"
    if not xyz_file.exists():
        logger.warning(f"S0.xyz not found at {xyz_file}")
        return None

    try:
        # Read structure using ASE
        atoms = read(str(xyz_file))

        # Dipole moment vector (in a.u.)
        dipole_vec = np.array([dipole_x, dipole_y, dipole_z])

        # Calculate rotation matrix to align dipole moment with X-axis
        dipole_norm = dipole_vec / np.linalg.norm(dipole_vec)
        x_axis = np.array([1.0, 0.0, 0.0])

        # Rotation axis (cross product)
        rotation_axis = np.cross(dipole_norm, x_axis)
        rotation_axis_norm = np.linalg.norm(rotation_axis)

        # Rotation angle
        cos_angle = np.dot(dipole_norm, x_axis)
        angle = np.arccos(np.clip(cos_angle, -1.0, 1.0))

        # Apply rotation to atoms if dipole is not already aligned with X
        if rotation_axis_norm > 1e-6:  # Not already aligned
            rotation_axis = rotation_axis / rotation_axis_norm

            # Rodrigues' rotation formula
            K = np.array([
                [0, -rotation_axis[2], rotation_axis[1]],
                [rotation_axis[2], 0, -rotation_axis[0]],
                [-rotation_axis[1], rotation_axis[0], 0]
            ])
            R = np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * (K @ K)

            # Rotate all atoms
            positions = atoms.get_positions()
            center = atoms.get_center_of_mass()
            positions_centered = positions - center
            positions_rotated = (R @ positions_centered.T).T + center
            atoms.set_positions(positions_rotated)

            # Rotate dipole vector
            dipole_vec = R @ dipole_vec

        # Save rotated structure to temporary file
        temp_xyz = project_dir / "temp_rotated_dipole.xyz"
        write(str(temp_xyz), atoms)

        # Get center of mass for dipole arrow placement
        center = atoms.get_center_of_mass()

        # Initialize PyMOL in quiet mode (no GUI)
        pymol.finish_launching(['pymol', '-c'])
        cmd.reinitialize()

        # Load the rotated structure
        cmd.load(str(temp_xyz), 'molecule')

        # Set up visualization style
        cmd.hide('everything', 'molecule')
        cmd.show('sticks', 'molecule')
        cmd.show('spheres', 'molecule')
        cmd.set('sphere_scale', 0.25)
        cmd.set('stick_radius', 0.1)
        cmd.set('stick_quality', 15)
        cmd.set('sphere_quality', 3)

        # Use ball-and-stick representation
        cmd.set('valence', 1)

        # Set element colors - carbon should be gray, not green
        cmd.color('gray50', 'elem C')
        cmd.color('white', 'elem H')
        cmd.color('slate', 'elem N')
        cmd.color('red', 'elem O')
        cmd.color('yellow', 'elem S')

        # Set background to white
        cmd.bg_color('white')

        # Enable ray tracing settings for high quality
        cmd.set('ray_trace_mode', 1)
        cmd.set('ray_shadows', 0)
        cmd.set('ray_opaque_background', 1)
        cmd.set('antialias', 2)
        cmd.set('depth_cue', 0)

        # Draw dipole moment vector as CGO (Compiled Graphics Object)
        from pymol.cgo import CYLINDER, CONE, COLOR

        # Use dipole vector directly for visualization (no artificial scaling)
        dipole_vec_scaled = dipole_vec
        arrow_start = center
        arrow_end = center + dipole_vec_scaled

        # Arrow shaft radius and cone dimensions
        shaft_radius = 0.1
        cone_radius = 0.22
        cone_length = 0.8

        # Calculate cone base position
        arrow_direction = dipole_vec_scaled / np.linalg.norm(dipole_vec_scaled)
        cone_base = arrow_end - arrow_direction * cone_length

        # Use same red hue as volumetric negative phase (#b00010)
        r, g, b = 0.690, 0.0, 0.063
        arrow_obj = [
            COLOR, r, g, b,
            CYLINDER, float(arrow_start[0]), float(arrow_start[1]), float(arrow_start[2]),
                     float(cone_base[0]), float(cone_base[1]), float(cone_base[2]),
                     shaft_radius,
                     r, g, b,
                     r, g, b,
            CONE, float(cone_base[0]), float(cone_base[1]), float(cone_base[2]),
                 float(arrow_end[0]), float(arrow_end[1]), float(arrow_end[2]),
                 cone_radius, 0.0,
                 r, g, b,
                 r, g, b,
                 1.0, 1.0,  # Caps
        ]
        cmd.load_cgo(arrow_obj, 'dipole_arrow')

        # Set camera view to emphasize X-axis alignment
        cmd.orient('molecule')
        cmd.zoom('all', buffer=2)

        # Render 6 views (3x2 montage) for a more informative figure
        view_files = [
            output_path.with_name(output_path.stem + "_v1.png"),
            output_path.with_name(output_path.stem + "_v2.png"),
            output_path.with_name(output_path.stem + "_v3.png"),
            output_path.with_name(output_path.stem + "_v4.png"),
            output_path.with_name(output_path.stem + "_v5.png"),
            output_path.with_name(output_path.stem + "_v6.png"),
        ]
        # Azimuth (y) x Elevation (x)
        y_angles = [-60, 0, 60]
        x_angles = [15, -30]
        k = 0
        for xa in x_angles:
            for ya in y_angles:
                cmd.orient('molecule')
                cmd.turn('y', ya)
                cmd.turn('x', xa)
                cmd.zoom('all', buffer=2)
                cmd.ray(1200, 1000)
                cmd.png(str(view_files[k]), dpi=300)
                k += 1

        montage_path = _montage(view_files, output_path, cols=3, pad_px=10)
        for vf in view_files:
            try:
                if vf.exists():
                    vf.unlink()
            except Exception:
                pass
        if montage_path is None:
            # Fallback: single view (legacy)
            cmd.orient('molecule')
            cmd.turn('y', -60)
            cmd.turn('x', 15)
            cmd.zoom('all', buffer=2)
            cmd.ray(2400, 2000)
            cmd.png(str(output_path), dpi=300)

        # Clean up
        cmd.delete('all')
        cmd.reinitialize()
        if temp_xyz.exists():
            temp_xyz.unlink()

        logger.info(f"Dipole moment plot saved to {output_path}")
        return output_path

    except Exception as exc:
        logger.error(f"Failed to create dipole moment plot: {exc}")
        import traceback
        logger.error(traceback.format_exc())
        return None


def _create_mo_visualizations(project_dir: Path, mo_entries: list[Dict[str, Any]]) -> Dict[str, Path]:
    """Generate molecular orbital visualizations using ORCA and PyMOL.

    Args:
        project_dir: Project directory containing ESD/S0.gbw
        orbital_indices: List of orbital indices relative to HOMO (e.g., [-3, -2, -1, 0, 1, 2, 3, 4] for HOMO-3 to LUMO+3)

    Returns:
        Dictionary mapping orbital names (e.g., 'HOMO', 'LUMO+1') to PNG paths
    """
    try:
        import pymol
        from pymol import cmd
    except ImportError:
        from delfin.reporting.esp_report import PYMOL_MISSING_NOTICE

        logger.warning("MO pictures: %s", PYMOL_MISSING_NOTICE)
        return {}

    # Try S0.gbw first, fallback to initial.gbw in parent directory
    gbw_file = project_dir / "ESD" / "S0.gbw"
    if not gbw_file.exists():
        gbw_file = project_dir / "initial.gbw"
        if not gbw_file.exists():
            logger.warning(f"S0.gbw not found in ESD and no initial.gbw fallback in {project_dir}")
            return {}

    mo_images = {}

    # Work directly in ESD directory where .gbw file is located
    esd_dir = gbw_file.parent
    run_dir = esd_dir / "run"
    try:
        run_dir.mkdir(parents=True, exist_ok=True)
        run_dir_created = True
    except Exception:
        run_dir = esd_dir
        run_dir_created = False

    created_temp_files: list[Path] = []

    # Ensure densitiesinfo is available where orca_plot expects it
    dens_candidates = [
        project_dir / f"{gbw_file.stem}.densitiesinfo",
        esd_dir / f"{gbw_file.stem}.densitiesinfo",
        project_dir / "initial.densitiesinfo",
        esd_dir / "initial.densitiesinfo",
    ]
    dens_src = next((p for p in dens_candidates if p.exists()), None)
    if dens_src is not None:
        dests = {run_dir / dens_src.name, run_dir / f"{gbw_file.stem}.densitiesinfo"}
        for dens_dest in dests:
            if not dens_dest.exists():
                try:
                    shutil.copy2(dens_src, dens_dest)
                    created_temp_files.append(dens_dest)
                except Exception:
                    pass

    def _occupation_tag(occ: Any) -> str:
        try:
            return "occ" if float(occ) > 1e-3 else "virt"
        except Exception:
            return "na"

    for entry in mo_entries:
        abs_mo_number = entry.get("index")
        spin = entry.get("spin")
        label = entry.get("label")
        if abs_mo_number is None:
            continue
        if label:
            mo_name = label
        else:
            mo_name = f"MO {abs_mo_number}"
            if spin:
                mo_name = f"{mo_name} ({spin})"

        logger.info(f"Generating MO visualization for {mo_name}")

        try:
            # Prepare orca_plot input for interactive mode
            # Menu sequence:
            # 1 - Enter type of plot -> 1 (MO-PLOT)
            # 2 - Enter no of orbital -> abs_mo_number
            # 3 - Enter operator of orbital (0=alpha,1=beta)
            # 4 - Enter number of grid intervals -> 70
            # then "Generate the plot" and "exit this program", whose numbers
            # differ between ORCA versions (see delfin.orca_plot_menu).
            spin_op = 0 if spin in (None, "alpha") else 1

            # Run orca_plot in interactive mode from ESD directory
            orca_plot_exe = _orca_plot_binary()
            if not orca_plot_exe:
                logger.warning("orca_plot not found (PATH or /opt/orca/orca_plot); skipping MO cube generation")
                continue

            env = os.environ.copy()
            env["ORCA_SCRDIR"] = str(esd_dir)
            env["ORCA_TMPDIR"] = str(esd_dir)
            env.setdefault("TMPDIR", str(esd_dir))
            mo_settings = mo_plot_settings(abs_mo_number, spin_op)
            result = run_plot(orca_plot_exe, gbw_file, mo_settings, env=env, timeout=120)

            if result.returncode != 0:
                stderr_text = result.stderr.decode()
                logger.warning(f"orca_plot failed for {mo_name}: {stderr_text}")
                # Retry once if orca_plot expects a missing densitiesinfo at a recorded path
                retry_path = None
                match = re.search(r"Filename:\s*(\S+\.densitiesinfo)", stderr_text)
                if match:
                    retry_path = Path(match.group(1))
                if retry_path and dens_src is not None:
                    try:
                        retry_path.parent.mkdir(parents=True, exist_ok=True)
                        if not retry_path.exists():
                            shutil.copy2(dens_src, retry_path)
                            created_temp_files.append(retry_path)
                        logger.info("Copied %s to %s for orca_plot retry", dens_src.name, retry_path.parent)
                        result = run_plot(orca_plot_exe, gbw_file, mo_settings,
                                          env=env, timeout=120)
                    except Exception:
                        pass
                if result.returncode != 0:
                    logger.warning(f"orca_plot failed for {mo_name} after retry: {result.stderr.decode()}")
                    continue

            # Find generated cube file (ORCA creates S0.mo<X>a.cube or similar)
            cube_files = sorted(esd_dir.glob("*.cube"), key=lambda p: p.stat().st_mtime)
            if not cube_files:
                logger.warning(f"No cube file generated for {mo_name}")
                continue

            cube_file = cube_files[-1]  # Use the most recently created

            # Visualize with PyMOL
            pymol.finish_launching(['pymol', '-c'])
            cmd.reinitialize()

            # Load molecular structure from S0.xyz or initial.xyz
            xyz_candidates = [
                project_dir / "ESD" / "S0.xyz",
                project_dir / "initial.xyz",
                gbw_file.with_suffix(".xyz"),
            ]
            xyz_file = next((p for p in xyz_candidates if p.exists()), None)
            if xyz_file:
                cmd.load(str(xyz_file), 'molecule')

                # Display molecule as sticks
                cmd.hide('everything', 'molecule')
                cmd.show('sticks', 'molecule')
                cmd.set('stick_radius', 0.1)
                cmd.set('stick_quality', 15)

                # Set element colors
                cmd.color('gray50', 'elem C')
                cmd.color('white', 'elem H')
                cmd.color('slate', 'elem N')
                cmd.color('red', 'elem O')
                cmd.color('yellow', 'elem S')

            # Load cube file for MO isosurface
            cmd.load(str(cube_file), 'orbital')

            # Match 3D viewer volumetric defaults as closely as PyMOL allows
            cmd.isosurface('positive', 'orbital', 0.02)
            cmd.isosurface('negative', 'orbital', -0.02)

            cmd.set_color('delfin_mo_pos', [0.0, 0.149, 1.0])   # #0026ff
            cmd.set_color('delfin_mo_neg', [0.690, 0.0, 0.063])  # #b00010
            cmd.color('delfin_mo_pos', 'positive')
            cmd.color('delfin_mo_neg', 'negative')

            # 3Dmol uses opacity=0.85 -> PyMOL transparency=0.15
            cmd.set('transparency', 0.15, 'positive')
            cmd.set('transparency', 0.15, 'negative')

            # Set background to white
            cmd.bg_color('white')

            # Enable ray tracing
            cmd.set('ray_trace_mode', 1)
            cmd.set('ray_shadows', 0)
            cmd.set('ray_opaque_background', 1)
            cmd.set('antialias', 2)

            # Orient and zoom
            cmd.orient()
            cmd.zoom('all', buffer=2.5)

            # Render
            safe_name = mo_name.replace(" ", "_").replace("(", "").replace(")", "")
            if spin in ("alpha", "beta"):
                spin_tag = _occupation_tag(entry.get("occupancy"))
                safe_name = f"{safe_name}_{spin_tag}"
            output_png = project_dir / f"MO_{safe_name}.png"
            cmd.ray(1200, 1200)
            cmd.png(str(output_png), dpi=150)

            # Keep and rename cube file for later inspection
            if cube_file.exists():
                cube_dir = project_dir / "MO_CUBES"
                try:
                    cube_dir.mkdir(parents=True, exist_ok=True)
                    cube_dest = cube_dir / f"{safe_name}.cube"
                    if cube_dest.exists():
                        cube_dest.unlink()
                    cube_file.replace(cube_dest)
                except Exception:
                    pass

            # Clean up PyMOL
            cmd.delete('all')
            cmd.reinitialize()

            mo_images[mo_name] = output_png
            logger.info(f"MO visualization saved: {output_png}")

        except Exception as exc:
            logger.error(f"Failed to create MO visualization for {mo_name}: {exc}")
            continue

    for temp_path in created_temp_files:
        try:
            if temp_path.exists():
                temp_path.unlink()
        except Exception:
            pass
    if run_dir_created:
        try:
            if run_dir.exists() and not any(run_dir.iterdir()):
                run_dir.rmdir()
        except Exception:
            pass

    return mo_images


def _create_correlation_plot(data: Dict[str, Any], output_path: Path) -> Optional[Path]:
    """Create correlation diagram between S0 vertical excitations and optimized state energies.

    Left axis: S0 TDDFT vertical excitations (eV)
    Right axis: Final single point energies of optimized states, normalized to S0=0 eV
    Dashed lines connect corresponding states.

    Args:
        data: DELFIN data dictionary
        output_path: Path to save the PNG plot

    Returns:
        Path to saved plot or None if creation failed
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib
        matplotlib.use('Agg')  # Non-interactive backend
    except ImportError:
        logger.warning("matplotlib not available; skipping correlation plot")
        return None

    # Get S0 energy for normalization
    gs = data.get("ground_state_S0", {}) or {}
    gs_opt = gs.get("optimization", {}) or {}
    s0_hartree = gs_opt.get("hartree")
    if s0_hartree is None:
        logger.warning("S0 energy not found for correlation plot")
        return None
    s0_energy_ev = float(s0_hartree) * HARTREE_TO_EV

    # Collect optimized state energies (right side), normalized to S0=0
    excited = data.get("excited_states", {}) or {}
    right_states_dict = {"S0": 0.0}  # S0 at 0 eV reference
    for state_name in sorted(excited.keys()):
        state_data = excited[state_name] or {}
        opt = state_data.get("optimization", {}) or {}
        hartree = opt.get("hartree")
        if hartree is not None:
            # Convert to eV and normalize to S0=0
            energy_ev = float(hartree) * HARTREE_TO_EV - s0_energy_ev
            right_states_dict[state_name] = energy_ev

    # Collect S0 vertical excitations (left side) - only for states that have FSPE
    s0_abs = (gs.get("tddft_absorption") or {}).get("transitions", []) or []
    left_states_dict = {"S0": 0.0}  # S0 ground state at 0 eV
    for t in s0_abs:
        from_state = _translate_state(t.get("from_state", ""))
        to_state = _translate_state(t.get("to_state", ""))
        energy_ev = t.get("energy_eV")
        # Only include if there is a corresponding optimized state
        if energy_ev is not None and to_state in right_states_dict:
            left_states_dict[to_state] = float(energy_ev)

    # Find common states
    common_states = set(left_states_dict.keys()) & set(right_states_dict.keys())
    if len(common_states) <= 1:
        logger.warning("Insufficient common states for correlation plot")
        return None

    # Convert to lists for plotting - keep state ordering separate for left and right
    # Sort by energy for visual clarity on each side
    left_states = [(state, left_states_dict[state]) for state in sorted(common_states, key=lambda x: left_states_dict[x])]
    right_states = [(state, right_states_dict[state]) for state in sorted(common_states, key=lambda x: right_states_dict[x])]

    # Create mapping for connecting corresponding states (not by sorted order)
    state_connections = {state: (left_states_dict[state], right_states_dict[state]) for state in common_states}

    # Create plot with layout matching Energy Level Diagram
    num_lanes = 2  # left and right sides
    fig_width = 4 + num_lanes * 2
    fig, ax = plt.subplots(figsize=(fig_width, 6))

    # Define x positions (matching Energy Level Diagram style)
    lane_spacing = 1.2
    left_x = 1.0
    right_x = left_x + lane_spacing
    line_width = 0.3

    # Helper function to avoid label overlap - returns horizontal and vertical offsets
    def _get_label_offsets(states_list):
        """Calculate label offsets to avoid overlap.

        Returns: (x_offsets, y_offsets) lists for each state
        """
        overlap_threshold = 0.15  # eV
        x_offsets = []
        y_offsets = []
        overlap_groups = []
        current_group = []

        # Group overlapping states
        for i, (state_name, energy) in enumerate(states_list):
            if not current_group:
                current_group = [i]
            else:
                prev_idx = current_group[-1]
                prev_energy = states_list[prev_idx][1]
                if abs(energy - prev_energy) < overlap_threshold:
                    current_group.append(i)
                else:
                    overlap_groups.append(current_group)
                    current_group = [i]

        if current_group:
            overlap_groups.append(current_group)

        # Assign offsets for overlapping groups
        y_spacing = 0.06  # eV vertical spacing for labels
        default_y_offset = 0.02
        for group in overlap_groups:
            if len(group) == 1:
                x_offsets.append(0)
                y_offsets.append(default_y_offset)
            else:
                n = len(group)
                for j, idx in enumerate(group):
                    x_offset = (j - (n - 1) / 2) * 0.08  # Horizontal spacing
                    y_offset = (j - (n - 1) / 2) * y_spacing
                    x_offsets.append(x_offset)
                    y_offsets.append(y_offset)

        return x_offsets, y_offsets

    # Plot left side (vertical excitations)
    left_x_offsets, left_y_offsets = _get_label_offsets(left_states)
    min_energy = None
    max_energy = None
    max_label_y = None
    for idx, (state_name, energy) in enumerate(left_states):
        if min_energy is None or energy < min_energy:
            min_energy = energy
        if max_energy is None or energy > max_energy:
            max_energy = energy
        color = "blue" if state_name.startswith("S") else "red" if state_name.startswith("T") else "gray"
        ax.plot([left_x - line_width, left_x + line_width], [energy, energy],
                color=color, linewidth=2, solid_capstyle='butt')
        label = _format_state_label(state_name)
        # Apply horizontal offset if overlapping
        x_label = left_x + line_width + 0.05 + left_x_offsets[idx]
        y_label = energy + left_y_offsets[idx]
        if max_label_y is None or y_label > max_label_y:
            max_label_y = y_label
        ax.text(x_label, y_label, label, ha='left', va='center', fontsize=10)

    # Plot right side (optimized states)
    right_x_offsets, right_y_offsets = _get_label_offsets(right_states)
    for idx, (state_name, energy) in enumerate(right_states):
        if min_energy is None or energy < min_energy:
            min_energy = energy
        if max_energy is None or energy > max_energy:
            max_energy = energy
        color = "blue" if state_name.startswith("S") else "red" if state_name.startswith("T") else "gray"
        ax.plot([right_x - line_width, right_x + line_width], [energy, energy],
                color=color, linewidth=2, solid_capstyle='butt')
        label = _format_state_label(state_name)
        # Apply horizontal offset if overlapping
        x_label = right_x + line_width + 0.05 + right_x_offsets[idx]
        y_label = energy + right_y_offsets[idx]
        if max_label_y is None or y_label > max_label_y:
            max_label_y = y_label
        ax.text(x_label, y_label, label, ha='left', va='center', fontsize=10)

    # Connect corresponding states with dashed lines
    # Use state_connections to match T1↔T1, S1↔S1, etc., not by sorted order
    for state_name, (left_energy, right_energy) in state_connections.items():
        color = "blue" if state_name.startswith("S") else "red" if state_name.startswith("T") else "gray"
        ax.plot([left_x + line_width, right_x - line_width], [left_energy, right_energy],
                color=color, linestyle='--', linewidth=1, alpha=0.6)

    # Styling (matching Energy Level Diagram)
    if min_energy is not None and max_energy is not None:
        top = max_energy
        if max_label_y is not None and max_label_y > top:
            top = max_label_y
        ypad = 0.2
        ax.set_ylim(min_energy - ypad, top + ypad)
    ax.set_xlim(0.3, right_x + 0.8)
    ax.set_ylabel("Energy (eV)", fontsize=12)
    ax.set_xticks([left_x, right_x])
    ax.set_xticklabels(["S0 Vertical Excitations\n(TDDFT)", "Optimized States\n(FSPE, S0=0 eV)"], fontsize=11)
    ax.tick_params(axis='both', labelsize=11)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.title("Correlation: Vertical Excitations vs. Optimized State Energies", fontsize=14, fontweight='bold')
    plt.tight_layout(pad=2.0)  # Add padding to prevent title overlap with y-axis labels

    # Save plot
    try:
        plt.savefig(str(output_path), dpi=300, bbox_inches='tight')
        plt.close(fig)
        logger.info(f"Correlation plot saved to {output_path}")
        return output_path
    except Exception as exc:
        logger.error(f"Failed to save correlation plot: {exc}")
        plt.close(fig)
        return None


def generate_combined_docx_report(
    project_dir: Path,
    json_path: Path,
    output_docx: Path,
    assets: ReportAssets | None = None,
) -> Optional[Path]:
    """
    Build DELFIN.docx using the collected JSON data and available plots.

    Args:
        project_dir: Workspace directory (used for relative paths)
        json_path: Path to DELFIN_Data.json
        output_docx: Destination DOCX path
        assets: Optional plot paths to embed

    Returns:
        Path to generated DOCX or None if generation failed.
    """
    if not DOCX_AVAILABLE:
        logger.error("python-docx not installed; cannot build DELFIN.docx")
        return None

    if assets is None:
        assets = ReportAssets()

    if not json_path.exists():
        logger.error("JSON data file not found: %s", json_path)
        return None

    try:
        data = json.loads(json_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        logger.error("Failed to read %s: %s", json_path, exc)
        return None

    if assets.smiles_png is None:
        input_data = data.get("input", {}) or {}
        assets.smiles_png = _generate_smiles_image(project_dir, input_data)

    doc = Document()

    # Title and metadata
    meta = data.get("metadata", {}) or {}
    molecule_name = meta.get("name") or meta.get("NAME") or project_dir.name
    heading = doc.add_heading(f"DELFIN Report – {molecule_name}", level=1)
    heading.alignment = WD_ALIGN_PARAGRAPH.CENTER

    summary_text, color_boxes, delta00_color_boxes, delta_fspe = _build_summary_text(data, project_dir)
    if summary_text:
        summary_para = _add_paragraph_with_subscript(doc, summary_text)
        summary_para.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY

    # Color chips for key transitions - TDDFT vertical transitions
    if color_boxes:
        chip_para = doc.add_paragraph()
        chip_para.add_run("Transition colors TDDFT: ")
        for label, wl, rgb in color_boxes:
            chip_path = _render_color_chip(rgb, project_dir, label)
            if chip_path and chip_path.exists():
                run = chip_para.add_run()
                run.add_picture(str(chip_path), width=Inches(0.25))
            else:
                run_box = chip_para.add_run("[]")
                run_box.font.color.rgb = RGBColor(*rgb)
                run_box.font.bold = True
            chip_para.add_run(f" {label} ({wl:.0f} nm)  ")

    # Display ΔFSPE between TDDFT and Δ0-0 transition colors showing S₁→S₀ and T₁→S₀ WITHOUT ZPE
    delta_fspe_eh, delta_fspe_ev, delta_fspe_color_boxes = delta_fspe
    if delta_fspe_color_boxes:
        fspe_para = doc.add_paragraph()
        fspe_para.add_run("ΔFSPE color (adiabatic excitation, geometry optimized): ")

        # Show the two transitions that define FSPE: S₁→S₀ and T₁→S₀ (electronic energies, no ZPE)
        for label, wl, rgb in delta_fspe_color_boxes:
            chip_path = _render_color_chip(rgb, project_dir, f"FSPE_{label}")
            if chip_path and chip_path.exists():
                run = fspe_para.add_run()
                run.add_picture(str(chip_path), width=Inches(0.25))
            else:
                run_box = fspe_para.add_run("[]")
                run_box.font.color.rgb = RGBColor(*rgb)
                run_box.font.bold = True
            fspe_para.add_run(f" {label} ({wl:.0f} nm)  ")

    # Color chips for Δ0-0 transitions (from optimized state energies)
    if delta00_color_boxes:
        delta00_para = doc.add_paragraph()
        delta00_para.add_run("Δ0-0 Transition colors: ")
        for label, wl, rgb in delta00_color_boxes:
            chip_path = _render_color_chip(rgb, project_dir, f"delta00_{label}")
            if chip_path and chip_path.exists():
                run = delta00_para.add_run()
                run.add_picture(str(chip_path), width=Inches(0.25))
            else:
                run_box = delta00_para.add_run("[]")
                run_box.font.color.rgb = RGBColor(*rgb)
                run_box.font.bold = True
            delta00_para.add_run(f" {label} ({wl:.0f} nm)  ")

    # SMILES picture (if available) near the top
    if assets.smiles_png and assets.smiles_png.exists():
        doc.add_heading("Structure from SMILES", level=2)
        doc.add_picture(str(assets.smiles_png), width=Inches(2.25))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER

    meta_rows = [
        ("Functional", meta.get("functional", "")),
        ("Basis set", meta.get("basis_set", "")),
        ("Auxiliary basis", meta.get("auxiliary_basis", "")),
        ("RI method", meta.get("ri_method", "")),
        ("Dispersion correction", meta.get("dispersion_correction", "")),
        ("Solvent model", meta.get("implicit_solvation", "")),
        ("Solvent", meta.get("solvent", "")),
        ("Charge", meta.get("charge", "")),
        ("Multiplicity", meta.get("multiplicity", "")),
    ]
    _add_key_value_table(doc, "Calculation Setup", meta_rows)

    # Add frontier orbital energies table for S0
    gs = data.get("ground_state_S0", {}) or {}
    gs_orbitals = gs.get("orbitals") if gs else None
    _add_frontier_orbital_table(doc, gs_orbitals, mo_pngs=assets.mo_pngs)

    # Collect state summaries for one consolidated table
    state_rows: Dict[str, Dict[str, Any]] = {}

    if gs:
        gs_entry = dict(gs)
        gs_entry["_type"] = "Ground"
        state_rows["S0"] = gs_entry
        # Absorption transitions from S0_TDDFT - start on new page
        doc.add_page_break()
        s0_abs = (gs.get("tddft_absorption") or {}).get("transitions", [])
        _add_transition_table(doc, "Absorption transitions (S0)", s0_abs)

    excited = data.get("excited_states", {}) or {}
    for name, entry in excited.items():
        entry = dict(entry)
        entry["_type"] = "Excited"
        state_rows[name] = entry
        transitions = (entry.get("tddft_from_geometry") or {}).get("transitions", [])
        if transitions:
            _add_transition_table(doc, f"Vertical transitions from {name}", transitions)

    for name, entry in (data.get("oxidized_states", {}) or {}).items():
        row = dict(entry)
        row["_type"] = "Oxidized"
        state_rows[name] = row

    for name, entry in (data.get("reduced_states", {}) or {}).items():
        row = dict(entry)
        row["_type"] = "Reduced"
        state_rows[name] = row

    # Attach BS info from OCCUPIER preferred entries if present
    occupier = data.get("occupier", {}) or {}
    for state_name, row in state_rows.items():
        occ_info = occupier.get(state_name, {})
        if not occ_info:
            continue
        pref_idx = occ_info.get("preferred_index")
        entries = occ_info.get("entries") or []
        preferred = next((e for e in entries if e.get("index") == pref_idx), None)
        bs_val = preferred.get("BS") if preferred else None
        if bs_val:
            row["_bs"] = bs_val

    # Add vertical excitation diagram
    _add_plot_if_exists(doc, "Vertical Excitation Energies", assets.vertical_excitation_png)

    # Add energetics overview table
    _add_state_table(doc, "Energetics overview", state_rows)

    # Add energy level diagram
    _add_plot_if_exists(doc, "Energy Level Diagram (Optimized State Energies)", assets.energy_level_png)

    # Add correlation diagram
    _add_plot_if_exists(doc, "Correlation: Vertical Excitations vs. Optimized State Energies", assets.correlation_png)

    # Rates
    _add_rate_table(doc, "Intersystem crossing", data.get("intersystem_crossing", {}) or {}, show_isc_columns=True)
    _add_rate_table(doc, "Internal conversion", data.get("internal_conversion", {}) or {})
    _add_rate_table(doc, "Fluorescence (radiative)", data.get("fluorescence_rates", {}) or {}, project_dir=project_dir, show_color_chips=True)

    # Phosphorescence: expand sublevel rates and append arithmetic mean
    phosp_rates = data.get("phosphorescence_rates", {}) or {}
    if phosp_rates:
        expanded: Dict[str, Any] = {}
        for name, rec in phosp_rates.items():
            if not isinstance(rec, dict):
                continue
            iroots = rec.get("iroot_rates_s1") or {}
            if isinstance(iroots, dict):
                for iroot, rate in sorted(iroots.items(), key=lambda kv: int(str(kv[0])) if str(kv[0]).isdigit() else 999):
                    expanded[f"{name} (IROOT {iroot})"] = {
                        "rate_s1": rate,
                        "temperature_K": rec.get("temperature_K"),
                        "delta_E_cm1": rec.get("delta_E_cm1"),
                    }
            mean_rate = rec.get("rate_mean_s1")
            if mean_rate is not None:
                expanded[f"{name} (mean)"] = {
                    "rate_s1": mean_rate,
                    "temperature_K": rec.get("temperature_K"),
                    "delta_E_cm1": rec.get("delta_E_cm1"),
                }
        _add_rate_table(doc, "Phosphorescence (radiative)", expanded, project_dir=project_dir, show_color_chips=True)

    # Plots
    _add_plot_if_exists(doc, "AFP spectrum", assets.afp_png)
    if assets.uv_vis_pngs:
        for state, png_path in sorted(assets.uv_vis_pngs.items()):
            label = {
                "S0": "Absorption spectrum (S0)",
                "S1": "Fluorescence spectrum (S1)",
                "T1": "Phosphorescence spectrum (T1)",
            }.get(state, f"Spectrum ({state})")
            # Use heading with subscript for spectrum labels
            if label:
                _add_heading_with_subscript(doc, label, level=2)
                doc.add_picture(str(png_path), width=Inches(6.5))
                doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    # IR spectrum
    if assets.ir_png:
        _add_heading_with_subscript(doc, "IR spectrum (S0)", level=2)
        doc.add_picture(str(assets.ir_png), width=Inches(6.5))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER

    # Dipole moment visualization
    if assets.dipole_moment_png:
        _add_heading_with_subscript(doc, "Dipole Moment Visualization (S0)", level=2)
        doc.add_picture(str(assets.dipole_moment_png), width=Inches(6.5))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER

        # Add caption with dipole magnitude
        gs = data.get("ground_state_S0", {}) or {}
        dipole = gs.get("dipole_moment", {}) or {}
        dipole_mag = dipole.get("magnitude_debye")
        if dipole_mag is not None:
            caption = doc.add_paragraph(f"μ = {dipole_mag:.2f} D")
            caption.alignment = WD_ALIGN_PARAGRAPH.CENTER
            caption_run = caption.runs[0]
            caption_run.font.size = Pt(11)
            caption_run.font.italic = True

    # Electrostatic potential (ESP) visualization (add at the very end)
    if assets.esp_pngs:
        for state, png_path in sorted(assets.esp_pngs.items()):
            if png_path and png_path.exists():
                _add_heading_with_subscript(doc, f"Electrostatic Potential Plot ({state})", level=2)
                doc.add_picture(str(png_path), width=Inches(6.5))
                doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
            elif png_path:
                logger.warning("Plot 'Electrostatic Potential Plot (%s)' not found at %s", state, png_path)
    elif assets.esp_png and assets.esp_png.exists():
        _add_heading_with_subscript(doc, "Electrostatic Potential Plot (S0)", level=2)
        doc.add_picture(str(assets.esp_png), width=Inches(6.5))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    elif assets.esp_png:
        logger.warning("Plot 'Electrostatic Potential Plot (S0)' not found at %s", assets.esp_png)

    output_docx.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(output_docx))
    logger.info("DELFIN.docx written to %s", output_docx)
    return output_docx
