"""``delfin crystal-tables``: build, verify, install and show the crystal-tables folder.

    delfin crystal-tables status [--json]
    delfin crystal-tables verify DIR [--json]
    delfin crystal-tables build --csd-export DIR --out DIR --source-label TEXT [--csd-version TEXT]
                                [--organic-export DIR --smiles-pool FILE] [--pairs FILE]
                                [--exclude F1,F2] [--only weddell,manta,ranking] [--workers N]
                                [--csd-python PATH] [--dry-run]
    delfin crystal-tables install DIR [--to DIR] [--force]

CSD-derived tables are for CSD licence holders only and must never be
published or committed. See docs/crystal_tables.md.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from delfin import crystaltables as CT
from delfin.common.paths import is_within_or_unknown

_PKG = Path(__file__).resolve().parent
_DELFIN = _PKG.parent
_REPO = _DELFIN.parent
PUBLISHED = _PKG / "CHECKSUMS"
WEDDELL_CHECKSUMS = _DELFIN / "weddell" / "calibration" / "CHECKSUMS"
LICENCE_NOTE = ("CSD-derived tables are for CSD licence holders only and must never be published or "
                "committed.")


# ------------------------------------------------------------------------------------------- checksums
def published_checksums() -> Dict[str, Dict[str, str]]:
    """``{"csd": {rel: sha}, "cod": {rel: sha}}`` of every published table (content checksums).

    manta/ and ranking/ come from delfin/crystaltables/CHECKSUMS (``csd/<rel>`` and
    ``cod/<rel>`` lines); weddell/ from delfin/weddell/calibration/CHECKSUMS (its
    ``csd/<name>`` lines and its shipped COD lines).
    """
    from delfin.weddell.tools.calibration.compare_tables import read_checksums
    out: Dict[str, Dict[str, str]] = {"csd": {}, "cod": {}}
    if PUBLISHED.is_file():
        for name, sha in read_checksums(str(PUBLISHED)).items():
            kind, _, rel = name.partition("/")
            if kind in out and rel:
                out[kind][rel] = sha
    if WEDDELL_CHECKSUMS.is_file():
        for name, sha in read_checksums(str(WEDDELL_CHECKSUMS)).items():
            if name.startswith("csd/"):
                out["csd"]["weddell/" + name[4:]] = sha
            elif "/" not in name:
                out["cod"]["weddell/" + name] = sha
    return out


def _ct_table_files(root: Path) -> List[str]:
    """Relative paths of every table file under manta/, weddell/ and ranking/."""
    rels = []
    for area in CT.AREAS:
        d = root / area
        if not d.is_dir():
            continue
        for p in sorted(d.iterdir()):
            if p.is_file() and not p.name.startswith(".") and p.suffix in (".tsv", ".json", ".py", ".csv", ".txt"):
                rels.append(f"{area}/{p.name}")
    return rels


def _ct_embedded_files(root: Path) -> List[str]:
    """Relative paths of the embedded-constant overrides (``embedded/<name>.tsv``)."""
    d = root / "embedded"
    if not d.is_dir():
        return []
    return [f"embedded/{p.name}" for p in sorted(d.iterdir())
            if p.is_file() and not p.name.startswith(".") and p.suffix == ".tsv"]


def verify_folder(root: Path) -> Tuple[int, Dict[str, object]]:
    """``(exit code, report)``: is every table of the folder one of the published tables,
    and (with a MANIFEST.json) did every file arrive as it was written?"""
    rep: Dict[str, object] = {"root": str(root), "files": {}, "manifest": None, "problems": []}
    problems: List[str] = rep["problems"]  # type: ignore[assignment]
    if not root.is_dir():
        problems.append(f"no such folder: {root}")
        return 2, rep
    pub = published_checksums()
    rels = _ct_table_files(root)
    if not rels and not _ct_embedded_files(root):
        problems.append("the folder holds no table under manta/, weddell/, ranking/ or embedded/")
    man_path = root / CT.MANIFEST_NAME
    manifest = None
    if man_path.is_file():
        try:
            manifest = json.loads(man_path.read_text(encoding="utf-8"))
            rep["manifest"] = {k: manifest.get(k) for k in ("source", "csd_version", "created", "delfin_version")}
        except ValueError:
            problems.append("MANIFEST.json is not valid JSON")
    files: Dict[str, Dict[str, object]] = rep["files"]  # type: ignore[assignment]
    for rel in rels:
        sha = CT.table_content_sha256(str(root / rel))
        if pub["csd"].get(rel) == sha:
            verdict = "csd"
        elif pub["cod"].get(rel) == sha:
            verdict = "cod"
        elif rel in pub["csd"] or rel in pub["cod"]:
            verdict = "differs"
            problems.append(f"{rel}: content differs from the published table")
        else:
            verdict = "unpublished"
            problems.append(f"{rel}: no published checksum for this table")
        rec: Dict[str, object] = {"match": verdict, "content_sha256": sha}
        if manifest is not None:
            m = (manifest.get("files") or {}).get(rel)
            if m is None:
                rec["manifest"] = "not listed"
                problems.append(f"{rel}: not listed in MANIFEST.json")
            else:
                ok = m.get("sha256") == CT.ct_file_sha256(str(root / rel))
                rec["manifest"] = "intact" if ok else "changed"
                if not ok:
                    problems.append(f"{rel}: bytes differ from MANIFEST.json (changed after the build)")
        files[rel] = rec
    # embedded-constant overrides have no published checksum (a licensee's own
    # numbers): each must name a known slot and carry a valid mode, and with a
    # manifest arrive as written
    for rel in _ct_embedded_files(root):
        p = root / rel
        rec = {"match": "embedded", "content_sha256": CT.table_content_sha256(str(p))}
        if rel not in {s.rel for s in CT.all_slots()}:
            problems.append(f"{rel}: no embedded table of that name (delfin crystal-tables status lists them)")
        else:
            try:
                rec["mode"] = CT.embedded_mode(CT._embedded_slot(rel[len("embedded/"):-len(".tsv")], "?"),
                                               str(p), {CT.ROOT_ENV: str(root)})
            except CT.TableOverrideError as exc:
                problems.append(str(exc))
        if manifest is not None:
            m = (manifest.get("files") or {}).get(rel)
            if m is None:
                rec["manifest"] = "not listed"
                problems.append(f"{rel}: not listed in MANIFEST.json")
            else:
                ok = m.get("sha256") == CT.ct_file_sha256(str(p))
                rec["manifest"] = "intact" if ok else "changed"
                if not ok:
                    problems.append(f"{rel}: bytes differ from MANIFEST.json (changed after the build)")
        files[rel] = rec
    if manifest is not None:
        for rel in sorted((manifest.get("files") or {})):
            if rel not in files:
                problems.append(f"{rel}: listed in MANIFEST.json but missing")
    return (0 if not problems else 1), rep


# ------------------------------------------------------------------------------------------- manifest
def _ct_delfin_commit() -> Optional[str]:
    """The commit of the DELFIN checkout this runs from (None for an installed package)."""
    from delfin.agent import safe_git
    if not safe_git.is_checkout(_REPO):
        return None
    r = safe_git.run(["rev-parse", "HEAD"], _REPO, timeout=10)
    return (r.stdout.strip() or None) if r.returncode == 0 else None


def write_manifest(root: Path, source: str, csd_version: Optional[str], steps: Dict[str, object],
                  mode: Optional[str] = None) -> Path:
    """MANIFEST.json: source label, CSD version, date, DELFIN version, the folder mode
    (replace | extend), and per file the byte checksum, the content checksum, the marker
    and the table version."""
    from delfin import __version__
    files = {}
    for rel in _ct_table_files(root) + _ct_embedded_files(root):
        p = str(root / rel)
        files[rel] = {"sha256": CT.ct_file_sha256(p), "content_sha256": CT.table_content_sha256(p),
                      "bytes": os.path.getsize(p), "source": CT.table_marker(p),
                      "generator": CT.table_marker(p, "generator"),
                      "table_version": CT.table_marker(p, "key_version") or CT.table_marker(p, "generator"),
                      # the mode each table is really read with: a file table
                      # replaces the shipped file (no merge exists); an
                      # embedded table its own '# mode:' line, else the folder's
                      "mode": ("replace" if not rel.startswith("embedded/") else
                               (CT.table_marker(p, "mode") or mode or "replace").strip().lower())}
    man = {"schema": 1, "source": source, "csd_version": csd_version, "mode": mode,
           "created": _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat(),
           "delfin_version": __version__, "delfin_commit": _ct_delfin_commit(),
           "licence": LICENCE_NOTE, "steps": steps, "files": files}
    out = root / CT.MANIFEST_NAME
    out.write_text(json.dumps(man, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return out


# ------------------------------------------------------------------------------------------- build
def _ct_inside_repo(p: Path) -> bool:
    # Inside refuses the write: a path whose place cannot be told (a link
    # loop, a component past PATH_MAX) may lie in the repository.
    if not is_within_or_unknown(p, _REPO):
        return False
    from delfin.agent import safe_git
    return safe_git.is_checkout(_REPO)


def build_plan(a: argparse.Namespace) -> List[Tuple[str, List[str], Dict[str, str]]]:
    """The commands of a build, in order: ``[(step, argv, extra env)]``."""
    out = Path(a.out).expanduser().resolve()
    corpus = str(Path(a.csd_export).expanduser().resolve())
    only = set((a.only or "weddell,manta,ranking").split(","))
    py = sys.executable
    env_path = {"PYTHONPATH": os.pathsep.join([str(_REPO)] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p])}
    plan: List[Tuple[str, List[str], Dict[str, str]]] = []
    if a.csd_python and not (Path(corpus) / "corpus.ids").is_file():
        plan.append(("export", [a.csd_python, "-m", "delfin.weddell.tools.calibration.export_csd_corpus",
                                "--out-dir", corpus, "--verify"], env_path))
    if "weddell" in only:
        cmd = [py, "-m", "delfin.weddell.tools.calibration.rebuild_tables", "--corpus", corpus,
               "--out", str(out / "weddell"), "--source-label", a.source_label, "--workers", str(a.workers)]
        if a.organic_export:
            cmd += ["--organic-corpus", str(Path(a.organic_export).expanduser().resolve())]
        if a.smiles_pool:
            cmd += ["--smiles-pool", str(Path(a.smiles_pool).expanduser().resolve())]
        plan.append(("weddell", cmd, env_path))
    if "manta" in only and a.pairs:
        tool = _REPO / "tools" / "derive_ml_targets.py"
        rec = str(out / "manta" / ".ml_targets_records.jsonl")
        c1 = [py, str(tool), "records-pairs", str(Path(a.pairs).expanduser().resolve()), "--xyz-dir", corpus,
              "--out", rec, "--workers", str(a.workers)]
        c2 = [py, str(tool), "table", rec, "--out", str(out / "manta" / "ml_targets_bv.tsv"),
              "--source", a.source_label, "--fit"]
        if a.exclude:
            c1 += ["--exclude", a.exclude]
            c2 += ["--exclude", a.exclude]
        plan += [("manta:ml_targets_bv records", c1, env_path), ("manta:ml_targets_bv table", c2, env_path)]
    if "ranking" in only:
        cmd = [py, "-m", "delfin.crystaltables.ranking_build", "--corpus", corpus,
               "--out", str(out / "ranking" / "crystal_frequency.tsv"), "--source", a.source_label,
               "--workers", str(a.workers)]
        if a.exclude:
            cmd += ["--exclude", a.exclude]
        plan.append(("ranking", cmd, env_path))
    return plan


def run_build(a: argparse.Namespace) -> int:
    if getattr(a, "mode", "replace") == "extend":
        print("refused: --mode extend. The build writes file tables (manta/, weddell/, ranking/); each "
              "replaces the shipped COD file as a whole and nothing merges them row by row. Extend "
              "exists for embedded/ dict tables: give each its own '# mode: extend' line (the "
              "generators' --tsv-out files carry it).")
        return 2
    out = Path(a.out).expanduser().resolve()
    if _ct_inside_repo(out):
        print(f"refused: --out {out} is inside the DELFIN repository; crystal tables live outside it "
              f"(for example ~/.delfin/crystal_tables). {LICENCE_NOTE}")
        return 2
    corpus = Path(a.csd_export).expanduser()
    if not corpus.is_dir() and not a.csd_python:
        print(f"no export folder {corpus}: export your CSD first (docs/crystal_tables.md) or pass --csd-python")
        return 2
    plan = build_plan(a)
    only = set((a.only or "weddell,manta,ranking").split(","))
    notes = []
    if "manta" in only and not a.pairs:
        notes.append("manta/ml_targets_bv.tsv skipped: it needs --pairs (one id;SMILES per exported structure)")
    if "manta" in only:
        notes.append("the other manta/ tables have no generator in DELFIN; copy them from a licensed colleague's "
                     "folder (delfin crystal-tables verify checks them)")
    if a.dry_run:
        for step, cmd, _env in plan:
            print(f"[{step}] {' '.join(cmd)}")
        for n in notes:
            print("note:", n)
        return 0
    for area in CT.AREAS:
        (out / area).mkdir(parents=True, exist_ok=True)
    steps: Dict[str, object] = {}
    rc = 0
    for step, cmd, extra in plan:
        print(f"== {step}: {' '.join(cmd)}", flush=True)
        env = dict(os.environ)
        env.update(extra)
        r = subprocess.run(cmd, env=env)
        steps[step] = {"exit": r.returncode}
        if r.returncode != 0:
            print(f"step {step} failed (exit {r.returncode})")
            rc = 1
            break
    rec = out / "manta" / ".ml_targets_records.jsonl"
    if rec.exists():
        rec.unlink()
    steps["notes"] = notes
    man = write_manifest(out, a.source_label, a.csd_version, steps, mode=a.mode)
    for n in notes:
        print("note:", n)
    print(f"manifest: {man}\n{LICENCE_NOTE}\nUse it: export {CT.ROOT_ENV}={out}  "
          f"(or: delfin crystal-tables install {out})")
    return rc


# ------------------------------------------------------------------------------------------- commands
def _ct_print_status(st: Dict[str, object]) -> None:
    root = st.get("root")
    how = st.get("root_from")
    if root:
        print(f"crystal-tables folder: {root}  ({'from ' + CT.ROOT_ENV if how == CT.ROOT_ENV else 'default location'})")
    elif how == "off":
        print(f"crystal-tables folder: switched off ({CT.ROOT_ENV}=none)")
    else:
        print(f"crystal-tables folder: none ({CT.ROOT_ENV} unset, {CT.DEFAULT_ROOT} absent): shipped COD tables")
    if st.get("manifest"):
        print(f"manifest: {json.dumps(st['manifest'])}")
    print()
    print(f"{'table':34s} {'source':8s} {'variable':42s} path")
    for rel, rec in st["tables"].items():  # type: ignore[union-attr]
        print(f"{rel:34s} {str(rec['source']):8s} {str(rec['env']):42s} "
              f"{rec.get('path') or rec.get('value') or '-'}"
              + (f"  (mode {rec['mode']})" if rec.get('mode') else "")
              + ("  (MISSING)" if rec.get("missing") else ""))
    print("\nsource: folder = the crystal-tables folder, env = an explicit variable, shipped = DELFIN's COD "
          "table, none = no table (the reader keeps its built-in rule)")
    prov = CT.tables_provenance()
    s = prov.get("summary") or {}
    print(f"summary: source {s.get('source')}, mode {s.get('mode')}, slots from folder {s.get('slots_from_folder')}")


def install_folder(src: Path, dest: Path, force: bool) -> int:
    rc, rep = verify_folder(src)
    if rc != 0 and not force:
        for p in rep["problems"]:  # type: ignore[union-attr]
            print("  ", p)
        print("not installed: the folder does not verify (use --force to install it anyway)")
        return rc
    if _ct_inside_repo(dest):
        print(f"refused: {dest} is inside the DELFIN repository")
        return 2
    if dest.exists():
        if not force:
            print(f"{dest} exists; use --force to replace it")
            return 2
        shutil.rmtree(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dest)
    print(f"installed {src} -> {dest}\n{LICENCE_NOTE}")
    if str(dest) != CT._ct_abspath(CT.DEFAULT_ROOT):
        print(f"point DELFIN at it: export {CT.ROOT_ENV}={dest}")
    return 0


def _import_embedded_modules() -> None:
    """Import every module holding a module-level ``table(...)`` call.

    Embedded constants register themselves at import; the CLI process does
    not touch detectors, so ``status`` and ``export-defaults`` import the
    list in ``_embedded_slots.EMBEDDED_MODULES`` here (a test holds that list
    against every ``table(`` call in the package).
    """
    import importlib
    from delfin.crystaltables._embedded_slots import EMBEDDED_MODULES
    for mod in EMBEDDED_MODULES:
        importlib.import_module(mod)


def slot_list_source() -> str:
    """The text of ``_embedded_slots.py`` for the registry as it is now
    (``delfin crystal-tables slot-list --write`` writes it)."""
    from delfin.crystaltables import _embedded_slots as ES
    _import_embedded_modules()
    rows = sorted((rel[len("embedded/"):-len(".tsv")], CT._EMBEDDED_SOURCE[rel])
                  for rel in CT._EMBEDDED_SOURCE)
    head = ES.__doc__.strip("\n")
    mods = "".join(f"    {m!r},\n" for m in ES.EMBEDDED_MODULES)
    slots = "".join(f"    ({n!r}, {s!r}),\n" for n, s in rows)
    first = sorted((rel[len("embedded/"):-len(".tsv")], var)
                   for rel, var in CT._EMBEDDED_ENV_FIRST.items())
    firsts = "".join(f"    {n!r}: {v!r},\n" for n, v in first)
    return (f'"""{head}\n"""\n\n'
            f"#: Every module with a module-level ``table(...)`` call.\nEMBEDDED_MODULES = (\n{mods})\n\n"
            f"#: ``(name, source label)`` of every embedded constant those modules register.\n"
            f"EMBEDDED_SLOTS = (\n{slots})\n\n"
            f"#: The older tuning variable that beats a slot's file, by slot name (``table(env_first=...)``).\n"
            f"EMBEDDED_ENV_FIRST = {{\n{firsts}}}\n")


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="delfin crystal-tables", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("status", help="which tables are used now (folder, variable or shipped COD)")
    s.add_argument("--json", action="store_true")
    v = sub.add_parser("verify", help="does a folder hold exactly the published tables?")
    v.add_argument("folder")
    v.add_argument("--json", action="store_true")
    b = sub.add_parser("build", help="build every table from your own CSD export")
    b.add_argument("--csd-export", required=True, help="folder of <refcode>.xyz (export_csd_corpus.py)")
    b.add_argument("--out", required=True, help="the new crystal-tables folder (outside the repository)")
    b.add_argument("--source-label", required=True, help='e.g. "CSD 2026.1 export of 2026-06-09"')
    b.add_argument("--mode", choices=("replace", "extend"), default="replace",
                   help="replace only: the build writes file tables (manta/, weddell/, ranking/), and each "
                        "replaces the shipped COD file as a whole. 'extend' is refused here: it exists for "
                        "embedded/ dict tables, each marked by its own '# mode: extend' line")
    b.add_argument("--csd-version", default=None, help="CSD release, recorded in MANIFEST.json")
    b.add_argument("--organic-export", default=None, help="organic export (WEDDELL _org_bond_prior)")
    b.add_argument("--smiles-pool", default=None, help="<id>|<SMILES> of the organic export")
    b.add_argument("--pairs", default=None, help="id;SMILES of the export (MANTA ml_targets_bv)")
    b.add_argument("--exclude", default="", help="id;SMILES files of held-out systems (comma-separated)")
    b.add_argument("--only", default=None, help="comma-separated subset of weddell,manta,ranking")
    b.add_argument("--workers", type=int, default=8)
    b.add_argument("--csd-python", default=None, help="the CSD Python API interpreter: export first when "
                                                       "the export folder has no corpus.ids")
    b.add_argument("--dry-run", action="store_true", help="print the commands only")
    i = sub.add_parser("install", help="verify a folder and copy it to ~/.delfin/crystal_tables")
    i.add_argument("folder")
    i.add_argument("--to", default=CT.DEFAULT_ROOT)
    i.add_argument("--force", action="store_true")
    e = sub.add_parser("export-defaults",
                       help="write every embedded default constant as its TSV file")
    e.add_argument("dir", help="folder to write the TSV files into (created when missing)")
    sl = sub.add_parser("slot-list", help="print (or --write) the static list of embedded constants")
    sl.add_argument("--write", action="store_true",
                    help="rewrite delfin/crystaltables/_embedded_slots.py from the registry")
    a = ap.parse_args(argv)
    if a.cmd == "slot-list":
        text = slot_list_source()
        if a.write:
            target = Path(CT.__file__).with_name("_embedded_slots.py")
            target.write_text(text, encoding="utf-8")
            print(f"wrote {target}")
        else:
            print(text, end="")
        return 0
    if a.cmd == "status":
        problem = None
        try:
            _import_embedded_modules()
            CT.check_overrides()     # an orphan file or an unknown DELFIN_TABLE_* variable
        except CT.TableOverrideError as exc:
            # status still lists every slot (the static list); the broken
            # override is the problem it reports, and the exit code says so
            problem = str(exc)
        st = CT.tables_status()
        if problem:
            st["problem"] = problem
        if a.json:
            print(json.dumps(st, indent=1, default=str))
        else:
            _ct_print_status(st)
            if problem:
                print(f"problem: {problem}")
        return 1 if problem else 0
    if a.cmd == "verify":
        rc, rep = verify_folder(Path(a.folder).expanduser())
        if a.json:
            print(json.dumps(rep, indent=1))
            return rc
        for rel, rec in rep["files"].items():  # type: ignore[union-attr]
            m = rec.get("manifest")
            print(f"{str(rec['match']).upper():12s} {rel}" + (f"   (manifest: {m})" if m else ""))
        for p in rep["problems"]:  # type: ignore[union-attr]
            print("problem:", p)
        print("OK: every table is a published table; readings with this folder match the project's"
              if rc == 0 else "NOT OK")
        return rc
    if a.cmd == "build":
        return run_build(a)
    if a.cmd == "export-defaults":
        _import_embedded_modules()
        written = CT.embedded_defaults_tsv(a.dir)
        for p in written:
            print(p)
        print(f"{len(written)} embedded defaults written to {a.dir}")
        return 0
    return install_folder(Path(a.folder).expanduser(), Path(a.to).expanduser(), a.force)


if __name__ == "__main__":
    sys.exit(main())
