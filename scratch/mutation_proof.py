"""Mutation proof runner for the OCCUPIER rewrite fold (r-w201).

Applies one mutant at a time to ``delfin/cli.py``, runs the provenance
test, restores the file, and reports killed/survived per mutant.  The
three mutants are the ``negate_condition`` sites the land gate named:
cli.py:693, 698, 700 -- the ``original_preferred`` capture chain.

Usage: ``python scratch/mutation_proof.py``
"""
from pathlib import Path
import subprocess

CLI = Path("delfin/cli.py")
TEST = "tests/test_the_reapplied_occupier_override_keeps_its_provenance.py::test_the_original_preferred_capture_chain_retags_the_right_entry"

MUTANTS = {
    "cli.py:693 negate_condition": (
        "    if _orig_marker:\n        try:\n            original_preferred = int(_orig_marker.group(1))",
        "    if not _orig_marker:\n        try:\n            original_preferred = int(_orig_marker.group(1))",
    ),
    "cli.py:698 negate_condition": (
        "    if original_preferred is None:\n        _orig_idx_match = _PREFERRED_INDEX_RE.search(content)\n        if _orig_idx_match:",
        "    if original_preferred is not None:\n        _orig_idx_match = _PREFERRED_INDEX_RE.search(content)\n        if _orig_idx_match:",
    ),
    "cli.py:700 negate_condition": (
        "        if _orig_idx_match:\n            try:\n                original_preferred = int(_orig_idx_match.group(2))",
        "        if not _orig_idx_match:\n            try:\n                original_preferred = int(_orig_idx_match.group(2))",
    ),
}


def main() -> None:
    original = CLI.read_text()
    for name, (good, bad) in MUTANTS.items():
        assert good in original, f"{name}: site not found"
        CLI.write_text(original.replace(good, bad))
        run = subprocess.run(
            ["python", "-m", "pytest", TEST, "-q"],
            capture_output=True, text=True, timeout=300)
        killed = run.returncode != 0
        print(f"{name}: {'KILLED' if killed else 'SURVIVED'}")
        CLI.write_text(original)
    print("cli.py restored to HEAD")


if __name__ == "__main__":
    main()
