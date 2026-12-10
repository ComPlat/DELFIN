"""Per-frame build-path labels of the frozen full build.

Uses the harness probe (MANTA2/harness/builder_per_frame_classification._eine_datei, read-only):
probe 1 = the frame carries a polyhedron label of the constructor, probe 2 = the metal sits at
atom index 0 (the constructor writes it there).  A frame is a constructor frame if probe 1 holds;
the two probes agree when both hold or both fail.
Usage: python path_labels_freeze.py ARCHIVE_DIR OUT.json [WORKERS]
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.expanduser("~/agent_workspace/MANTA2/harness"))
from builder_per_frame_classification import _eine_datei  # noqa: E402


def main():
    src, dst = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    files = sorted(f for f in os.listdir(src) if f.endswith(".xyz"))
    n = ff = m0 = agree = 0
    sys_ff = sys_lg = sys_both = sys_none = first_ff = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_eine_datei, (os.path.join(src, f) for f in files), chunksize=200):
            if r is None:
                sys_none += 1
                continue
            k, fl, fm, fb, lb, erst = r
            n += k
            ff += fl
            m0 += fm
            agree += fb + lb
            first_ff += erst == "FFFREI"
            if fl == k:
                sys_ff += 1
            elif fl == 0:
                sys_lg += 1
            else:
                sys_both += 1
    out = {
        "archive": src,
        "n_systems": sys_ff + sys_lg + sys_both,
        "n_systems_without_frames": sys_none,
        "n_frames": n,
        "n_frames_constructor": ff,
        "n_frames_metal_index0": m0,
        "probe_agreement_frames": agree / n if n else None,
        "frac_frames_constructor": ff / n if n else None,
        "n_systems_constructor_only": sys_ff,
        "n_systems_legacy_only": sys_lg,
        "n_systems_both_paths": sys_both,
        "n_systems_first_frame_constructor": first_ff,
    }
    with open(dst, "w") as fh:
        json.dump(out, fh, indent=1)
    print(out)


if __name__ == "__main__":
    main()
