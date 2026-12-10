"""Count the frozen-build systems whose frames come from the legacy hapto path.

In the frozen build the legacy hapto path replaces the constructor's frames for an
eta-coordinated complex (the union of both paths is not on for hapto systems).  Its frames
carry eta labels (e.g. 'η6-arene', 'η2-alkene/η2-alkene') in the xyz comment line, so the
built archive itself says which systems were handed over.

Reads every <refcode>.xyz in the archive, takes the label (third token of each comment
line) and writes a JSON summary:
  n_systems       archives with at least one frame
  n_any_eta       systems with at least one eta-labelled frame
  n_all_eta       systems whose frames are all eta-labelled (handed over completely)
  n_mixed         systems with eta and non-eta frames
Usage: python hapto_handover.py ARCHIVE_DIR OUT.json [WORKERS]
"""
import json
import os
import sys
from multiprocessing import Pool


def labels(path):
    out = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        while True:
            head = fh.readline()
            if not head:
                break
            head = head.strip()
            if not head:
                continue
            try:
                n = int(head)
            except ValueError:
                break
            com = fh.readline().split()
            out.append(com[2] if len(com) > 2 else "")
            for _ in range(n):
                fh.readline()
    return out


def one(path):
    lab = labels(path)
    eta = sum(1 for x in lab if x.startswith("η"))
    return os.path.basename(path)[:-4], len(lab), eta


def main():
    src, dst = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    files = sorted(os.path.join(src, f) for f in os.listdir(src) if f.endswith(".xyz"))
    with Pool(workers) as p:
        res = p.map(one, files, chunksize=200)
    built = [r for r in res if r[1] > 0]
    any_eta = [r for r in built if r[2] > 0]
    all_eta = [r for r in built if r[2] == r[1]]
    summary = {
        "archive": src,
        "n_files": len(res),
        "n_systems": len(built),
        "n_any_eta": len(any_eta),
        "n_all_eta": len(all_eta),
        "n_mixed": len(any_eta) - len(all_eta),
        "all_eta_refcodes": sorted(r[0] for r in all_eta),
        "mixed_refcodes": sorted(r[0] for r in any_eta if r[2] < r[1]),
    }
    with open(dst, "w") as fh:
        json.dump(summary, fh, indent=1, ensure_ascii=False)
    print({k: v for k, v in summary.items() if not k.endswith("refcodes")})


if __name__ == "__main__":
    main()
