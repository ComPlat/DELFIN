"""parity_compare.py OUT ARCH IDS -- 03.11.2026: compare public-CLI builds (OUT/<rid>/manifest.json + per-isomer xyz)
with harness archives (ARCH/<rid>.xyz, multi-frame) on the coordinate lines, byte-exact after token join, in frame
order.  Prints one line per system and a summary (identical / same frame set, other order / different / missing)."""
import json
import sys
from pathlib import Path


def blocks_of(text):
    out, cur = [], []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) == 1 and t[0].isdigit():
            n = int(t[0])
            out.append(tuple(" ".join(x.split()) for x in lines[i + 2:i + 2 + n]))
            i += 2 + n
        else:
            i += 1
    return out


def main():
    out, arch, ids = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]).read_text().split()
    cnt = {"identical": 0, "same_set_other_order": 0, "different": 0, "missing": 0}
    for rid in ids:
        man, af = out / rid / "manifest.json", arch / f"{rid}.xyz"
        if not man.exists() or not af.exists():
            cnt["missing"] += 1
            print(rid, "missing")
            continue
        cli = []
        for e in json.loads(man.read_text())["isomers"]:
            cli += blocks_of((out / rid / e["file"]).read_text())
        har = blocks_of(af.read_text())
        if cli == har:
            k = "identical"
        elif sorted(cli) == sorted(har):
            k = "same_set_other_order"
        else:
            k = "different"
        cnt[k] += 1
        print(rid, k, len(cli), len(har), len(set(cli) & set(har)))
    print("SUMMARY", json.dumps(cnt))


if __name__ == "__main__":
    main()
