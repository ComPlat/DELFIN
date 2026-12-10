"""Export the frames of the scale figure, panel a (printed Fig. 6a) as LOCAL candidates, so that the panel no longer
needs the private candidate map (figure_candidates.tsv) or the private archive of the frozen build.

For every pool ID listed in figures_config.yaml selection.class_examples (or given on the command line) it writes
figures/assets/fig6_class_examples/<ID>/
    frame.xyz     the shown frame (MANTA output of the frozen build; the comment line names only the ID)
    input.smi     the input SMILES
    meta.json     the public metadata of the candidate (figures/selection/candidates.json: path, class, counts)
                  and build_frame, the index of the shown frame in the frozen build (recorded in provenance.json)
No database identifier is written; the script refuses to write when one appears in an output file.
Run once on the private machine (it reads the private map); the panel then reads the local folders.

  python figures/tools/fig6a_export_class_examples_2026_12_01.py [EX-02 EX-07 ...]

(Helper names carry the prefix c6x_ to stay unique in the code base: hook check_exists_first.)
"""
import csv
import json
import os
import sys

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "figures"))
from render.molrender import load_xyz_frames  # noqa: E402

OUT = os.path.join(REPO, "figures", "assets", "fig6_class_examples")


def c6x_ids(cfg):
    if len(sys.argv) > 1:
        return sys.argv[1:]
    out = []
    for x in (cfg.get("selection") or {}).get("class_examples") or []:
        out.append(x if isinstance(x, str) else x.get("id"))
    return out


def c6x_main():
    cfg = yaml.safe_load(open(os.path.join(REPO, "figures", "figures_config.yaml")))
    P = cfg["paths"]
    tsv = os.path.join(P["results"], "paper_data_private", "figure_candidates.tsv")
    priv = {r["id"]: r for r in csv.DictReader(open(tsv), delimiter="\t")}
    pub = {c["id"]: c for c in json.load(open(os.path.join(REPO, "figures", "selection", "candidates.json")))}
    pool = {}
    with open(os.path.join(P["results"], P["pool"])) as fh:
        for ln in fh:
            if "|" in ln:
                rc, smi = ln.rstrip("\n").split("|", 1)
                pool[rc.strip()] = smi.strip()
    for cid in c6x_ids(cfg):
        c, p = pub[cid], priv[cid]
        rc = p["refcode"]
        k = int(c["frames"]["main"])
        fr = load_xyz_frames(os.path.join(p["archive"], rc + ".xyz"))[k]
        d = os.path.join(OUT, cid)
        os.makedirs(d, exist_ok=True)
        xyz = [str(len(fr["symbols"])), f"{cid} frozen build, shown frame"]
        xyz += [f"{s:<2s} {x:12.6f} {y:12.6f} {z:12.6f}" for s, (x, y, z) in zip(fr["symbols"], fr["xyz"])]
        texts = {"frame.xyz": "\n".join(xyz) + "\n", "input.smi": pool[rc] + "\n",
                 "meta.json": json.dumps(dict(id=cid, source=c.get("source"), build_frame=k, meta=c["meta"]),
                                       indent=1) + "\n"}
        for name, text in texts.items():
            if rc in text:
                sys.exit(f"refusing: {cid}/{name} would contain the database identifier")
        for name, text in texts.items():
            open(os.path.join(d, name), "w").write(text)
        print(f"{cid}: frame {k} of the frozen build, {len(fr['symbols'])} atoms -> {os.path.relpath(d, REPO)}")


if __name__ == "__main__":
    c6x_main()
