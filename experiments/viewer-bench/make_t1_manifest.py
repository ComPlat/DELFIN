"""Write the T1 manifest: ids, status, split side and input hashes -- no geometry.

Usage: python make_t1_manifest.py <t1 jobs dir> <out.json>
"""
import hashlib, json, sys
from pathlib import Path


def held_out(ident: str) -> bool:
    return int(hashlib.sha256(ident.encode()).hexdigest(), 16) % 3 == 0


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else ''


def main(jobs: Path, out: Path) -> None:
    rows = []
    for d in sorted(p for p in jobs.iterdir() if p.is_dir()):
        status = (d / 'STATUS').read_text().strip() if (d / 'STATUS').exists() else ''
        meta = json.loads((d / 'meta.json').read_text()) if (d / 'meta.json').exists() else {}
        rows.append({'id': d.name, 'status': status, 'domain': meta.get('domain'),
                     'charge': meta.get('charge'), 'mult': meta.get('mult'),
                     'n_atoms': meta.get('n_atoms'),
                     'side': 'heldout' if held_out(d.name) else 'dev',
                     'start_sha256': sha(d / 'start.xyz'),
                     'final_sha256': sha(d / 'job.xyz') if status == 'done' else ''})
    rule = 'int(sha256(id).hexdigest(), 16) % 3 == 0 -> heldout'
    json.dump({'set': 'T1', 'protocol': 'v1', 'split_rule': rule, 'rows': rows},
              out.open('w'), indent=1)
    done = [r for r in rows if r['status'] == 'done']
    print(len(rows), 'jobs;', sum(r['side'] == 'heldout' for r in rows), 'held out;',
          len(done), 'done of which', sum(r['side'] == 'heldout' for r in done), 'held out')


if __name__ == '__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]))
