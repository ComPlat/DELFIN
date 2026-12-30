"""Import a curated reaction CSV and species JSON into the native XC contract.

CSV columns: id,subset,split,stoichiometry,reference_kcal_mol. Stoichiometry
is a JSON object mapping species IDs to coefficients; species JSON uses the
native atoms/charge/spin/group records. No states or split labels are inferred.
"""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

from .schema import label, parse_json, read_json, validate_dataset


def import_dataset(reactions_path, species_path, *, name, source, benchmark=None):
    label(source, "benchmark source")
    paths = {"reactions": Path(reactions_path), "species": Path(species_path)}
    # Hash and parse the same captured bytes even if a producer replaces a file.
    payloads = {key: path.read_bytes() for key, path in paths.items()}
    hashes = {
        key: hashlib.sha256(payload).hexdigest() for key, payload in payloads.items()
    }
    reader = csv.DictReader(io.StringIO(payloads["reactions"].decode("utf-8-sig")))
    columns = {"id", "subset", "split", "stoichiometry", "reference_kcal_mol"}
    if (
        reader.fieldnames is None
        or len(reader.fieldnames) != len(columns)
        or set(reader.fieldnames) != columns
    ):
        raise ValueError("Invalid reaction CSV columns")
    reactions = []

    def unique_pairs(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate stoichiometry species: {key}")
            result[key] = value
        return result

    for row in reader:
        if set(row) != columns or any(value is None for value in row.values()):
            raise ValueError("Malformed reaction CSV row")
        reactions.append(
            {
                **row,
                "stoichiometry": json.loads(
                    row["stoichiometry"], object_pairs_hook=unique_pairs
                ),
                "reference_kcal_mol": float(row["reference_kcal_mol"]),
            }
        )
    dataset = {
        "schema_version": 1,
        "name": name,
        "source": f"{source}; imported source SHA-256: {json.dumps(hashes, sort_keys=True)}",
        "species": parse_json(payloads["species"]),
        "reactions": reactions,
    }
    if benchmark is not None:
        dataset["benchmark"] = benchmark
    return validate_dataset(dataset)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("reactions", "species", "output", "name", "source"):
        parser.add_argument(f"--{flag}", required=True)
    parser.add_argument("--benchmark", help="Versioned normalizer JSON")
    args = parser.parse_args(argv)
    dataset = import_dataset(
        args.reactions,
        args.species,
        name=args.name,
        source=args.source,
        benchmark=read_json(args.benchmark) if args.benchmark else None,
    )
    with Path(args.output).open("x", encoding="utf-8") as stream:
        json.dump(dataset, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
