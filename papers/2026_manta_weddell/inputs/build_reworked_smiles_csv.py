#!/usr/bin/env python3
"""Build a CSV with Column1, Column2, and transformed (kekulized) SMILES.

Transformation steps for each SMILES:
1) Convert dative bonds (A->B) to single covalent bonds.
2) Transfer charge for each converted dative bond: donor +1, acceptor -1.
3) Kekulize aromatic systems to explicit alternating double bonds.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger


RDLogger.DisableLog("rdApp.*")


def transform_smiles(smiles: str) -> str | None:
    """Return transformed, kekulized SMILES or None if parsing/sanitizing fails."""
    if smiles is None or pd.isna(smiles):
        return None

    text = str(smiles).strip()
    if not text:
        return None

    if text.lower() in {
        "nan",
        "none",
        "api_smiles_missing",
        "smiles_csd_api",
        "smiles_csd_api_fixed",
    }:
        return None

    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return None

    rw = Chem.RWMol(mol)
    dative_edges: list[tuple[int, int]] = []
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DATIVE:
            dative_edges.append((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))

    for donor_idx, acceptor_idx in dative_edges:
        donor = rw.GetAtomWithIdx(donor_idx)
        acceptor = rw.GetAtomWithIdx(acceptor_idx)
        donor.SetFormalCharge(donor.GetFormalCharge() + 1)
        acceptor.SetFormalCharge(acceptor.GetFormalCharge() - 1)

        bond = rw.GetBondBetweenAtoms(donor_idx, acceptor_idx)
        if bond is not None:
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetIsAromatic(False)

    try:
        out = rw.GetMol()
        Chem.SanitizeMol(out)
        Chem.Kekulize(out, clearAromaticFlags=True)
        return Chem.MolToSmiles(out, kekuleSmiles=True)
    except Exception:
        return None


def choose_input_sheet(path: Path, requested_sheet: str | None) -> str:
    if requested_sheet:
        return requested_sheet

    xls = pd.ExcelFile(path)
    for sheet in xls.sheet_names:
        df = pd.read_excel(path, sheet_name=sheet, nrows=3)
        if not df.empty and len(df.columns) >= 2:
            return sheet
    raise ValueError("No suitable sheet found (needs at least 2 columns and data).")


def choose_source_smiles_column(df: pd.DataFrame) -> str:
    if "Column3" in df.columns:
        series = df["Column3"].dropna().astype(str)
        if not series.empty and series.str.contains(r"->|<-", regex=True).any():
            return "Column3"

    if len(df.columns) >= 3:
        third = df.columns[2]
        series = df[third].dropna().astype(str)
        if not series.empty and series.str.contains(r"->|<-", regex=True).any():
            return third

    return df.columns[1]


def drop_embedded_header_rows(df: pd.DataFrame, col1: str, col2: str) -> pd.DataFrame:
    c1 = df[col1].fillna("").astype(str).str.strip().str.lower()
    c2 = df[col2].fillna("").astype(str).str.strip().str.lower()

    bad_c1 = {str(col1).strip().lower(), "id", "ids"}
    bad_c2 = {str(col2).strip().lower(), "smiles", "smiles_csd_api"}
    mask = c1.isin(bad_c1) & c2.isin(bad_c2)
    if mask.any():
        return df.loc[~mask].copy()
    return df


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create CSV with first two columns + transformed SMILES."
    )
    parser.add_argument(
        "--input",
        default="SMILES2xyz.xlsx",
        help="Input Excel file (default: SMILES2xyz.xlsx).",
    )
    parser.add_argument(
        "--output",
        default="SMILES2xyz_reworked.csv",
        help="Output CSV path (default: SMILES2xyz_reworked.csv).",
    )
    parser.add_argument(
        "--sheet",
        default=None,
        help="Sheet name to use. If omitted, first suitable sheet is used.",
    )
    parser.add_argument(
        "--source-smiles-column",
        default=None,
        help=(
            "Column used for transformation. If omitted, auto-detects a column with "
            "dative notation (-> / <-), otherwise uses column 2."
        ),
    )
    parser.add_argument(
        "--output-smiles-column",
        default="Column3_reworked_smiles",
        help="Name for output SMILES column (default: Column3_reworked_smiles).",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    output_path = Path(args.output)

    sheet_name = choose_input_sheet(input_path, args.sheet)
    df = pd.read_excel(input_path, sheet_name=sheet_name)

    if len(df.columns) < 2:
        raise ValueError("Input sheet needs at least two columns.")

    col1 = df.columns[0]
    col2 = df.columns[1]
    df = drop_embedded_header_rows(df, col1, col2)
    source_col = args.source_smiles_column or choose_source_smiles_column(df)

    transformed: list[str] = []
    fail_count = 0
    for _, row in df.iterrows():
        candidate = row.get(source_col, None)
        smi = transform_smiles(candidate)

        if smi is None and source_col != col2:
            smi = transform_smiles(row.get(col2, None))

        if smi is None:
            fail_count += 1
            transformed.append("")
        else:
            transformed.append(smi)

    out_df = pd.DataFrame(
        {
            col1: df[col1],
            col2: df[col2],
            args.output_smiles_column: transformed,
        }
    )
    out_df.to_csv(output_path, index=False)

    print(f"Input sheet: {sheet_name}")
    print(f"Source SMILES column: {source_col}")
    print(f"Rows written: {len(out_df)}")
    print(f"Failed transformations: {fail_count}")
    print(f"Output: {output_path.resolve()}")


if __name__ == "__main__":
    main()
