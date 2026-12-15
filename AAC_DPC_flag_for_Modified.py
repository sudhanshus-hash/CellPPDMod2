#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import re
import argparse
from pathlib import Path

import pandas as pd

# Standard amino acids (no X)
aas = list("ACDEFGHIKLMNPQRSTVWY")


def clean_seq(seq):
    """Clean sequence for AAC/DPC calculation."""
    seq = str(seq).upper()

    # Replace non-natural residues with X
    seq = re.sub(r"\{nnr:.*?\}", "X", seq, flags=re.IGNORECASE)

    # Remove all other modifications
    seq = re.sub(r"\{.*?\}", "", seq)

    return seq


def calc_dpc(seq):
    """Calculate dipeptide composition."""
    seq = clean_seq(seq)

    # Remove X before DPC calculation
    seq = seq.replace("X", "")

    n = len(seq)

    dpc_keys = [a1 + a2 for a1 in aas for a2 in aas]

    if n < 2:
        return {dp: 0 for dp in dpc_keys}

    counts = {dp: 0 for dp in dpc_keys}

    for i in range(n - 1):
        dp = seq[i:i + 2]
        if dp in counts:
            counts[dp] += 1

    total = n - 1

    return {dp: counts[dp] / total for dp in dpc_keys}


def calc_aac(seq):
    """Calculate amino acid composition."""
    seq = clean_seq(seq)

    # Remove X before AAC calculation
    seq = seq.replace("X", "")

    n = len(seq)

    if n == 0:
        return {aa: 0 for aa in aas}

    return {aa: seq.count(aa) / n for aa in aas}


def add_modification_flags(df):
    """Add modification flags and peptide length."""
    df = df.copy()

    seq = df["sequence"].fillna("").astype(str)

    df["flag_nt"] = seq.str.contains(
        r"\{nt:.*?\}", case=False, regex=True
    ).astype(int)

    df["flag_ct"] = seq.str.contains(
        r"\{ct:.*?\}", case=False, regex=True
    ).astype(int)

    df["flag_ptm"] = seq.str.contains(
        r"\{ptm:.*?\}", case=False, regex=True
    ).astype(int)

    df["flag_nnr"] = seq.str.contains(
        r"\{nnr:.*?\}", case=False, regex=True
    ).astype(int)

    df["flag_cyc"] = seq.str.contains(
        r"\{cyc:.*?\}", case=False, regex=True
    ).astype(int)

    df["flag_d"] = seq.str.contains(
        r"\{d.*?\}", case=False, regex=True
    ).astype(int)

    # Length after cleaning (NNR counts as one residue)
    df["length"] = seq.apply(clean_seq).str.len()

    return df


def process_file(input_csv, output_dir):
    """Generate AAC, DPC and flag files."""
    df = pd.read_csv(input_csv)

    if "sequence" not in df.columns:
        raise ValueError("Input CSV must contain a 'sequence' column.")

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    stem = Path(input_csv).stem

    # ---------------- DPC ----------------
    dpc_df = df["sequence"].apply(calc_dpc).apply(pd.Series)
    df_dpc = pd.concat([df, dpc_df], axis=1)
    dpc_file = output_dir / f"{stem}.dpc"
    df_dpc.to_csv(dpc_file, index=False)

    # ---------------- AAC ----------------
    aac_df = df["sequence"].apply(calc_aac).apply(pd.Series)
    df_aac = pd.concat([df, aac_df], axis=1)
    aac_file = output_dir / f"{stem}.aac"
    df_aac.to_csv(aac_file, index=False)

    # ------------ AAC + Flags ------------
    df_aac_flag = add_modification_flags(df_aac)
    aac_flag_file = output_dir / f"{stem}.aac_flag"
    df_aac_flag.to_csv(aac_flag_file, index=False)

    # ------------ DPC + Flags ------------
    df_dpc_flag = add_modification_flags(df_dpc)
    dpc_flag_file = output_dir / f"{stem}.dpc_flag"
    df_dpc_flag.to_csv(dpc_flag_file, index=False)

    print("Generated files:")
    print(f"  {aac_file}")
    print(f"  {dpc_file}")
    print(f"  {aac_flag_file}")
    print(f"  {dpc_flag_file}")


def main():
    parser = argparse.ArgumentParser(
        description="Generate AAC, DPC, AAC_flag and DPC_flag files from a peptide CSV."
    )

    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input CSV file containing a 'sequence' column.",
    )

    parser.add_argument(
        "-o",
        "--output-dir",
        default=".",
        help="Directory to save output files (default: current directory).",
    )

    args = parser.parse_args()

    process_file(args.input, args.output_dir)


if __name__ == "__main__":
    main()