#!/usr/bin/env python3
"""
Generate a presence/absence matrix from EggNOG-mapper annotation files in one or more directories.

Usage:
    python eggnog_pa_matrix_multi.py dir1 dir2 dir3 output_file.csv
"""

import pandas as pd
import glob
import os
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description="Generate presence/absence matrix from EggNOG annotations")
    parser.add_argument("input_dirs", nargs="+", help="One or more directories containing .emapper.annotations files")
    parser.add_argument("output_file", help="CSV file to save the presence/absence matrix")
    return parser.parse_args()

def main():
    args = parse_args()

    # Gather all annotation files from all directories
    files = []
    for d in args.input_dirs:
        files.extend(glob.glob(os.path.join(d, "*.emapper.annotations")))

    if not files:
        print(f"No .emapper.annotations files found in {args.input_dirs}")
        return

    pa_dict = {}

    for f in files:
        genome = os.path.basename(f).replace(".emapper.annotations", "")
        # Read annotation file
        df = pd.read_csv(f, sep="\t", comment="#", header=None)
        df.columns = [
            "query_name", "seed_ortholog", "evalue", "score", "eggNOG_OG", 
            "tax_scope", "OGs", "COG_category", "description", "GO", "KEGG_ko",
            "KEGG_pathway", "KEGG_module", "KEGG_reaction", "KEGG_rclass", 
            "BRITE", "PFAMs", "TIGRFAMs", "SignalP", "Others", "Pfam_domain"
        ]

        # Unique EggNOG orthologs per genome
        pa_dict[genome] = df["eggNOG_OG"].dropna().drop_duplicates().to_list()

    # Combine into presence/absence matrix
    all_ogs = sorted({og for ogs in pa_dict.values() for og in ogs})
    matrix = pd.DataFrame(0, index=all_ogs, columns=pa_dict.keys())
    for genome, ogs in pa_dict.items():
        matrix.loc[ogs, genome] = 1

    # Save to CSV
    matrix.to_csv(args.output_file, index=True)  # index=True keeps OGs as row labels

    print(f"Presence/absence matrix saved to {args.output_file}")

if __name__ == "__main__":
    main()

