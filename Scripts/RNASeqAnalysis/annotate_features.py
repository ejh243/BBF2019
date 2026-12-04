#!/usr/bin/env python3

"""
Add transcriptome annotations to differential expression results.

Modes:
    gene        Gene-level DGE results
    transcript  Transcript-level DTE results
"""

# IMPORT REQUIRED LIBRARIES 
import argparse
import pandas as pd
import sys


# ADD FUNCTIONS 
# Function to add gene-level annotations 
def annotate_gene_level(dge_df, ann_df):
    """
    Add gene-level annotations to DGE results.

    Expected merge key:
        associated_gene
    """

    ann_gene = (
        ann_df[
            ["gene_id", 
            "associated_gene",
            "rna_type",
            "transcript_type",
            "annotation_status"]
        ].drop_duplicates()
    )

    annotated = dge_df.merge(
        ann_gene,
        how="left",
        on="associated_gene") # change to gene_id when using gencode

    return annotated


# Function to add transcript level annotations 
def annotate_transcript_level(dge_df, ann_df):
    """
    Add transcript-level annotations to DE results.

    Expected merge key:
        isoform
    """

    annotated = dge_df.merge(
        ann_df,
        how="left",
        on="isoform"
    )

    return annotated


## MAIN SCRIPT 
def main():

    # Add argument parsers 
    parser = argparse.ArgumentParser(
        description="Add transcriptome annotations to differential expression results")

    parser.add_argument("--mode", choices=["gene", "transcript"], required=True, help="Annotation mode (gene or transcript)")
    parser.add_argument("--dge", required=True, help="Raw DGE/DTE results file")
    parser.add_argument("--annotation", required=True, help="Transcriptome annotation table")
    parser.add_argument("--output", required=True, help="Annotated output file")

    args = parser.parse_args()

    # Read in the files 
    print("Loading DGE/DTE results and annotation files...")

    dge_df = pd.read_csv(args.dge)
    ann_df = pd.read_csv(args.annotation)

    print(f"DGE/DTE rows: {len(dge_df):,}")
    print(f"Annotation rows: {len(ann_df):,}")

    # Call appropriate functions 
    if args.mode == "gene":
        print("\nRunning gene-level annotation...")
        annotated_df = annotate_gene_level(dge_df, ann_df)
    
    else:
        print("\nRunning transcript-level annotation...")
        annotated_df = annotate_transcript_level(dge_df, ann_df)

    # Write out annotated results file 
    annotated_df.to_csv(args.output, index=False)

    print(f"\nAnnotated results written to:")
    print(args.output)

    print(f"Output rows: {len(annotated_df):,}")
    print("\nDone.")


if __name__ == "__main__":
    main()