#!/usr/bin/env python3

"""
Add transcriptome annotations to filtered Iso-Seq GFF.

Input:
    transcriptome annotation CSV
    filtered collapsed GFF

Output:
    characterised transcriptome GFF
"""

import argparse
import pandas as pd
import re
import sys


# Function to pick relevant attributes from transcriptome annotation file 
def build_lookup(annotation):
    lookup = (
        annotation
        .set_index("isoform")
        [[
            "associated_gene",
            "gene_id",
            "rna_type",
            "transcript_type",
            "annotation_status",
            "structural_category"
        ]]
        .to_dict("index")
    )

    return lookup


# Function to reannotate Pigeon's collapsed GFF with above attributes 
def reannotate_gff(input_gff, output_gff, lookup):

    # Initialise no of transcripts annotated 
    transcripts_updated = 0

    # Open the I/O GTF files 
    with open(input_gff) as fin, open(output_gff, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue

            # Extract transcript ID attribute from col8 
            fields = line.rstrip().split("\t")
            attrs = fields[8]
            tx_match = re.search(r'transcript_id "([^"]+)"', attrs)

            # Only write for entries with matching transcript IDs
            if not tx_match:
                fout.write(line)
                continue

            tx = tx_match.group(1)

            if tx not in lookup:
                fout.write(line)
                continue

            # Add additional attributes 
            gene_name = lookup[tx]["associated_gene"]
            gene_id = lookup[tx]["gene_id"]
            rna_type = lookup[tx]["rna_type"]
            transcript_type = lookup[tx]["transcript_type"]
            annotation_status = lookup[tx]["annotation_status"]
            structural_category = lookup[tx]["structural_category"]

            fields[8] = (
                f'gene_id "{gene_id}"; '
                f'gene_name "{gene_name}"; '
                f'transcript_id "{tx}"; '
                f'rna_type "{rna_type}"; '
                f'transcript_type "{transcript_type}"; '
                f'annotation_status "{annotation_status}"; '
                f'structural_category "{structural_category}";'
            )

            # Write out file
            fout.write("\t".join(fields) + "\n")

            # Update no of transcripts annotated
            transcripts_updated += 1

    return transcripts_updated


# Main script 
def main():

    # Add argument parser
    parser = argparse.ArgumentParser(description="Add transcriptome annotations to filtered GFF")

    parser.add_argument("--annotation", required=True, help="Transcriptome annotation CSV")
    parser.add_argument("--gff", required=True, help="Filtered transcriptome GFF")
    parser.add_argument("--output", required=True, help="Output characterised GFF")

    args = parser.parse_args()

    print("Reading transcriptome annotation...")
    ann = pd.read_csv(args.annotation)

    print(f"Number of annotated transcripts: {len(ann):,}")

    print("Building lookup table...")
    lookup = build_lookup(ann)

    print(f"Lookup entries: {len(lookup):,}")

    print("Re-annotating GFF...")
    transcripts_updated = reannotate_gff(args.gff, args.output, lookup)

    print(f"Transcripts updated: {transcripts_updated:,}")
    print(f"Output written to: {args.output}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        sys.stderr.write(f"ERROR: {e}\n")
        sys.exit(1)