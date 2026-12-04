#!/usr/bin/env python3

"""
Create a GENCODE gene lookup table.

Input:
    GENCODE GTF

Output:
    A lookup table with: 
    gene_id (ENSG), gene_name (symbol), rna_subtype (eg protein-coding, lncRNA) columns
"""

import argparse
import pandas as pd
import re
import sys

def main():

    # Add argument parser 
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True, help="GENCODE annotation GTF")
    parser.add_argument("--output", required=True, help="Output lookup TSV")

    args = parser.parse_args()


    # Load GENCODE annotation
    print("Reading GENCODE annotation...")

    records = [] 

    # Read in file 
    with open(args.gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue

            fields = line.rstrip().split("\t")

            if fields[2] != "gene":
                continue

            attrs = fields[8]

            # Extract gene attributes
            gene_id = re.search(r'gene_id "([^"]+)"', attrs)
            gene_name = re.search(r'gene_name "([^"]+)"', attrs)
            gene_type = re.search(r'gene_type "([^"]+)"', attrs)

            if gene_id and gene_name and gene_type:

                records.append({
                    "gene_id": gene_id.group(1),
                    "gene_name": gene_name.group(1),
                    "rna_subtype": gene_type.group(1)
                })


    # Create lookup table
    gencode_lookup = pd.DataFrame(records)

    print(f"Number of genes in GENCODE v49: {len(gencode_lookup):,}")
    print(f"Number of unique gene names: {gencode_lookup['gene_name'].nunique():,}")
    print(f"Number of duplicate gene names: {gencode_lookup['gene_name'].duplicated().sum():,}")
    print()


    # Create broader RNA type categories 
    # Not required for protein_coding, lncRNA, TEC and artifact feature types 
    # Pseudogene subtypes 
    pseudogene_types = ["processed_pseudogene", "unprocessed_pseudogene", "rRNA_pseudogene", 
                        "transcribed_processed_pseudogene", "transcribed_unprocessed_pseudogene",
                        "translated_processed_pseudogene", "transcribed_unitary_pseudogene",
                        "transcribed_unitary_pseudogene", "unitary_pseudogene", 
                        "IG_V_pseudogene", "TR_V_pseudogene", "IG_C_pseudogene", 
                        "TR_J_pseudogene", "IG_J_pseudogene", "IG_pseudogene"
    ]

    # Small RNA subtypes 
    smallRNA_types = ["misc_RNA", "snRNA", "sRNA", "miRNA","snoRNA","scaRNA", 
                    "rRNA", "Mt_tRNA", "Mt_rRNA",  "ribozyme", "vault_RNA" 
    ]

    # Immune segments - these are immune receptors that have start codon but no end codon, so we can treat them as separate 
    immune_types = ["IG_V_gene", "IG_D_gene", "IG_J_gene", "IG_C_gene", 
                    "TR_V_gene", "TR_J_gene", "TR_D_gene", "TR_C_gene"
    ]

    # Broad categories mapping 
    rna_categories = {
        "protein_coding": ["protein_coding"],
        "lncRNA": ["lncRNA"],
        "pseudogene": pseudogene_types,
        "small_RNA": smallRNA_types,
        "immune_segment": immune_types,
        "TEC": ["TEC"],
        "artifact": ["artifact"]
    }

    rna_type_map = {
        rna_subtype: category
        for category, rna_subtypes in rna_categories.items()
        for rna_subtype in rna_subtypes
    }

    # Add broader RNA type column
    gencode_lookup["rna_type"] = (
        gencode_lookup["rna_subtype"]
        .map(rna_type_map)
        .fillna("other")
)

    # Print log messages 
    print("Broad RNA type summary:")
    print(gencode_lookup["rna_type"].value_counts())
    print()


    # Write lookup table
    gencode_lookup.to_csv(args.output, sep="\t", index=False)
    print(f"Lookup table written to: {args.output}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        sys.stderr.write(f"ERROR: {e}\n")
        sys.exit(1)