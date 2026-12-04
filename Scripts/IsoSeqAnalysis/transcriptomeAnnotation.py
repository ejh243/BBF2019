#!/usr/bin/env python3

"""
Characterise final isoform transcriptome 

Input:
    final isoform classification (TXT)
    gencode gene lookup (TSV)

Output:
    transcriptome annotation (CSV)
    characterised novel transcripts (CSV)
    characterised novel antisense transcripts (CSV)
    characterised other fusion transcripts (CSV)
"""

# Load required packages 
import argparse
import pandas as pd
import numpy as np
import re
import os
import sys


# CUSTOM FUNCTION  
def classify_name(name):
    """
    Classify Pigeon novel genes into subcategories based on assigned geneID patterns 
    """
    # If ends with number 
    if re.match(r"^novelGene_\d+$", name):
        return "novel_numbered"

    # If ends with AS
    if re.match(r"^novelGene_.+_AS$", name):
        return "novel_antisense"

    # Other novel gene naming styles 
    if name.startswith("novelGene_"):
        return "novel_other"

    return "not_novel"


def main():

    # ADD ARGUMENT PARSER 
    parser = argparse.ArgumentParser()
    parser.add_argument("--isoforms", required=True, help="Final isoform classification table TXT")
    parser.add_argument("--gencode-lookup", required=True, help="GENCODE gene lookup TSV")
    parser.add_argument("--output-dir", required=True, help="Output directory")

    args = parser.parse_args()


    ## ADD RNA TYPE ANNOTATION TO ISOFORM CLASSIFICATION TABLE 
    # Read in the input files
    isoform_classify = pd.read_csv(args.isoforms, sep="\t")
    gencode_lookup = pd.read_csv(args.gencode_lookup, sep="\t")

    print(f'Number of isoform transcripts: {len(isoform_classify)}')
    print(f'Number of unique genes captured: {isoform_classify["associated_gene"].nunique()}')
    print("")

    print("\nAdding RNA type annotations...")

    # Add priority of rna-type assignment when mapping  
    priority = {
        "artifact": 1,
        "TEC": 2,
        "immune_segment": 3,
        "small_RNA": 4,
        "pseudogene": 5,
        "lncRNA": 6,
        "protein_coding": 7,
    }

    # Assign the highest-priority category for each gene entry
    rna_lookup = (
        gencode_lookup
        .assign(priority=gencode_lookup["rna_type"].map(priority))
        .sort_values(["gene_name", "priority"], ascending=[True, False])
        .drop_duplicates("gene_name")
        [["gene_id", "gene_name", "rna_type"]]
    )

    # Merge into a new transcriptome dataframe 
    transcriptome = isoform_classify.merge(
        rna_lookup,
        left_on="associated_gene",
        right_on="gene_name",
        how="left"
    )

    # Gene names not found in the lookup -> "other"
    transcriptome["rna_type"] = transcriptome["rna_type"].fillna("other")

    # Remove the additional gene_name column 
    transcriptome = transcriptome.drop(columns="gene_name")


    ## ADD GENE NOVELTY TYPE COLUMN (as seen in Pigeon classification)
    print("\nAdding Gene novelty type annotation...")
    transcriptome["annotation_status"] = np.where(
        transcriptome["associated_gene"].str.startswith("novelGene_"),
        "novel",
        "known")

    print(f"Known genes: {(transcriptome['annotation_status'] == 'known').sum():,}")
    print(f"Novel genes: {(transcriptome['annotation_status'] == 'novel').sum():,}")


    ## CREATE TRANSCRIPTOME ANNOTATION TABLE 
    annotation = transcriptome[['isoform', 'chrom', 'strand', 'length', 'exons', 'structural_category',
                            'associated_gene', 'associated_transcript', 'ref_length', 'ref_exons', 'gene_id',
                            'rna_type', 'annotation_status']].copy()


    ## GENERATE NOVEL INTERGENIC OUTPUT 
    # Determine novel gene subcategory 
    annotation["novel_name_pattern"] = annotation["associated_gene"].apply(classify_name)

    # Extract and write out novel intergenic genes/transcripts
    novel_int = annotation[annotation["novel_name_pattern"]=="novel_numbered"].copy()

    # Write out file 
    print("\nIdentifying Novel Intergenic transcripts (novel gene loci)...")
    print(f"Transcripts: {len(novel_int):,}")
    print(f"Genes: {novel_int['associated_gene'].nunique():,}")
    print("\nWriting output file...")
    
    novel_int.to_csv(os.path.join(args.output_dir, "novel_genes.csv"), index=False)


    ## CHARACTERTISE NOVEL ANTISENSE TRANSCRIPTS 
    novel_AS = annotation[annotation["novel_name_pattern"]=="novel_antisense"].copy()

    # Determine target gene (sense) of antisense transcripts 
    novel_AS["target_gene"] = (novel_AS["associated_gene"]
                            .str.replace("^novelGene_", "", regex=True)
                            .str.replace("_AS$", "", regex=True))

    # Add RNA type of target genes 
    gene_type_dict = dict(zip(gencode_lookup["gene_name"], gencode_lookup["rna_type"]))

    novel_AS["target_type"] = (novel_AS["target_gene"].map(gene_type_dict))
    novel_AS["target_type"].value_counts()

    # Write out file 
    print("\nIdentifying Novel Antisense (AS) transcripts")
    print(f"Transcripts: {len(novel_AS):,}")
    print(f"Genes: {novel_AS['associated_gene'].nunique():,}")
    print("\nWriting output file...")

    novel_AS.to_csv(os.path.join(args.output_dir, "antisense_transcripts.csv"), index=False)


    ## GENERATE FUSION TRANSCRIPTS TABLE 
    # Filtering out the known "other" genes 
    other_known = annotation[(annotation["rna_type"]=="other") &
                            (annotation["annotation_status"]=="known")
    ].copy()

    # Remove "novel naming pattern" col from DF
    other_known.drop("novel_name_pattern", axis=1, inplace=True)

    # Count number of "_" i.e. fusions 
    other_known["associated_gene"].str.count("_").value_counts()

    # Break the other-known fusion genes into two gene parts 
    other_known["gene1"] = other_known["associated_gene"].str.split("_").str[0]
    other_known["gene2"] = other_known["associated_gene"].str.split("_").str[1]

    # Map each gene to the RNA type using lookup 
    other_known["gene1_rnatype"] = other_known["gene1"].map(gene_type_dict)
    other_known["gene2_rnatype"] = other_known["gene2"].map(gene_type_dict)

    # Write out file
    print("\nIdentifying Fusion transcripts...")
    print(f"Transcripts: {len(other_known):,}")
    print(f"Fusion genes: {other_known['associated_gene'].nunique():,}")
    print("\nWriting output file...")

    other_known.to_csv(os.path.join(args.output_dir, "fusion_transcripts.csv"), index=False)


    # GENERATE FINAL CHARACTERISED TRANSCRIPTOME TABLE 
    # Create a transcript type column 
    annotation["transcript_type"] = annotation["rna_type"]

    # Split "other" into novel and antisense 
    annotation.loc[annotation["novel_name_pattern"] == "novel_numbered",
        "transcript_type"
    ] = "novel_intergenic"

    annotation.loc[
        annotation["novel_name_pattern"] == "novel_antisense",
        "transcript_type"
    ] = "novel_antisense"

    annotation.drop("novel_name_pattern", axis=1, inplace=True)

    # Characterise remaining fusion and other categories 
    annotation.loc[
        annotation["structural_category"] == "fusion",
        "transcript_type"
    ] = "other_fusion"

    annotation.loc[
        annotation["transcript_type"] == "other",
        "transcript_type"
    ] = "other_fusion"

    # Write out file 
    print("\nWriting final Transcriptome Annotation file...")
    annotation.to_csv(os.path.join(args.output_dir, "transcriptome_annotation.csv"), index=False)



if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        sys.stderr.write(f"ERROR: {e}\n")
        sys.exit(1)