#!/bin/bash
#SBATCH --export=ALL # export all environment variables to the batch job.
#SBATCH -p pq # submit to the serial queue
#SBATCH --time=01:00:00 # Maximum wall time for the job.
#SBATCH -A Research_Project-193495 # research project to submit under. 
#SBATCH --nodes=1 # specify number of nodes
#SBATCH --ntasks=1 # specify number of tasks per node
#SBATCH --cpus-per-task=16 # full node utilisation 
#SBATCH --mail-type=END # send email at job completion 
#SBATCH --mail-user=v.suresh@exeter.ac.uk # email me at job completion
#SBATCH --output=/lustre/home/vs455/LogFiles/CharacteriseTranscriptome-%j.out
#SBATCH --error=/lustre/home/vs455/LogFiles/CharacteriseTranscriptome-%j.err
#SBATCH --job-name=CharacteriseTranscriptome

## bash wrapper script to characterise bespoke transcriptome following SQANTI and Pigeon annotation

## do not store any sensitive data use config file to specify filepaths etc.

## this script needs to be submitted from the main repository folder
## Usage: sbatch Scripts/IsoSeqAnalysis/01_characterise_transcriptome.sh


set -euo pipefail

echo "Starting Characterising Bespoke Transcriptome job..."
echo


## Load required software and configurations 
source ./Config/config.txt

module load Miniconda3
source activate isoseq_tools 


## Set variables  
gencode_lookup_script="${SCRIPTSDIR}/IsoSeqAnalysis/createGencodeLookup.py"
annotation_script="${SCRIPTSDIR}/IsoSeqAnalysis/transcriptomeAnnotation.py"

isoforms="${TRANSCRIPTOMEDIR}/Annotation/against_gencode_v49/Final_isoform_classification/coverage_patched_classification.filtered_lite_classification.txt"

OUTDIR="${TRANSCRIPTOMEDIR}/Characterised"
mkdir -p "$OUTDIR"

output_tsv="${OUTDIR}/gencode_genes_lookup.tsv"


## Run Characterisations
## Step 1: Generate a GENCODE Gene lookup table 
if [[ ! -f "${output_tsv}" ]]; then
    echo "Creating GENCODE Gene Lookup table..."
    echo

    python "${gencode_lookup_script}" \
      --gtf "${ANNOTATIONGTF}"  \
      --output "${output_tsv}" 

else
    echo "GENCODE lookup table already exist. Skipping..."
    echo
fi


## Step 2: Characterise the transcriptome with RNA type and other annotations
if [[ ! -f "${OUTDIR}/transcriptome_annotation.csv" ]]; then
    echo "Characterising Transcriptome..."
    echo

    python "${annotation_script}" \
      --isoforms "${isoforms}"  \
      --gencode-lookup "${output_tsv}" \
      --output-dir "${OUTDIR}" 

else
    echo "Characterised transcriptome already exists. Skipping..."
    echo
fi

echo 
echo "Characterising transcriptome job complete!" 