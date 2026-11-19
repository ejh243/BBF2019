#!/bin/bash
#SBATCH --export=ALL # export all environment variables to the batch job.
#SBATCH --time=01:00:00 # Maximum wall time for the job.
#SBATCH --nodes=1 # specify number of nodes
#SBATCH --ntasks=1 # specify number of tasks per node
#SBATCH --cpus-per-task=4 
#SBATCH --mem=64G 
#SBATCH --mail-type=END # send email at job completion 
#SBATCH --mail-user=v.suresh@exeter.ac.uk # email me at job completion
#SBATCH --output=/lfs1i3/projects/e6e/LogFiles/DTE-%j.out 
#SBATCH --error=/lfs1i3/projects/e6e/LogFiles/DTE-%j.err 
#SBATCH --job-name=DTE

## bash wrapper script to run Differential Transcript Expression (DTE) analysis following Salmon quantification 

## do not store any sensitive data use config file to specify filepaths etc.

## this script needs to be submitted from the main repository folder
## Usage: sbatch Scripts/RNASeqAnalysis/02_differential_transcript_expression.sh

set -euo pipefail

echo "Starting Differential Transcript Expression (DTE) analysis job..."
echo


## Load required software and configurations 
source ./Config/config_v2.txt

source ~/miniconda3/etc/profile.d/conda.sh  # in place of module load Miniconda3
conda activate rnaseq_tools


## Set variables  
THREADS="${SLURM_CPUS_PER_TASK:-16}"

DTE_script="${SCRIPTSDIR}/RNASeqAnalysis/DTE_analysis.R"
annotation_script="${SCRIPTSDIR}/RNASeqAnalysis/annotate_features.py"

salmon_res_dir="${RNASEQDIR}/04_transcript_quantification/salmonResults"
metadata="${METADATA}"

OUTDIR="${RNASEQDIR}/04_transcript_quantification/DTE_analysis"
mkdir -p "$OUTDIR"


## Run analyses
## Step 1: Run DTE analysis
if [[ ! -f "${OUTDIR}/DTE_results_raw.csv" ]]; then
    echo "Running DTE analysis..."
    echo

    Rscript "${DTE_script}" \
        "${salmon_res_dir}" \
        "${metadata}" \
        "${OUTDIR}"

else
    echo "DTE results already exist. Skipping DTE analysis."
    echo
fi


## Step 2: Annotate DTE results
if [[ ! -f "${OUTDIR}/DTE_results_annotated.csv" ]]; then
    echo
    echo "Annotating DTE results..."

    # Check if DTE results is present 
    if [[ ! -f "${OUTDIR}/DTE_results_raw.csv" ]]; then
        echo "ERROR: DTE results file not found."
        echo "       ${OUTDIR}/DTE_results_raw.csv"
        exit 1
    fi

    # Run python script 
    python "${annotation_script}" \
        --mode transcript \
        --dge "${OUTDIR}/DTE_results_raw.csv" \
        --annotation "${TRANSCRIPTANNOTATION}" \
        --output "${OUTDIR}/DTE_results_annotated.csv"

else
    echo "Annotated DTE results already exist. Skipping annotation."
    echo
fi

echo "Completed DTE analysis and annotation job..."
echo

# End of script
