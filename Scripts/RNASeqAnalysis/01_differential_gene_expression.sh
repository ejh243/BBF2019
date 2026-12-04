#!/bin/bash
#SBATCH --export=ALL # export all environment variables to the batch job.
#SBATCH --time=00:15:00 # Maximum wall time for the job.
#SBATCH --nodes=1 # specify number of nodes
#SBATCH --ntasks=1 # specify number of tasks per node
#SBATCH --cpus-per-task=4 
#SBATCH --mem=64G 
#SBATCH --mail-type=END # send email at job completion 
#SBATCH --mail-user=v.suresh@exeter.ac.uk # email me at job completion
#SBATCH --output=/lfs1i3/projects/e6e/LogFiles/DGE_txome_final-%j.out 
#SBATCH --error=/lfs1i3/projects/e6e/LogFiles/DGE_txome_final-%j.err 
#SBATCH --job-name=DGE_txome

## bash wrapper script to run Differential Gene Expression (DGE) analysis 
## following alignment (STAR) and quantification (FeatureCounts)

## do not store any sensitive data use config file to specify filepaths etc.

## this script needs to be submitted from the main repository folder
## Usage: sbatch Scripts/RNASeqAnalysis/01_differential_gene_expression.sh

set -euo pipefail

echo "Starting Differential Gene Expression (DGE) analysis job..."
echo


## Load required software and configurations 
source ./Config/config_v2.txt

source ~/miniconda3/etc/profile.d/conda.sh  # in place of module load Miniconda3
conda activate rnaseq_tools


## Set variables  
THREADS="${SLURM_CPUS_PER_TASK:-16}"

DGE_script="${SCRIPTSDIR}/RNASeqAnalysis/DGE_analysis.R"
annotation_script="${SCRIPTSDIR}/RNASeqAnalysis/annotate_features.py"

count="${RNASEQDIR}/03_gene_quantification/FeatureCounts_transcriptome/gene_counts_transcriptome.txt"

metadata="${METADATA}"

OUTDIR="${RNASEQDIR}/03_gene_quantification/DGE_analysis_transcriptome"
mkdir -p "$OUTDIR"


## Run analyses
## Step 1: Run DGE analysis
if [[ ! -f "${OUTDIR}/DGE_results_raw.csv" ]]; then
    echo "Running DGE analysis..."
    echo

    Rscript "${DGE_script}" \
        "${count}" \
        "${metadata}" \
        "${OUTDIR}"

else
    echo "DGE results already exist. Skipping DGE analysis."
    echo
fi


## Step 2: Annotate DGE results
if [[ ! -f "${OUTDIR}/DGE_results_annotated.csv" ]]; then
    echo
    echo "Annotating DGE results..."

    # Check if DGE results is present 
    if [[ ! -f "${OUTDIR}/DGE_results_raw.csv" ]]; then
        echo "ERROR: DGE results file not found."
        echo "       ${OUTDIR}/DGE_results_raw.csv"
        exit 1
    fi

    # Run python script 
    python "${annotation_script}" \
        --mode gene \
        --dge "${OUTDIR}/DGE_results_raw.csv" \
        --annotation "${TRANSCRIPTANNOTATION}" \
        --output "${OUTDIR}/DGE_results_annotated.csv"

else
    echo "Annotated DGE results already exist. Skipping annotation."
    echo
fi

echo "Completed DGE analysis and annotation job..."
echo

# End of script
