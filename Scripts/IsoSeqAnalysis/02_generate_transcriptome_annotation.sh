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
#SBATCH --output=/lustre/home/vs455/LogFiles/GenerateAnnotations-%j.out
#SBATCH --error=/lustre/home/vs455/LogFiles/GenerateAnnotations-%j.err
#SBATCH --job-name=GenerateAnnotations

## bash wrapper script to generate final transcriptome GTF and FASTA files

## do not store any sensitive data use config file to specify filepaths etc.

## this script needs to be submitted from the main repository folder
## Usage: sbatch Scripts/IsoSeqAnalysis/02_generate_transcriptome_annotation

set -euo pipefail

echo "Starting Updated Transcriptome Annotation job..."
echo


## Load required software and configurations 
source ./Config/config.txt

module load Miniconda3
source activate isoseq_tools 


## Set variables  
reannotate_script="${SCRIPTSDIR}/IsoSeqAnalysis/reannotateFinalGTF.py"

collapsed_filt_isoforms="${TRANSCRIPTOMEDIR}/Isoforms/collapsed.sorted.filtered_lite.gff" 
collapsed_fasta="${TRANSCRIPTOMEDIR}/Isoforms/collapsed.fasta"

transcriptome_annotation="${TRANSCRIPTOMEDIR}/Characterised/transcriptome_annotation.csv"

output_gff="${TRANSCRIPTOMEDIR}/Characterised/characterised_transcriptome.gff"
output_fasta="${TRANSCRIPTOMEDIR}/Characterised/final_transcriptome.fasta"
output_ids="${TRANSCRIPTOMEDIR}/Characterised/final_isoform_ids.txt"


## Generate updated annotations
## Step 1: Reannotate the final isoform GTF 
if [[ ! -f "${output_gff}" ]]; then
    echo "Generating updated transcriptome GTF file..."
    echo

    python "${reannotate_script}" \
    --annotation "${transcriptome_annotation}" \
    --gff "${collapsed_filt_isoforms}" \
    --output "${output_gff}"

else
    echo "Updated transcriptome GTF already exist. Skipping..."
    echo
fi


# Step 2: Generate FASTA file of final isoforms
if [[ ! -f "${output_fasta}" ]]; then
    echo "Generating updated transcriptome FASTA file..."
    echo

    # Extract only transcript IDs 
    cut -d',' -f1 "${transcriptome_annotation}" | tail -n +2 > "${output_ids}"

    # Simplify headers from collapsed FASTA file 
    awk '
        /^>/ {
            split(substr($1,2), a, "|")
            print ">" a[1]
            next
        }
        {print}
    ' "${collapsed_fasta}" \
    > "${collapsed_fasta%.txt}.simplified.txt"

    # Filter FASTA to only contain final transcripts
    seqtk subseq "${collapsed_fasta%.txt}.simplified.txt" "${output_ids}" > "${output_fasta}"

else
    echo "Updated transcriptome FASTA already exist. Skipping..."
    echo
fi

echo "Job complete!"
