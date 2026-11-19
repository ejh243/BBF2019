#!/usr/bin/env Rscript

## Script to run Differential Transcript expression (DTE) analysis 
## And explore changes in overall abundance of a gene's transcripts between conditions

## LOAD REQUIRED LIBRARIES 
if (!requireNamespace("tximport", quietly = TRUE)) {
  stop("tximport is not installed. Please install it using BiocManager before running this script.")
}
library(tximport)
library(DESeq2)
library(ggplot2)
library(readr)
library(dplyr)
library(stringr)


## PARSE COMMAND LINE ARGUMENTS 
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
    stop(
        paste(
            "Usage:",
            "Rscript DTE_analysis.R",
            "<salmonRes_dir>",
            "<metadata>",
            "<output_dir>"
        )
    )
}

salmon_dir   <- args[1]
metadata_file <- args[2]
outdir       <- args[3]

cat("Salmon results directory:", salmon_dir, "\n")
cat("Metadata:", metadata_file, "\n")
cat("Output directory:", outdir, "\n\n")


## LOAD AND PARSE INPUT DATA 
# Read in metadata - a .tsv file containing sample IDs and experimental design
cat("Reading in metadata...\n")

metadata <- read.table(metadata_file, header=TRUE)
sample_names <- metadata$sample_id


# Extract Salmon transcript quantification results
cat("Locating Salmon Results folder...", "\n")

files <- list.files(
    path = salmon_dir,
    pattern = "quant.sf",
    recursive = TRUE,
    full.names = TRUE
)

cat("Number of RNA-Seq samples detected:", length(files), "\n")

# Rename headers 
files <- file.path(salmon_dir, metadata$sample_id, "quant.sf")
names(files) <- metadata$sample_id

# Check all files exist 
all(file.exists(files))

# Read in the files using tximport 
txi <- tximport(
    files,
    type = "salmon",
    txOut = TRUE
)

cat("Number of input transcripts:", nrow(txi$counts), "\n")


## RUN DESEQ2 ## 
# Create DESeq object
dds <- DESeqDataSetFromTximport(
    txi,
    colData = metadata,
    design = ~ batch + sex + age + condition
)


# Apply same pre-filters 
cat("Applying set pre-filters:", "\n")
cat("   minimim 10 read counts in at least 3 samples", "\n")

keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]


# Run DESeq2 and results
cat("Running DESeq2...", "\n")
dds <- DESeq(dds)
res <- results(dds, name="condition_SCZ_vs_Control")

# Save output file
dte_table <- as.data.frame(res)
dte_table$isoform <- rownames(dte_table)

cat("DTE analysis complete.\n\n")

cat("Writing results...", "\n")
write.csv(dte_table, file.path(outdir, "DTE_results_raw.csv"), row.names = FALSE)

# Save normalised counts 
norm_counts <- txi$counts(dds, normalized = TRUE)
write.csv(norm_counts, file.path(outdir, "normalised_counts.csv"))



## PRESENT RESULT SUMMARIES ##
# Count number of transcript features that passed prefilters: 
passed <- round((nrow(dds)/nrow(txi$counts)*100), 2)
cat("Number of transcript that passed prefilters:",nrow(dds), "(",passed,"% )", "\n")

# Get summaries 
cat("Summary of expressed transcripts\n")
print(summary(res))

cat("\nSummary of adjusted p-values (DE transcripts) \n")
print(summary(res$padj))


# Check no of transcripts in padj value below 0.05 and 0.01 
cat("\nTranscripts with padj < 0.05:\n", sum(res$padj < 0.05, na.rm=TRUE), "\n")
cat("\nTranscripts with padj < 0.01:\n", sum(res$padj < 0.01, na.rm=TRUE), "\n")


# Write out significant transcripts 
res_sig <- res[which(res$padj < 0.05), ]
res_sig[order(res_sig$padj), ]
res_sig_df <- as.data.frame(res_sig)
res_sig_df$associated_gene <- rownames(res_sig_df)

write.csv(res_sig_df, file.path(outdir, "DTE_significant_padj0.05.csv"), row.names = FALSE)
cat("\nWriting out DTE results...","\n")


## GENERATE EXPLORATORY PLOTS ## 
cat("Generating exploratory plots...","\n")

# MA plot 
ma_plot <- ggplot(dte_table, aes(baseMean, log2FoldChange)) +
  geom_point(alpha=0.3) +
  scale_x_log10() +
  geom_hline(yintercept=0, color="red") +
  labs(title="MA Plot", x="Mean expression", y="Log2 fold change") +
  theme_bw()

ggsave(filename = file.path(outdir, "MA_plot.png"), plot = ma_plot, width = 6,height = 5)


# Volcano plot 
dte_table$padj[is.na(dte_table$padj)] <- 1

volcano_plot <- ggplot(dte_table,
  aes(x=log2FoldChange, y=-log10(padj))) +
  geom_point(alpha=0.4) +
  labs(title="Volcano Plot", x="Log2 Fold Change", y="-log10(adj p-value)") +
  theme_bw()

ggsave(filename = file.path(outdir, "Volcano_plot.png"), plot = volcano_plot, width = 6,height = 5)


# Volcano plot - Significant DE transcripts 
dte_table$significant <- dte_table$padj < 0.05

sig_transcripts <- ggplot(dte_table, 
  aes(log2FoldChange, -log10(padj), color=significant)) +
  geom_point(alpha=0.5) +
  scale_color_manual(values=c("grey", "red")) +
  theme_bw()

ggsave(filename = file.path(outdir, "Volcano_plot_sig_transcripts.png"), plot = sig_transcripts, width = 6,height = 5)

# End of script
cat("Plots generated.\n")