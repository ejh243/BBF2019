#!/usr/bin/env Rscript

## Script to run Differential Gene Expression (DGE) analysis 
## And explore expression patterns of genes in the transcriptome

## LOAD REQUIRED LIBRARIES 
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 is not installed. Please install it using BiocManager before running this script.")
}
library(DESeq2)
library(ggplot2)
library(readr)
library(dplyr)


## PARSE COMMAND LINE ARGUMENTS 
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
    stop(
        paste(
            "Usage:",
            "Rscript DGE_analysis.R",
            "<count_matrix>",
            "<metadata>",
            "<output_dir>"
        )
    )
}

count_file   <- args[1]
metadata_file <- args[2]
outdir       <- args[3]

cat("Count matrix:", count_file, "\n")
cat("Metadata:", metadata_file, "\n")
cat("Output directory:", outdir, "\n\n")


## LOAD AND PARSE INPUT DATA 
# Load count data - the count matrix .txt file (FeatureCounts output)
cat("Reading in gene count matrix...\n")

counts <- read.table(
  count_file,
  header=TRUE,
  row.names=1,
  comment.char="#"
)

# Cleanup column names (optional)
colnames(counts) <- sub(
  ".*\\.([0-9]+_[A-Z]+_L[0-9]{3})Aligned.*",
  "\\1",
  colnames(counts))

# Remove annotation columns 
counts <- counts[, 6:ncol(counts)]

# Print log
cat("Number of gene features:", nrow(counts), "\n")
cat("Number of RNA-Seq samples:", ncol(counts), "\n")


# Load metadata - a .tsv file containing sample IDs and experimental design
cat("Reading in metadata...\n")

metadata <- read.table(
  metadata_file,
  header=TRUE,
  row.names=1
)

# Reorder samples in metadata to match count data
metadata <- metadata[match(colnames(counts), rownames(metadata)), ]

# Check sample matching
if (!all(colnames(counts) == rownames(metadata))) {
  stop("Sample names in count and metadata do not match!")
}
cat("Sample names in count and metadata successfully matched.\n")
cat("\n")


## RUN DESEQ2 
# Create DESeq object
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ batch + sex + age + condition
)

# Filter low counts 
# minimim 10 read counts in at least 3 samples 
cat("Applying set pre-filters:", "\n")
cat("   minimim 10 read counts in at least 3 samples", "\n")

keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

# Run DESeq2 and results 
cat("Running DESeq2...", "\n")
dds <- DESeq(dds)
res <- results(dds, name="condition_SCZ_vs_Control")


# Save output file
dge_table <- as.data.frame(res)
dge_table$associated_gene <- rownames(dge_table)

write.csv(dge_table, file.path(outdir, "DGE_results_raw.csv"), row.names = FALSE)
cat("DGE analysis complete.\n\n")

# Save normalised counts 
norm_counts <- counts(dds, normalized = TRUE)
write.csv(norm_counts, file.path(outdir, "normalised_counts.csv"))


## PRESENT SUMMARY RESULTS
# Count number of features that passed prefilters: 
passed <- round((nrow(dds)/nrow(counts)*100), 2)
cat("Number of gene features that passed prefilters:",nrow(dds), "(",passed,"% )", "\n")

# Get summaries 
cat("Summary of expressed genes\n")
print(summary(res))

cat("\nSummary of adjusted p-values (DE genes) \n")
print(summary(res$padj))


# Check no of genes in padj value below 0.05 and 0.01 
cat("\nGenes with padj < 0.05:\n", sum(res$padj < 0.05, na.rm=TRUE), "\n")
cat("\nGenes with padj < 0.01:\n", sum(res$padj < 0.01, na.rm=TRUE), "\n\n")


# Write out significant genes 
res_sig <- res[which(res$padj < 0.05), ]
res_sig[order(res_sig$padj), ]
res_sig_df <- as.data.frame(res_sig)
res_sig_df$associated_gene <- rownames(res_sig_df)

write.csv(res_sig_df, file.path(outdir, "DGE_significant_padj0.05.csv"), row.names = FALSE)
cat("\nWriting out DGE results...","\n")


## GENERATE EXPLORATORY PLOTS ## 
cat("Generating exploratory plots...","\n")

# PCA 
vsd <- vst(dds, blind=FALSE)
pcaData <- plotPCA(vsd, intgroup="condition", returnData=TRUE)

pca_plot <- ggplot(pcaData, aes(PC1, PC2, color=condition)) +
  geom_point(size=3) +
  labs(
    title = "PCA Plot",
    x = paste0("PC1: ", round(attr(pcaData, "percentVar")[1]*100), "% variance"),
    y = paste0("PC2: ", round(attr(pcaData, "percentVar")[2]*100), "% variance")
  ) +
  theme_bw()

ggsave(filename = file.path(outdir, "PCA_plot.png"), plot = pca_plot, width = 6,height = 5)


# MA plot 
ma_plot <- ggplot(dge_table, aes(baseMean, log2FoldChange)) +
  geom_point(alpha=0.3) +
  scale_x_log10() +
  geom_hline(yintercept=0, color="red") +
  labs(title="MA Plot", x="Mean expression", y="Log2 fold change") +
  theme_bw()

ggsave(filename = file.path(outdir, "MA_plot.png"), plot = ma_plot, width = 6,height = 5)


# Volcano plot 
dge_table$padj[is.na(dge_table$padj)] <- 1

volcano_plot <- ggplot(dge_table,
  aes(x=log2FoldChange, y=-log10(padj))) +
  geom_point(alpha=0.4) +
  labs(title="Volcano Plot", x="Log2 Fold Change", y="-log10(adj p-value)") +
  theme_bw()

ggsave(filename = file.path(outdir, "Volcano_plot.png"), plot = volcano_plot, width = 6,height = 5)


# Significant genes 
dge_table$significant <- dge_table$padj < 0.05

sig_genes <- ggplot(dge_table, 
  aes(log2FoldChange, -log10(padj), color=significant)) +
  geom_point(alpha=0.5) +
  scale_color_manual(values=c("grey", "red")) +
  theme_bw()

ggsave(filename = file.path(outdir, "Volcano_plot_sig_genes.png"), plot = sig_genes, width = 6,height = 5)


# End of script
cat("Plots generated.\n")