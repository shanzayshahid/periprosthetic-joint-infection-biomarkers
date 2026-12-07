
# ==========================================
# Project: PJI Bioinformatics Research
# Dataset: GSE255786
# Analysis: Differential Expression (PJI vs AF)
# ==========================================

library(GEOquery)
library(DESeq2)
library(readxl)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(pheatmap)

# 1. Load Data (Assumes working directory is project root)
counts <- read.delim("data/GSE255786/GSE255786_gene_counts.txt.gz", header = TRUE, check.names = FALSE)
gse <- getGEO("GSE255786", GSEMatrix = TRUE)
eset <- gse[[1]]
metadata <- as.data.frame(colData(eset))
metadata$sample_id <- sub(".*\[([0-9]+)\].*", "\1", metadata$title)

clinical <- read_excel("NIHMS1792307-supplement-1.xlsx", sheet = "Supp Table 2", skip = 5)
names(clinical)[1:2] <- c("sample_id", "group")
clinical <- clinical[clinical$group %in% c("PJI", "AF"), ]
clinical$sample_id <- as.character(clinical$sample_id)

# Inferred sample ID correction for sample 262
clinical$sample_id_original <- clinical$sample_id
clinical$sample_id_corrected <- clinical$sample_id
clinical$sample_id_corrected[clinical$sample_id_original == "261.833333333333"] <- "262"

count_sample_ids <- colnames(counts)[8:ncol(counts)]
clinical_ordered <- clinical[match(count_sample_ids, clinical$sample_id_corrected), ]

# 2. Construct Matrix and DESeq2 Dataset
count_matrix <- as.matrix(counts[, 8:ncol(counts)])
rownames(count_matrix) <- make.unique(as.character(counts$GeneId))
storage.mode(count_matrix) <- "integer"

metadata_ordered <- metadata[match(count_sample_ids, metadata$sample_id), ]
metadata_ordered$group <- factor(clinical_ordered$group, levels = c("AF", "PJI"))

col_data <- data.frame(group = metadata_ordered$group, row.names = count_sample_ids)

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = col_data, design = ~ group)
dds$group <- relevel(dds$group, ref = "AF")

# 3. Filter and Run DESeq2
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
dds <- DESeq(dds)

# 4. Extract Results
res <- results(dds, contrast=c("group", "PJI", "AF"))
res_df <- as.data.frame(res)
res_df$analysis_id <- rownames(res_df)

# Save results
dir.create("results", showWarnings = FALSE, recursive = TRUE)
write.csv(res_df, file = "results/PJI_vs_AF_DESeq2_results.csv", row.names = FALSE)

