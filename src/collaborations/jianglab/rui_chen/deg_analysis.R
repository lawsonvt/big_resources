library(DESeq2)
library(openxlsx)
library(ggplot2)
library(ggrepel)

root_dir <- "/Users/mjl3p/Documents/projects/jianglab/rui_chen/"

out_dir <- paste0(root_dir, "results/deg_analysis/")
dir.create(out_dir, recursive = T, showWarnings = F)

# 1. Load counts
fc <- read.delim(paste0(root_dir, "YNBXSP_bam/counts.txt"), comment.char = "#", row.names = 1, check.names = FALSE)
counts <- as.matrix(fc[, 6:ncol(fc)])
colnames(counts) <- sub("_dedup-mapped-reads\\.bam$", "", basename(colnames(counts)))
counts <- counts[!grepl("^ERCC-", rownames(counts)), ]

# 2. Sample table: EDIT to match the order of colnames(counts)
colnames(counts)
coldata <- data.frame(
  condition = factor(c("WT","WT","WT","PS19","PS19","PS19"), levels = c("WT","PS19")),
  row.names = colnames(counts))

# 3. Filter low counts and run
dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= min(table(coldata$condition))
dds <- DESeq(dds[keep, ])

# 4. QC before looking at genes
vsd <- vst(dds)
plotPCA(vsd, intgroup = "condition")
plotDispEsts(dds)

pcaData <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA") +
  geom_text_repel(aes(label=name), color="black") +
  theme_bw()
ggsave(paste0(out_dir, "pca_plot.png"), width=7, height=5)

# 5. Results
resultsNames(dds)
res <- results(dds, contrast=c("condition","PS19","WT"))
# summary(res)
# shr <- lfcShrink(dds, coef = "condition_KO_vs_WT", res = res, type = "apeglm")
# plotMA(shr)

res <- as.data.frame(res)
# remove NAs
res <- res[!is.na(res$padj),]

# 6. Add gene symbols and save
gtf <- rtracklayer::import(paste0(root_dir, "GRCm39_114_ERCC.gtf"))
genes <- gtf[gtf$type == "gene"]


res$gene_id <- rownames(res)
res$gene <- genes$gene_name[match(res$gene_id, genes$gene_id)]

# reorder columns for output
res <- res[,c("gene",
              "gene_id",
              "baseMean",
              "log2FoldChange",
              "lfcSE",
              "stat",
              "pvalue",
              "padj")]


res <- res[order(res$padj), ]

# save the results
saveRDS(res, paste0(out_dir, "deg_results.RDS"))
write.xlsx(res, paste0(out_dir, "deg_results.xlsx"), colWidths = "auto")

# lets make a volcan0 plot!

subset <- res

subset$log_p <- -log10(subset$pvalue)

subset_sig <- subset[subset$padj < 0.05 &
                       abs(subset$log2FoldChange) > 0.5,]

logp_thresh <- min(subset_sig$log_p)

ggplot(subset,
       aes(x=log2FoldChange,
           y=log_p)) +
  geom_point(alpha=0.4, color="black") +
  geom_hline(yintercept = logp_thresh,
             color="red", linetype=2) +
  geom_vline(xintercept = 0.5,
             color="red", linetype=2) +
  geom_vline(xintercept = -0.5,
             color="red", linetype=2) +
  geom_point(data=subset_sig,
             color="red",
             alpha=0.4) +
  geom_text_repel(data=subset_sig,
                  aes(label=gene),
                  color="red", size=2.5,
                  max.overlaps = 50) +
  theme_bw() +
  labs(x="Log2 Fold Change", y="-log10(P-Value)")
ggsave(paste0(out_dir, "volcano_plot.png"), width=6, height=5)



