library(DESeq2)
library(mashr)
library(purrr)
library(dplyr)
library(snakecase)
library(ggplot2)

root_dir <- "~/Documents/projects/sheybanilab/stef_maslova/"

out_dir <- paste0(root_dir, "results/salmon_deg_mashr.direct_comparison/")
dir.create(out_dir, showWarnings = F, recursive = T)

# this workflow has been copied from Claude output, caveat emptor

# read in DEG data
results_list <- readRDS(paste0(root_dir, 
                               "results/salmon_deg_analysis.direct_comparison/deg_results.RDS"))
# rename rownames with gene IDs
results_list <- lapply(results_list, function(x) {
  rownames(x) <- x$gene_id
  
  return(x)
})

# Find common genes across all comparisons
common_genes <- reduce(map(results_list, rownames), intersect)

# create an xref
gene_xref <- results_list[[1]][common_genes,c("gene_id","gene_symbol")]

# Build Bhat (effect sizes) and Shat (standard errors) matrices
Bhat <- sapply(results_list, function(res) res[common_genes, "log2FoldChange"])
Shat <- sapply(results_list, function(res) res[common_genes, "lfcSE"])

# ensure correct row and column names
rownames(Bhat) <- rownames(Shat) <- common_genes
colnames(Bhat) <- colnames(Shat) <- names(results_list)

# Drop genes with any NA (e.g. from DESeq2's outlier/low-count NA-ing)
keep <- complete.cases(Bhat) & complete.cases(Shat)
Bhat <- Bhat[keep, ]
Shat <- Shat[keep, ]

# setup the mash data object
data <- mash_set_data(Bhat, Shat)

# estimate the null correlation since we have shared samples between comparisons
# i.e. these are not independent comparisons

Vhat <- estimate_null_correlation_simple(data)
data <- mash_set_data(Bhat, Shat, V = Vhat)

# Mash needs a set of candidate covariance matrices describing patterns effects 
# might follow (shared-and-equal across all comparisons, specific to one comparison, 
#               shared-but-different-magnitude, etc.). 
# Best practice is to combine canonical patterns with data-driven patterns 
# learned from your strongest hits.

# --- Canonical covariance matrices (simple structured patterns) ---
U_c <- cov_canonical(data)

# --- Data-driven covariance matrices, learned from the genes with 
#     strongest signal (using a "1-by-1" analysis to find them first) ---
m_1by1 <- mash_1by1(data)
strong_subset <- get_significant_results(m_1by1, thresh = 0.05)

# Learn covariance patterns from strong hits using PCA + extreme deconvolution
U_pca <- cov_pca(data, npc = min(5, ncol(Bhat) - 1), subset = strong_subset)
U_ed  <- cov_ed(data, U_pca, subset = strong_subset)

# Combine canonical + data-driven matrices
U <- c(U_c, U_ed)

# Do the mash (fit the mash model)
m <- mash(data, Ulist = U)

# Posterior probability that each gene is DE (lfsr = local false sign rate,
# mash's analog to an adjusted p-value / posterior significance measure)
lfsr <- get_lfsr(m)          # genes x comparisons
post_mean <- get_pm(m)       # posterior mean effect sizes (shrunk)
post_sd <- get_psd(m)        # posterior standard deviations

# confidence values (equivalent to the posteriors i was using before)
p <- 1 - lfsr

# compare and integrate into the DEG results

# simplify the results
results_list_simple <- lapply(results_list, function(x) {
  
  contrast <- unique(x$contrast)
  
  subset <- x[,c("gene_id","gene_symbol","log2FoldChange","pvalue","padj")]
  colnames(subset)[3:5] <- paste0(colnames(subset)[3:5], ".", to_snake_case(contrast))
  
  return(subset)
})

# merge em up

total_df <- reduce(results_list_simple, inner_join, by=c("gene_id","gene_symbol"))


# convert and integrate the mashr results

pm_df <- as.data.frame(post_mean)
colnames(pm_df) <- paste0("pm.", to_snake_case(colnames(pm_df)))

pm_df$gene_id <- rownames(pm_df)

p_df <- as.data.frame(p)
colnames(p_df) <- paste0("post_p.", to_snake_case(colnames(p_df)))

p_df$gene_id <- rownames(p_df)

# merge them in
total_df <- merge(total_df,
                  merge(p_df,pm_df,by="gene_id"),
                  by="gene_id")

# do some tests
max_fdr <- 0.1

total_df$joint_p.car_fus_2_control <- total_df$post_p.fus_control *
  total_df$post_p.car_control

sig_both_ind <- total_df[total_df$padj.car_control < max_fdr &
                           total_df$padj.fus_control < max_fdr,]


gene <- "ENSMUSG00000024308.16"

Bhat[gene,]
Shat[gene,]

lfsr[gene,]

total_df[total_df$gene_id == gene,]

m_1by1 <- mash_1by1(data)

get_lfsr(m_1by1)[gene, ]
