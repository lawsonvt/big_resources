library(Seurat)
library(SeuratObject)
library(DESeq2)
library(plyr)
library(dplyr)
library(openxlsx)

print("Made it here")

#root_dir <- "/Users/mjl3p/Documents/projects/gaultierlab/shreyas_gujar/snRNASeq/"
root_dir <- "/home/mjl3p/projects/gaultierlab/shreyas_gujar/snRNASeq/"

out_dir <- paste0(root_dir, "results/deg_analysis.marker_cells.no_mt/")
dir.create(out_dir, showWarnings = F)

seu_obj <- LoadSeuratRds(paste0(root_dir,
                                "results/marker_plots/seurat_marker_celltypes.RDS"))

metadata <- seu_obj@meta.data

# just do all of them
cells <- unique(seu_obj$marker_cell_type)

# set assay to RNA and join layers
DefaultAssay(seu_obj) <- "RNA"
seu_obj <- JoinLayers(seu_obj)

seu_obj <- NormalizeData(seu_obj)
seu_obj <- FindVariableFeatures(seu_obj)
seu_obj <- ScaleData(seu_obj)

# filter out mt genes
mt_genes <- grep("^mt-", rownames(seu_obj), value = TRUE)

keep <- rownames(seu_obj)[!rownames(seu_obj) %in% mt_genes]

seu_obj <- subset(seu_obj, features = keep)

# aggregate data
seu_pseudo <- AggregateExpression(
  seu_obj,
  assays = "RNA",
  slot = "counts",
  group.by = c("marker_cell_type","sample_id")
)

# Extract the count matrix
pseudobulk_matrix <- seu_pseudo$RNA

# Extract unique sample-level metadata
sample_metadata <- metadata %>%
  select(sample_id, condition) %>%
  distinct() %>%
  as.data.frame()

rownames(sample_metadata) <- sample_metadata$sample

# specify conditions / order
condition1 <- "S"
condition2 <- "O"

de_results <- lapply(cells, function(cell) {
  
  cat("Processing:", cell, "\n")
  
  cell_cols <- grep(paste0("^", cell, "_"), 
                       colnames(pseudobulk_matrix), 
                       value = TRUE)
  
  
  # Extract sample names from column names
  sample_names <- sub(paste0("^", cell, "_"), "", cell_cols)
  
  # Subset counts
  counts <- pseudobulk_matrix[, cell_cols]
  colnames(counts) <- sample_names
  
  meta <- sample_metadata[sample_names, , drop = FALSE]
  
  # Filter to only the two conditions being compared
  samples_to_keep <- meta$condition %in% c(condition1, condition2)
  counts <- counts[, samples_to_keep, drop = FALSE]
  meta <- meta[samples_to_keep, , drop = FALSE]
  
  # Keep genes with at least 10 counts in at least 2 samples
  keep <- rowSums(counts >= 10) >= 2
  counts <- counts[keep, ]
  
  meta$condition <- factor(as.character(meta$condition), levels = c(condition1, condition2))
  
  # Create DESeq2 object
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = meta,
    design = ~ condition
  )
  
  # Run DESeq2
  dds <- DESeq(dds)
  
  # Get results
  res <- results(dds, contrast = c("condition", condition1, condition2))
  
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    arrange(pvalue) %>%
    mutate(cell = cell,
           comparison = paste0(condition1, " - ", condition2))
  
  # filter out NAs
  res_df <- res_df[!is.na(res_df$padj),]
  
  return(res_df)
})
names(de_results) <- cells

de_results_out <- de_results

names(de_results_out) <- substr(names(de_results_out), 1, 31)

# save the results
write.xlsx(de_results_out, 
           file=paste0(out_dir, "total_cell.de_results.xlsx"),
           colWidths="auto")

saveRDS(de_results,
        file=paste0(out_dir, "total_cell.de_results.RDS"))