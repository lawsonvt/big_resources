library(Seurat)
library(SeuratObject)
library(ggplot2)
library(openxlsx)
library(dplyr)


root_dir <- "~/Documents/projects/lukenslab/ruonan_duan/"
#root_dir <- "~/projects/lukenslab/ruonan_duan/"

out_dir <- paste0(root_dir, "results/immune_cell_split/immune_non_immune_celltype_annotate.ruonans_version/")
dir.create(out_dir, showWarnings = F, recursive = T)

# load in excel annotations
annot_immune_raw <- read.xlsx(paste0(root_dir, "202609 immune nonimmune cell classification.xlsx"),
                              sheet=1)

annot_nonimmune_raw <- read.xlsx(paste0(root_dir, "202609 immune nonimmune cell classification.xlsx"),
                                 sheet=2)

# drop em
annot_immune_raw <- annot_immune_raw[!grepl("Remove", annot_immune_raw$Cell.type),]
annot_nonimmune_raw <- annot_nonimmune_raw[!grepl("Remove", annot_nonimmune_raw$Cell.type),]

# reformat
annot_immune_df <- lapply(annot_immune_raw$Cell.type, function(cell_type) {
  
  data_row <- annot_immune_raw[annot_immune_raw$Cell.type == cell_type,]
  
  data.frame(immune_cell_type = cell_type,
             cluster = trimws(unlist(strsplit(data_row$Cluster, ","))))
  
})
annot_immune_df <- bind_rows(annot_immune_df)

annot_nonimmune_df <- lapply(annot_nonimmune_raw$Cell.type, function(cell_type) {
  
  data_row <- annot_nonimmune_raw[annot_nonimmune_raw$Cell.type == cell_type,]
  
  data.frame(nonimmune_cell_type = cell_type,
             cluster = trimws(unlist(strsplit(data_row$Cluster, ","))))
  
})
annot_nonimmune_df <- bind_rows(annot_nonimmune_df)

# laod in seurat objects
immune_seu <- LoadSeuratRds(paste0(root_dir, "results/immune_cell_split/immune_cell_subclustering/subset_immune.seurat.RDS"))

immune_metadata <- immune_seu@meta.data
immune_metadata$cell_id <- rownames(immune_metadata)

# merge in cell annotations
immune_metadata <- merge(immune_metadata,
                         annot_immune_df,
                         by.x="immune_clusters",
                         by.y="cluster")
rownames(immune_metadata) <- immune_metadata$cell_id

# subset seurat object
immune_seu <- subset(immune_seu, cells = immune_metadata$cell_id)

# add in metadata
immune_seu@meta.data <- immune_metadata[colnames(immune_seu),]

# plot UMAP with names
DimPlot(immune_seu, reduction = "umap.immune_pca",
        group.by="immune_cell_type", label=T, repel = T)
ggsave(paste0(out_dir, "immune_cell.umap.png"), width=8, height=6)

# save seurat object
SaveSeuratRds(immune_seu, file=paste0(out_dir, "immune_cells_named.seurat.RDS"))

rm(immune_seu)
gc()

# same for nonimmune

nonimmune_seu <- LoadSeuratRds(paste0(root_dir, "results/immune_cell_split/nonimmune_cell_subclustering/subset_nonimmune.seurat.RDS"))

nonimmune_metadata <- nonimmune_seu@meta.data
nonimmune_metadata$cell_id <- rownames(nonimmune_metadata)

# merge in cell annotations
nonimmune_metadata <- merge(nonimmune_metadata,
                         annot_nonimmune_df,
                         by.x="nonimmune_clusters",
                         by.y="cluster")
rownames(nonimmune_metadata) <- nonimmune_metadata$cell_id

# subset seurat object
nonimmune_seu <- subset(nonimmune_seu, cells = nonimmune_metadata$cell_id)

# add in metadata
nonimmune_seu@meta.data <- nonimmune_metadata[colnames(nonimmune_seu),]

# plot UMAP with names
DimPlot(nonimmune_seu, reduction = "umap.nonimmune_pca",
        group.by="nonimmune_cell_type", label=T, repel = T)
ggsave(paste0(out_dir, "nonimmune_cell.umap.png"), width=8, height=6)

# save seurat object
SaveSeuratRds(nonimmune_seu, file=paste0(out_dir, "nonimmune_cells_named.seurat.RDS"))

