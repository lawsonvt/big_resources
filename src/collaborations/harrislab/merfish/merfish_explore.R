library(Seurat)
library(SeuratObject)
library(anndataR)
library(ggplot2)

root_dir <- "/Users/mjl3p/Documents/projects/harrislab/merfish/"

out_dir <- paste0(root_dir, "results/merfish_explore/")

dir.create(out_dir, showWarnings = F, recursive = T)

merfish_file <- paste0(root_dir, "merfish-integrated.h5ad")

seu_obj <- read_h5ad(merfish_file, as = "Seurat")

metadata <- seu_obj@meta.data

table(metadata$cell_type)

DimPlot(seu_obj, reduction = "X_umap", group.by = "cell_type", label=T, repel=T)
ggsave(paste0(out_dir, "total_cell.umap.png"), width = 8, height=6)

DimPlot(seu_obj, reduction = "X_umap", group.by = "cluster", label=T, repel=T)
ggsave(paste0(out_dir, "total_cell_cluster.umap.png"), width = 10, height=6)

# get markers
DefaultAssay(seu_obj) <- "RNA"
seu_obj <- JoinLayers(seu_obj)

seu_obj <- NormalizeData(seu_obj)
seu_obj <- FindVariableFeatures(seu_obj)
seu_obj <- ScaleData(seu_obj)

Idents(seu_obj) <- "cluster"

all_markers <- FindAllMarkers(seu_obj)

saveRDS(all_markers, file=paste0(out_dir, "total_markers.RDS"))

# save seurat object
SaveSeuratRds(seu_obj, file=paste0(out_dir, "total_seurat.RDS"))


