library(Seurat)
library(SeuratObject)
library(ggplot2)
library(tibble)
library(scDblFinder)
library(BiocParallel)
library(openxlsx)
library(harmony)

root_dir <- "/Users/mjl3p/Documents/projects/harrislab/merfish/"

out_dir <- paste0(root_dir, "results/endothelial_sub_subclustering/")
dir.create(out_dir, showWarnings = F)

# read in Seurat object

seu_obj <- LoadSeuratRds(paste0(root_dir,
                                "results/endothelial_subclustering/endothelial_subcluster.seurat.RDS"))

metadata <- seu_obj@meta.data

# fitler down
endo_seu <- subset(seu_obj, subset = endothelial_clusters %in% c("1","7"))

endo_meta <- endo_seu@meta.data

ggplot(endo_meta,
       aes(x=sample,
           fill=condition)) +
  geom_bar(color="black") +
  theme_bw() +
  theme(axis.text.x = element_text(angle=35, hjust=1)) +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "endothelial_subcluster.sample_cell_counts.png"),
       width=7, height=5)

endo_seu <- SCTransform(endo_seu)

endo_seu <- RunPCA(endo_seu, npcs = 50)


# inspect elbow plot
ElbowPlot(endo_seu, ndims=50) + 
  labs(title="Endothelial Subset") +
  scale_x_continuous(breaks=seq(0,50,5)) +
  scale_y_continuous(breaks=seq(0,50,5), limits=c(0,NA))
ggsave(paste0(out_dir, "endothelial_subset.pre_doublet.pca_elbow_plot.png"), width=6, height=5, bg="white")

max_pc_dim <- 15

# cluster the harmonized data
endo_seu <- FindNeighbors(endo_seu, dims = 1:max_pc_dim, reduction = "pca")
endo_seu <- FindClusters(endo_seu, cluster.name = "endothelial_clusters")

# set assay to RNA and join layers
DefaultAssay(endo_seu) <- "RNA"
endo_seu <- JoinLayers(endo_seu)

endo_seu <- NormalizeData(endo_seu)
endo_seu <- FindVariableFeatures(endo_seu)
endo_seu <- ScaleData(endo_seu)

# do some doublet finding
# run doublet finder
endo_sce <- as.SingleCellExperiment(endo_seu)

bp <- MulticoreParam(2, RNGseed=1234) # equivalent to set seed, for reproducibility
endo_sce <- scDblFinder(endo_sce, clusters="endothelial_clusters", BPPARAM=SerialParam(RNGseed = 1234),
                        samples = "sample")

endo_seu$scDblFinder.class <- endo_sce$scDblFinder.class

VlnPlot(endo_seu, group.by="orig.ident", split.by = "scDblFinder.class",
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0) + theme(legend.position = 'right')
ggsave(paste0(out_dir, "endothelial.doublet_qc_plots.png"), width=9, height=6)


doublet_counts <- as.data.frame(table(endo_seu$scDblFinder.class))

ggplot(doublet_counts, 
       aes(x=Var1, y=Freq)) +
  geom_bar(stat="identity", fill="grey", color="black") +
  geom_text(aes(label=Freq), vjust=-0.4) +
  theme_bw() +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "endothelial.doublet_counts.png"), width=4, height=5)

dbl_meta <- as.data.frame(colData(endo_sce))

saveRDS(dbl_meta, file=paste0(out_dir, "endothelial.doublet_output.RDS"))

# remove doublets, redo clustering
endo_seu <- subset(endo_seu, scDblFinder.class == "singlet")

endo_seu <- SCTransform(endo_seu)

endo_seu <- RunPCA(endo_seu, npcs = 50)

endo_seu <- RunHarmony(endo_seu, group.by.vars="sample", theta = 2)


ElbowPlot(endo_seu, ndims=50) + 
  labs(title="Endothelial Subset") +
  scale_x_continuous(breaks=seq(0,50,5)) +
  scale_y_continuous(breaks=seq(0,50,5), limits=c(0,NA))
ggsave(paste0(out_dir, "endothelial_subset.post_doublet.pca_elbow_plot.png"), width=6, height=5, bg="white")

max_pc_dim <- 15

# cluster the harmonized data
endo_seu <- FindNeighbors(endo_seu, dims = 1:max_pc_dim, reduction = "harmony")
endo_seu <- FindClusters(endo_seu, cluster.name = "endothelial_clusters", resolution = 0.8)

# create umap
endo_seu <- RunUMAP(endo_seu, dims = 1:max_pc_dim, reduction="harmony", reduction.name="umap.endothelial_pca")

DimPlot(endo_seu, reduction="umap.endothelial_pca", group.by= "endothelial_clusters",
        label=T, label.box = T) 
ggsave(paste0(out_dir, "endothelial_subcluster.umap.png"), width=7, height=5)

DimPlot(endo_seu, reduction="umap.endothelial_pca", group.by= "endothelial_clusters",
        label=T, split.by = "condition", ncol = 2) 
ggsave(paste0(out_dir, "endothelial_subcluster.per_condition.umap.png"), width=10, height=5)

# make more plots
endo_meta <- endo_seu@meta.data


ggplot(endo_meta,
       aes(x=sample,
           fill=condition)) +
  geom_bar(color="black") +
  theme_bw() +
  facet_wrap(~ endothelial_clusters, scale="free", ncol=5) +
  theme(axis.text.x = element_text(angle=35, hjust=1)) +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "endothelial_subcluster.per_cluster_sample_counts.png"),
       width=10, height=8)

# find all markers

Idents(endo_seu) <- "endothelial_clusters"

# set assay to RNA and join layers
DefaultAssay(endo_seu) <- "RNA"
endo_seu <- JoinLayers(endo_seu)

endo_seu <- NormalizeData(endo_seu)
endo_seu <- FindVariableFeatures(endo_seu)
endo_seu <- ScaleData(endo_seu)

all_markers <- FindAllMarkers(endo_seu)

saveRDS(all_markers, file=paste0(out_dir, "all_markers.RDS"))

# save file
SaveSeuratRds(endo_seu, paste0(out_dir, "endothelial_subcluster.seurat.RDS"))

