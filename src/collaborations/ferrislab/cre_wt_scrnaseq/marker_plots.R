library(Seurat)
library(openxlsx)
library(ggplot2)
library(snakecase)

root_dir <- "/Users/mjl3p/Documents/projects/ferrislab/cre_wt_scrnaseq/"
#root_dir <- "/home/mjl3p/projects/ferrislab/cre_wt_scrnaseq/"


out_dir <- paste0(root_dir, "results/marker_plots/")
dir.create(out_dir, showWarnings = F, recursive = T)

# read in integrated seurat
seu_obj <- LoadSeuratRds(paste0(root_dir,
                                "results/integrate_seurat_samples/all_samples.integrated_seurat.RDS"))

metadata <- seu_obj@meta.data

metadata$sample_id <- metadata$orig.ident

metadata$condition <- sapply(metadata$sample_id, function(x) {unlist(strsplit(x, "_"))[1]})
metadata$sex <- sapply(metadata$sample_id, function(x) {unlist(strsplit(x, "_"))[2]})

seu_obj@meta.data <- metadata

# total up cell counts
sample_counts <- as.data.frame(table(metadata$sample_id))
condition_counts <- as.data.frame(table(metadata$condition,
                                        metadata$sex))

ggplot(sample_counts,
       aes(x=Var1,
           y=Freq)) +
  geom_bar(stat="identity", color="black", fill="maroon") +
  geom_text(aes(label=Freq), vjust=-0.2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle=35, hjust=1)) +
  labs(x=NULL, y="Cell Counts")
ggsave(paste0(out_dir, "sample_cell_counts.png"), width=6, height=5)


ggplot(condition_counts,
       aes(x=Var1,
           y=Freq)) +
  geom_bar(stat="identity", color="black", fill="maroon") +
  geom_text(aes(label=Freq), vjust=-0.2) +
  facet_wrap(~ Var2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle=35, hjust=1)) +
  labs(x=NULL, y="Cell Counts")
ggsave(paste0(out_dir, "condition_sex_cell_counts.png"), width=6, height=5)


# markers supplied by lab

marker_list <- list("Endothelial"="Cldn5, Flt1, Pecam1, Cdh5, Esam, Kdr, Slco1a4, Mfsd2a, Efnb2, Dll4, Gja4, Aqp4, Rgcc, Gpihbp1, Plvap, Ackr1, Selp, Prox1, Lyve1, Flt4",
                    "Pericyte"="Pdgfrb, Rgs5, Abcc9, Kcnj8, Notch3, Higd1b, Vtn, Cspg4, Atp13a5",
                    "Microglia"="Hexb, Csf1r, P2ry12, Tmem119, Cx3cr1, Fcrls, Sall1, C1qa",
                    "Astrocytes"="Aldh1l1, Slc1a3, Slc1a2, Slc2a1, Aqp4, Gja1, Fgfr3, Gpr37l1")

marker_list <- lapply(marker_list, function(x) {trimws(unlist(strsplit(x,",")))})

# check if genes are present
total_genes <- rownames(seu_obj)

missing_markers <- lapply(marker_list, function(markers) {
  
  markers[!markers %in% total_genes]
  
})

# cleaned up all I can

# set assay to RNA and join layers
DefaultAssay(seu_obj) <- "RNA"
seu_obj <- JoinLayers(seu_obj)

seu_obj <- NormalizeData(seu_obj)
seu_obj <- FindVariableFeatures(seu_obj)
seu_obj <- ScaleData(seu_obj)

# output dot plot for each marker list

Idents(seu_obj) <- "harmony_clusters"

for (cell in names(marker_list)) {
  
  markers <- marker_list[[cell]]
  
  DotPlot(seu_obj, features = markers) + RotatedAxis() +
    labs(x=NULL, y="Cluster", title=cell)
  ggsave(paste0(out_dir, to_snake_case(cell), ".dot_plot.png"), width=7, height=10, bg="white")
  
}

# read in cell marker predictions
marker_cell_types <- read.xlsx(paste0(out_dir, "cell_types_based_on_markers.xlsx"))

# merge em in
metadata$cell_id <- rownames(metadata)

metadata <- merge(metadata,
                  marker_cell_types, by="harmony_clusters")

rownames(metadata) <- metadata$cell_id

metadata <- metadata[colnames(seu_obj),]

seu_obj$marker_cell_type <- metadata$marker_cell_type

# plot it out

DimPlot(seu_obj, reduction="umap.harmony", group.by= "harmony_clusters", label=T)
ggsave(paste0(out_dir, "harmony_clusters_umap.png"), width=12, height=10)

DimPlot(seu_obj, reduction="umap.harmony", group.by= "marker_cell_type", label=T)
ggsave(paste0(out_dir, "marker_cell_types_clusters_umap.png"), width=12, height=10)

# bring in the cassia predictions
cassia_cell_types <- read.xlsx(paste0(out_dir, "cell_types_based_on_cassia.xlsx"))

metadata <- merge(metadata,
                  cassia_cell_types,
                  by="harmony_clusters")

rownames(metadata) <- metadata$cell_id

metadata <- metadata[colnames(seu_obj),]

#seu_obj$cassia_cell_type <- metadata$cassia_cell_type

seu_obj@meta.data <- metadata

DimPlot(seu_obj, reduction="umap.harmony", group.by= "cassia_cell_type", label=T, repel=T)
ggsave(paste0(out_dir, "cassia_cell_types_clusters_umap.png"), width=15, height=10)

# make plots for cell types
sample_cell_counts <- as.data.frame(table(metadata$sample_id,
                            metadata$marker_cell_type))

ggplot(sample_cell_counts,
       aes(x=Var1,
           y=Freq)) +
  geom_bar(stat="identity", color="black", fill="maroon") +
  geom_text(aes(label=Freq), vjust=-0.2) +
  facet_wrap(~ Var2, scales="free_y", ncol=2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 35, hjust=1)) +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "marker_cell_sample_counts.png"), width=9, height = 7)

# same for cassia

sample_cell_counts <- as.data.frame(table(metadata$sample_id,
                                          metadata$cassia_cell_type))

ggplot(sample_cell_counts,
       aes(x=Var1,
           y=Freq)) +
  geom_bar(stat="identity", color="black", fill="maroon") +
  geom_text(aes(label=Freq), vjust=-0.2, size=3) +
  facet_wrap(~ Var2, scales="free_y", ncol=6) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 35, hjust=1)) +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "cassia_cell_sample_counts.png"), width=14, height = 10)

# make some Violin plots

Idents(seu_obj) <- "marker_cell_type"

VlnPlot(seu_obj, features = "Atp13a5", split.by = "condition")
ggsave(paste0(out_dir, "atp13a5.violin_plot.png"), width=6, height=4)

DotPlot(seu_obj, features = marker_list$Pericyte)

FeaturePlot(seu_obj, features = "Atp13a5", split.by = "condition", reduction="umap.harmony")

# save seurat object
SaveSeuratRds(seu_obj, paste0(out_dir, "seurat.cell_named.RDS"))


