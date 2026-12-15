library(Seurat)
library(SeuratObject)
library(openxlsx)
library(ggplot2)
library(ggrepel)
library(snakecase)
library(cowplot)
library(gtools)

root_dir <- "/Users/mjl3p/Documents/projects/gaultierlab/shreyas_gujar/snRNASeq/"
#root_dir <- "/home/mjl3p/projects/gaultierlab/shreyas_gujar/snRNASeq/"

out_dir <- paste0(root_dir, "results/marker_plots/")
dir.create(out_dir, showWarnings = F)

seu_obj <- LoadSeuratRds(paste0(root_dir,
                                "results/cell_type_naming/seurat.cell_named.RDS"))

metadata <- seu_obj@meta.data

# load in markers

marker_file <- paste0(root_dir, "Siling_Kipnis_lab_mouse_brain_markers.xlsx")

raw_markers <- read.xlsx(marker_file, rows = 1:15)

marker_list <- lapply(raw_markers$major_cell_type, function(cell) {
  
  data_row <- raw_markers[raw_markers$major_cell_type == cell,]
  
  markers <- trimws(c(unlist(strsplit(data_row$primary_markers, ";")),
                      unlist(strsplit(data_row$supporting_markers, ";"))))
  
  return(markers)
})
names(marker_list) <- raw_markers$major_cell_type

# check for missing markers

total_genes <- rownames(seu_obj)

missing_markers <- lapply(marker_list, function(markers) {
  
  markers[!markers %in% total_genes]
  
})

# only missing Pf4, aliases are also not present

# MAKE SOME PLOTS!!!!

# set assay to RNA and join layers
DefaultAssay(seu_obj) <- "RNA"
seu_obj <- JoinLayers(seu_obj)

seu_obj <- NormalizeData(seu_obj)
seu_obj <- FindVariableFeatures(seu_obj)
seu_obj <- ScaleData(seu_obj)

# output dot plot for each marker list

Idents(seu_obj) <- "harmony_clusters"

plot_dir <- paste0(out_dir, "cluster_major_celltype/")
dir.create(plot_dir, showWarnings = F)

for (cell in names(marker_list)) {
  
  markers <- marker_list[[cell]]
  
  DotPlot(seu_obj, features = markers) + RotatedAxis() +
    labs(x=NULL, y="Cluster", title=cell)
  ggsave(paste0(plot_dir, to_snake_case(cell), ".dot_plot.png"), width=7, height=10, bg="white")
  
}

# one big plot
total_markers <- unique(unlist(marker_list))

# read in determined cell types based on markers
cell_types <- read.xlsx(paste0(out_dir, "marker_based_cell_names.xlsx"))
colnames(cell_types)[1] <- "harmony_clusters"

# merge em in
cell_types$harmony_clusters <- factor(as.character(cell_types$harmony_clusters),
                                      levels=levels(metadata$harmony_clusters))

metadata <- merge(metadata,
                  cell_types,
                  by="harmony_clusters")

rownames(metadata) <- metadata$cell_id

metadata <- metadata[colnames(seu_obj),]

seu_obj$marker_cell_type <- metadata$marker_cell_type

DimPlot(seu_obj, reduction="umap.harmony", group.by=c("harmony_clusters","marker_cell_type"), label=T,
        label.box = T, repel = T)
ggsave(paste0(out_dir, "umap.clusters_marker_cell_types.png"), width=16, height = 7)


# make dot plots for the new cell types
Idents(seu_obj) <- "marker_cell_type"

plot_dir <- paste0(out_dir, "cell_predict_major_celltype/")
dir.create(plot_dir, showWarnings = F)

for (cell in names(marker_list)) {
  
  markers <- marker_list[[cell]]
  
  DotPlot(seu_obj, features = markers) + RotatedAxis() +
    labs(x=NULL, y="Cluster", title=cell)
  ggsave(paste0(plot_dir, to_snake_case(cell), ".dot_plot.png"), width=7, height=5, bg="white")
  
}

# neuronal subtypes

raw_sub_markers <- read.xlsx(marker_file, rows=20:35)

sub_marker_list <- lapply(raw_sub_markers$neuronal_subclass, function(cell) {
  
  data_row <- raw_sub_markers[raw_sub_markers$neuronal_subclass == cell,]
  
  markers <- trimws(c(unlist(strsplit(data_row$primary_markers, ";")),
                      unlist(strsplit(data_row$supporting_markers, ";"))))
  
  return(markers)
})
names(sub_marker_list) <- raw_sub_markers$neuronal_subclass

# check for missing markers
missing_sub_markers <- lapply(sub_marker_list, function(markers) {
  
  markers[!markers %in% total_genes]
  
})

# update gene name https://www.genecards.org/card/LRATD2#Orthologs
sub_marker_list$`Cortical L5 ET/PT-like` <- gsub("^Fam84b$", "Lratd2", sub_marker_list$`Cortical L5 ET/PT-like`)

# MAKE PLOTS
Idents(seu_obj) <- "harmony_clusters"

plot_dir <- paste0(out_dir, "cluster_sub_neuron.total/")
dir.create(plot_dir, showWarnings = F)

for (cell in names(sub_marker_list)) {
  
  markers <- sub_marker_list[[cell]]
  
  DotPlot(seu_obj, features = markers) + RotatedAxis() +
    labs(x=NULL, y="Cluster", title=cell)
  ggsave(paste0(plot_dir, to_snake_case(cell), ".dot_plot.png"), width=7, height=10, bg="white")
  
}

# subset the neurons

neuron_clusters <- unique(metadata[grepl("Neuron", metadata$marker_cell_type),]$harmony_clusters)

plot_dir <- paste0(out_dir, "cluster_sub_neuron.just_neurons/")
dir.create(plot_dir, showWarnings = F)

for (cell in names(sub_marker_list)) {
  
  markers <- sub_marker_list[[cell]]
  
  DotPlot(seu_obj, features = markers, idents=neuron_clusters) + RotatedAxis() +
    labs(x=NULL, y="Cluster", title=cell)
  ggsave(paste0(plot_dir, to_snake_case(cell), ".dot_plot.png"), width=7, height=10, bg="white")
  
}

sub_marker_total <- unique(unlist(sub_marker_list))

# one big plot
DotPlot(seu_obj, features = sub_marker_total, idents = neuron_clusters) + RotatedAxis() +
  labs(x=NULL, y="Cluster", title="Sub-Neuron Markers")
ggsave(paste0(out_dir, "subtype_neuron_markers.png"), width=16, height = 7, bg="white")

# try umap of just neurons
neuron_cells <- metadata[grepl("Neuron", metadata$marker_cell_type),]$cell_id

DimPlot(seu_obj, 
        cells = neuron_cells,
        reduction="umap.harmony", group.by=c("harmony_clusters","marker_cell_type"), label=T,
        label.box = T, repel = T)
ggsave(paste0(out_dir, "umap.clusters_marker_cell_types.neurons.png"), width=16, height = 7)

# determine neuronal subtypes

sub_neuron_types <- read.xlsx(paste0(out_dir, "marker_based_neuron_subtypes.xlsx"))
colnames(sub_neuron_types)[1] <- "harmony_clusters"


# merge em in
sub_neuron_types$harmony_clusters <- factor(as.character(sub_neuron_types$harmony_clusters),
                                      levels=levels(metadata$harmony_clusters))

metadata <- merge(metadata,
                  sub_neuron_types,
                  by="harmony_clusters",
                  all.x=T)

# fill in NAs
metadata[is.na(metadata$neuron_subtype),]$neuron_subtype <- 
  metadata[is.na(metadata$neuron_subtype),]$marker_cell_type

rownames(metadata) <- metadata$cell_id

metadata <- metadata[colnames(seu_obj),]

seu_obj$neuron_subtype <- metadata$neuron_subtype


DimPlot(seu_obj, 
        cells = neuron_cells,
        reduction="umap.harmony", group.by=c("marker_cell_type", "neuron_subtype"), label=T,
        label.box = T, repel = T)
ggsave(paste0(out_dir, "umap.marker_cell_types_neuron_subtypes.neurons.png"), width=16, height = 7)

# save the marker cell types
SaveSeuratRds(seu_obj, file=paste0(out_dir, "seurat_marker_celltypes.RDS"))


# make count plots for samples and conditions
sample_cell_counts <- as.data.frame(table(metadata$sample_id,
                                          metadata$marker_cell_type))
condition_cell_counts <- as.data.frame(table(metadata$condition,
                                             metadata$marker_cell_type))

ggplot(sample_cell_counts,
       aes(x=Var1,
           y=Freq)) +
  geom_bar(stat="identity", fill="lightblue") +
  geom_text(aes(label=Freq)) +
  facet_wrap(~ Var2, ncol=3, scale="free_y") +
  theme_bw() +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "sample_cell_counts.png"), width=8, height=7)


ggplot(condition_cell_counts,
       aes(x=Var1,
           y=Freq)) +
  geom_bar(stat="identity", fill="lightblue") +
  geom_text(aes(label=Freq)) +
  facet_wrap(~ Var2, ncol=3, scale="free_y") +
  theme_bw() +
  labs(x=NULL, y="Cell Count")
ggsave(paste0(out_dir, "condition_cell_counts.png"), width=8, height=7)


# do same for cassia cell types



