library(Seurat)
library(SeuratObject)
library(ggplot2)
library(openxlsx)
library(dplyr)

root_dir <- "~/Documents/projects/lukenslab/ruonan_duan/"
#root_dir <- "~/projects/lukenslab/ruonan_duan/"

out_dir <- paste0(root_dir, "results/immune_cell_split/opc_cell_marker_cell_prop/")
dir.create(out_dir, showWarnings = F, recursive = T)

# load in markers

markers_df <- read.xlsx(paste0(root_dir, "202609 immune nonimmune cell classification.expanded.xlsx"),
                        sheet = 3)
markers_df$OPC.marker.gene <- trimws(markers_df$OPC.marker.gene)

# load in seurat object
seu_obj <- LoadSeuratRds(paste0(root_dir, "results/immune_cell_split/subclustering_opc.round2/subset_opc.seurat.RDS"))

metadata <- seu_obj@meta.data

DimPlot(seu_obj, reduction = "umap.opc_pca",
        group.by="opc_clusters", label=T, repel = T)

# filter down markers
markers_df <- markers_df[markers_df$OPC.marker.gene %in% rownames(seu_obj),]

# one big plot
FeaturePlot(seu_obj,
            features = markers_df,
            reduction = "umap.opc_pca",
            ncol=5)
ggsave(paste0(out_dir, "total_gene_expression_umap.png"), width=17, height=12)

# make directory for the individ plots
plot_dir <- paste0(out_dir, "marker_plots/")
dir.create(plot_dir, showWarnings = F)

# loop through to make individ plots
for (marker in markers_df) {
  
  FeaturePlot(seu_obj,
              features = marker,
              reduction = "umap.opc_pca")
  ggsave(paste0(plot_dir, marker, ".total_umap.png"), width=5, height=4)
  
  FeaturePlot(seu_obj,
              features = marker,
              split.by = "condition",
              reduction = "umap.opc_pca")
  ggsave(paste0(plot_dir, marker, ".condition_umap.png"), width=9, height=4)
  
  
}

metadata$cell_type <- paste0("OPC ", metadata$opc_clusters)

# cell proportion plots
total_sample_counts <- as.data.frame(table(metadata$sample))
colnames(total_sample_counts) <- c("sample","total_count")

sample_cell_counts <- as.data.frame(table(metadata$sample,
                                          metadata$cell_type))
colnames(sample_cell_counts) <- c("sample", "cell", "cell_count")

sample_cell_counts <- merge(sample_cell_counts,
                            total_sample_counts,
                            by="sample")

sample_cell_counts$proportion <- sample_cell_counts$cell_count / sample_cell_counts$total_count

sample_cell_counts <- sample_cell_counts[order(sample_cell_counts$proportion),]
sample_cell_counts$cell <- factor(as.character(sample_cell_counts$cell),
                                  levels=unique(as.character(sample_cell_counts$cell)))

ggplot(sample_cell_counts,
       aes(x=proportion,
           y=sample,
           fill=cell)) +
  geom_bar(stat = "identity", color="black") +
  theme_bw() +
  labs(y=NULL, x="Proportion of Cells Per Sample", fill=NULL)
ggsave(paste0(out_dir, "opc_sample_cell_proportions.png"), width=7, height=5)

# condition

total_condition_counts <- as.data.frame(table(metadata$condition))
colnames(total_condition_counts) <- c("condition","total_count")

condition_cell_counts <- as.data.frame(table(metadata$condition,
                                          metadata$cell_type))
colnames(condition_cell_counts) <- c("condition", "cell", "cell_count")

condition_cell_counts <- merge(condition_cell_counts,
                            total_condition_counts,
                            by="condition")

condition_cell_counts$proportion <- condition_cell_counts$cell_count / condition_cell_counts$total_count

condition_cell_counts <- condition_cell_counts[order(condition_cell_counts$proportion),]
condition_cell_counts$cell <- factor(as.character(condition_cell_counts$cell),
                                  levels=unique(as.character(condition_cell_counts$cell)))

ggplot(condition_cell_counts,
       aes(x=proportion,
           y=condition,
           fill=cell)) +
  geom_bar(stat = "identity", color="black") +
  theme_bw() +
  labs(y=NULL, x="Proportion of Cells Per Condition", fill=NULL)
ggsave(paste0(out_dir, "opc_condition_cell_proportions.png"), width=7, height=3)








