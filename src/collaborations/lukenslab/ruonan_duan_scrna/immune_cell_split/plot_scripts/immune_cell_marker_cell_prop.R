library(Seurat)
library(SeuratObject)
library(ggplot2)
library(openxlsx)
library(dplyr)

root_dir <- "~/Documents/projects/lukenslab/ruonan_duan/"
#root_dir <- "~/projects/lukenslab/ruonan_duan/"

out_dir <- paste0(root_dir, "results/immune_cell_split/immune_cell_marker_cell_prop/")
dir.create(out_dir, showWarnings = F, recursive = T)

# load in excel annotations
annot_immune_raw <- read.xlsx(paste0(root_dir, "202609 immune nonimmune cell classification.expanded.xlsx"),
                              sheet=1)

annot_immune_raw <- annot_immune_raw[!grepl("Remove", annot_immune_raw$Cell.type),]

# reformat
annot_immune_df <- lapply(annot_immune_raw$Cell.type, function(cell_type) {
  
  data_row <- annot_immune_raw[annot_immune_raw$Cell.type == cell_type,]
  
  data.frame(immune_cell_type = cell_type,
             cluster = trimws(unlist(strsplit(data_row$Cluster, ","))))
  
})
annot_immune_df <- bind_rows(annot_immune_df)

# get the markers too
markers_immune_df <- lapply(annot_immune_raw$Cell.type, function(cell_type) {
  
  data_row <- annot_immune_raw[annot_immune_raw$Cell.type == cell_type,]
  
  data.frame(immune_cell_type = cell_type,
             marker = trimws(unlist(strsplit(data_row$Marker.gene, ","))))
  
  
})
markers_immune_df <- bind_rows(markers_immune_df)

markers_immune_df <- markers_immune_df[order(markers_immune_df$immune_cell_type),]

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

# reorder cell types,
immune_metadata$immune_cell_type <- factor(as.character(immune_metadata$immune_cell_type),
                                           levels=sort(unique(as.character(immune_metadata$immune_cell_type))))

# add in metadata
immune_seu@meta.data <- immune_metadata[colnames(immune_seu),]

DimPlot(immune_seu, reduction = "umap.immune_pca",
        group.by="immune_cell_type", label=T, repel = T)

# dot plot of total markers
Idents(immune_seu) <- "immune_cell_type"

DotPlot(immune_seu, features = markers_immune_df$marker) +
  RotatedAxis() + labs(x=NULL, y=NULL)
ggsave(paste0(out_dir, "immune_marker_dotplot.png"), width=8, height=5, bg="white")

# cell proportion plots
total_sample_counts <- as.data.frame(table(immune_metadata$sample))
colnames(total_sample_counts) <- c("sample","total_count")

sample_cell_counts <- as.data.frame(table(immune_metadata$sample,
                                          immune_metadata$immune_cell_type))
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
ggsave(paste0(out_dir, "immune_cell_sample_cell_proportions.png"), width=7, height=5)

# same for conditions

total_condition_counts <- as.data.frame(table(immune_metadata$condition))
colnames(total_condition_counts) <- c("condition","total_count")

condition_cell_counts <- as.data.frame(table(immune_metadata$condition,
                                          immune_metadata$immune_cell_type))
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
ggsave(paste0(out_dir, "immune_cell_condition_cell_proportions.png"), width=7, height=3)








