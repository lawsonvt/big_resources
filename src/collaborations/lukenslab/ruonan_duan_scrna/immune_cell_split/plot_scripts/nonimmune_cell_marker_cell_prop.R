library(Seurat)
library(SeuratObject)
library(ggplot2)
library(openxlsx)
library(dplyr)

root_dir <- "~/Documents/projects/lukenslab/ruonan_duan/"
#root_dir <- "~/projects/lukenslab/ruonan_duan/"

out_dir <- paste0(root_dir, "results/immune_cell_split/nonimmune_cell_marker_cell_prop/")
dir.create(out_dir, showWarnings = F, recursive = T)

# load in excel annotations
annot_nonimmune_raw <- read.xlsx(paste0(root_dir, "202609 immune nonimmune cell classification.expanded.xlsx"),
                              sheet=2)

annot_nonimmune_raw <- annot_nonimmune_raw[!grepl("Remove", annot_nonimmune_raw$Cell.type),]

# reformat
annot_nonimmune_df <- lapply(annot_nonimmune_raw$Cell.type, function(cell_type) {
  
  data_row <- annot_nonimmune_raw[annot_nonimmune_raw$Cell.type == cell_type,]
  
  data.frame(nonimmune_cell_type = cell_type,
             cluster = trimws(unlist(strsplit(data_row$Cluster, ","))))
  
})
annot_nonimmune_df <- bind_rows(annot_nonimmune_df)

# get the markers too
markers_nonimmune_df <- lapply(annot_nonimmune_raw$Cell.type, function(cell_type) {
  
  data_row <- annot_nonimmune_raw[annot_nonimmune_raw$Cell.type == cell_type,]
  
  data.frame(nonimmune_cell_type = cell_type,
             marker = trimws(unlist(strsplit(data_row$Marker.gene, ","))))
  
  
})
markers_nonimmune_df <- bind_rows(markers_nonimmune_df)

markers_nonimmune_df <- markers_nonimmune_df[order(markers_nonimmune_df$nonimmune_cell_type),]

# laod in seurat objects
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

# reorder cell types,
nonimmune_metadata$nonimmune_cell_type <- factor(as.character(nonimmune_metadata$nonimmune_cell_type),
                                           levels=sort(unique(as.character(nonimmune_metadata$nonimmune_cell_type))))

# add in metadata
nonimmune_seu@meta.data <- nonimmune_metadata[colnames(nonimmune_seu),]

DimPlot(nonimmune_seu, reduction = "umap.nonimmune_pca",
        group.by="nonimmune_cell_type", label=T, repel = T)

# dot plot of total markers
Idents(nonimmune_seu) <- "nonimmune_cell_type"

DotPlot(nonimmune_seu, features = markers_nonimmune_df$marker) +
  RotatedAxis() + labs(x=NULL, y=NULL)
ggsave(paste0(out_dir, "nonimmune_marker_dotplot.png"), width=7, height=5, bg="white")

# cell proportion plots
total_sample_counts <- as.data.frame(table(nonimmune_metadata$sample))
colnames(total_sample_counts) <- c("sample","total_count")

sample_cell_counts <- as.data.frame(table(nonimmune_metadata$sample,
                                          nonimmune_metadata$nonimmune_cell_type))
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
ggsave(paste0(out_dir, "nonimmune_cell_sample_cell_proportions.png"), width=7, height=5)

# same for condition

total_condition_counts <- as.data.frame(table(nonimmune_metadata$condition))
colnames(total_condition_counts) <- c("condition","total_count")

condition_cell_counts <- as.data.frame(table(nonimmune_metadata$condition,
                                          nonimmune_metadata$nonimmune_cell_type))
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
ggsave(paste0(out_dir, "nonimmune_cell_condition_cell_proportions.png"), width=7, height=3)









