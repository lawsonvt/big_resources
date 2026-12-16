library(Seurat)
library(SeuratObject)
library(ggplot2)
library(openxlsx)
library(dplyr)

root_dir <- "~/Documents/projects/lukenslab/ruonan_duan/"
#root_dir <- "~/projects/lukenslab/ruonan_duan/"

out_dir <- paste0(root_dir, "results/immune_cell_split/tcell_subcluster_cell_marker_cell_prop/")
dir.create(out_dir, showWarnings = F, recursive = T)

# load in excel annotations
annot_tcell_raw <- read.xlsx(paste0(root_dir, "202609 immune nonimmune cell classification.expanded.xlsx"),
                              sheet=4)

# get the markers
markers_tcell_df <- lapply(annot_tcell_raw$T.subcluster, function(cell_type) {
  
  data_row <- annot_tcell_raw[annot_tcell_raw$T.subcluster == cell_type,]
  
  data.frame(tcell_cell_type = cell_type,
             marker = trimws(unlist(strsplit(data_row$Marker.gene, ","))))
  
  
})
markers_tcell_df <- bind_rows(markers_tcell_df)

markers_tcell_df <- markers_tcell_df[order(markers_tcell_df$tcell_cell_type),]

# laod in seurat objects
tcell_seu <- LoadSeuratRds(paste0(root_dir, 
                                  "results/immune_cell_split/t_cell_subcluster.annotate_cell_type/tcell_subcluster.filtered.RDS"))

tcell_metadata <- tcell_seu@meta.data
tcell_metadata$cell_id <- rownames(tcell_metadata)

# remove cell type names
tcell_metadata$cell_type <- gsub(" Cell", "", tcell_metadata$cell_type)


# reorder cell types,
tcell_metadata$cell_type <- factor(as.character(tcell_metadata$cell_type),
                                           levels=sort(unique(as.character(tcell_metadata$cell_type))))

# add in metadata
tcell_seu@meta.data <- tcell_metadata

DimPlot(tcell_seu, reduction = "umap.tcell_pca",
        group.by="cell_type", label=T, repel = T)

# dot plot of total markers
Idents(tcell_seu) <- "cell_type"

DotPlot(tcell_seu, features = markers_tcell_df$marker) +
  RotatedAxis() + labs(x=NULL, y=NULL)
ggsave(paste0(out_dir, "tcell_marker_dotplot.png"), width=6, height=4, bg="white")

# cell proportion plots
total_sample_counts <- as.data.frame(table(tcell_metadata$sample))
colnames(total_sample_counts) <- c("sample","total_count")

sample_cell_counts <- as.data.frame(table(tcell_metadata$sample,
                                          tcell_metadata$cell_type))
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
ggsave(paste0(out_dir, "tcell_cell_sample_cell_proportions.png"), width=7, height=5)

# condition

total_condition_counts <- as.data.frame(table(tcell_metadata$condition))
colnames(total_condition_counts) <- c("condition","total_count")

condition_cell_counts <- as.data.frame(table(tcell_metadata$condition,
                                          tcell_metadata$cell_type))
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
ggsave(paste0(out_dir, "tcell_cell_condition_cell_proportions.png"), width=7, height=3)









