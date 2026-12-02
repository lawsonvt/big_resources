library(openxlsx)
library(ggplot2)
library(ggrepel)
library(ComplexHeatmap)
library(circlize)
library(stringr)
library(snakecase)
library(mixOmics)
library(pheatmap)
library(RColorBrewer)
library(gtools)
library(pmp)
library(limma)
library(reshape2)
library(dplyr)

root_dir <- "~/Documents/projects/ferrislab/cheyenne_harvey_stolz/"

out_dir <- paste0(root_dir, "results/analysis_with_total_protein/")
dir.create(out_dir, showWarnings = F, recursive = T)

# read in data
metadata <- read.xlsx(paste0(root_dir, "BAF_CH_4681_Random number.xlsx"))
colnames(metadata)[1] <- "baf"
rownames(metadata) <- metadata$baf

# addded run data
run_data <- read.xlsx(paste0(root_dir, "BAF_CH_4681_Random number.xlsx"),
                      sheet = "Run Batch")
colnames(run_data)[1] <- "baf"


# add run data in
metadata <- merge(metadata,
                  run_data[,c("baf","LC-MS_pos","LC-MS_neg","run_batch")],
                  by="baf")
rownames(metadata) <- metadata$baf

metadata <- metadata[mixedorder(metadata$baf),]

# add in sample type for ease

metadata$sample_type <- apply(metadata, 1, function(r) {
  
  if(grepl("Control 1", r[[4]])) {
    paste0(r[[3]], "c1")
  } else if (grepl("Control 2", r[[4]])) {
    paste0(r[[3]], "c2")
  } else if (grepl("Experimental 1", r[[4]])) {
    paste0(r[[3]], "e1")
  } else {
    paste0(r[[3]], "e2")
  }
  
})

# add in total protein data
total_protein <- read.xlsx(paste0(root_dir, "ApoE Lipidomics Total Protein BCA Assay  (1).xlsx"),
                           sheet = "final")
total_protein <- total_protein[,c(1,7)]
colnames(total_protein) <- c("baf","total_protein")

# merge into metadata
metadata <- merge(metadata,
                  total_protein,
                  by="baf")


n_matrix <- read.xlsx(paste0(root_dir, "BAF_CH_4681_Data.xlsx"), 
                      sheet = "p-value", startRow = 5, cols=1:51)


# reformat n matrix

metabolite_xref <- n_matrix[,1:2]

metabolite_xref$metabolite_id <- 1:nrow(metabolite_xref)

rownames(n_matrix) <- metabolite_xref$metabolite_id
rownames(metabolite_xref) <- metabolite_xref$metabolite_id

n_matrix$Metabolite.name <- NULL
n_matrix$Ontology <- NULL

# fix column names to match metadata baf
colnames(n_matrix) <- sapply(colnames(n_matrix), function(x) {
  as.numeric(unlist(strsplit(x, "_"))[1])
})

metadata[!metadata$baf %in% colnames(n_matrix),]

# remove from metadata missing sample
metadata <- metadata[metadata$baf %in% colnames(n_matrix),]

# ensure same order
n_matrix <- n_matrix[,rownames(metadata)]

# first test, does total intensity explain the clumps

total_intensity <- colSums(n_matrix, na.rm = T)
max_intensity <- apply(n_matrix, 2, max)

all(rownames(metadata) == names(total_intensity))

metadata$total_intensity <- total_intensity
metadata$max_intensity <- max_intensity

cor.test(log2(metadata$total_intensity), 
         log2(metadata$total_protein))

ggplot(metadata,
       aes(x=log2(total_intensity),
           y=log2(total_protein),
           color=Group)) +
  geom_point(size=3) + theme_bw()
ggsave(paste0(out_dir, "total_intensity_v_total_protein.scatter.png"), width=6, height=5)

# integrate with PCA chunks
clumpA <- read.xlsx(paste0(root_dir, 
                           "results/comparisons_with_limma.PC1_batch_modeled/samples.pc1_clump_split.xlsx"),
                    sheet=1)
clumpB <- read.xlsx(paste0(root_dir, 
                           "results/comparisons_with_limma.PC1_batch_modeled/samples.pc1_clump_split.xlsx"),
                    sheet=2)

total_clump <- rbind(clumpA,
                     clumpB)

total_protein$baf <- as.character(total_protein$baf)

total_clump <- merge(total_clump,
                     total_protein,
                     by="baf")

ggplot(total_clump,
       aes(x=pc1_clump,
           y=log2(total_protein))) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color=Group), width=0.1, size=3) +
  theme_bw() +
  labs(x="PC1 Clump")
ggsave(paste0(out_dir, "clump_total_protein_box_plots.png"), width=6, height=5)

ggplot(total_clump,
       aes(x=Group,
           y=log2(total_protein))) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color=Internal.Treatment), width=0.1, size=3) +
  theme_bw()
ggsave(paste0(out_dir, "group_total_protein_box_plots.png"), width=7, height=5)



