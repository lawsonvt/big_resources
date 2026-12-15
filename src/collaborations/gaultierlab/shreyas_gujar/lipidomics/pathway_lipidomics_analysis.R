library(openxlsx)
library(ggplot2)
library(ggrepel)
library(cowplot)
library(dplyr)
library(msigdbr)
library(ComplexHeatmap)
library(circlize)
library(reshape2)
library(snakecase)

root_dir <- "/Users/mjl3p/Documents/projects/gaultierlab/shreyas_gujar/snRNASeq/"
#root_dir <- "/home/mjl3p/projects/gaultierlab/shreyas_gujar/snRNASeq/"

out_dir <- paste0(root_dir, "results/pathway_lipidomics_analysis/")

dir.create(out_dir, showWarnings = F)

# read in GSEA data
gsea_dir <- paste0(root_dir, "results/marker_cell.no_mt.gsea_analysis/")

gsea_files <- list.files(gsea_dir, ".RDS", full.names = T)

gsea_results <- lapply(gsea_files, function(file) {
  
  data <- readRDS(file)
  
  # merge up the results
  data <- bind_rows(data$gsea_results)
  
  data$cell <- gsub("\\.gsea_results\\.RDS", "", basename(file))
  
  return(data)
  
})
gsea_results_df <- bind_rows(gsea_results)

# read in positive and negative pathway results
pos_pathways <- read.xlsx(paste0(root_dir, "CPLZ02202601-2_positive data.xlsx"),
                          sheet = "table 2(pathway 1)",
                          startRow = 83)
neg_pathways <- read.xlsx(paste0(root_dir, "CPLZ02202601-2_negative data.xlsx"),
                          sheet = "table 2(pathway 1)",
                          startRow = 99)

# get kegg pathway information
kegg_gene_sets <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG_LEGACY")

kegg_id_xref <- unique(kegg_gene_sets[,c("gs_exact_source","gs_name","gs_description")])
kegg_id_xref$kegg_id <- gsub("hsa", "", kegg_id_xref$gs_exact_source)

# filter down to kegg pathways
gsea_kegg <- gsea_results_df[grepl("KEGG", gsea_results_df$pathway),]


gsea_kegg_pathways <- sort(unique(gsea_kegg$pathway))

# try to put pathways on the same level
gsea_kegg$pathway_simple <- tolower(gsub("_", " ", gsub("KEGG_", "", gsea_kegg$pathway)))

pos_pathways$pathway_simple <- tolower(pos_pathways$Pathway.Name)
neg_pathways$pathway_simple <- tolower(neg_pathways$Pathway.Name)

sum(pos_pathways$pathway_simple %in% gsea_kegg$pathway_simple)
sum(neg_pathways$pathway_simple %in% gsea_kegg$pathway_simple)
# well, there's SOME overlap

# try the KEGG IDs
sum(pos_pathways$Pathway.ID %in% kegg_id_xref$kegg_id)
sum(neg_pathways$Pathway.ID %in% kegg_id_xref$kegg_id)
# MORE!!!!

gsea_kegg <- merge(gsea_kegg,
                   kegg_id_xref,
                   by.x="pathway",
                   by.y="gs_name")

gsea_kegg_pos <- gsea_kegg[gsea_kegg$kegg_id %in% pos_pathways$Pathway.ID,]
gsea_kegg_neg <- gsea_kegg[gsea_kegg$kegg_id %in% neg_pathways$Pathway.ID,]

# make matrices for heatmaps

pos_nes_mat <- acast(gsea_kegg_pos, 
                     gs_description ~ cell,
                     value.var = "NES")
pos_fdr_mat <- acast(gsea_kegg_pos, 
                     gs_description ~ cell,
                     value.var = "padj")
pos_fdr_mat_print <- pos_fdr_mat

pos_fdr_mat_print[pos_fdr_mat <= 0.05] <- "*"
pos_fdr_mat_print[pos_fdr_mat > 0.05] <- ""

lim <- max(abs(pos_nes_mat), na.rm = TRUE)
col_fun <- colorRamp2(c(-lim, 0, lim), c("blue", "white", "red"))

pdf(paste0(out_dir, "pos_pathways_gsea_heatmap.pdf"), width=8, height=7)
Heatmap(pos_nes_mat,
        name = "NES",
        col = col_fun,
        cell_fun = function(j, i, x, y, width, height, fill) {
          grid.text(pos_fdr_mat_print[i, j], x, y, gp = gpar(fontsize = 14))
        },
        row_names_gp = gpar(fontsize = 8))
dev.off()

# negartive data

neg_nes_mat <- acast(gsea_kegg_neg, 
                     gs_description ~ cell,
                     value.var = "NES")
neg_fdr_mat <- acast(gsea_kegg_neg, 
                     gs_description ~ cell,
                     value.var = "padj")
neg_fdr_mat_print <- neg_fdr_mat

neg_fdr_mat_print[neg_fdr_mat <= 0.05] <- "*"
neg_fdr_mat_print[neg_fdr_mat > 0.05] <- ""

lim <- max(abs(neg_nes_mat), na.rm = TRUE)
col_fun <- colorRamp2(c(-lim, 0, lim), c("blue", "white", "red"))

pdf(paste0(out_dir, "neg_pathways_gsea_heatmap.pdf"), width=8, height=7)
Heatmap(neg_nes_mat,
        name = "NES",
        col = col_fun,
        cell_fun = function(j, i, x, y, width, height, fill) {
          grid.text(neg_fdr_mat_print[i, j], x, y, gp = gpar(fontsize = 14))
        },
        row_names_gp = gpar(fontsize = 8))
dev.off()

# output to excel file
results <- list("positive_pathway"=gsea_kegg_pos[order(gsea_kegg_pos$padj),],
     "negative_pathway"=gsea_kegg_neg[order(gsea_kegg_neg$padj),])

write.xlsx(results, paste0(out_dir, "lipid_pathways_in_gsea.xlsx"), colWidths="auto")


# pull out and xref data

pos_pathway_xref <- lapply(pos_pathways$Pathway.ID, function(id) {
  
  data_row <- pos_pathways[pos_pathways$Pathway.ID == id,]
  
  data.frame(pathway_id = id,
             pathway_name = data_row$Pathway.Name,
             pathway_simple = data_row$pathway_simple,
               lipid_id = trimws(unlist(strsplit(data_row$`all-compound`, "\\|"))))
  
})
pos_pathway_xref <- bind_rows(pos_pathway_xref)

# negative

neg_pathway_xref <- lapply(neg_pathways$Pathway.ID, function(id) {
  
  data_row <- neg_pathways[neg_pathways$Pathway.ID == id,]
  
  data.frame(pathway_id = id,
             pathway_name = data_row$Pathway.Name,
             pathway_simple = data_row$pathway_simple,
             lipid_id = trimws(unlist(strsplit(data_row$`all-compound`, "\\|"))))
  
})
neg_pathway_xref <- bind_rows(neg_pathway_xref)

# read in lipid analysis data
pos_lipid_data <- read.xlsx(paste0(root_dir, "CPLZ02202601-2_positive data.xlsx"),
                            sheet = "table 1(analysis 1)")


# make changes to line them up
pos_lipid_data$lipid_simple <- gsub("(\\+|\\-)[A-Za-z0-9]+", "", pos_lipid_data$LipidIon)
pos_pathway_xref$lipid_simple <- gsub("\\)\\([C0-9]+\\)", ")", pos_pathway_xref$lipid_id)

dupes <- pos_lipid_data$lipid_simple[duplicated(pos_lipid_data$lipid_simple)]

# remove dupes
pos_lipid_data <- pos_lipid_data[order(pos_lipid_data$`T-Test`),]

pos_lipid_data <- pos_lipid_data[!duplicated(pos_lipid_data$lipid_simple),]

# merge em up

pos_pathway_xref <- merge(pos_pathway_xref,
                          pos_lipid_data, 
                          by="lipid_simple")


neg_lipid_data <- read.xlsx(paste0(root_dir, "CPLZ02202601-2_negative data.xlsx"),
                            sheet = "table 1(analysis 1)")


# make changes to line them up
neg_lipid_data$lipid_simple <- gsub("(\\-|\\+)[A-Za-z0-9]+", "", neg_lipid_data$LipidIon)
neg_pathway_xref$lipid_simple <- gsub("\\)\\([C0-9]+\\)", ")", neg_pathway_xref$lipid_id)

# remove dupes
neg_lipid_data <- neg_lipid_data[order(neg_lipid_data$`T-Test`),]

neg_lipid_data <- neg_lipid_data[!duplicated(neg_lipid_data$lipid_simple),]

# merge em up

neg_pathway_xref <- merge(neg_pathway_xref,
                          neg_lipid_data, 
                          by="lipid_simple")

# cross reference kegg pathways
gsea_kegg_neg_xref <- lapply(1:nrow(gsea_kegg_neg), function(i) {
  
  data_row <- gsea_kegg_neg[i,]
  
  data.frame(pathway_id=data_row$kegg_id,
             pathway_simple=data_row$pathway_simple,
             cell=data_row$cell,
             pathway_padj=data_row$padj,
             NES=data_row$NES,
             gene=unlist(data_row$leadingEdge))
  
  
})
gsea_kegg_neg_xref <- bind_rows(gsea_kegg_neg_xref)

gsea_kegg_pos_xref <- lapply(1:nrow(gsea_kegg_pos), function(i) {
  
  data_row <- gsea_kegg_pos[i,]
  
  data.frame(pathway_id=data_row$kegg_id,
             pathway_simple=data_row$pathway_simple,
             cell=data_row$cell,
             pathway_padj=data_row$padj,
             NES=data_row$NES,
             gene=unlist(data_row$leadingEdge))
  
  
})
gsea_kegg_pos_xref <- bind_rows(gsea_kegg_pos_xref)

# get deg data
deg_results <- lapply(gsea_files, function(file) {
  
  data <- readRDS(file)
  
  # merge up the results
  data <- data$degs
  
  data$cell <- gsub("\\.gsea_results\\.RDS", "", basename(file))
  
  return(data)
  
})
deg_results_df <- bind_rows(deg_results)

# merge in DEG data
gsea_kegg_pos_xref <- merge(gsea_kegg_pos_xref,
                            deg_results_df,
                            by=c("cell","gene"))

gsea_kegg_neg_xref <- merge(gsea_kegg_neg_xref,
                            deg_results_df,
                            by=c("cell","gene"))

# ok, got all the data, now how to plot this

sig_pos <- gsea_kegg_pos[gsea_kegg_pos$padj < 0.05,]
sig_neg <- gsea_kegg_neg[gsea_kegg_neg$padj < 0.05,]

sig_pos_pathways <- unique(sig_pos$kegg_id)

pos_pathway_xref_sig <- pos_pathway_xref[pos_pathway_xref$pathway_id %in% sig_pos_pathways,]

table(pos_pathway_xref_sig$lipid_simple,
      pos_pathway_xref_sig$pathway_simple)


plot_dir <- paste0(out_dir, "pathway_correlation_volcanoes/")
dir.create(plot_dir, showWarnings = F)

# volcano plots

for (pathway in unique(gsea_kegg_pos$kegg_id)) {
  
  # lipid data
  lipid_pathway <- pos_pathway_xref[pos_pathway_xref$pathway_id == pathway,]
  
  pathway_name <- unique(lipid_pathway$pathway_name)
  
  fc_max <- ceiling(max(abs(lipid_pathway$`Log2(FC)`)))
  p_max <- ceiling(max(lipid_pathway$`-Log10(P_value)`))
  
  p1 <- ggplot(lipid_pathway,
         aes(x=`Log2(FC)`,
             y=`-Log10(P_value)`,
             label=lipid_simple)) +
    geom_point() +
    geom_text_repel() +
    theme_bw() +
    xlim(-fc_max,fc_max) + ylim(0, p_max) +
    geom_vline(xintercept = 0, color="black") +
    geom_hline(yintercept = 0, color="black") +
    labs(title=pathway_name)
  
  # gene data
  gene_pathway <- gsea_kegg_pos_xref[gsea_kegg_pos_xref$pathway_id == pathway,]
  
  fc_max <- ceiling(max(abs(gene_pathway$log2FoldChange)))
  p_max <- ceiling(max(-log10(gene_pathway$pvalue)))
  
  gene_pathway$gsea_sig <- factor(as.character(gene_pathway$pathway_padj < 0.05),
                                  levels=c("FALSE","TRUE"))
  
  p2 <- ggplot(gene_pathway,
         aes(x=log2FoldChange,
             y=-log10(pvalue),
             label=gene, 
             color=gsea_sig)) +
    geom_point() +
    #geom_text_repel(max.overlaps = 500) +
    theme_bw() +
    facet_wrap(~ cell, ncol=3) +
    xlim(-fc_max,fc_max) + ylim(0, p_max) +
    geom_vline(xintercept = 0, color="black") +
    geom_hline(yintercept = 0, color="black") +
    scale_color_manual(values=c("black","red")) +
    labs(color="GSEA P-Value < 0.05", title="Leading Edge Gene Expression") +
    theme(legend.position = "bottom")
  
  plot_grid(p1,p2, ncol=2)
  ggsave(paste0(plot_dir, to_snake_case(unique(gene_pathway$pathway_simple)), ".pos.volcanoes.png"),
         width=10, height=6)
  
  # export values to excel file
  
  gene_pathway_list <- lapply(unique(gene_pathway$cell), function(cell) {
    
    data <- gene_pathway[gene_pathway$cell == cell,]
    data <- data[order(data$padj),]
    
    return(data)
  })
  names(gene_pathway_list) <- unique(gene_pathway$cell)
  
  out_results <- c("Lipids"=list(lipid_pathway[order(lipid_pathway$`T-Test`),]),
                   gene_pathway_list)
  
  write.xlsx(out_results,
             paste0(plot_dir, to_snake_case(unique(gene_pathway$pathway_simple)), ".pos.data.xlsx"))
  
  
}

sig_neg_pathways <- unique(sig_neg$kegg_id)

for (pathway in sig_neg_pathways) {
  
  # lipid data
  lipid_pathway <- neg_pathway_xref[neg_pathway_xref$pathway_id == pathway,]
  
  pathway_name <- unique(lipid_pathway$pathway_name)
  
  fc_max <- ceiling(max(abs(lipid_pathway$`Log2(FC)`)))
  p_max <- ceiling(max(lipid_pathway$`-Log10(P_value)`))
  
  p1 <- ggplot(lipid_pathway,
               aes(x=`Log2(FC)`,
                   y=`-Log10(P_value)`,
                   label=lipid_simple)) +
    geom_point() +
    geom_text_repel() +
    theme_bw() +
    xlim(-fc_max,fc_max) + ylim(0, p_max) +
    geom_vline(xintercept = 0, color="black") +
    geom_hline(yintercept = 0, color="black") +
    labs(title=pathway_name)
  
  # gene data
  gene_pathway <- gsea_kegg_neg_xref[gsea_kegg_neg_xref$pathway_id == pathway,]
  
  fc_max <- ceiling(max(abs(gene_pathway$log2FoldChange)))
  p_max <- ceiling(max(-log10(gene_pathway$pvalue)))
  
  gene_pathway$gsea_sig <- factor(as.character(gene_pathway$pathway_padj < 0.05),
                                  levels=c("FALSE","TRUE"))
  
  p2 <- ggplot(gene_pathway,
               aes(x=log2FoldChange,
                   y=-log10(pvalue),
                   label=gene, 
                   color=gsea_sig)) +
    geom_point() +
    #geom_text_repel(max.overlaps = 500) +
    theme_bw() +
    facet_wrap(~ cell, ncol=3) +
    xlim(-fc_max,fc_max) + ylim(0, p_max) +
    geom_vline(xintercept = 0, color="black") +
    geom_hline(yintercept = 0, color="black") +
    scale_color_manual(values=c("black","red")) +
    labs(color="GSEA P-Value < 0.05", title="Leading Edge Gene Expression") +
    theme(legend.position = "bottom")
  
  plot_grid(p1,p2, ncol=2)
  ggsave(paste0(plot_dir, to_snake_case(unique(gene_pathway$pathway_simple)), ".neg.volcanoes.png"),
         width=10, height=6)
  
  # export values to excel file
  
  gene_pathway_list <- lapply(unique(gene_pathway$cell), function(cell) {
    
    data <- gene_pathway[gene_pathway$cell == cell,]
    data <- data[order(data$padj),]
    
    return(data)
  })
  names(gene_pathway_list) <- unique(gene_pathway$cell)
  
  out_results <- c("Lipids"=list(lipid_pathway[order(lipid_pathway$`T-Test`),]),
                   gene_pathway_list)
  
  write.xlsx(out_results,
             paste0(plot_dir, to_snake_case(unique(gene_pathway$pathway_simple)), ".neg.data.xlsx"))
  
  
  
}



# plot_dir <- paste0(out_dir, "pathway_correlation_heatmaps/")
# dir.create(plot_dir, showWarnings = F)
# 
# for (pathway in unique(gsea_kegg_pos$kegg_id)) {
#   
#   # lipid data
#   lipid_pathway <- pos_pathway_xref[pos_pathway_xref$pathway_id == pathway,]
#   
#   pathway_name <- unique(lipid_pathway$pathway_name)
#   
#   fc_vals <- lipid_pathway$`Log2(FC)`
#   names(fc_vals) <- lipid_pathway$lipid_simple
#   
# 
#   lim <- max(abs(fc_vals), na.rm = TRUE)
#   col_fun <- colorRamp2(c(-lim, 0, lim), c("blue", "white", "red"))
# 
#   h1 <- Heatmap(fc_vals,
#                 name = "Lipid Log2FC",
#                 col = col_fun, 
#                 show_column_names = F)  
#   
#   # get genes
#   gene_pathway <- gsea_kegg_pos_xref[gsea_kegg_pos_xref$pathway_id == pathway,]
#   
#   gene_pathway_list <- unique(gene_pathway$gene)
#   
#   gene_pathway_deg <- deg_results_df[deg_results_df$gene %in% gene_pathway_list,]
#   
#   fc_matrix <- acast(gene_pathway_deg, gene ~ cell, value.var = "log2FoldChange")
#   
#   lim <- max(abs(fc_matrix), na.rm = TRUE)
#   col_fun <- colorRamp2(c(-lim, 0, lim), c("blue", "white", "red"))
#   
#   h2 <- Heatmap(fc_matrix,
#                 name="Gene Log2FC",
#                 col = col_fun)
#   
#   h1 + h2
#   
# }




