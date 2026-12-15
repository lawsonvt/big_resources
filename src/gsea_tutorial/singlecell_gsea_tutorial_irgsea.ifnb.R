library(Seurat)
library(SeuratData)
library(irGSEA)
library(msigdbr)  # For gene sets
library(dplyr)

# get data for doing analysis
InstallData("ifnb")

LoadData("ifnb")
# Update old Seurat object to accommodate new features
ifnb <- UpdateSeuratObject(ifnb)

ifnb

hallmark_gene_sets <- msigdbr(species = "Homo sapiens", collection = "H")
reactome_gene_sets <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
gobp_gene_sets <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")

list_convert <- function(gene_sets) {
  
  gene_sets %>%
    split(x = .$gene_symbol, f = .$gs_name)
  
}

hallmark_gene_sets <- list_convert(hallmark_gene_sets)
reactome_gene_sets <- list_convert(reactome_gene_sets)
gobp_gene_sets <- list_convert(gobp_gene_sets)

# RUN ALL THE THINGS
# against the Hallmark dataset
# ifnb_hallmark <- irGSEA.score(object = ifnb, 
#                      assay = "RNA", 
#                      slot = "data", 
#                      seeds = 123, 
#                      ncores = 4,
#                      min.cells = 3, 
#                      min.feature = 0,
#                      custom = F, 
#                      geneset = NULL, 
#                      msigdb = T, 
#                      species = "Homo sapiens", 
#                      category = "H",  
#                      subcategory = NULL, 
#                      geneid = "symbol",
# #                     method = c("AUCell", "UCell", "singscore", 
# #                                "ssgsea", "JASMINE", "viper"),
#                       method = "AUCell",
#                      aucell.MaxRank = NULL, 
#                     # ucell.MaxRank = NULL, 
#                      kcdf = 'Gaussian')

ifnb <- irGSEA.score(object = ifnb, 
                                   assay = "RNA", 
                                   slot = "counts", 
                                   seeds = 123, 
                                   ncores = 4,
                                   min.cells = 3, 
                                   min.feature = 0,
                                   custom = T, 
                                   geneset = hallmark_gene_sets, 
                                   method = "AUCell",
                                   aucell.MaxRank = NULL, 
                                   ucell.MaxRank = NULL, 
                                   kcdf = 'Gaussian')
ifnb <- RenameAssays(ifnb, "AUCell", "AUCell_hallmark")

ifnb <- irGSEA.score(object = ifnb, 
                              assay = "RNA", 
                              slot = "data", 
                              seeds = 123, 
                              ncores = 4,
                              min.cells = 3, 
                              min.feature = 0,
                              custom = T, 
                              geneset = reactome_gene_sets, 
                              method = "AUCell",
                              aucell.MaxRank = NULL, 
                              kcdf = 'Gaussian')

ifnb <- RenameAssays(ifnb, "AUCell", "AUCell_reactome")


ifnb <- irGSEA.score(object = ifnb, 
                     assay = "RNA", 
                     slot = "data", 
                     seeds = 123, 
                     ncores = 4,
                     min.cells = 3, 
                     min.feature = 0,
                     custom = T, 
                     geneset = gobp_gene_sets, 
                     method = "AUCell",
                     aucell.MaxRank = NULL, 
                     kcdf = 'Gaussian')


ifnb <- RenameAssays(ifnb, "AUCell", "AUCell_gobp")


