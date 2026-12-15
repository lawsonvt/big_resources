library(SpatialExperiment)
library(reticulate)
library(Seurat)

root_dir <- "/Users/mjl3p/Documents/projects/harrislab/merfish/"

merfish_file <- paste0(root_dir, "merfish-integrated.h5ad")

use_python("/opt/anaconda3/envs/ad/bin/python")


ad <- import("anndata", convert=F)

ann_data <- ad$read_h5ad(merfish_file)


counts <- t(ann_data$raw$X)
colnames(counts) <- adata$obs_names$to_list()
rownames(counts) <- adata$var_names$to_list()





sce_obj <- zellkonverter::readH5AD(merfish_file, reader="R")
uns_r <- py_to_r(ann_data$uns)

obsm_r <- py_to_r(ann_data$obsm)

sce_obj@metadata <- uns_r

#spatial_coords_matrix <- as.matrix(colData(sce_obj)[, c("X", "Y", "Z")])

# create spatial experiment
se_obj <- SpatialExperiment(
  assays=assays(sce_obj),
  colData=colData(sce_obj),
  rowData=rowData(sce_obj),
  metadata=metadata(sce_obj),
  reducedDims=reducedDims(sce_obj),
  spatialCoords = spatial_coords_matrix
)

# save it?
spatial_out <- gsub(".h5ad", ".spatial_exp.RDS", ann_file)

saveRDS(se_obj, spatial_out)
