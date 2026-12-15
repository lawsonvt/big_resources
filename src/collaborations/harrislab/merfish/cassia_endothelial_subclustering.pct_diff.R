library(CASSIA)
library(gtools)
library(stringr)

validate_api_keys()

root_dir <- "/Users/mjl3p/Documents/projects/harrislab/merfish/"

out_dir <- paste0(root_dir, "results/cassia_endothelial_subclustering.pct_diff/")
dir.create(out_dir, showWarnings = F, recursive = T)

# load in markers
all_markers <- readRDS(paste0(root_dir, "results/endothelial_subclustering/all_markers.RDS"))

# annotate!

# start with the cheapest model

runCASSIA_batch(
  marker = all_markers,                # Marker data from FindAllMarkers
  output_name = paste0(out_dir, "results_gemini_lc"),   # Output file name
  tissue = "Brain",                             # Tissue type
  species = "Mouse",                           # Species
  model = "google/gemini-3-flash-preview",       # Model to use
  provider = "openrouter",                     # API provider
  ranking_method = "pct_diff",
  max_workers = 4                              # Number of parallel workers
)