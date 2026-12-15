library(openxlsx)
library(tidyr)
library(prolfqua)
library(ggplot2)

root_folder <- "~/Documents/projects/jianglab/ellie_sherman/"

out_dir <- paste0(root_folder, "proteomics_analysis.explore/")

dir.create(out_dir, showWarnings = F)

data <- read.xlsx(paste0(root_folder, "20260216_132640_APOE2 organoid_Report_Lulu Jiang lab.xlsx"),
                  startRow = 2)
# count field seems to represent NA counts
any(duplicated(data$PG.Genes))

data_long <- pivot_longer(data, cols = matches("(Quantity|Count)"), 
                          values_transform = as.numeric,
                          names_to="sample_raw")
# take NA counts out
na_counts <- data_long[data_long$sample_raw == "Count",]
data_long <- data_long[data_long$sample_raw != "Count",]


# fix sample ID
data_long$sample_id <- sapply(data_long$sample_raw,
                              function(x) {
                                
                                split_x <- unlist(strsplit(x, "[_.]"))
                                paste0(split_x[7:8], collapse="_")
                                
                              })

data_long$group <- "APOE3_Ctrl"
data_long[grepl("A3AD", data_long$sample_id),]$group <- "APOE3_AD"
data_long[grepl("AZDU", data_long$sample_id),]$group <- "APOE2_Ctrl"
data_long[grepl("AZAD", data_long$sample_id),]$group <- "APOE2_AD"

data_long$protein_Id <- data_long$PG.ProteinAccessions

# start proflqua analysis

# create TableAnnotation and AnalysisConfiguration

config <- prolfqua::AnalysisConfiguration$new()
config$file_name = "sample_id"
config$work_intensity = "value"
config$hierarchy[["protein_Id"]]    <-  "protein_Id"
config$factors[["group"]] <- "group"

# Build LFQData object
analysis_data <- prolfqua::setup_analysis(data_long, config)
lfqdata <- prolfqua::LFQData$new(analysis_data, config)

lfqdata$factors()

# make plots
lfqplotter <- lfqdata$get_Plotter()
density_nn <- lfqplotter$intensity_distribution_density()

# na heatmap
#pdf(paste0(out_dir, "na_heatmap.pdf"), width=7, height=6)
#print(lfqplotter$na_heatmap())
#dev.off()
#dev.off()

# heatmap of NAs
lfqplotter$na_heatmap()

lfqdata$get_Summariser()$plot_missingness_per_group()

lfqplotter$missigness_histogram()

# working with stats
stats <- lfqdata$get_Stats()

stats$violin()

prolfqua::table_facade( stats$stats_quantiles()$wide, paste0("quantile of ",stats$stat ))

stats$density_median()

# normalize data
lt <- lfqdata$get_Transformer()
transformed <- lt$log2()$robscale()$lfq
transformed$config$is_response_transformed

pl <- transformed$get_Plotter()
density_norm <- pl$intensity_distribution_density()

gridExtra::grid.arrange(density_nn, density_norm)

pl$pairs_smooth()

p <- pl$heatmap_cor()

p

# maybe remove A3AD_1?

transformed$factors()

formula_Condition <-  strategy_lm("transformedIntensity ~ group")

# specify model definition
modelName  <- "Model"
contr_spec <- c("APOE3_ADvsAPOE3_Ctrl" = "groupAPOE3_AD - groupAPOE3_Ctrl",
                "APOE2_ADvsAPOE2_Ctrl" = "groupAPOE2_AD - groupAPOE2_Ctrl")

# build model
mod <- prolfqua::build_model(
  transformed$data,
  formula_Condition,
  subject_id = transformed$config$hierarchy_keys() )

mod$anova_histogram("FDR")

aovtable <- mod$get_anova()
head(aovtable)

# do contrasts
contr <- prolfqua::Contrasts$new(mod, contr_spec)
v1 <- contr$get_Plotter()$volcano()

v1$p.value
v1$FDR

#results_data <- contr$contrast_result

contr <- prolfqua::ContrastsModerated$new(contr)
contrdf <- contr$get_contrasts()

plotter <- contr$get_Plotter()
v2 <- plotter$volcano()
gridExtra::grid.arrange(v1$FDR,v2$FDR, ncol = 1)








strat <- strategy_limma("value ~ group")
mod_limma <- build_model_limma(lfqdata, strat)

contr_limma <- prolfqua::ContrastsLimma$new(mod_limma, contr_spec)

res <- contr_limma$get_contrasts()

istar <- sim_lfq_data_protein_config(Nprot = 50)
lProt <- LFQData$new(istar$data, istar$config)
lProt$rename_response("transformedIntensity")
