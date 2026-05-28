# Build phylogenetic logistic regression models
# Instruction: to be run once per each model setup (total 4 model setup)

# required library
library(dplyr)
library(phytools)
library(phylolm)
library(parallel) # if using parallelization

source("scripts/fun_model_fitting.R")
options(future.globals.maxSize = 4 * 1024^3) # 4 GiB

# -----------------------------------------------------------
# model version (SELECT AND RUN ONE BLOCK ONLY)
# -----------------------------------------------------------
# global, predation (main)
if (TRUE) {
  data_version <- ""
  model_version <- "pred"
}
# # global, climate (main)
# if (TRUE) {
#   data_version <- ""
#   model_version <- "clim"
# }
# # Northern hemisphere, predation (supplementary)
# if (TRUE) {
#   data_version <- "_north"
#   model_version <- "pred"
# }
# # Northern hemisphere, climate (supplementary)
# if (TRUE) {
#   data_version <- "_north"
#   model_version <- "clim"
# }

# -----------------------------------------------------------
# parameter setting and pre-processing
# -----------------------------------------------------------
if (TRUE) {
  # output folder
  path_out <- paste0("output/model", data_version, "_", model_version, "/")

  # Concesnsus tree model parameter
  N_BETA_RAND <- 300 # number of sets of random initial beta values to select from
  N_BOOT <- 1000 # number of bootstrap in the final model fitting

  # Multiple tree model parameter
  ntree <- 1000 # number of trees

  # Create three subsets
  dt_all <- read.csv(
    paste0("data/processed/trait/sp_traits_pca", data_version, ".csv"),
    row.names = 1
  ) # all apseices
  dt_np <- dt_all |> filter(Order != "Passeriformes") # non-passerines
  dt_psr <- dt_all |> filter(Order == "Passeriformes") # passerines

  # Model formula
  if (model_version == "full") {
    formula <- formula(
      "Y ~ pred + PC1 + PC2 + I(PC2^2) +
                    Ground + Cooperative + Migration + Egg + Clutch +
                    pred*Ground + pred*Cooperative + pred*Clutch +
                    PC1*Egg + PC2*Egg + I(PC2^2)*Egg"
    )
  } else if (model_version == "pred") {
    formula <- formula(
      "Y ~ pred + Ground + Cooperative + Migration + Clutch +
                    pred*Ground + pred*Cooperative + pred*Clutch"
    )
  } else if (model_version == "clim") {
    formula <- formula(
      "Y ~ PC1 + PC2 + I(PC2^2) + Migration + Egg +
                    PC1*Egg + PC2*Egg + I(PC2^2)*Egg"
    )
  }

  ## import phylogenetic trees
  # For main analysis (import consensus tree)
  contree <- readRDS("data/input/tree/consensus_tree_ultrametric.rds")

  # For 1000 tree analysis (import and select candidate phylogenetic trees)
  tree1k <- readRDS("data/input/tree/tree1k.rds") # use Sample1kTree.R to generate file
  set.seed(123)
  trees <- tree1k[sample(1000, ntree)]
  ncores <- 5 # number of cores to run (For no parallelization, set ncores to NULL)
}

#---------------------------------------
# Fit models
#---------------------------------------
#### Fit models and save results for each subset and model type (Main analysis)
tic <- proc.time() # up to 5.5 hr with single core
fit_model(dt_all, "enclosed", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_all, "dome", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_all, "cavity", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_np, "enclosed", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_np, "dome", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_np, "cavity", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_psr, "enclosed", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_psr, "dome", contree, N_BETA_RAND, N_BOOT, path_out)
fit_model(dt_psr, "cavity", contree, N_BETA_RAND, N_BOOT, path_out)
proc.time() - tic

#### Fit models using 1,000 candidate phylogenetic trees (Supplementary analysis)
# Fit model and save results (parallelized version, available on Unix OS)
tic <- proc.time() # up tp 4.5 hr with 5 cores
fit_model_multi_trees(
  dt_all,
  path_out,
  "enclosed",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_all_enclosed.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_all,
  path_out,
  "dome",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_all_dome.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_all,
  path_out,
  "cavity",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_all_cavity.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_np,
  path_out,
  "enclosed",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_np_enclosed.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_np,
  path_out,
  "dome",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_np_dome.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_np,
  path_out,
  "cavity",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_np_cavity.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_psr,
  path_out,
  "enclosed",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_psr_enclosed.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_psr,
  path_out,
  "dome",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_psr_dome.rds"))[[1]],
  ncores
)
fit_model_multi_trees(
  dt_psr,
  path_out,
  "cavity",
  trees,
  beta.ini = readRDS(paste0(path_out, "beta_model_psr_cavity.rds"))[[1]],
  ncores
)
proc.time() - tic
