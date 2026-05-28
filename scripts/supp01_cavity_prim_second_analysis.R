# Supplementary analysis: separate analyses for primary and secondary cavity nesters

library(dplyr)
library(phytools)
library(phylolm)
library(ggplot2)
library(parallel)
library(ggpubr) # ggarrange
conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("filter", "dplyr")

##################################################################
# Combine multiple species trait & environmental datasets
##################################################################
if (TRUE) {
  # import data
  sp_envi <- read.csv(paste0("data/processed/trait/sp_envi.csv")) %>%
    mutate(species = gsub("_", " ", species)) %>%
    select(species, pred, tmean, dtr, hurs, rsds, vpd, precp, wind)
  nest <- read.csv("data/input/trait/NestTrait_v2_202311.csv") %>%
    select(Seq_HBWBLv5, Scientific_name, Order, SISRecID, starts_with("Nest"))
  avonet <- read.csv("data/input/trait/AVONET_BirdLife.csv") %>%
    select(Sequence, Migration)
  clutch <- read.csv("data/input/trait/tobias_pigot_2019.csv") %>%
    select(Species, LogClutchSize)
  egg_coop <- read.csv("data/input/trait/eggmass_cooperative.csv") %>%
    select(HBWv5_BL_Sequence, Cooperative, Egg)
  blbt <- read.csv("data/input/trait/BirdLife-BirdTree crosswalk.csv") %>%
    select(Species1, Species3) %>%
    mutate(BirdTree = gsub(" ", "_", Species3))
  bt_order <- blbt %>%
    left_join(
      nest %>% select(Scientific_name, Order),
      by = join_by(Species1 == Scientific_name)
    ) %>%
    distinct(BirdTree, Order) %>%
    na.omit

  # merge data
  trait <- nest %>%
    left_join(blbt, by = join_by(Scientific_name == Species1)) %>%
    left_join(avonet, by = join_by(Seq_HBWBLv5 == Sequence)) %>%
    left_join(sp_envi, by = join_by(Scientific_name == species)) %>%
    left_join(egg_coop, by = join_by(Seq_HBWBLv5 == HBWv5_BL_Sequence)) %>%
    left_join(clutch, by = join_by(BirdTree == Species)) %>%
    mutate(
      Ground = ifelse(NestSite_ground + NestSite_underground > 0, 1, 0),
      Dome = ifelse(NestStr_dome + NestStr_dome_tunnel > 0, 1, 0),
      Cavity = ifelse(NestStr_primary_cavity + NestStr_second_cavity > 0, 1, 0),
      Cavity_prim = ifelse(NestStr_primary_cavity > 0, 1, 0),
      Cavity_second = ifelse(NestStr_second_cavity > 0, 1, 0),
      Open = ifelse(NestStr_scrape + NestStr_platform + NestStr_cup > 0, 1, 0),
      Enclosed = ifelse(Dome + Cavity > 0, 1, 0),
      Clutch = exp(LogClutchSize)
    ) %>%
    select(
      BirdTree,
      Enclosed,
      Dome,
      Cavity,
      Cavity_prim,
      Cavity_second,
      Open,
      Egg,
      Ground,
      Cooperative,
      Clutch,
      Migration,
      pred,
      tmean,
      dtr,
      hurs,
      rsds,
      vpd,
      precp,
      wind
    ) %>%
    group_by(BirdTree) %>%
    summarise_all(list(~ mean(., na.rm = T))) %>%
    filter(Clutch > 0 & Enclosed + Open > 0 & hurs != 0) %>%
    na.omit %>%
    mutate(Egg = log(Egg), Clutch = log(Clutch)) %>%
    left_join(bt_order, by = join_by(BirdTree)) %>%
    tibble::column_to_rownames(var = "BirdTree")

  # save dataframe
  dt_pca <- read.csv(
    paste0("data/processed/trait/sp_traits_pca.csv"),
    row.names = 1
  ) # all apseices
  trait$PC1 <- dt_pca$PC1
  trait$PC2 <- dt_pca$PC2
  write.csv(
    trait,
    paste0("data/processed/trait/sp_traits_pca_cavity.csv"),
    row.names = T
  )
}

##################################################################
# Build phylo models
##################################################################

# ---------------------------Functions---------------------------
# Generate dataset for model fitting (modifying source script)
subset_data <- function(data, nest) {
  list_var <- c(
    "Migration",
    "Egg",
    "Ground",
    "Cooperative",
    "Clutch",
    "pred",
    "PC1",
    "PC2"
  )
  if (nest == "cavity_prim") {
    rs <- data %>%
      mutate(Y = Cavity_prim > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  } else if (nest == "cavity_second") {
    rs <- data %>%
      mutate(Y = Cavity_second > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  }
  return(rs)
}
# Select initial beta values
find_best_ini_beta <- function(
  data,
  tree,
  n.random.beta,
  logfile
) {
  # Generate n sets of random initial beta values
  set.seed(123)
  if (model_version == "full") {
    beta <- matrix(runif(n.random.beta * 16, -.2, .2), ncol = 16) # 16 betas per set
  } else {
    beta <- matrix(runif(n.random.beta * 9, -.2, .2), ncol = 9)
  }

  # Build models using the initial beta values
  mlist <- list()
  for (i in 1:n.random.beta) {
    cat(
      Sys.time(),
      paste0("Fitting model ", i, "\n"),
      file = logfile,
      append = TRUE
    ) # print progress in log file
    tryCatch(
      {
        withCallingHandlers(
          {
            mlist[[i]] <- phyloglm(
              f,
              data = data,
              phy = tree,
              method = "logistic_MPLE",
              full.matrix = T,
              btol = 50,
              boot = 0,
              start.beta = beta[i, ]
            )
          },
          warning = function(w) {
            msg <- paste(
              Sys.time(),
              "Warning in model",
              i,
              ":",
              conditionMessage(w),
              "\n"
            )
            cat(msg, file = logfile, append = TRUE)
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
      },
      error = function(e) {
        msg <- paste(
          Sys.time(),
          "Error in model",
          i,
          ":",
          conditionMessage(e),
          "\n"
        )
        cat(msg, file = logfile, append = TRUE)
      }
    )
  }

  # Select the set of beta values with the lowest AIC
  aic <- NULL
  for (i in 1:length(mlist)) {
    if (is.null(mlist[[i]])) {
      aic <- c(aic, NA)
    } else {
      aic <- c(aic, mlist[[i]]$aic)
    }
  }
  idx.best <- which(aic == min(aic, na.rm = T))
  beta.best <- beta[idx.best, ]
  cat(
    Sys.time(),
    paste0("Best beta is set ", idx.best, "\n"),
    file = logfile,
    append = TRUE
  ) # print progress in log file
  return(list(beta.best, idx.best, aic, mlist))
}

# Fit model using given initial beta values
fit_model <- function(
  subset,
  nest,
  contree,
  n.random.beta,
  nboot,
  path_output,
  btol = 20
) {
  # # print progres to log file
  # dir.create(file.path(path_output), showWarnings = FALSE)
  logfile <- paste0(
    path_output,
    "log_",
    model_version,
    "_",
    sub("dt_", "", deparse(substitute(subset))),
    "_",
    nest,
    ".txt"
  )
  msg <- paste(Sys.time(), "Starting model.\n")
  cat(msg, file = logfile, append = TRUE)

  # get data subset
  data <- subset_data(subset, nest)
  tree <- contree %>% drop.tip(.$tip.label[!.$tip.label %in% rownames(data)])

  # find best fit initial beta values
  beta.ini <- find_best_ini_beta(
    data,
    tree,
    n.random.beta,
    logfile
  )
  saveRDS(
    beta.ini,
    paste0(
      path_output,
      "beta_model_",
      sub("dt_", "", deparse(substitute(subset))),
      "_",
      nest,
      ".rds"
    )
  ) # optional
  cat(
    Sys.time(),
    "Initial beta computed. Running final model.\n",
    file = logfile,
    append = TRUE
  ) # print progress in log file

  # fit model using the best initial betas and save results
  # beta.ini <- readRDS(paste0(
  #   path_output,
  #   "beta_model_",
  #   sub("dt_", "", deparse(substitute(subset))),
  #   "_",
  #   nest,
  #   ".rds"
  # ))

  set.seed(123)
  m <- phyloglm(
    f,
    data = data,
    phy = tree,
    method = "logistic_MPLE",
    start.beta = beta.ini[[1]],
    btol = btol,
    boot = nboot,
    full.matrix = T
  )
  saveRDS(
    m,
    paste0(
      path_output,
      "model_",
      sub("dt_", "", deparse(substitute(subset))),
      "_",
      nest,
      ".rds"
    )
  )

  cat(Sys.time(), "Finished and saved model.\n", file = logfile, append = TRUE) # print progress in log file
  return(m)
}

fit_cavity_model <- function(model_version) {
  options(future.globals.maxSize = 4 * 1024^3) # 4 GiB
  model_version <<- model_version

  # output folder
  path_output <- paste0("output/model_", model_version, "/")

  # Concesnsus tree model parameter
  N_BETA_RAND <- 300 # number of sets of random initial beta values to select from
  N_BOOT <- 1000 # number of bootstrap in the final model fitting

  # Create three subsets
  dt_all <- read.csv(
    paste0("data/processed/trait/sp_traits_pca_cavity.csv"),
    row.names = 1
  ) # all apseices
  dt_np <- dt_all %>% filter(Order != "Passeriformes") # non-passerines
  dt_psr <- dt_all %>% filter(Order == "Passeriformes") # passerines

  # Model formula
  if (model_version == "pred_cavity") {
    f <<- formula(
      "Y ~ pred + Ground + Cooperative + Migration + Clutch +
                    pred*Ground + pred*Cooperative + pred*Clutch"
    )
  } else if (model_version == "clim_cavity") {
    f <<- formula(
      "Y ~ PC1 + PC2 + I(PC2^2) + Migration + Egg +
                    PC1*Egg + PC2*Egg + I(PC2^2)*Egg"
    )
  }

  # import phylogenetic trees (consensus tree)
  contree <- readRDS("data/input/tree/consensus_tree_ultrametric.rds")

  # Fit models and save results (warning: long runtime)
  fit_model(dt_all, "cavity_prim", contree, N_BETA_RAND, N_BOOT, path_output)
  fit_model(dt_all, "cavity_second", contree, N_BETA_RAND, N_BOOT, path_output)
  fit_model(dt_np, "cavity_prim", contree, N_BETA_RAND, N_BOOT, path_output)
  fit_model(dt_np, "cavity_second", contree, N_BETA_RAND, N_BOOT, path_output)
  fit_model(dt_psr, "cavity_prim", contree, N_BETA_RAND, N_BOOT, path_output)
  fit_model(dt_psr, "cavity_second", contree, N_BETA_RAND, N_BOOT, path_output)
}

# ---------------------------------------------
# Fit models (runtime ~13 hr)
# ---------------------------------------------
tic <- proc.time()
fit_cavity_model("pred_cavity")
fit_cavity_model("clim_cavity")
proc.time() - tic


##################################################################
# Plot results
##################################################################

# -----------------Functions-----------------
source("scripts/fun_plot.R")

subset_data <- function(data, nest) {
  if (nest == "cavity_prim") {
    rs <- data %>%
      mutate(Y = Cavity_prim > 0, N = Open > 0 & Enclosed == 0) %>%
      process_dataset
  } else if (nest == "cavity_second") {
    rs <- data %>%
      mutate(Y = Cavity_second > 0, N = Open > 0 & Enclosed == 0) %>%
      process_dataset
  }
  return(rs)
}

process_cavity_data <- function(model_version) {
  model_version <<- model_version

  # output folder and filename
  path_output <- paste0("output/model_", model_version, "_cavity/")

  # Import bird trait data
  path_trait <- paste0("data/processed/trait/")
  dt_all <- read.csv(
    paste0(path_trait, "sp_traits_pca_cavity.csv"),
    row.names = 1
  ) # all apseices
  dt_np <- dt_all %>% filter(Order != "Passeriformes") # non-passerines
  dt_psr <- dt_all %>% filter(Order == "Passeriformes") # passerines
  ds <<- list(dt_all, dt_np, dt_psr)

  # Set confidence interval for coefficient plots
  ci <- 95
  ncol <- 10

  # Import data (main analysis with consensus tree)
  coef_Ap <- readRDS(paste0(
    path_output,
    "model_all_cavity_prim.rds"
  ))$bootstrap[, -ncol]
  coef_As <- readRDS(paste0(
    path_output,
    "model_all_cavity_second.rds"
  ))$bootstrap[, -ncol]
  coef_Np <- readRDS(paste0(
    path_output,
    "model_np_cavity_prim.rds"
  ))$bootstrap[, -ncol]
  coef_Ns <- readRDS(paste0(
    path_output,
    "model_np_cavity_second.rds"
  ))$bootstrap[, -ncol]
  coef_Pp <- readRDS(paste0(
    path_output,
    "model_psr_cavity_prim.rds"
  ))$bootstrap[, -ncol]
  coef_Ps <- readRDS(paste0(
    path_output,
    "model_psr_cavity_second.rds"
  ))$bootstrap[, -ncol]

  # Get coefficient plot datasets
  dt_Cprim_all <- rbind(
    df_for_coef_plot(coef_Ap, "All", "Cavity_prim", ci),
    df_for_coef_plot(coef_Np, "Non-passerines", "Cavity_prim", ci),
    df_for_coef_plot(coef_Pp, "Passerines", "Cavity_prim", ci)
  )
  dt_Csecond_all <- rbind(
    df_for_coef_plot(coef_As, "All", "Cavity_second", ci),
    df_for_coef_plot(coef_Ns, "Non-passerines", "Cavity_second", ci),
    df_for_coef_plot(coef_Ps, "Passerines", "Cavity_second", ci)
  )

  # Correction of round-end line range for plotting purpose (output into 8x6.6in pdf image)
  adj <- 0.012
  dt_Cprim_all$lower <- dt_Cprim_all$lower + adj
  dt_Cprim_all$upper <- dt_Cprim_all$upper - adj
  dt_Csecond_all$lower <- dt_Csecond_all$lower + adj
  dt_Csecond_all$upper <- dt_Csecond_all$upper - adj

  # generate and save forest plot
  xlim <- c(-.3, .3)
  p1 <- plot_coef(dt_Cprim_all, xlim, F)
  p2 <- plot_coef(dt_Csecond_all, xlim, F)
  ggarrange(p1, p2, ncol = 3, nrow = 1)
  ggsave(
    filename = paste0("output/img/forest_", model_version, "_cavity.pdf"),
    width = 8,
    height = 4
  )
}

# -----------------MAIN-----------------
process_cavity_data("pred")
process_cavity_data("clim")
