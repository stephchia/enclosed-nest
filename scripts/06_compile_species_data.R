# Compile species dataset including environmental variables and traits

library(dplyr)
library(terra)
library(factoextra) # PCA visualization
library(PerformanceAnalytics) # pairwise correlations visualization

# -----------------------------------------------------
# Extract environmental variables for each species
# -----------------------------------------------------
extract_environment <- function(North = FALSE) {
  # import environmental datasets
  pred <- rast("data/processed/predator/predatorSR.tif")
  tmean <- rast("data/processed/breeding_clim/tmean.tif")
  dtr <- rast("data/processed/breeding_clim/dtr.tif")
  hurs <- rast("data/processed/breeding_clim/hurs.tif")
  rsds <- rast("data/processed/breeding_clim/rsds.tif")
  vpd <- rast("data/processed/breeding_clim/vpd.tif")
  precp <- rast("data/processed/breeding_clim/pr.tif")
  wind <- rast("data/processed/breeding_clim/sfcWind.tif")
  if (North) {
    sp_occur <- readRDS("data/processed/sp_north.rds") # sparse matrix
  } else {
    sp_occur <- readRDS("data/processed/sp_occur.rds") # sparse matrix
  }

  ## subset environmental and distribution datasets to keep shared non-NA grid cells
  # extract terrestrial and non-NA cell indices across all datasets
  land <- rast("data/input/land.tif")
  idx_land <- which(values(land) == 1)
  if (North) {
    idx_land <- idx_land[which(idx_land <= 1001 * ncol(land))]
  } #### for norther hemisphere analysis
  clim_mtx <- cbind(
    values(pred),
    values(tmean),
    values(dtr),
    values(hurs),
    values(rsds),
    values(vpd),
    values(precp),
    values(wind)
  )[idx_land, ]
  idx_keep <- which(rowSums(is.na(clim_mtx)) == 0)
  clim_mtx <- clim_mtx[idx_keep, ]

  # compute environmental values for each species (mean value across the species' distribution range)
  range_size <- rowSums(sp_occur)
  sp_clim <- sp_occur[, idx_keep] %*%
    clim_mtx |> # matrix multiplication of [species x cell] * [cell x envi]
    sweep(1, range_size, "/") |> # divide each species value by the number of cells of its distribution range
    as.matrix()
  colnames(sp_clim) <- c(
    "pred",
    "tmean",
    "dtr",
    "hurs",
    "rsds",
    "vpd",
    "precp",
    "wind"
  )

  df <- data.frame(
    species = rownames(sp_clim),
    sp_clim,
    row.names = NULL
  )

  if (North == FALSE) {
    write.csv(df, "data/processed/trait/sp_envi.csv")
  }
  return(df)
}

# --------------------------------------------------------------------
# Combine multiple species trait & environmental datasets into one
# --------------------------------------------------------------------
# function for dataset compilation
compile_speies_data <- function(sp_clim) {
  sp_envi <- sp_clim %>%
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
      Open = ifelse(NestStr_scrape + NestStr_platform + NestStr_cup > 0, 1, 0),
      Enclosed = ifelse(Dome + Cavity > 0, 1, 0),
      Clutch = exp(LogClutchSize)
    ) %>%
    select(
      BirdTree,
      Enclosed,
      Dome,
      Cavity,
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

  return(trait)
}

#-------------------------------------------------------
# derive PCs of climatic variables
#-------------------------------------------------------
add_climatic_PC <- function(dt) {
  ## PCA for climatic variables
  # (variable explanation: https://chelsa-climate.org/exchelsa-extended-bioclim/)
  pca <- prcomp(
    as.matrix(dt[, c("tmean", "dtr", "hurs", "rsds", "vpd", "precp", "wind")]),
    scale = T
  )

  # Make necessary change of signs of PC1 & PC2 loadings
  # (+precp for PC1 (aridity), +tmean for PC2 (temperature))
  if (pca$rotation["precp", 1] > 0) {
    pca$x[, "PC1"] <- -pca$x[, "PC1"]
    pca$rotation[, 1] <- -pca$rotation[, 1]
  }
  if (pca$rotation["tmean", 2] < 0) {
    pca$x[, "PC2"] <- -pca$x[, "PC2"]
    pca$rotation[, 2] <- -pca$rotation[, 2]
  }

  # PCA summary table (loadings and variance explained) (Table S1)
  pca_summary <- rbind(pca$rotation, (pca$sdev)^2 / sum((pca$sdev)^2) * 100)
  pca_summary

  # Add PC1 & PC2 into the trait dataset and save
  dt$PC1 <- pca$x[, "PC1"] # aridity
  dt$PC2 <- pca$x[, "PC2"] # temperature

  # Plot and save PCA biplot (Figure S3)
  rownames(pca$rotation) <- c(
    "Mean tmperature",
    "Diurnal temperature range",
    "Humidity",
    "Solar radiation",
    "Vapor pressure deficit",
    "Precipitation",
    "Wind"
  )
  p <- fviz_pca_biplot(
    pca,
    repel = TRUE,
    label = c("var", "quali"),
    axes = c(1, 2),
    col.var = "black",
    col.ind = "cornflowerblue",
    alpha.ind = 0.4,
    labelsize = 4,
    pointsize = 1,
    stroke = 0,
    xlab = paste0("PC1 (", round(pca_summary[nrow(pca_summary), 1], 1), "%)"),
    ylab = paste0("PC2 (", round(pca_summary[nrow(pca_summary), 2], 1), "%)")
  ) +
    theme(panel.grid = element_blank())

  return(list(dt, p))
}

process_envi_trait_data <- function(North) {
  suffix <- ifelse(North == TRUE, "_north", "")
  sp_clim <- extract_environment(North)
  trait <- compile_speies_data(sp_clim)
  out <- add_climatic_PC(trait)
  write.csv(
    out[[1]],
    paste0("data/processed/trait/sp_traits_pca", suffix, ".csv")
  )
  ggsave(
    plot = out[[2]],
    filename = paste0("output/img/pca", suffix, ".pdf"),
    width = 6,
    height = 4
  )
}

# -----------------------------------------------------
# MAIN
# -----------------------------------------------------
# process global version (main)
process_envi_trait_data(North = FALSE)

# process Northern Hemisphere only (supplementary)
process_envi_trait_data(North = TRUE)

#-------------------------------------------------------
# Pairwise correlation between species traits
#-------------------------------------------------------
dt <- read.csv("data/processed/trait/sp_traits_pca.csv")

trait_cor <- cor(dt[, c(
  "Enclosed",
  "Dome",
  "Cavity",
  "Ground",
  "Cooperative",
  "Egg",
  "Clutch",
  "PC1",
  "PC2",
  "pred"
)])
write.csv(trait_cor, "output/pairwise_corr.csv") # Table S3
cor(dt[, c("tmean", "PC2")]) # correlation between PC2 and mean temperature r = 0.96
