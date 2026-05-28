# supplementary analysis: compare model performance between latitude and predator species richness as predation risk proxies

library(dplyr)
library(phytools)
library(phylolm)

conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("filter", "dplyr")

##################################################################
# Combine multiple species trait & environmental datasets
##################################################################
if (TRUE) {
  # import data
  sp_envi <- read.csv(paste0(
    "data/processed/trait/sp_envi.csv"
  )) %>%
    mutate(species = gsub("_", " ", species)) %>%
    select(species, pred, tmean, dtr, hurs, rsds, vpd, precp, wind)
  nest <- read.csv("data/input/trait/NestTrait_v2_202311.csv") %>%
    select(Seq_HBWBLv5, Scientific_name, Order, SISRecID, starts_with("Nest"))
  avonet <- read.csv("data/input/trait/AVONET_BirdLife.csv") %>%
    select(Sequence, Migration, Centroid.Latitude)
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
      Centroid.Latitude,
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
    paste0("data/processed/trait/sp_traits_pca_lat.csv"),
    row.names = T
  )
}

##################################################################
# Build and compare phylo models
##################################################################
# function for extract data subset
subset_data <- function(data, nest) {
  list_var <- c(
    "Migration",
    "Egg",
    "Ground",
    "Cooperative",
    "Clutch",
    "pred",
    "Centroid.Latitude",
    "PC1",
    "PC2"
  )

  if (nest == "enclosed") {
    rs <- data %>%
      mutate(Y = Enclosed > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  } else if (nest == "dome") {
    rs <- data %>%
      mutate(Y = Dome > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  } else if (nest == "cavity") {
    rs <- data %>%
      mutate(Y = Cavity > 0, N = Open > 0 & Enclosed == 0) %>%
      filter(Y + N > 0) %>%
      mutate_at(list_var, ~ (scale(.) %>% as.vector))
  }
  return(rs)
}

# import data
dt_all <- read.csv(
  paste0("data/processed/trait/sp_traits_pca_lat.csv"),
  row.names = 1
) # all apseices
dt_np <- dt_all %>% filter(Order != "Passeriformes") # non-passerines
dt_psr <- dt_all %>% filter(Order == "Passeriformes") # passerines
contree <- readRDS("data/input/tree/consensus_tree_ultrametric.rds")

# compare AIC between models built with latitude and predator species richness
compare_lat_psr <- function(data, nest) {
  data <- subset_data(data, nest)
  tree <- contree %>% drop.tip(.$tip.label[!.$tip.label %in% rownames(data)])

  # predator diversity
  formula_lat <- formula(
    "Y ~ pred + Ground + Cooperative + Migration + Clutch +
                    pred*Ground + pred*Cooperative + pred*Clutch"
  )
  m_lat <- phyloglm(
    formula_lat,
    data = data,
    phy = tree,
    method = "logistic_MPLE",
    btol = 20,
    full.matrix = T
  )

  # latitude
  formula_psr <- formula(
    "Y ~ Centroid.Latitude + Ground + Cooperative + Migration + Clutch +
                    Centroid.Latitude*Ground + Centroid.Latitude*Cooperative + Centroid.Latitude*Clutch"
  )
  m_psr <- phyloglm(
    formula_psr,
    data = data,
    phy = tree,
    method = "logistic_MPLE",
    btol = 30,
    full.matrix = T
  )

  print(paste("Latitude model AIC:", m_lat$aic))
  print(paste("Predator species richness model AIC:", m_psr$aic))
}

# fit models and print results (generate data in Table S12)
compare_lat_psr(dt_all, "enclosed")
compare_lat_psr(dt_all, "dome")
compare_lat_psr(dt_all, "cavity")
compare_lat_psr(dt_np, "enclosed")
compare_lat_psr(dt_np, "dome")
compare_lat_psr(dt_np, "cavity")
compare_lat_psr(dt_psr, "enclosed")
compare_lat_psr(dt_psr, "dome")
compare_lat_psr(dt_psr, "cavity")
