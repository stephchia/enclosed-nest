# generate predator species richness map
# !Sections 1 & 2 requires additional preparation of raw data.
# Sections 3 & 4 can be run directly using the outputs from sections 1 & 2.

library(dplyr)
library(terra)
library(raster)
library(sf)
library(parallel)

# set path
path_in <- "data/input/predator"
path_out <- "data/processed/predator"

# import rasters
land <- rast("data/input/land.tif")
my_ras <- readRDS("data/processed/my_ras.rds")

# --------------------------------------------------------------------
# 1. Compute species richness of mammals (Carnivora and Rodentia)
# --------------------------------------------------------------------
# Data source: Lumbierres et al. 2022 (https://datadryad.org/dataset/doi:10.5061/dryad.02v6wwq48).
# Original data not included in this code package.
# Preparation: Download Mammals_carnivora.zip and Mammals_rodentia.zip and unzip them in "data/input/predator/".

carn_files <- list.files(
  "data/input/predator/Mammals_carnivora",
  pattern = ".tif"
)

# reproject them to raster template (executed on clusters)
reproj_carn_FUN <- function(x) {
  rast(file.path(path_in, "Mammals_carnivora", x)) %>%
    raster() %>%
    projectRaster(to = my_ras, method = "ngb") %>%
    writeRaster(file.path(path_out, "carnivora", x))
}

mclapply(carn_files, FUN = reproj_carn_FUN, mc.cores = 20)

#-----------------------------
roden_files <- list.files(
  "data/input/predator/Mammals_rodentia",
  pattern = ".tif"
)

# reproject them to raster template (executed on clusters)
reproj_roden_FUN <- function(x) {
  rast(file.path(path_in, "Mammals_rodentia", x)) %>%
    raster() %>%
    projectRaster(to = my_ras, method = "ngb") %>%
    writeRaster(file.path(path_out, "rodentia", x))
}

mclapply(roden_files, FUN = reproj_roden_FUN, mc.cores = 40)

#-----------------------------

carn_all <- list.files(
  path = file.path(path_out, "carnivora"),
  pattern = "\\.tif$",
  full.names = TRUE
) %>%
  rast

carnsum <- app(carn_all, fun = sum, na.rm = TRUE)
carnsum_land <- carnsum

values(carnsum_land)[is.na(values(carnsum_land))] <- 0
values(carnsum_land)[which(values(land) != 1)] <- 0

writeRaster(carnsum_land, file.path(path_out, "SR_carnivora.tif"))


#-----------------------------
roden_all <- list.files(
  path = file.path(path_out, "rodentia"),
  pattern = "\\.tif$",
  full.names = TRUE
) %>%
  rast

rodensum <- app(roden_all, fun = sum, na.rm = TRUE)
rodensum_land <- rodensum

values(rodensum_land)[is.na(values(rodensum_land))] <- 0
values(rodensum_land)[which(values(land) != 1)] <- 0

writeRaster(rodensum_land, file.path(path_out, "SR_rodentia.tif"))

# -----------------------------------------------------------
# 2. Compute species richness of reptile (snake)
# -----------------------------------------------------------
# Data source: GARD 1.7 (https://datadryad.org/dataset/doi:10.5061/dryad.9cnp5hqmb)
# Original data not included in this code package.
# Preparation: Download full dataset and save in data/input/predator/reptile/

# load, filter, and reproject range map
reptile <- st_read(file.path(path_in, "reptile/Gard_1_7_ranges.shp"))
snake <- reptile[reptile$group == "snake", ] |> st_transform(crs(land))

# for each species, rasterize range map using land raster and save as tif
# runtime ~20 min
dir.create(file.path(path_out, "snake"), showWarnings = FALSE, recursive = TRUE)
for (i in 1:nrow(snake)) {
  rs <- rasterize(snake[i, ], land, field = 1, background = 0)
  writeRaster(
    rs,
    file.path(
      path_out,
      "snake",
      paste0(as.character(snake$binomial[i]), ".tif")
    )
  )
}

# load all snake species as raster stack
snake_all <- rast(list.files(
  path = file.path(path_out, "snake"),
  pattern = "\\.tif$",
  full.names = TRUE
))

# compute sum of the stack (get species richness) and keep land cells only (runtime ~6 min)
sum_snake <- app(snake_all, fun = sum, na.rm = TRUE)
values(sum_snake)[is.na(values(sum_snake))] <- 0
values(sum_snake)[which(values(land) != 1)] <- NA

# save output
writeRaster(sum_snake, file.path(path_out, "SR_snake.tif"))

# -----------------------------------------------------------
# 3. Nest predatory birds
# -----------------------------------------------------------
# import bird distribution and trait data
sp_occur <- readRDS("data/processed/sp_occur.rds")
spname <- sp_occur@Dimnames[[1]]
trait <- read.csv("data/input/trait/AVONET_BirdLife.csv")

# extract nest predator species
list_pred_bird <- filter(
  trait,
  Order1 %in%
    c("Accipitriformes", "Strigiformes", "Falconiformes") | # raptors
    Family1 %in% c("Corvidae", "Laridae") | # corvids, gulls
    stringr::str_starts(Species1, "Molothrus ") | # cowbirds
    Trophic.Niche == "Vertivore"
) # other vertivores
list_pred_bird <- dplyr::select(
  list_pred_bird,
  Sequence,
  Species1,
  Family1,
  Order1,
  Trophic.Niche
)
write.csv(list_pred_bird, file.path(path_out, "list_pred_bird.csv")) # save species list

# compute predator species richness
get_sr_rast <- function(species) {
  # extract distribution of nest predator bird species
  target.sp <- gsub(" ", "_", species$Species1)
  matched.idx <- which(spname %in% target.sp) # 749 out of 804 species matched (most unmatched ones are seabirds, likely without sptial overlaps with land raster)
  sm.predator <- sp_occur[matched.idx, ]
  sm.predator@Dimnames[1] <- list(spname[matched.idx])

  # compute sum of the stack (get species richness) and keep land cells only
  pred.bird.sr <- colSums(sm.predator)
  pred.bird.ras <- land
  values(pred.bird.ras)[values(land) == 1] <- pred.bird.sr
  values(pred.bird.ras)[values(land) == 0] <- NA
  return(pred.bird.ras)
}
# run function
sr_pred_bird <- get_sr_rast(list_pred_bird)
# save output
writeRaster(sr_pred_bird, file.path(path_out, "SR_predator_bird.tif"))

# -----------------------------------------------------------
# 4. Total predator species richness
# -----------------------------------------------------------
# import previously processed data
carnivora <- rast(file.path(path_out, "SR_carnivora.tif"))
rodentia <- rast(file.path(path_out, "SR_rodentia.tif"))
pred_bird <- rast(file.path(path_out, "SR_predator_bird.tif"))
snake <- rast(file.path(path_out, "SR_snake.tif"))

# sum up species richness
predator.sr <- carnivora + rodentia + pred_bird + snake

# plot output
plot(predator.sr)

# save output
writeRaster(predator.sr, file.path(path_out, "predatorSR.tif"))
