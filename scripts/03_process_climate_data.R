# Process climatic data and prepare breeding season climate layers
# !Requires additinal preparation of raw data

library(raster)
library(terra)

# import raster template
my_ras <- readRDS("data/processed/my_ras.rds") |> rast()

# breeding months
breed_N <- 3:6
breed_S <- 9:12
breed_T <- 1:12

# ------------------------------------------------------------------
# Compile CHELSA monthly data (1981-2010) into breeding season data
# ------------------------------------------------------------------
# Data source: CHELSA v2.1 monthly data (https://www.chelsa-climate.org/datasets/chelsa_monthly)
# Original data are not included in this code package due to their large file size.
compile_breeding_climate <- function(source_folder, filename) {
  stack_monthly <- c(rast(list.files(
    path = source_folder,
    pattern = ".tif",
    full.names = TRUE
  )))

  # average the relevant monthly rasters for each region
  dt_n <- stack_monthly[[breed_N]] |>
    crop(ext(-180, 180, 23.5, 90)) |>
    mean() # Nothern hemisphere
  dt_s <- stack_monthly[[breed_S]] |>
    crop(ext(-180, 180, -90, -23.5)) |>
    mean() # Southern hemisphere
  dt_t <- stack_monthly[[breed_T]] |>
    crop(ext(-180, 180, -23.5, 23.5)) |>
    mean() # Tropical region

  # merges the regions into one global layer and projects the result to template raster
  dt_breed <- merge(dt_n, dt_s, dt_t) |> project(my_ras, method = "bilinear")

  # save output
  writeRaster(dt_breed, filename, overwrite = T)
}

# saves one breeding season raster per climate variable (~1 hr)
path <- "data/processed/breeding_clim" # output path
dir.create(path, recursive = TRUE, showWarnings = FALSE)

tic <- proc.time()
compile_breeding_climate(
  "data/input/climate/chelsa_hurs",
  file.path(path, "hurs.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_rsds",
  file.path(path, "rsds.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_sfcWind",
  file.path(path, "sfcWind.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_vpd",
  file.path(path, "vpd.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_pr",
  file.path(path, "pr.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_tas",
  file.path(path, "tmean.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_tasmax",
  file.path(path, "tmax.tif")
)
compile_breeding_climate(
  "data/input/climate/chelsa_tasmin",
  file.path(path, "tmin.tif")
)
proc.time() - tic

# compute diurnal temperature range (DTR)
dtr <- rast("data/processed/breeding_clim/tmax.tif") -
  rast("data/processed/breeding_clim/tmin.tif") # tmax - tmin
writeRaster(dtr, "data/processed/breeding_clim/dtr.tif") # save output

# ------------------------------------------------------------------
# Visualization (optoinal. not part of the analysis)
# ------------------------------------------------------------------
library(ggplot2)

path <- "data/processed/breeding_clim"

# store indices of land cells
land <- rast("data/input/land.tif")
idx.land <- which(values(land) == 1)

plot_clim <- function(file, var_name) {
  data <- rast(file)
  values(data)[-idx.land] <- NA # mask out non-land cells
  names(data) <- var_name
  ggplot() +
    geom_raster(
      data = as.data.frame(data, xy = T),
      aes(x = x, y = y, fill = !!sym(var_name))
    ) +
    scale_fill_viridis_c(option = "inferno", name = var_name) +
    coord_fixed() +
    theme_void()
}

# plot each climate variables
plot_clim(file.path(path, "hurs.tif"), "HURS")
plot_clim(file.path(path, "rsds.tif"), "RSDS")
plot_clim(file.path(path, "sfcWind.tif"), "sfcWind")
plot_clim(file.path(path, "vpd.tif"), "VPD")
plot_clim(file.path(path, "pr.tif"), "Precp")
plot_clim(file.path(path, "tmean.tif"), "TMean")
plot_clim(file.path(path, "dtr.tif"), "DTR")
