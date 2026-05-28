# Process distribution data and export breeding range maps for each species
# !Requires additinal preparation of raw data

# -----------
# Data source: Lumbierres et al. 2022 (https://datadryad.org/dataset/doi:10.5061/dryad.02v6wwq48)
# Original data are not included in this code package due to their large file size.
# Preparation: data downloaded and unzipped, migratory and non-migratory files separated into two folders
# -----------

library(raster)
library(parallel) # for multiprocessing (mclapply), only works on Unix OS


# import raster template
my_ras <- readRDS("data/processed/my_ras.rds")

# -------------------------------------------------------
# Migratory species (merge breeding and resident ranges)
# -------------------------------------------------------
merge_resident_breeding_range <- function(sppath) {
  # extract breeding and resident map files
  files <- paste0(path_in, sppath, c("_B.tif", "_R.tif"))

  # reproject them to raster template
  rasters <- lapply(files, function(x) {
    if (file.exists(x)) {
      raster(x) |>
        projectRaster(to = my_ras, method = "ngb")
    }
  })
  # exclude null results in the list
  rasters <- rasters[!sapply(rasters, is.null)]

  # merge maps (if both breeding and resident maps are present, merge; if only one present, use that one)
  if (length(rasters) == 2) {
    range_merge <- do.call("merge", rasters)
  } else if (length(rasters) == 1) {
    range_merge <- rasters[[1]]
  }

  # mark raster cells within the distribution as 1 and others as 0
  values(range_merge)[is.na(values(range_merge))] <- 0

  # save map
  spname <- gsub(".*/", "", sppath)
  writeRaster(
    range_merge,
    paste0(path_out, spname, ".tif")
  )
}

# set paths
path_in <- "data/input/AOH_bird/migratory/"
path_out <- "data/processed/breeding_map/AOH_mig/"

# create directories
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# extract species list
files <- list.files(path = path_in, pattern = "\\.tif$", recursive = TRUE)
sp.paths <- sapply(strsplit(files, "_"), function(x) {
  paste(x[1:4], collapse = "_")
}) |>
  unique

# run and save rasters (~1 hr with 6 cores on a PC)
tic <- proc.time()
mclapply(sp.paths, FUN = merge_resident_breeding_range, mc.cores = 6)
proc.time() - tic

# -------------------------------------------------------
# Non-migratory species
# -------------------------------------------------------
reproject_map <- function(sppath) {
  rs <- raster(paste0(path_in, sppath)) |>
    projectRaster(to = my_ras, method = "ngb")
  values(rs)[is.na(values(rs))] <- 0

  filename <- gsub(".*/", "", sppath)
  writeRaster(rs, paste0(path_out, filename))
}

# set path
path_in <- "data/input/AOH_bird/nonmigratory/"
path_out <- "data/processed/breeding_map/AOH_nonmig/"

# create directories
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# read files
files <- list.files(path = path_in, pattern = "\\.tif$", recursive = TRUE)

# run and save (~2 hr with 6 cores on a PC)
mclapply(files, FUN = reproject_map, mc.cores = 6)
