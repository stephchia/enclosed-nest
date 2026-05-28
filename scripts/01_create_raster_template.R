# create raster template

library(terra)
library(raster)

# define extent
my_extent <- c(-180, 180, -90, 90) * 2 * pi * 6371000 / 360 # degree converting to meter (earth radius 6371 km)

# define raster
my_ras <- rast(
  extent = my_extent,
  resolution = 10000,
  crs = "+proj=moll +datum=WGS84" # mollweide projection
)

# convert to object of the raster package for faster reprojection/resampling
my_ras <- raster(my_ras)

# save raster template
saveRDS(my_ras, "data/processed/my_ras.rds")
