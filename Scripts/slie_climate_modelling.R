# Coskun Kucukkaragoz
# November 30 2026
# Microclimate modelling for Lindiwe Khoza

# Instructions for most of the data gathering are found here: https://rpubs.com/ilyamaclean/microclimdataguide
# Instructions in the link have required set-up steps that are not covered in this script.
# All steps which DWONLOAD data can be skipped if already downloaded, and you only need to read it from your drive

# set-up -----------------------------------------------------------------------

# packages

{
  library(microclimdata)
  library(rgee)
  library(terra)
  library(httr)
  library(Rcpp)
  library(microclimf)
  # library(micropoint)
  library(mcera5)
  library(dplyr)
  library(ecmwfr)
  library(ncdf4)
  library(curl)
  library(keyring)
  library(abind)
  library(lubridate)
  library(NicheMapR)
}

{
  data(credentials) # Each required website/datasource is listed here. User will need to make their own account for each one individually. My user data has been left anonimised for privacy

  credentials$username <- c(
    "*******",
    "*******",
    "kckcos001@myuct.ac.za",
    "*******"
  )
  credentials$password <- c(
    "*******************",
    "*******************",
    "*******************",
    "*******************"
  )
}
ee_Authenticate() # take not of the Earth Engine project and token for ease of use in future.


# GEOGRAPHICAL DATA ------------------------------------------------------------

#### Getting geographical data ####
# You can skip to the section titled "Fast Set-Up" If you have already run through preparing the geographical data once before

# Create a template raster used to define the area of download

e <- ext(19.41, 19.51, -34.58, -34.51) # coordinates of geographic extent of area. make sure to give room around your most extreme coordinate points sampled.
r <- rast(e)
crs(r) <- "EPSG:4326" # co-ordinate system of the extent
GoogleDrivefolder <- "GEE_Exports" # google drive folder where the files will be downloaded
pathtopython <- "/home/sabrina/.virtualenvs/rgee/bin/" # path to the installation of python on your PC
projectname <- 'cederberg-beetles-kckcos001' # name of your project in Google Earth Engine

# vegetation land cover

lcover_download(
  r,
  type = "ESA",
  year = 2025,
  GoogleDrivefolder,
  pathtopython,
  projectname
) # will download it directly to Google drive

# **** Copy data across to a local drive once complete ***
landcover <- rast("./Data/geographical_data/veg_land_cover.tif") # changed this from default file name for clarity
plot(landcover)

# vegetation Height

vegheight_download(r, GoogleDrivefolder, pathtopython, projectname) # will download it directly to Google drive

vhgt <- rast("./Data/geographical_data/veg_height.tif")
plot(vhgt)


# Leaf Area Index (LAI)

e_lai <- ext(353200, 363900, 6172000, 6180700) # much larger extent in a different coordinate reference system (crs) than the earlier one. This is because the function to refine the LAI mapping does not work for the usual WGS84 crs. The LAI map has some odd tilting near the borders so the extent is made much large than needed, and then the mapping is reprojected and cropped to match the other geographic data

r_lai <- rast(e_lai)
crs(r_lai) <- "EPSG:22234" # crs for western cape

# Need to redownload the previous maps with the crs needed for LAI.
lcover_download(
  r_lai,
  type = "ESA",
  year = 2025,
  GoogleDrivefolder,
  pathtopython,
  projectname
) # will download it directly to Google drive

vegheight_download(r_lai, GoogleDrivefolder, pathtopython, projectname) # will download it directly to Google drive

# **** Copy data across to a local drive once complete ***
lai_mask_cover <- rast("./Data/geographical_data/lai_veg_land_cover.tif") # changed this from default file name for clarity
lai_mask_height <- rast("./Data/geographical_data/lai_veg_height.tif") # changed this from default file name for clarity

pathout_lai <- "./Data/geographical_data/leaf_area_index_raw" # where the raw LAI data will be downloaded
dir.create(pathout_lai) # creates the folder in the previous line if it did not already exist

tme_lai <- as.POSIXlt(c(0:218) * 3600 * 24, origin = "2025-03-27", tz = "UTC") # empty time series for the duration of sampling in project

{
  lai_download(
    r_lai,
    tme_lai,
    reso = 500,
    pathout_lai,
    credentials,
    pathtopython
  )
  beepr::beep(sound = 3) # download can take a while so this function makes a sound when it is done. can be omitted if package is not installed or desired
}

# Create sensible mask
lai_mask_cover_downscale <- lai_mask_cover
lai_mask_cover[lai_mask_cover == 80] <- NA # set permanent water bodies to NA'
lai_mask_cover <- lai_mask_cover * 0
lai_mask_cover <- aggregate(lai_mask_cover, 50, fun = 'mean', na.rm = TRUE)
# Perform mosaic
lai <- lai_mosaic(
  lai_mask_cover,
  "./Data/geographical_data/leaf_area_index_raw/",
  reso = 500,
  msk = TRUE
)
lai <- lai_downscale(
  lai,
  lai_mask_cover_downscale,
  lai_mask_height,
  aszero = 80
)
{
  # crop the raster to the same crs and extent as our other rasters
  lai2 <- project(lai, crs(landcover))
  lai2 <- crop(lai2, ext(landcover))
  lai <- lai2
  lai <- resample(lai, landcover)
  rm(lai2)
}
plot(lai)

writeRaster(lai, "./Data/geographical_data/lai_mask.tif") # save the created raster to your drive so that if this code is run again you can just load the processed file instead of having to redo the processing

lai <- rast("./Data/geographical_data/lai_mask.tif") # load the processed file if previously created
plot(lai)


# Elevation Data

elv_cover <- landcover
elv_cover[elv_cover == 80] <- NA # set permanent water bodies to NA

{
  dtm <- dem_download(elv_cover, msk = TRUE) # download Digital Elevation Map
  beepr::beep(sound = 3) # download can take a while so this function makes a sound when it is done. can be omitted if package is not installed or desired
}
writeRaster(dtm, "./Data/geographical_data/dem.tif") # save the created raster to your drive so that if this code is run again you can just load the processed file instead of having to redo the processing
dtm <- rast("./Data/geographical_data/dem.tif") # load the processed file if previously created

plot(dtm)

# Soil Data
# Can only download soil data if elevation data is downloaded

soildata <- soildata_download(
  dtm,
  pathdir = "./Data/geographical_data/",
  deletefiles = TRUE
)
soildata <- soildata_downscale(soildata, landcover, water = 80)
writeRaster(soildata, "./Data/geographical_data/soil_data.tif") # save the created raster to your drive so that if this code is run again you can just load the processed file instead of having to redo the processing

soildata <- rast("./Data/geographical_data/soil_data.tif") # load the processed file if previously created
plot(soildata)

# Albedo

tme_alb <- as.POSIXlt(
  c(0:5255) * 3600,
  origin = "2025-03-27 00:00",
  tz = "UTC"
)
pathout_alb <- "./Data/geographical_data/albedo_raw/"
dir.create(pathout_alb)
{
  albedo_download(r, tme_alb, pathout_alb, credentials)
  beepr::beep(sound = 3) # download can take a while so this function makes a sound when it is done. can be omitted if package is not installed or desired
}

{
  albmodis <- albedo_process(r, pathout_alb) # we cannot improve the resolution of the albedo map as shown in the documentation, as we do not have aerial photography for our location
  beepr::beep(sound = 3) # download can take a while so this function makes a sound when it is done. can be omitted if package is not installed or desired
}

plot(albmodis, col = gray.colors(255), range = c(0, 1))
albedo <- resample(albmodis, landcover)
writeRaster(albedo, "./Data/geographical_data/albedo.tif") # save the created raster to your drive so that if this code is run again you can just load the processed file instead of having to redo the processing

albedo <- rast("./Data/geographical_data/albedo.tif") # load the processed file if previously created

# Reflection Data

# Derive leaf inclination angle coefficient and tidy it
x <- x_calc(landcover, lctype = "ESA")
x <- mask(x, lai)

# Derive leaf and ground reflectance
refldata <- reflectance_calc(albedo, lai, x, plotprogress = TRUE)
# Plot outputs
par(mfrow = c(1, 2))
plot(refldata$gref, col = gray.colors(255), range = c(0, 1), main = "Ground")
plot(refldata$lref, col = gray.colors(255), range = c(0, 1), main = "Leaf")

# Custom Function
# The create_vegpoint function in the original package has a coding error and does not work so I had to make my own custom version of it. Modelled from the "create_vegpoint" function in the "microclimdata" package.
custom_vegpoint <- function(
  landcover,
  vhgt,
  lai,
  refldata,
  lctype = "ESA",
  lat = NA,
  long = NA
) {
  if (class(lat) == "logical") {
    e <- ext(landcover)
    xy <- data.frame(
      x = (e$xmin + e$xmax) / 2,
      y = (e$ymin +
        e$ymax) /
        2
    )
  } else {
    xy <- data.frame(x = long, y = lat)
    xy <- sf::st_as_sf(xy, coords = c("x", "y"), crs = 4326)
    xy <- sf::st_transform(xy, crs(landcover))
    xy <- data.frame(
      x = sf::st_coordinates(xy)[1],
      y = sf::st_coordinates(xy)[2]
    )
  }
  reso <- res(landcover)[1]
  xmin <- floor((xy$x - reso) / reso) * reso
  xmax <- xmin + 2 * reso
  ymin <- floor((xy$y - reso) / reso) * reso
  ymax <- ymin + 2 * reso
  e <- ext(xmin, xmax, ymin, ymax)
  lcc <- crop(landcover, e)
  vhgtc <- crop(vhgt, e)
  laic <- crop(lai, e)
  refldata$lref <- crop(refldata$lref, e)
  vegp <- create_veggrid(lcc, vhgtc, laic, refldata, lctype)
  x <- rast(vegp$x)
  gsmax <- rast(vegp$gsmax)
  clump <- rast(vegp$clump)
  leafd <- rast(vegp$leafd)
  leaft <- rast(vegp$leaft)
  vegpp <- list(
    h = extract(vhgtc, xy)[, 2],
    pai = extract(laic, xy)[, 2],
    x = extract(x, xy)[, 2],
    clump = extract(clump, xy)[, 2],
    lref = extract(refldata$lref, xy)[, 2],
    ltra = extract(leaft, xy)[, 2],
    leafd = extract(leafd, xy)[, 2],
    gsmax = extract(gsmax, xy)[, 2],
    q50 = 100
  )
  class(vegpp) <- "vegparams"
  return(vegpp)
}

# clean-up
rm(
  albedo,
  credentials,
  albmodis,
  e,
  e_lai,
  elv_cover,
  GoogleDrivefolder,
  lai_mask_cover,
  lai_mask_cover_downscale,
  lai_mask_height,
  pathout_alb,
  pathout,
  pathtopython,
  projectname,
  r,
  r_lai,
  tme_alb,
  tme_lai,
  x
)


#### Fast Set-Up ####
# This will only work if you have run the previous section obtaining the geographic data once and saved the respective files to your computer.

{
  landcover <- rast("./Data/geographical_data/veg_land_cover.tif")
  vhgt <- rast("./Data/geographical_data/veg_height.tif")
  lai <- rast("./Data/geographical_data/lai_mask.tif")
  soildata <- rast("./Data/geographical_data/soil_data.tif")
  dtm <- rast("./Data/geographical_data/dem.tif")
  {
    albedo <- rast("./Data/geographical_data/albedo.tif")
    x <- x_calc(landcover, lctype = "ESA")
    x <- mask(x, lai)
    refldata <- reflectance_calc(albedo, lai, x, plotprogress = FALSE)
    rm(x, albedo)
  }

  custom_vegpoint <- function(
    landcover,
    vhgt,
    lai,
    refldata,
    lctype = "ESA",
    lat = NA,
    long = NA
  ) {
    if (class(lat) == "logical") {
      e <- ext(landcover)
      xy <- data.frame(
        x = (e$xmin + e$xmax) / 2,
        y = (e$ymin +
          e$ymax) /
          2
      )
    } else {
      xy <- data.frame(x = long, y = lat)
      xy <- sf::st_as_sf(xy, coords = c("x", "y"), crs = 4326)
      xy <- sf::st_transform(xy, crs(landcover))
      xy <- data.frame(
        x = sf::st_coordinates(xy)[1],
        y = sf::st_coordinates(xy)[2]
      )
    }
    reso <- res(landcover)[1]
    xmin <- floor((xy$x - reso) / reso) * reso
    xmax <- xmin + 2 * reso
    ymin <- floor((xy$y - reso) / reso) * reso
    ymax <- ymin + 2 * reso
    e <- ext(xmin, xmax, ymin, ymax)
    lcc <- crop(landcover, e)
    vhgtc <- crop(vhgt, e)
    laic <- crop(lai, e)
    refldata$lref <- crop(refldata$lref, e)
    vegp <- create_veggrid(lcc, vhgtc, laic, refldata, lctype)
    x <- rast(vegp$x)
    gsmax <- rast(vegp$gsmax)
    clump <- rast(vegp$clump)
    leafd <- rast(vegp$leafd)
    leaft <- rast(vegp$leaft)
    vegpp <- list(
      h = extract(vhgtc, xy)[, 2],
      pai = extract(laic, xy)[, 2],
      x = extract(x, xy)[, 2],
      clump = extract(clump, xy)[, 2],
      lref = extract(refldata$lref, xy)[, 2],
      ltra = extract(leaft, xy)[, 2],
      leafd = extract(leafd, xy)[, 2],
      gsmax = extract(gsmax, xy)[, 2],
      q50 = 100
    )
    class(vegpp) <- "vegparams"
    return(vegpp)
  }
}


# CLIMATE DATA -----------------------------------------------------------------
##### GETTING METEOROLOGICAL CLIMATE DATA ####
# Assign your credentials from the CDS User ID and Personal Access Token
# I am using my own credentials and will censor them after creating the models
# There are found here: https://cds.climate.copernicus.eu/profile

cds_access_token <- "cb7c4e9e-00c2-4749-9928-2bbc64c3a685"

ecmwfr::wf_set_key(key = cds_access_token)

### prepare ERA climate data ####

## bounding coordinates (in WGS84 / EPSG:4326)
{
  xmn <- 19.41
  xmx <- 19.51
  ymn <- -34.58
  ymx <- -34.51
}

## temporal extent
{
  st_time <- as.POSIXlt("2025-01-01 00:00", tz = "UTC")
  en_time <- as.POSIXlt("2025-12-31 23:00", tz = "UTC")
}

## Set a unique prefix for the filename (here based on spatial coordinates), and the file path for downloaded .nc files
file_prefix <- "era5_temps"
file_path <- paste0("./Data/era5_temps")

## build a request
req <- build_era5_request(
  xmin = xmn,
  xmax = xmx,
  ymin = ymn,
  ymax = ymx,
  start_time = st_time,
  end_time = en_time,
  outfile_name = file_prefix
)

# request data
{
  request_era5(request = req, out_path = file_path, overwrite = TRUE)
  beepr::beep(sound = 3)
} # only need to run this once to download that data


# RUNNING THE MODEL ####

site_data <- data.table::fread("./Data/site_data/slie_coords.csv")

{
  st_time <- as.POSIXlt("2025-01-01 00:00", tz = "UTC")
  en_time <- as.POSIXlt("2025-12-31 23:00", tz = "UTC")
}

vegp <- create_veggrid(landcover, vhgt, lai, refldata, lctype = "ESA")
soilc <- create_soilgrid(soildata, refldata, landcover, water = 80)

for (k in 1:nrow(site_data)) {
  clim_point <- extract_clim(
    nc = "./Data/era5_temps/era5_temps_2025.nc",
    long = site_data$longitude[k],
    lat = site_data$latitude[k],
    start_time = st_time,
    end_time = en_time,
    format = "microclimf"
  )

  mout <- runpointmodel(
    clim_point,
    reqhgt = -0.01,
    dtm,
    vegp,
    soilc,
    lat = site_data$latitude[k],
    long = site_data$longitude[k]
  )

  dat <- mout$dfo %>%
    select(soilm, Tg) %>%
    cbind(mout$Tbz, clim_point$precip, clim_point$obs_time) %>%
    rename(
      "soil_moisture" = "soilm",
      "ground_temp" = "Tg",
      "1cm_below_temp" = "mout$Tbz",
      "precipitation" = "clim_point$precip",
      "obs_time" = "clim_point$obs_time"
    ) %>%
    relocate(obs_time)

  dat$obs_time <- format(dat$obs_time, format = "%Y-%m-%d %H:%M:%S")
  dat <- dat %>% mutate(obs_time = as.character(obs_time))

  data.table::fwrite(
    dat,
    paste0(
      "./Output/raw/",
      site_data$location[k],
      " ",
      site_data$site[k],
      ".csv"
    )
  )
}

# SUMMARY STATISTICS ####

temps_list <- list.files("./Output/raw")

k <- 1

for (k in 1:length(temps_list)) {
  dat <- data.table::fread(paste0("./Output/raw/", temps_list[k])) %>%
    filter(month(obs_time) > 2, month(obs_time) < 11) %>%
    group_by(month(obs_time)) %>%
    summarise(
      "mean_soil_moisture" = mean(soil_moisture),
      "max_soil_moisture" = max(soil_moisture),
      "mean_ground_temp" = mean(ground_temp),
      "max_ground_temp" = max(ground_temp),
      "mean_1cm_below_temp" = mean(`1cm_below_temp`),
      "max_1cm_below_temp" = max(`1cm_below_temp`),
      "mean_precipitation" = mean(precipitation),
      "max_precipitation" = max(precipitation),
    )

  data.table::fwrite(
    dat,
    paste0(
      "./Output/summarised/",
      site_data$location[k],
      " ",
      site_data$site[k],
      " summarised.csv"
    )
  )
}
