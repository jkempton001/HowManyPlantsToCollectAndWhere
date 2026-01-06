#-----------------------------------Packages-----------------------------------#
rm(list=ls())
library(WorldClimData)
library(terra) # load terra package required for stack raster (.tif file) layers
library(virtualspecies) # load virtual species package needed to generate virtual species distributions
library(sf)
library(geodata)   # downloads GADM boundaries (ADM1 etc.) :contentReference[oaicite:1]{index=1}
library(dplyr)

#--------------------------Create mask and bbox for study region------------------------#

# Download ADM1 boundaries for Indonesia + PNG

idn_adm1 <- geodata::gadm(country = "IDN", level = 1, version = "latest", path = tempdir())
png_adm1 <- geodata::gadm(country = "PNG", level = 1, version = "latest", path = tempdir())

# Convert SpatVector objects to sf objects

idn_sf <- st_as_sf(idn_adm1) |> st_make_valid()
png_sf <- st_as_sf(png_adm1) |> st_make_valid()


# Create sf object of Papua + Papua Barat

idn_target_strict <- idn_sf |> filter(NAME_1 %in% c("Papua", "Papua Barat"))

# Create sf object of PNG mainland

# List island provinces
png_islands <- c("Bougainville", "East New Britain", "Manus", "New Ireland", "West New Britain")
# Remove island provinces from png_sf object
png_mainland <- png_sf |> filter(!(NAME_1 %in% png_islands))

# Bind the PNG and IP province geometries into a single geometry to create a mask

mask_sf <- bind_rows(
  idn_target_strict |> mutate(country = "IDN"),
  png_mainland      |> mutate(country = "PNG")
) |> st_union() |> st_as_sf() |> st_make_valid()

# Make a minimal bounding box around the mask
bb <- st_bbox(mask_sf)
bb_expanded <- bb
bb_expanded[c("xmin","ymin")] <- bb[c("xmin","ymin")] - 0.5  # degrees
bb_expanded[c("xmax","ymax")] <- bb[c("xmax","ymax")] + 0.5  # degrees

#-----------------------Download New Guinea elevation data---------------------#

# Download World Clim data

#download_worldclim(period = "current",
#                   variable = "bio",
#                   resolution = 2.5,
#                   folder_path = "./WorldClim_data")

# Specify folder containing WorldClim bioclim .tifs

bio_dir <- file.path(getwd(), "gis_data")

# list the 19 files in order (bio_1 ... bio_19)
bio_files <- list.files(
  bio_dir,
  pattern = "^wc2\\.1_2.5m_bio_[0-9]+\\.tif$",
  full.names = TRUE
)

# optional: make sure they sort numerically (so bio_2 doesn't come after bio_19)
bio_files <- bio_files[order(as.integer(sub(".*bio_([0-9]+)\\.tif$", "\\1", bio_files)))]

bio_files[20] = "D:/AcademicResearch/01BiodiversityOfNewGuinea/01PanExpedition/04sampleSizeAndSDMs/gis_data/wc2.1_2.5m_elev.tif"

# create a single SpatRaster with those files as sources
bio <- rast(bio_files)

# rename climatic variables
names(bio) <- paste0("bio", 1:20) # note bio20 is elevation
bio_ng <- crop(bio, vect(mask_sf))
elev <- bio_ng[["bio20"]]
elev_ng <- mask(elev, mask_sf)


#----------------- Create raster file of New Guinea ecoregions ----------------#

# This is all done in CRS 4326 WGS 84

# 1) Read ecoregions
eco_sf <- st_read("D:/AcademicResearch/01BiodiversityOfNewGuinea/01PanExpedition/04sampleSizeAndSDMs/gis_data/Ecoregions2017.shp", quiet = TRUE) |> st_make_valid()

# bbox crop to New Guinea area
eco_crop <- st_crop(eco_sf, bb_expanded)

# Precise crop to study region (using st_intersection)
eco_clip <- st_intersection(eco_crop, mask_sf)

# Create raster from ecoregions

eco_v <- vect(eco_clip)  # Create template SpatVector

eco_id <- rasterize(
  eco_v, elev_ng,
  field   = "ECO_NAME",
  touches = TRUE
)

writeRaster(eco_id, "NewGuinea_ecoregion_id_2.5m.tif", overwrite = TRUE)

# Create one layer per ecoregion

# Make sure we have a category table
lev <- levels(eco_id)[[1]]

# Find which column contains the names
# (in your case it should be "ECO_NAME" because that's what you rasterized)
stopifnot("ECO_NAME" %in% names(lev))

# The raster values are integer category IDs; this maps those IDs to names
id_col <- names(lev)[1]   # usually "ID" or similar first column
name_col <- "ECO_NAME"

# Create a SpatRaster with 17 layers, one per ecoregion
binary_stack <- rast(lapply(seq_len(nrow(lev)), function(i) {
  this_id   <- lev[[id_col]][i]
  this_name <- lev[[name_col]][i]
  r <- (eco_id == this_id)      # TRUE/FALSE
  r <- as.int(r)                # 1/0, keeps NA as NA
  names(r) <- make.names(this_name)  # safe layer name
  r
}))

binary_stack
nlyr(binary_stack)  # should be 17

# save

outdir <- "NewGuinea_ecoregions_binary"
dir.create(outdir, showWarnings = FALSE)

for (i in 1:nlyr(binary_stack)) {
  writeRaster(binary_stack[[i]],
              file.path(outdir, paste0(names(binary_stack)[i], "_bin.tif")),
              overwrite = TRUE)
}


#------------------------------ Many species ----------------------------#

# Species richness curve

# Richness curve R(z): species richness as a function of elevation z (m)
richness_curve <- function(z, a = 1, b = 3) {
  z <- pmax(pmin(z, 4500), 0)  # clamp to [0, 4500]
  
  R <- numeric(length(z))
  
  # 0..1000: increase 1500 -> 2500
  idx_lo <- z <= 1000
  R[idx_lo] <- 1500 + (2500 - 1500) * (z[idx_lo] / 1000)^a
  
  # 1000..4500: accelerating monotonic decline 2500 -> 0
  idx_hi <- z > 1000
  t <- (z[idx_hi] - 1000) / 3500  # in (0,1]
  R[idx_hi] <- 2500 * (1 - t^b)
  
  pmax(R, 0)
}

# quick sanity check at anchors
richness_curve(c(0, 1000, 4500), a = 0.8, b = 2)

# Convert PDF to sampling distribution

set.seed(123)

# Choose binning for elevation (controls resolution of the "PDF")
bin_width <- 25  # metres
breaks <- seq(0, 4500, by = bin_width)
mids   <- (breaks[-1] + breaks[-length(breaks)]) / 2

# Turn richness curve into sampling probabilities over bins
a <- 0.8        # shape of rise 0..1000 (a=1 linear; a>1 slow-then-fast; a<1 fast-then-slow)
b <- 2      # decline acceleration 1000..4500 (b>1 accelerates; larger = steeper late drop)

w <- richness_curve(mids, a = a, b = b)
p <- w / sum(w)

# Sample species optima (mu_i) from this "PDF"
sample_mu <- function(n) {
  mu <- sample(mids, size = n, replace = TRUE, prob = p)
  # jitter within the bin to avoid spikes at midpoints
  mu + runif(n, -bin_width/2, bin_width/2)
}

n_species <- 200   # if you literally want ~2500 spp at the peak, simulate 2500 species
mu_draws <- sample_mu(n_species)

# Diagnostics: sampled optima should mirror your richness curve
hist(mu_draws, breaks = 80, main = "Sampled elevation optima (mu_i)", xlab = "Elevation (m)")

# Induce sampling bias

# --- read New Guinea polygon ---
ng_path <- file.path(getwd(), "PNGIDP.shp") # make sure this shapefile is actually the polygon you wish to analyse -- i.e., Shawn study region
new_guinea <- vect(ng_path)

# --- make sure geometry is valid (optional but often helpful) ---
new_guinea <- makeValid(new_guinea)

# create sampling bias polygon
png_extent <- ext(141, 180, -20, 20)   # wide latitude range to cover the island
png_poly <- crop(new_guinea, png_extent)

# raster mask: 1 in PNG, 0 elsewhere (NA outside raster)
png_mask <- rasterize(png_poly, elev_ng, field = 1, background = 0) #is elev_ng correct here?
# everything on New Guinea that is not PNG becomes Indonesia
id_mask  <- ifel(is.na(png_mask), NA, 1 - png_mask)


#sampleOccurrences_90_10 <- function(pa_i, n_occ, png_mask, id_mask) {
#pa  <- pa_i$pa.raster
#pres <- (pa == 1)

# count presence cells on each side
#n_png <- as.numeric(global(pres & (png_mask == 1), "sum", na.rm = TRUE))
#n_id  <- as.numeric(global(pres & (id_mask  == 1), "sum", na.rm = TRUE))

# handle edge cases (species has no presences on one side)
#if (is.na(n_png) || n_png == 0) {
#return(sampleOccurrences(pa_i, n = n_occ, type = "presence only"))  # fallback
#}
#if (is.na(n_id) || n_id == 0) {
# all occurrences must come from PNG anyway
#return(sampleOccurrences(pa_i, n = n_occ, type = "presence only"))
#}

# weights that enforce 90/10 in expectation
#w_png <- 0.9 / n_png
#w_id  <- 0.1 / n_id

#weights <- ifel(png_mask == 1, w_png,
#ifel(id_mask == 1, w_id, NA))

#sampleOccurrences(
#pa_i,
#n      = n_occ,
#type   = "presence only",
#bias   = "manual",
#weights = weights,
#plot   = FALSE
#)
#}

sampleOccurrences_90_10 <- function(pa, n_occ, png_mask, id_mask) {
  # pa can be SpatRaster or a list-like object containing pa.raster
  #if (!inherits(pa, "SpatRaster")) {
  #if (!is.null(pa$pa.raster)) pa <- pa$pa.raster
  #pa <- rast(pa)
  #}
  
  #debug(sampleOccurrences_90_10)
  paRast = pa$pa.raster
  pres <- (paRast == 1)
  
  # candidate presence cells in PNG vs Indonesia
  png_cells <- which(values(pres & (png_mask == 1)) == 1)
  id_cells  <- which(values(pres & (id_mask  == 1)) == 1)
  
  # If one side has none, sample from all presence cells
  all_cells <- which(values(pres) == 1)
  if (length(all_cells) == 0) {
    return(list(sample.points = data.frame(x = numeric(0), y = numeric(0))))
  }
  if (length(png_cells) == 0 || length(id_cells) == 0) {
    n_eff <- min(n_occ, length(all_cells))
    samp <- sample(all_cells, n_eff)
    xy <- xyFromCell(paRast, samp)
    return(list(sample.points = as.data.frame(xy)))
  }
  
  # target split 90/10 (rounded but guaranteed to sum to n_occ)
  n_png <- min(length(png_cells), round(0.9 * n_occ))
  n_id  <- min(length(id_cells),  n_occ - n_png)
  
  # if one side can't supply enough, top up from the other side
  if (n_png + n_id < n_occ) {
    remaining <- n_occ - (n_png + n_id)
    if (length(png_cells) - n_png >= remaining) {
      n_png <- n_png + remaining
    } else if (length(id_cells) - n_id >= remaining) {
      n_id <- n_id + remaining
    } else {
      # last fallback: sample from all presence cells
      n_eff <- min(n_occ, length(all_cells))
      samp <- sample(all_cells, n_eff)
      xy <- xyFromCell(paRast, samp)
      return(list(sample.points = as.data.frame(xy)))
    }
  }
  
  samp_png <- sample(png_cells, n_png)
  samp_id  <- sample(id_cells,  n_id)
  
  samp <- c(samp_png, samp_id)
  xy <- xyFromCell(paRast, samp)
  
  list(sample.points = as.data.frame(xy))
}



#------------------------Define ecoregion tolerance combined with elevation----#

# --- Elevation bins (same breaks as your richness_curve sampling) ---
bin_width <- 25
breaks <- seq(0, 4500, by = bin_width)

# classify elevation into bin IDs 1..(length(breaks)-1)
rcl <- cbind(breaks[-length(breaks)], breaks[-1], seq_len(length(breaks)-1))
elev_bin <- classify(elev_ng, rcl = rcl, include.lowest = TRUE)
elev_bin <- as.factor(elev_bin)

# make sure ecoregion raster is categorical
eco_cat <- as.factor(eco_id)

# Give the rasters stable names so crosstab returns stable column names
names(elev_bin) <- "elev_bin"
names(eco_cat)  <- "eco_cat"

avail <- crosstab(c(elev_bin, eco_cat), long = TRUE)

# Inspect what you actually got
names(avail)
head(avail)

# --- Availability table: counts of cells by (elev_bin, ecoregion) ---
# terra::crosstab counts combinations of categories across rasters
avail <- crosstab(c(elev_bin, eco_cat), long = TRUE)

# avail columns typically: elev_bin, eco_cat, count
head(avail)

# helper: list of ecoregion IDs present
eco_lev <- levels(eco_cat)[[1]]
id_col  <- names(eco_lev)[1]     # the integer code column
nm_col  <- "ECO_NAME"            # in your case

# Add a mid-elevation (for matching mu_i to a bin)
bin_mids <- (breaks[-1] + breaks[-length(breaks)]) / 2

sample_ecoregions_given_mu <- function(mu_i, k = 1) {
  bin_id <- which.min(abs(bin_mids - mu_i))
  
  # detect count column name
  count_col <- intersect(c("count", "Freq", "n"), names(avail))[1]
  if (is.na(count_col)) stop("Couldn't find a count column in 'avail'. Names are: ", paste(names(avail), collapse=", "))
  
  sub <- avail[avail$elev_bin == bin_id, , drop = FALSE]
  if (nrow(sub) == 0) sub <- avail
  
  # guard: still empty?
  if (nrow(sub) == 0) stop("Availability table is empty. Check elev_bin/eco_cat masking and categories.")
  
  probs <- sub[[count_col]] / sum(sub[[count_col]])
  
  # guard: all zeros / NA
  if (!is.finite(sum(probs)) || sum(probs) <= 0) {
    # fallback to uniform among available categories in this subset
    probs <- rep(1 / nrow(sub), nrow(sub))
  }
  
  # if k > number available, allow replacement or reduce k
  k_eff <- min(k, nrow(sub))
  sample(sub$eco_cat, size = k_eff, replace = FALSE, prob = probs)
}




#------------------------Create virtual species--------------------------------#

env <- elev_ng

make_one_species <- function(i, env, mu_i, sd_species = 400, n_occ = 5) {
  params_i <- formatFunctions(
    bio20 = c(fun = "dnorm", mean = mu_i, sd = sd_species)
  )
  
  sp_i <- generateSpFromFun(raster.stack = env, parameters = params_i, plot = FALSE)
  pa_i <- convertToPA(sp_i, plot = FALSE)
  pres_i <- sampleOccurrences_90_10(pa_i, n_occ, png_mask, id_mask)
  
  list(
    species_id      = i,
    elevation_mean  = mu_i,
    suitability     = sp_i,
    true_pa         = pa_i,
    presence_points = pres_i
  )
}

#debug(make_one_species)

species_list <- lapply(seq_len(n_species), function(i) {
  make_one_species(i, env = env, mu_i = mu_draws[i], sd_species = 400, n_occ = 5)
})


#make_one_species <- function(i, env_elev, mu_i,
#sd_species = 400,
#n_occ = 5,
#eco_k = 1,
#eco_tol = 0.2) {

#pref_ids <- sample_ecoregions_given_mu(mu_i, k = eco_k)

#eco_w <- ifel(eco_cat %in% pref_ids, 1, eco_tol)

#elev_s <- app(env_elev, fun = function(z) dnorm(z, mean = mu_i, sd = sd_species))
#elev_s <- (elev_s - global(elev_s, "min", na.rm = TRUE)[1,1]) /
#(global(elev_s, "max", na.rm = TRUE)[1,1] - global(elev_s, "min", na.rm = TRUE)[1,1])

#suit <- elev_s * eco_w

# convert to PA (this may return a raster or a list depending on version)
#pa_obj <- convertToPA(suit, plot = FALSE)

# ALWAYS extract a SpatRaster PA layer
#pa_r <- if (inherits(pa_obj, "SpatRaster")) pa_obj else rast(pa_obj$pa.raster)

#pres_i <- sampleOccurrences_90_10(pa_r, n_occ, png_mask, id_mask)

#list(
#species_id      = i,
#elevation_mean  = mu_i,
#pref_ecoregions = pref_ids,
#suitability     = suit,
#true_pa         = pa_r,
#presence_points = pres_i
#)
#}

#env <- elev_ng  # your bio20 layer (masked)

#species_list <- lapply(seq_len(n_species), function(i) {
#make_one_species(i, env_elev = env, mu_i = mu_draws[i],
#sd_species = 400, n_occ = 5,
#eco_k = 1, eco_tol = 0.2)
#})


##-----------------------------Plots sample points of many species-------------#


plot(bio_ng[["bio20"]], main = "Sample occurrence data for 200 virtual species")
lines(new_guinea)

for (i in seq_along(species_list)) {
  sp_df <- species_list[[i]]$presence_points$sample.points
  xy <- sp_df[, 1:2]
  points(xy[, 1], xy[, 2], pch = 16, col = "white", cex = 0.25)
}

#========================== Diversity maps (alpha, beta, WE) ==========================#

# 1) Build a SpatRaster stack of TRUE PA layers (0/1, NA outside mask)
pa_stack <- rast(lapply(species_list, function(s) s$true_pa$pa.raster))

# Give layer names (optional but helpful)
names(pa_stack) <- paste0("sp_", seq_len(nlyr(pa_stack)))

# Ensure PA is 0/1 integer (safety)
pa_stack <- as.int(pa_stack > 0)  # keeps NA as NA

#------------------------------#
# ALPHA diversity (richness)
#------------------------------#
# richness per cell = sum across species layers
alpha <- app(pa_stack, fun = sum, na.rm = TRUE)
names(alpha) <- "alpha_richness"

### Haven't tested beyond this point yet

#------------------------------#
# WEIGHTED ENDEMISM
#------------------------------#
# range size per species = number of occupied cells (global sum of each layer)
# global() returns a data.frame with one row per layer
range_sizes <- global(pa_stack, fun = "sum", na.rm = TRUE)[, 1]
range_sizes[range_sizes == 0] <- NA  # guard (shouldn't happen, but avoids /0)

# per-cell WE = sum_s( I_s / range_size_s )
# terra will recycle the vector across layers (one scalar per layer)
we_stack <- pa_stack / range_sizes
weighted_endemism <- app(we_stack, fun = sum, na.rm = TRUE)
names(weighted_endemism) <- "weighted_endemism"

#------------------------------#
# LOCAL BETA diversity (Whittaker) in a moving window
#------------------------------#
# Choose neighborhood window size (odd numbers: 3,5,7...). 5x5 is a common start.
w <- matrix(1, 5, 5)

# Mean alpha in window (ȧlpha-bar)
alpha_mean <- focal(alpha, w = w, fun = mean, na.rm = TRUE, expand = TRUE)

# Gamma in window: count species present ANYWHERE in the window.
# For each species layer: focal max tells if species occurs in window (0/1), then sum across layers.
gamma_stack <- focal(pa_stack, w = w, fun = max, na.rm = TRUE, expand = TRUE)
gamma <- app(gamma_stack, fun = sum, na.rm = TRUE)
names(gamma) <- "gamma_window"

# Whittaker beta
beta_whittaker <- (gamma / alpha_mean) - 1
names(beta_whittaker) <- "beta_whittaker_5x5"

# Optional: mask outputs to your study region (if needed)
alpha <- mask(alpha, elev_ng)
weighted_endemism <- mask(weighted_endemism, elev_ng)
beta_whittaker <- mask(beta_whittaker, elev_ng)

#------------------------------#
# Plot
#------------------------------#
par(mfrow = c(1, 3))
plot(alpha, main = "Alpha diversity (richness)")
plot(beta_whittaker, main = "Local beta (Whittaker, 5x5)")
plot(weighted_endemism, main = "Weighted endemism")

# Optional: save rasters
# writeRaster(alpha, "alpha_richness.tif", overwrite=TRUE)
# writeRaster(beta_whittaker, "beta_whittaker_5x5.tif", overwrite=TRUE)
# writeRaster(weighted_endemism, "weighted_endemism.tif", overwrite=TRUE)




