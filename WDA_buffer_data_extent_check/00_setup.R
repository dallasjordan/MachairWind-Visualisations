# ==============================================================================
# 00_setup.R  -  shared settings and helper functions
# Checks what APEM / Quaybridge survey data lies OUTSIDE the WDA + 4 km buffer.
# Edit the two paths below if your folders are somewhere else.
# ==============================================================================
suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ---- paths -------------------------------------------------------------------
project_dir <- Sys.getenv("PROJECT_DIR", "C:/Users/dallas.jordan/OneDrive - SLR Consulting/Projects/GitHubPages/MachairWind Visualisations/WDA_buffer_data_extent_check")
data_dir    <- Sys.getenv("DATA_DIR",    "C:/Users/dallas.jordan/Downloads/Original Apem Data")

fig_dir <- file.path(project_dir, "outputs", "figures")
tab_dir <- file.path(project_dir, "outputs", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- boundaries (supplied .Rdata files) ----------------------------------------
load_boundary <- function(file, obj) {
  e <- new.env()
  load(file.path(project_dir, "boundaries", file), envir = e)
  g <- get(obj, envir = e)
  st_geometry(g) <- "geometry"
  st_sf(geometry = st_geometry(g))
}
WDA    <- load_boundary("WDA_boundary.Rdata",    "WDA_boundary")
WDA_2k <- load_boundary("WDA_2k_boundary.Rdata", "WDA_2k_boundary")
WDA_4k <- load_boundary("WDA_4k_boundary.Rdata", "WDA_4k_boundary")

# ---- ECC (export cable corridor) scoping boundary and its 4 km buffer ---------------
ecc_dir <- file.path(project_dir, "boundaries", "261216 to DJ_SLR - EEC")
read_poly <- function(f) {
  g <- st_read(file.path(ecc_dir, f), quiet = TRUE)
  st_sf(geometry = st_make_valid(st_union(st_geometry(st_transform(g, 25829)))))
}
ECC    <- read_poly("MCW_HUM_BOU_IBR_EECScopingBoundaryRev2_ply.shp")
ECC_4k <- read_poly("MCW_HUM_BOU_IBR_EECScopingBoundaryRev2_ply_4kmBuf.shp")
ecc_km2  <- as.numeric(st_area(ECC)) / 1e6
ecc4_km2 <- as.numeric(st_area(ECC_4k)) / 1e6

crs_use <- st_crs(WDA)               # ETRS89 / UTM zone 29N (EPSG:25829)
stopifnot(crs_use$epsg == 25829)
buf4     <- st_geometry(WDA_4k)
buf4_bb  <- st_bbox(WDA_4k)          # bounding box of the WDA + 4 km buffer
buf4_km2 <- as.numeric(st_area(WDA_4k)) / 1e6
wda_km2  <- as.numeric(st_area(WDA)) / 1e6

# ---- reading survey csv files ----------------------------------------------------
# Finds the Easting / Northing columns whatever they are called. One APEM file
# (S01 GPS log) has the Northing column mis-spelt as "Nothing".
pick_col <- function(nms, pattern) {
  hit <- grep(pattern, nms, ignore.case = TRUE, value = TRUE)
  if (length(hit)) hit[1] else NA_character_
}

read_xy <- function(file, survey_id, dataset, kind, group_col = NA) {
  d  <- fread(file, showProgress = FALSE)
  ec <- pick_col(names(d), "^easting$")
  nc <- pick_col(names(d), "^(northing|nothing)$")
  if (is.na(ec) || is.na(nc)) stop("No Easting/Northing columns in ", file)
  out <- data.table(
    dataset   = dataset, kind = kind, survey = survey_id,
    file      = basename(file),
    E         = suppressWarnings(as.numeric(d[[ec]])),
    N         = suppressWarnings(as.numeric(d[[nc]]))
  )
  # optional species columns (observations only)
  sp <- pick_col(names(d), "^(common[ _.]?name|species)$")
  gp <- pick_col(names(d), "^grouping$")
  out[, species  := if (!is.na(sp)) as.character(d[[sp]]) else NA_character_]
  out[, grouping := if (!is.na(gp)) as.character(d[[gp]]) else NA_character_]
  out[is.finite(E) & is.finite(N)]
}

survey_from_name <- function(path) {
  m <- regmatches(path, regexpr("(^|[/\\\\_])S[0-9]{2}(?=[_/\\\\.])", path, perl = TRUE))
  toupper(gsub("[^S0-9]", "", m))
}

# ---- classify points against the WDA + 4 km buffer --------------------------------
band_levels <- c("Inside WDA + 4 km", "0-2 km beyond", "2-5 km beyond",
                 "5-10 km beyond", "10-20 km beyond", ">20 km beyond")

classify <- function(dt) {
  pts <- st_as_sf(dt, coords = c("E", "N"), crs = crs_use, remove = FALSE)
  d_m <- as.numeric(st_distance(pts, buf4))        # 0 if inside
  dt[, dist_beyond_km := d_m / 1000]
  dt[, inside := dist_beyond_km == 0]
  dt[, in_ecc  := lengths(st_intersects(pts, st_geometry(ECC)))    > 0]
  dt[, in_ecc4 := lengths(st_intersects(pts, st_geometry(ECC_4k))) > 0]
  dt[, band := cut(dist_beyond_km, c(-Inf, 0, 2, 5, 10, 20, Inf),
                   labels = band_levels, right = TRUE)]
  # km south of the southern edge of the buffer's bounding box (0 if not south)
  dt[, km_south_of_buffer := pmax(0, (buf4_bb["ymin"] - N) / 1000)]
  dt
}

# Records more than `far_km` beyond the buffer are counted separately and left out of
# the extent / area / map figures: they are isolated points far from the survey
# area (e.g. transit legs or bad GPS fixes) and would stretch every axis.
far_km <- 20

# ---- summaries ----------------------------------------------------------------------
summarise_extent <- function(dt, by = character()) {
  dt[, .(
    n_records            = .N,
    n_outside_4km        = sum(!inside),
    pct_outside_4km      = round(100 * mean(!inside), 1),
    n_over_20km_beyond   = sum(dist_beyond_km > far_km),
    max_dist_beyond_km   = round(max(dist_beyond_km[dist_beyond_km <= far_km]), 1),
    max_km_south_of_buf  = round(max(km_south_of_buffer[dist_beyond_km <= far_km]), 1),
    min_northing         = round(min(N[dist_beyond_km <= far_km])),
    max_northing         = round(max(N[dist_beyond_km <= far_km])),
    min_easting          = round(min(E[dist_beyond_km <= far_km])),
    max_easting          = round(max(E[dist_beyond_km <= far_km]))
  ), by = by]
}

# area of 1 km grid cells that contain at least one point, split by whether the
# cell centre is inside the WDA + 4 km buffer
cell_area <- function(dt, cell_m = 1000) {
  dt <- dt[dist_beyond_km <= far_km]
  cells <- unique(dt[, .(cx = floor(E / cell_m) * cell_m + cell_m / 2,
                         cy = floor(N / cell_m) * cell_m + cell_m / 2)])
  ctr <- st_as_sf(cells, coords = c("cx", "cy"), crs = crs_use, remove = FALSE)
  cells[, inside := lengths(st_intersects(ctr, buf4)) > 0]
  cells[, area_km2 := (cell_m / 1000)^2]
  cells
}

hull_km2 <- function(dt) {
  dt <- dt[dist_beyond_km <= far_km]
  pts <- st_as_sf(dt, coords = c("E", "N"), crs = crs_use)
  as.numeric(st_area(st_convex_hull(st_union(pts)))) / 1e6
}

bbox_km2 <- function(dt) { dt <- dt[dist_beyond_km <= far_km]; (diff(range(dt$E)) / 1000) * (diff(range(dt$N)) / 1000) }

# ---- plotting -------------------------------------------------------------------------
col_in  <- "#2b6cb0"   # inside buffer
col_out <- "#e8590c"   # outside buffer

boundary_layers <- function() {
  list(
    geom_sf(data = WDA_4k, fill = NA, colour = "#c92a2a", linewidth = 0.6, inherit.aes = FALSE),
    geom_sf(data = WDA_2k, fill = NA, colour = "#e67700", linewidth = 0.4, linetype = "22", inherit.aes = FALSE),
    geom_sf(data = WDA,    fill = NA, colour = "black",   linewidth = 0.6, inherit.aes = FALSE)
  )
}

ecc_layers <- function() {
  list(
    geom_sf(data = ECC_4k, fill = NA, colour = "#7048e8", linewidth = 0.5, linetype = "22", inherit.aes = FALSE),
    geom_sf(data = ECC,    fill = NA, colour = "#7048e8", linewidth = 0.7, inherit.aes = FALSE)
  )
}

km_axes <- function() {
  list(
    scale_x_continuous(labels = label_number(scale = 1e-3, accuracy = 1)),
    scale_y_continuous(labels = label_number(scale = 1e-3, accuracy = 1)),
    coord_sf(datum = st_crs(25829), expand = TRUE),
    labs(x = "Easting (km, ETRS89 / UTM 29N)", y = "Northing (km)")
  )
}

legend_note <- "Black = WDA; orange dashed = WDA + 2 km; red = WDA + 4 km (analysed area)\nPurple = ECC scoping boundary (dashed = ECC + 4 km)"
