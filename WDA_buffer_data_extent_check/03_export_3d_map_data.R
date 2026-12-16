# ==============================================================================
# 03_export_3d_map_data.R  -  writes outputs/3d_map/data.js for the interactive 3D map
# Run after 01 and 02 (needs outputs/tables/APEM_classified_points.rds).
# Positions are converted to longitude / latitude (WGS84) for the web map.
# ==============================================================================
source("00_setup.R")
dir.create(file.path(project_dir, "outputs", "3d_map"), recursive = TRUE, showWarnings = FALSE)

apem <- readRDS(file.path(tab_dir, "APEM_classified_points.rds"))
# --- rebuild the Quaybridge classified tables (same reads as script 02) -------------
qb_dir <- file.path(data_dir, "Quaybridge")
eff_f <- list.files(file.path(qb_dir, "from_client", "Quaybridge_Merged_GPS_Effort"), pattern = "\\.csv$", full.names = TRUE)
qeff  <- classify(rbindlist(lapply(eff_f, function(f) read_xy(f, survey_from_name(f), "Quaybridge", "effort"))))
qobs  <- classify(read_xy(file.path(qb_dir, "Superseded", "observations.csv"), NA_character_, "Quaybridge", "obs"))

grp_map <- function(g) {
  g <- fifelse(is.na(g) | g == "", "Other", g)
  fcase(g == "Auk", "Auk", g == "Gannet", "Gannet", g %in% c("Small Gull", "Large Gull"), "Gull",
        g == "Shearwater", "Shearwater", g == "Fulmar", "Fulmar", g == "Marine Mammal", "Marine mammal",
        default = "Other")
}
groups <- c("Auk", "Gull", "Shearwater", "Gannet", "Fulmar", "Marine mammal", "Other")

ll <- function(E, N) {                      # UTM 29N -> lon/lat
  p <- st_transform(st_as_sf(data.frame(E, N), coords = c("E", "N"), crs = crs_use), 4326)
  round(st_coordinates(p), 5)
}
grid <- function(dt, cell, by_group = FALSE) {
  dt <- dt[dist_beyond_km <= far_km]
  dt[, `:=`(cx = floor(E / cell) * cell + cell / 2, cy = floor(N / cell) * cell + cell / 2)]
  if (by_group) dt[, g := match(grp_map(grouping), groups) - 1L] else dt[, g := 0L]
  a <- dt[, .(n = .N), by = .(cx, cy, inside = as.integer(inside), ecc = as.integer(in_ecc4), g)]
  xy <- ll(a$cx, a$cy)
  # compact rows: lon, lat, count, inside WDA+4km (1/0), group index, inside ECC+4km (1/0)
  unname(split(cbind(xy[, 1], xy[, 2], a$n, a$inside, a$g, a$ecc), seq_len(nrow(a))))
}
rows <- function(l) lapply(l, as.numeric)

ring <- function(g) {                       # polygon -> lon/lat ring
  p <- st_transform(st_sfc(st_geometry(g)[[1]], crs = crs_use), 4326)
  round(st_coordinates(p)[, 1:2], 5)
}
ring_all <- function(g) {                   # polygon (or multipolygon) -> list of lon/lat rings
  p <- st_transform(st_sfc(st_cast(st_geometry(g), "POLYGON"), crs = crs_use), 4326)
  lapply(seq_along(p), function(i) unname(split(round(st_coordinates(p[i])[, 1:2], 5), row(st_coordinates(p[i])[, 1:2]))))
}
bnd <- list(wda = ring(WDA), b2 = ring(WDA_2k), b4 = ring(WDA_4k))
cen <- st_coordinates(st_transform(st_centroid(st_geometry(WDA)), 4326))

stat <- function(dt) list(n = nrow(dt), pct_out = round(100 * mean(!dt$inside), 1),
                          max_south = round(max(dt[dist_beyond_km <= far_km]$km_south_of_buffer), 1),
                          max_beyond = round(max(dt[dist_beyond_km <= far_km]$dist_beyond_km), 1))

out <- list(
  groups   = groups,
  centre   = as.numeric(cen),
  boundary = c(lapply(bnd, function(m) unname(split(m, row(m)))),
                 list(ecc = ring_all(ECC)[[1]], ecc4 = ring_all(ECC_4k)[[1]])),
  ecc_centre = as.numeric(st_coordinates(st_transform(st_centroid(st_geometry(ECC)), 4326))),
  stats    = list(apem_eff = stat(apem$eff), apem_obs = stat(apem$obs),
                  qb_eff = stat(qeff), qb_obs = stat(qobs)),
  apem_obs = rows(grid(apem$obs, 500, TRUE)),
  qb_obs   = rows(grid(qobs, 500, TRUE)),
  apem_eff = rows(grid(apem$eff, 250)),
  qb_eff   = rows(grid(qeff, 250))
)
js <- paste0("window.WDA_DATA = ", jsonlite::toJSON(out, auto_unbox = TRUE, digits = 5), ";\n")
writeLines(js, file.path(project_dir, "outputs", "3d_map", "data.js"))
cat("data.js written:", round(nchar(js) / 1e6, 2), "MB\n")
