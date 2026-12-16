# ==============================================================================
# 02_quaybridge_extent_check.R  -  third-party (Quaybridge) data vs WDA + 4 km buffer
#  * effort  : Quaybridge_Merged_GPS_Effort/S01-S16 (current merged GPS effort)
#  * partial : partial_effort_logs/Clachan_Dubh_Effort_SPR/S01-S16 (camera-level effort)
#  * obs     : Superseded/observations.csv  (only observation file supplied as a
#              single csv - it is in the 'Superseded' folder, so treat with care)
# Also overlays APEM effort so the two footprints can be compared.
# ==============================================================================
source("00_setup.R")

qb_dir <- file.path(data_dir, "Quaybridge")
eff_f  <- list.files(file.path(qb_dir, "from_client", "Quaybridge_Merged_GPS_Effort"),
                     pattern = "\\.csv$", full.names = TRUE)
par_f  <- list.files(file.path(qb_dir, "from_client", "partial_effort_logs"),
                     pattern = "Effort\\.csv$", recursive = TRUE, full.names = TRUE)
obs_f  <- file.path(qb_dir, "Superseded", "observations.csv")
cat("Quaybridge files:", length(eff_f), "merged effort,", length(par_f), "partial effort,",
    as.integer(file.exists(obs_f)), "observations\n")

eff <- rbindlist(lapply(eff_f, function(f) read_xy(f, survey_from_name(f), "Quaybridge", "effort (merged GPS)")))
par <- rbindlist(lapply(par_f, function(f) read_xy(f, survey_from_name(f), "Quaybridge", "effort (partial logs)")))
ob  <- read_xy(obs_f, NA_character_, "Quaybridge", "observations (superseded file)")
ob_raw <- fread(obs_f, select = "survey_id"); ob[, survey := sprintf("S%02d", ob_raw$survey_id[seq_len(nrow(ob))])]
# (read_xy drops rows with non-finite coordinates; re-derive survey id safely)
ob_full <- fread(obs_f)
ob_full <- ob_full[is.finite(suppressWarnings(as.numeric(Easting))) & is.finite(suppressWarnings(as.numeric(Northing)))]
ob[, survey := sprintf("S%02d", ob_full$survey_id)]
eff <- classify(eff); par <- classify(par); ob <- classify(ob)

# ---- tables ------------------------------------------------------------------------------
sum_all <- rbind(cbind(data = "Merged GPS effort",          summarise_extent(eff)),
                 cbind(data = "Partial effort logs",        summarise_extent(par)),
                 cbind(data = "Observations (superseded)",  summarise_extent(ob)))
sum_surv <- merge(summarise_extent(eff, "survey"), summarise_extent(ob, "survey"),
                  by = "survey", suffixes = c("_effort", "_obs"), all = TRUE)
sum_band <- rbind(eff[, .(data = "Merged GPS effort", n = .N), by = band],
                  ob [, .(data = "Observations (superseded)", n = .N), by = band])
sum_band[, pct := round(100 * n / sum(n), 2), by = data]
setorder(sum_band, data, band)

grp <- ob[, .(n_inside = sum(inside), n_outside = sum(!inside)), by = grouping]
grp[, pct_of_group_outside := round(100 * n_outside / (n_inside + n_outside), 1)]
setorder(grp, -n_outside)

cells <- cell_area(eff)
area_tab <- data.table(
  measure = c("WDA area (km2)", "WDA + 4 km buffer area (km2)",
              "Effort footprint: 1 km cells with any GPS point, inside buffer (km2)",
              "Effort footprint: 1 km cells with any GPS point, outside buffer (km2)",
              "Effort footprint: convex hull of all GPS points (km2)",
              "Effort footprint: bounding box of all GPS points (km2)"),
  value = round(c(wda_km2, buf4_km2, sum(cells[inside == TRUE, area_km2]),
                  sum(cells[inside == FALSE, area_km2]), hull_km2(eff), bbox_km2(eff)), 1))

fwrite(sum_all,  file.path(tab_dir, "Quaybridge_summary_overall.csv"))
fwrite(sum_surv, file.path(tab_dir, "Quaybridge_summary_by_survey.csv"))
fwrite(sum_band, file.path(tab_dir, "Quaybridge_records_by_distance_band.csv"))
fwrite(grp,      file.path(tab_dir, "Quaybridge_observations_by_group_inside_outside.csv"))
fwrite(area_tab, file.path(tab_dir, "Quaybridge_area_covered.csv"))
fwrite(cells,    file.path(tab_dir, "Quaybridge_effort_1km_cells.csv"))

# ---- figures --------------------------------------------------------------------------------------
point_map <- function(dt, ttl, sz = 0.15) {
  n_far <- sum(dt$dist_beyond_km > far_km); dt_p <- dt[dist_beyond_km <= far_km]
  ggplot() +
    geom_point(data = dt_p[inside == TRUE],  aes(E, N, colour = "Inside WDA + 4 km"),  size = sz, alpha = 0.4) +
    geom_point(data = dt_p[inside == FALSE], aes(E, N, colour = "Outside WDA + 4 km"), size = sz, alpha = 0.5) +
    boundary_layers() + km_axes() +
    scale_colour_manual(NULL, values = c("Inside WDA + 4 km" = col_in, "Outside WDA + 4 km" = col_out),
                        guide = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = ttl, subtitle = paste0(legend_note, if (n_far > 0) sprintf("\n%d record(s) > %d km beyond the buffer not shown", n_far, far_km) else "")) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
}
p1 <- point_map(eff, sprintf("Quaybridge merged GPS effort, S01-S16\n%s records, %s%% outside the WDA + 4 km buffer",
                             comma(nrow(eff)), round(100 * mean(!eff$inside), 1)))
ggsave(file.path(fig_dir, "Quaybridge_1_effort_map.png"), p1, width = 9, height = 9, dpi = 200)

p2 <- point_map(ob, sprintf("Quaybridge observations (superseded file), S01-S16\n%s records, %s%% outside the WDA + 4 km buffer",
                            comma(nrow(ob)), round(100 * mean(!ob$inside), 1)), sz = 0.25)
ggsave(file.path(fig_dir, "Quaybridge_2_observations_map.png"), p2, width = 9, height = 9, dpi = 200)

eff_p <- eff[dist_beyond_km <= far_km]
p3 <- ggplot() +
  geom_point(data = eff_p[inside == TRUE],  aes(E, N), colour = col_in,  size = 0.05, alpha = 0.4) +
  geom_point(data = eff_p[inside == FALSE], aes(E, N), colour = col_out, size = 0.05, alpha = 0.5) +
  boundary_layers() + facet_wrap(~survey, ncol = 4) +
  scale_x_continuous(labels = label_number(scale = 1e-3), n.breaks = 3) +
  scale_y_continuous(labels = label_number(scale = 1e-3), n.breaks = 4) +
  coord_sf(datum = st_crs(25829)) +
  labs(title = "Quaybridge effort by survey (orange = outside WDA + 4 km)", x = "Easting (km)", y = "Northing (km)") +
  theme_bw(base_size = 8)
ggsave(file.path(fig_dir, "Quaybridge_3_effort_by_survey.png"), p3, width = 11, height = 12, dpi = 170)

# ---- APEM vs Quaybridge footprint comparison (1 km cells containing effort) --------------------------
apem <- readRDS(file.path(tab_dir, "APEM_classified_points.rds"))$eff
ca <- cell_area(apem)[, dataset := "APEM"]
cq <- cells[, dataset := "Quaybridge"]
cc <- rbind(ca, cq[, names(ca), with = FALSE])
cmp_map <- function(zoom) {
  g <- ggplot() +
    geom_tile(data = cc, aes(cx, cy, fill = dataset), width = 1000, height = 1000, alpha = 0.5) +
    ecc_layers() + boundary_layers() +
    scale_fill_manual("1 km cells with survey effort", values = c(APEM = "#1c7ed6", Quaybridge = "#f08c00")) +
    labs(title = "Where survey effort was collected: APEM vs Quaybridge",
         subtitle = legend_note) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
  if (zoom) {
    g + km_axes()[-3] + coord_sf(datum = st_crs(25829), xlim = c(617000, 665000), ylim = c(6181000, 6235000), expand = FALSE)
  } else {
    g + km_axes()[-3] + coord_sf(datum = st_crs(25829), expand = TRUE)
  }
}
ggsave(file.path(fig_dir, "Comparison_APEM_vs_Quaybridge_footprint.png"), cmp_map(TRUE),  width = 9, height = 10, dpi = 200)
ggsave(file.path(fig_dir, "Comparison_APEM_vs_Quaybridge_footprint_with_ECC_overview.png"), cmp_map(FALSE), width = 11, height = 8, dpi = 200)

# ---- how much survey data lies inside the ECC and ECC + 4 km -------------------------------------------
ecc_row <- function(name, dt) dt[, .(dataset = name, n_records = .N,
  n_in_ECC = sum(in_ecc), pct_in_ECC = round(100 * mean(in_ecc), 1),
  n_in_ECC_4km = sum(in_ecc4), pct_in_ECC_4km = round(100 * mean(in_ecc4), 1),
  n_in_WDA4km_or_ECC4km = sum(inside | in_ecc4), pct_in_WDA4km_or_ECC4km = round(100 * mean(inside | in_ecc4), 1),
  n_outside_both = sum(!(inside | in_ecc4)))]
ecc_tab <- rbind(ecc_row("APEM effort (GPS log)", apem), ecc_row("APEM observations", readRDS(file.path(tab_dir, "APEM_classified_points.rds"))$obs),
                 ecc_row("Quaybridge effort (merged)", eff), ecc_row("Quaybridge observations (superseded)", ob))
ecc_tab[, `:=`(ECC_area_km2 = round(ecc_km2, 1), ECC_4km_area_km2 = round(ecc4_km2, 1))]
fwrite(ecc_tab, file.path(tab_dir, "Survey_data_inside_ECC.csv"))

# ---- console summary ------------------------------------------------------------------------------------
cat("\n=== Quaybridge: overall ===\n");       print(sum_all)
cat("\n=== Quaybridge: area covered ===\n");  print(area_tab)
cat("\n=== Quaybridge: by distance band ===\n"); print(sum_band)
cat("\n=== Quaybridge: outside-buffer observations by group (top 10) ===\n"); print(head(grp, 10))
cat("\n=== Survey data inside ECC ===\n"); print(ecc_tab)
