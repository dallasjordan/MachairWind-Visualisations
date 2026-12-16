# ==============================================================================
# 01_apem_extent_check.R  -  APEM (project) DAS data vs WDA + 4 km buffer
# Uses every GPS log (effort) and observations csv from surveys S01-S30.
# ==============================================================================
source("00_setup.R")

# ---- find files ------------------------------------------------------------------------
apem_dirs <- c(file.path(data_dir, "Project", "APEM MachairWind DAS data"),
               file.path(data_dir, "Project", "APEM DAS April to Sept 2023 non-rounded"))
files <- unlist(lapply(apem_dirs, list.files, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE))
# ignore the merged / duplicate 24-month folder
files <- files[!grepl("Merged excel file", files)]
files <- files[grepl("S[0-9]{2}", files)]
is_obs <- grepl("Observations", basename(files), ignore.case = TRUE)
is_gps <- grepl("GPS", basename(files), ignore.case = TRUE) & !is_obs
cat("APEM files found: ", sum(is_gps), "GPS logs,", sum(is_obs), "observation files\n")

rd <- function(f, kind) read_xy(f, survey_from_name(f), "APEM", kind)
eff <- rbindlist(lapply(files[is_gps], rd, kind = "effort (GPS log)"))
obs <- rbindlist(lapply(files[is_obs], rd, kind = "observations"))
eff <- classify(eff);  obs <- classify(obs)

# ---- tables ----------------------------------------------------------------------------------
sum_all  <- rbind(cbind(data = "GPS log (effort points)", summarise_extent(eff)),
                  cbind(data = "Observations",            summarise_extent(obs)))
sum_surv <- merge(summarise_extent(eff, "survey"), summarise_extent(obs, "survey"),
                  by = "survey", suffixes = c("_effort", "_obs"), all = TRUE)
sum_band <- rbind(eff[, .(data = "GPS log (effort points)", n = .N), by = band],
                  obs[, .(data = "Observations",            n = .N), by = band])
sum_band[, pct := round(100 * n / sum(n), 2), by = data]
setorder(sum_band, data, band)

grp <- obs[, .(n_inside = sum(inside), n_outside = sum(!inside)), by = grouping]
grp[, pct_of_group_outside := round(100 * n_outside / (n_inside + n_outside), 1)]
setorder(grp, -n_outside)

cells <- cell_area(eff)
area_tab <- data.table(
  measure = c("WDA area (km2)", "WDA + 4 km buffer area (km2)",
              "Effort footprint: 1 km cells with any GPS-log point, inside buffer (km2)",
              "Effort footprint: 1 km cells with any GPS-log point, outside buffer (km2)",
              "Effort footprint: convex hull of all GPS-log points (km2)",
              "Effort footprint: bounding box of all GPS-log points (km2)"),
  value   = round(c(wda_km2, buf4_km2, sum(cells[inside == TRUE, area_km2]),
                    sum(cells[inside == FALSE, area_km2]), hull_km2(eff), bbox_km2(eff)), 1))

fwrite(sum_all,  file.path(tab_dir, "APEM_summary_overall.csv"))
fwrite(sum_surv, file.path(tab_dir, "APEM_summary_by_survey.csv"))
fwrite(sum_band, file.path(tab_dir, "APEM_records_by_distance_band.csv"))
fwrite(grp,      file.path(tab_dir, "APEM_observations_by_group_inside_outside.csv"))
fwrite(area_tab, file.path(tab_dir, "APEM_area_covered.csv"))
fwrite(cells,    file.path(tab_dir, "APEM_effort_1km_cells.csv"))
saveRDS(list(eff = eff, obs = obs), file.path(tab_dir, "APEM_classified_points.rds"))

# ---- figures ---------------------------------------------------------------------------------------
point_map <- function(dt, ttl, sz = 0.15) {
  n_far <- sum(dt$dist_beyond_km > far_km); dt_p <- dt[dist_beyond_km <= far_km]
  ggplot() +
    geom_point(data = dt_p[inside == TRUE],  aes(E, N, colour = "Inside WDA + 4 km"),  size = sz, alpha = 0.5) +
    geom_point(data = dt_p[inside == FALSE], aes(E, N, colour = "Outside WDA + 4 km"), size = sz, alpha = 0.6) +
    boundary_layers() + km_axes() +
    scale_colour_manual(NULL, values = c("Inside WDA + 4 km" = col_in, "Outside WDA + 4 km" = col_out),
                        guide = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = ttl, subtitle = paste0(legend_note, if (n_far > 0) sprintf("\n%d record(s) > %d km beyond the buffer not shown", n_far, far_km) else "")) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
}

p1 <- point_map(eff, sprintf("APEM effort (GPS log points), S01-S30\n%s records, %s%% outside the WDA + 4 km buffer",
                             comma(nrow(eff)), round(100 * mean(!eff$inside), 1)))
ggsave(file.path(fig_dir, "APEM_1_effort_map.png"), p1, width = 9, height = 9, dpi = 200)

p2 <- point_map(obs, sprintf("APEM bird observations, S01-S30\n%s records, %s%% outside the WDA + 4 km buffer",
                             comma(nrow(obs)), round(100 * mean(!obs$inside), 1)), sz = 0.2)
ggsave(file.path(fig_dir, "APEM_2_observations_map.png"), p2, width = 9, height = 9, dpi = 200)

eff_p <- eff[dist_beyond_km <= far_km]
# one panel per survey - shows which surveys went furthest out
p3 <- ggplot() +
  geom_point(data = eff_p[inside == TRUE],  aes(E, N), colour = col_in,  size = 0.05, alpha = 0.4) +
  geom_point(data = eff_p[inside == FALSE], aes(E, N), colour = col_out, size = 0.05, alpha = 0.5) +
  boundary_layers() + facet_wrap(~survey, ncol = 6) +
  scale_x_continuous(labels = label_number(scale = 1e-3), n.breaks = 3) +
  scale_y_continuous(labels = label_number(scale = 1e-3), n.breaks = 4) +
  coord_sf(datum = st_crs(25829)) +
  labs(title = "APEM effort by survey (orange = outside WDA + 4 km)", x = "Easting (km)", y = "Northing (km)") +
  theme_bw(base_size = 8)
ggsave(file.path(fig_dir, "APEM_3_effort_by_survey.png"), p3, width = 14, height = 11, dpi = 170)

# how far beyond the buffer
bd <- rbind(eff[, .(data = "GPS log (effort)", band)], obs[, .(data = "Observations", band)])
bd <- bd[, .N, by = .(data, band)][, pct := 100 * N / sum(N), by = data]
p4 <- ggplot(bd[band != "Inside WDA + 4 km"], aes(band, pct, fill = data)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = comma(N)), position = position_dodge(0.9), vjust = -0.3, size = 3) +
  scale_fill_manual(NULL, values = c("GPS log (effort)" = "#495057", "Observations" = col_out)) +
  labs(title = "APEM records outside the WDA + 4 km buffer,\nby distance beyond the buffer edge",
       subtitle = "Labels = number of records; % is of all records in that dataset",
       x = "Distance beyond the WDA + 4 km buffer", y = "% of all records") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "APEM_4_distance_beyond_buffer.png"), p4, width = 9, height = 5.5, dpi = 200)

# ---- console summary -----------------------------------------------------------------------------------
cat("\n=== APEM: overall ===\n");        print(sum_all)
cat("\n=== APEM: area covered ===\n");   print(area_tab)
cat("\n=== APEM: by distance band ===\n"); print(sum_band)
cat("\n=== APEM: by survey ===\n");      print(sum_surv[, .(survey, n_records_effort, pct_outside_4km_effort,
      max_dist_beyond_km_effort, max_km_south_of_buf_effort, n_records_obs, n_outside_4km_obs)])
cat("\n=== APEM: outside-buffer observations by group (top 10) ===\n"); print(head(grp, 10))
