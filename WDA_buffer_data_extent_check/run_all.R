# Run everything: setwd() to this folder first, or open the folder as an RStudio project.
# Needs packages: sf, data.table, ggplot2, scales
source("01_apem_extent_check.R")
source("02_quaybridge_extent_check.R")
source("03_export_3d_map_data.R")   # needs package jsonlite; writes outputs/3d_map/data.js
cat("\nDone. Figures in outputs/figures, tables in outputs/tables\n")
