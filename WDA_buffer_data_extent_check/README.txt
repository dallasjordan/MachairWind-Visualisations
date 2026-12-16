WDA + 4 km buffer: data extent check (APEM and Quaybridge)

To run: open R, setwd() to this folder, then source("run_all.R")
Needs packages: sf, data.table, ggplot2, scales, jsonlite
Data folder (edit at top of 00_setup.R if moved):
  C:/Users/dallas.jordan/Downloads/Original Apem Data

00_setup.R                 paths, boundaries, helper functions
01_apem_extent_check.R     APEM GPS logs + observations, S01-S30
02_quaybridge_extent_check.R  Quaybridge effort + observations, S01-S16, and APEM comparison
outputs/figures, outputs/tables  results
Records more than 20 km beyond the buffer are counted but left out of extents, areas and maps.
03_export_3d_map_data.R    writes outputs/3d_map/data.js for the interactive map
Interactive 3D map: open outputs/3d_map/WDA_3D_map.html in Chrome or Edge (needs internet for satellite tiles)
