# =============================================================
# Plot the FEEMS migration surface in R (ggplot2 + sf)
# Reproduces thraupis_feems_surface.png (feems.viz.Viz output)
# using the files exported by run_feems.py.
#
# Run from this folder (06_FEEMS):
#   setwd("./")
#   source("plot_feems.R")
#
# Inputs (all in run_dir, set below):
#   edge_coords.csv   edges + fitted weights (sp_graph.w)
#   node_coords.csv   grid node positions (lon, lat)
#   thraupis.coords   sample coordinates (lon lat, no header)
#   slurm-feems_thraupis-*.out-*  log, used only to read the CV lambda
# Outputs:
#   feems_plot.png (written to this folder)
#
# Only re-plots existing FEEMS outputs; FEEMS is not re-run.
# =============================================================

# Folder with the FEEMS run outputs (change for other runs)
run_dir <- "feems100_20261130"

# install.packages(c("ggplot2", "sf", "rnaturalearth", "rnaturalearthdata", "patchwork"))
library(ggplot2)
packageVersion("ggplot2") # 4.0.4
library(sf)
packageVersion("sf") # 1.1.3
library(rnaturalearth)
packageVersion("rnaturalearth") # 1.2.0
library(patchwork)
packageVersion("patchwork") # 1.3.2
# install.packages(c("terra", "geodata"))
library(terra)    # elevation raster handling
packageVersion("terra") # 1.9.34
library(geodata)  # downloads WorldClim elevation
packageVersion("geodata")
# -------------------------------------------------------------
# 1. Read FEEMS outputs
# -------------------------------------------------------------
edges   <- read.csv(file.path(run_dir, "edge_coords.csv"))
nodes   <- read.csv(file.path(run_dir, "node_coords.csv"))
samples <- read.table(file.path(run_dir, "thraupis.coords"), col.names = c("lon", "lat"))

# Lambda selected by cross-validation (read from the SLURM log; falls back to NA)
log_file <- list.files(run_dir, pattern = "^slurm-feems.*\\.out", full.names = TRUE)[1]
best_lambda <- NA
if (!is.na(log_file)) {
  hit <- grep("Optimal Lambda", readLines(log_file, warn = FALSE), value = TRUE)
  if (length(hit) > 0) best_lambda <- as.numeric(sub(".*:\\s*", "", hit[1]))
}

# -------------------------------------------------------------
# 2. Edge colour values (same convention as feems Viz)
#    colour = log10(weight), colour scale fixed to [-2, 2]
#    (10^-2 .. 10^2); values outside are squished to the ends.
#    The grey line on the colorbar = mean of log10(weights).
# -------------------------------------------------------------
edges$logw <- log10(edges$weight)
mean_logw  <- mean(edges$logw)

# feems default diverging colormap (orange = low migration, blue = high)
feems_cols <- c("#994000", "#CC5800", "#FF8F33", "#FFAD66", "#FFCA99",
                "#FFE6CC", "#FBFBFB", "#CCFDFF", "#99F8FF", "#66F0FF",
                "#33E4FF", "#00AACC", "#007A99")
cbar_lim <- c(-2, 2)

# Draw the most extreme edges last so they sit on top
edges <- edges[order(abs(edges$logw)), ]

# -------------------------------------------------------------
# 3. Assign samples to their nearest grid node (= observed demes)
#    FEEMS does this internally; here we recompute it for plotting.
# -------------------------------------------------------------
nodes_sf   <- st_as_sf(nodes,   coords = c("x", "y"),     crs = 4326)
samples_sf <- st_as_sf(samples, coords = c("lon", "lat"), crs = 4326)

samples$node <- nodes$node_id[st_nearest_feature(samples_sf, nodes_sf)]
obs <- as.data.frame(table(node_id = samples$node), stringsAsFactors = FALSE)
obs$node_id <- as.integer(obs$node_id)
obs <- merge(obs, nodes, by = "node_id")
obs_sf <- st_as_sf(obs, coords = c("x", "y"), crs = 4326)

# -------------------------------------------------------------
# 4. Projection: plain longitude/latitude (WGS84, EPSG:4326),
#    i.e. unprojected "flat" map, as in the reference map.
#    (The FEEMS Python figure used an equidistant conic projection:
#     "+proj=eqdc +lon_0=<mean lon> +lat_0=<mean lat> +lat_1=20 +lat_2=50")
# -------------------------------------------------------------
proj <- "EPSG:4326"

# Edges as projected line segments
edge_geom <- st_sfc(lapply(seq_len(nrow(edges)), function(i) {
  st_linestring(matrix(c(edges$x1[i], edges$x2[i], edges$y1[i], edges$y2[i]), ncol = 2))
}), crs = 4326)
edges_sf <- st_sf(logw = edges$logw, geometry = edge_geom)

# Basemap
# Crop countries to the study region BEFORE merging them. Merging the whole
# world creates a polygon around Fiji (crosses the 180° meridian) that is
# drawn as two horizontal lines across a flat lon/lat map.
nb   <- st_bbox(nodes_sf)
crop_box <- c(xmin = nb[["xmin"]] - 15, ymin = nb[["ymin"]] - 15,
              xmax = nb[["xmax"]] + 15, ymax = nb[["ymax"]] + 15)
land <- ne_countries(scale = "medium", returnclass = "sf")
sf_use_s2(FALSE)   # planar geometry for crop/union on a flat lon/lat map
land <- st_union(st_crop(st_make_valid(land), crop_box))
sf_use_s2(TRUE)

# Mountains > 1500 m (WorldClim 2.1 elevation, 5 arc-min ~ 9 km).
# Downloaded once to elevation_data/ and reused afterwards.
mtn_min_elev <- 1500
elev <- geodata::elevation_global(res = 5, path = "elevation_data")
elev <- crop(elev, ext(nb["xmin"] - 15, nb["xmax"] + 15, nb["ymin"] - 15, nb["ymax"] + 15))
mtn  <- classify(elev, rcl = matrix(c(-Inf, mtn_min_elev, NA,
                                      mtn_min_elev, Inf, 1), ncol = 3, byrow = TRUE))
mtn_sf <- st_as_sf(as.polygons(mtn, dissolve = TRUE))

# Plot extent: grid bounding box (projected) + padding
bb  <- st_bbox(st_transform(nodes_sf, proj))
pad <- 0.08   # fraction of range added on each side; increase to show more map
dx  <- (bb["xmax"] - bb["xmin"]) * pad
dy  <- (bb["ymax"] - bb["ymin"]) * pad
xlim <- c(bb["xmin"] - dx, bb["xmax"] + dx)
ylim <- c(bb["ymin"] - dy, bb["ymax"] + dy)

# -------------------------------------------------------------
# 5. Main map
# -------------------------------------------------------------
p_map <- ggplot() +
  geom_sf(data = land, fill = "#f7f7f7", colour = "#636363", linewidth = 0.25) +
  geom_sf(data = mtn_sf, fill = "gray85", colour = NA) +   # mountains > 1500 m
  geom_sf(data = edges_sf, aes(colour = logw), linewidth = 0.25) +
  scale_colour_gradientn(colours = feems_cols, limits = cbar_lim,
                         oob = scales::squish, guide = "none") +
  # sample points (black)
  geom_sf(data = samples_sf, colour = "black", size = 0.9) +
  # observed demes (grey, black outline; size ~ number of samples)
  geom_sf(data = obs_sf, aes(size = Freq), shape = 21,
          fill = "#d9d9d9", colour = "black", stroke = 0.3) +
  scale_size_area(max_size = 2.2, guide = "none") +
  coord_sf(crs = proj, xlim = xlim, ylim = ylim, expand = FALSE, datum = NA) +
  theme_void() +
  theme(panel.background = element_rect(fill = "white", colour = NA))

# -------------------------------------------------------------
# 6. Colorbar (built separately so we can add the grey mean line)
# -------------------------------------------------------------
cbar_df <- data.frame(x = seq(cbar_lim[1], cbar_lim[2], length.out = 300))
cbar_title <- if (is.na(best_lambda)) "Thraupis Migration Surface" else
  sprintf("Thraupis Migration Surface\n(λ = %.4f)", best_lambda)   # λ = Greek lambda

p_cbar <- ggplot(cbar_df) +
  geom_raster(aes(x = x, y = 0, fill = x)) +
  scale_fill_gradientn(colours = feems_cols, limits = cbar_lim, guide = "none") +
  geom_vline(xintercept = mean_logw, colour = "grey45", linewidth = 0.9) +
  scale_x_continuous(breaks = c(-2, 0, 2),
                     labels = c(expression(10^-2), expression(10^0), expression(10^2)),
                     expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = cbar_title) +
  theme_void() +
  theme(axis.text.x  = element_text(size = 11, margin = margin(t = 3)),
        axis.ticks.x = element_line(colour = "black", linewidth = 0.3),
        axis.ticks.length.x = unit(2, "pt"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        plot.title   = element_text(size = 10, hjust = 0, margin = margin(b = 4)))

# Place the colorbar in the empty Pacific area, lower-left corner
# (left, bottom, right, top as fractions of the map panel; adjust if needed)
p_final <- p_map +
  inset_element(p_cbar, left = 0.03, bottom = 0.05, right = 0.20, top = 0.14,   # taller for 2-line title
                align_to = "panel")

# -------------------------------------------------------------
# 7. Save
# -------------------------------------------------------------
ggsave("feems_plot.png", p_final, width = 10, height = 8, dpi = 300)

cat("Mean log10(weight):", round(mean_logw, 3), "\n")
cat("Observed demes:", nrow(obs), " | samples:", nrow(samples), "\n")
