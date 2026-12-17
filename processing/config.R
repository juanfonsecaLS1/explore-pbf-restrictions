# Shared settings for the processing and checks scripts. Run every script from
# the repository root (the folder with explore-pbf-restrictions.Rproj), e.g.
#   Rscript processing/01_build_network.R
#
# processing/  builds the data
#   restriction_members.R   turn-restriction relations from a .pbf (functions)
#   osm_network.R           directed driving network from a .pbf (functions)
#   line_graph.R            line graph, restrictions, U-turns, turn penalties
#                           (functions)
#   route_counts.R          routes entering each road edge for O-D pairs
#                           (functions, cppRouting)
#   od_cells.R              O-D pairs around cells of major roads (functions)
#   config.R                this file: shared settings; loads areas/<STUDY>.R
#   01_build_network.R      network + line graph for the study polygon
#   02_route_counts.R       route counts for major-road O-D pairs, per
#                           edge and per link (both directions summed)
# checks/      checks the data and produces results
#   01_routability_checks.R restriction, O-D and connectivity checks
#   02_buffer_check.R       edges still cut off when built with a buffer
#   03_plot_routes.R        static maps of the example routes
#   04_network_size.R       primal vs line graph size
#   turn_restriction_schematics.qmd  toy-network schematics (Quarto page;
#                           schematic_helpers.R has its plotting functions)

suppressMessages({
  library(sf)
  library(data.table)
  library(igraph)
})
# also sources osm_network.R and restriction_members.R
source("processing/line_graph.R")
source("processing/route_counts.R")
source("processing/od_cells.R")

# osmium-tool command. Through pixi it needs no installation:
#   pixi exec -s osmium-tool osmium ...
# If osmium is on the PATH, use OSMIUM <- "osmium"
OSMIUM <- c("pixi", "exec", "-s", "osmium-tool", "osmium")

# ---- Defaults ----------------------------------------------------------------
# Each study area has its own file in areas/ that sets at least AREA_NAME and
# POLYGON, and overrides any of these defaults.
NETWORK_BUFFER_M <- 0   # network built for the polygon plus this buffer (m)
# OSM extract containing the polygon: a local .pbf file, or else a region
# that osmextract can match and download (once) from PBF_PROVIDER
PBF_FILE <- NULL
PBF_REGION <- NULL
PBF_PROVIDER <- "geofabrik"
CRS_M <- NULL           # projected CRS in metres; NULL = UTM zone of polygon
SPEEDS <- default_speeds  # km/h by highway class where maxspeed is missing
# Per-edge speeds from another dataset (e.g. observed averages): NULL, a CSV
# path or a data.frame with speed_kmh and key columns way_id + from + to,
# edge_id or way_id (see add_edge_speeds()). They take precedence over
# maxspeed and SPEEDS; edges without one fall back to those.
EDGE_SPEEDS <- NULL
TURN_PARAMS <- osrm_turn_params(left_hand = FALSE)  # left_hand = TRUE: UK etc.

# ---- Analysis ----------------------------------------------------------------
# Major roads: OSM highway classes whose directed edges are the origins and
# destinations of the O-D routability checks. Add e.g. "primary_link" to
# include slip roads.
MAJOR_ROADS <- c("motorway", "trunk", "primary", "secondary")
# Number of random O-D pairs drawn (pairs with o == d are then dropped)
OD_PAIRS <- 1000
# Route counts (02_route_counts.R): origins per block in OD_MODE "all" (each
# block routes to every major-road destination; "cells" routes all pairs in
# one block) and threads for cppRouting (NULL = all cores)
ROUTE_BLOCK_ORIGINS <- 250
# Which O-D pairs the route counts use:
#   "all"   every ordered pair of O-D edges (od_edges())
#   "cells" cells are groups of minor roads connected without a major road
#           (network topology, so bridges and underpasses are handled); only
#           pairs of O-D edges at different major-road nodes of the same
#           cell, to find through routes across the cells
#           (processing/od_cells.R)
OD_MODE <- "cells"
THREADS <- NULL

# ---- Study area --------------------------------------------------------------
# Pick the study area with the STUDY environment variable (default
# "bogota_test"): areas/<STUDY>.R is loaded here, after the defaults above,
# e.g. in PowerShell  $env:STUDY = "bogota_city"; Rscript processing/01_build_network.R
STUDY <- Sys.getenv("STUDY", "bogota_test")
AREA_FILE <- file.path("areas", paste0(STUDY, ".R"))
if (!file.exists(AREA_FILE)) {
  stop("no study area file ", AREA_FILE, "; available: ",
       paste(sub("\\.R$", "", list.files("areas", "\\.R$")), collapse = ", "))
}
source(AREA_FILE, local = TRUE)
for (v in c("AREA_NAME", "POLYGON")) {
  if (!exists(v, inherits = FALSE)) stop(AREA_FILE, " must set ", v)
}
if (is.null(PBF_FILE) && is.null(PBF_REGION)) {
  stop(AREA_FILE, " must set PBF_FILE or PBF_REGION")
}

# ---- Outputs -----------------------------------------------------------------
OUT_DIR <- "outputs"
NETWORK_RDS <- file.path(OUT_DIR, paste0(AREA_NAME, "_network.rds"))
# route counts: <AREA_NAME>_route_counts[_<OD_MODE> unless "all"].*
RC_NAME <- paste0(AREA_NAME, "_route_counts",
                  if (OD_MODE != "all") paste0("_", OD_MODE))
ROUTE_COUNTS_CSV <- file.path(OUT_DIR, paste0(RC_NAME, ".csv"))
ROUTE_COUNTS_GPKG <- file.path(OUT_DIR, paste0(RC_NAME, ".gpkg"))
ROUTE_COUNTS_LINKS_CSV <- file.path(OUT_DIR, paste0(RC_NAME, "_links.csv"))
EXAMPLES_GPKG <- file.path(OUT_DIR, paste0(AREA_NAME, "_routability_examples.gpkg"))
OD_CSV <- file.path(OUT_DIR, paste0(AREA_NAME, "_od_major_roads.csv"))
PLOT_DIR <- file.path(OUT_DIR, paste0(AREA_NAME, "_route_plots"))
NETWORK_SIZE_CSV <- file.path(OUT_DIR, paste0(AREA_NAME, "_network_size.csv"))
NETWORK_SIZE_PNG <- file.path(OUT_DIR, paste0(AREA_NAME, "_network_size.png"))
dir.create(OUT_DIR, showWarnings = FALSE)

# Path to the OSM extract (downloaded once into osmextract's folder)
source_pbf <- function() {
  if (!is.null(PBF_FILE)) return(PBF_FILE)
  osmextract::oe_get(PBF_REGION, provider = PBF_PROVIDER, download_only = TRUE,
                     skip_vectortranslate = TRUE, quiet = TRUE)
}

study_polygon <- function() st_read(POLYGON, quiet = TRUE)

# EPSG code of the UTM zone at the centre of an sf/sfc object
utm_crs <- function(x) {
  xy <- st_coordinates(st_centroid(st_union(st_transform(st_geometry(x), 4326))))
  (if (xy[2] >= 0) 32600 else 32700) + floor((xy[1] + 180) / 6) + 1
}

# Projected CRS in metres for the study area
metric_crs <- function() if (is.null(CRS_M)) utm_crs(study_polygon()) else CRS_M

# Area the network is built for: the study polygon plus NETWORK_BUFFER_M
network_area <- function() {
  poly <- study_polygon()
  if (NETWORK_BUFFER_M <= 0) return(poly)
  st_buffer(st_transform(poly, metric_crs()), NETWORK_BUFFER_M) |>
    st_transform(4326)
}

# Driving network for an area (default: the study polygon), with EDGE_SPEEDS
# attached when set
study_network <- function(area = study_polygon()) {
  net <- osm_driving_network(source_pbf(), area, osmium = OSMIUM)
  if (!is.null(EDGE_SPEEDS)) {
    sp <- if (is.character(EDGE_SPEEDS)) {
      fread(EDGE_SPEEDS, integer64 = "double")
    } else EDGE_SPEEDS
    net$edges <- add_edge_speeds(net$edges, sp)
  }
  net
}

# edge_id of the directed edges on major roads (MAJOR_ROADS)
major_edges <- function(edges) edges$edge_id[edges$highway %in% MAJOR_ROADS]

# Origins and destinations of the O-D analyses: major-road edges fully inside
# the study polygon (edges in the network buffer carry routes but do not start
# or end them). Uses the `inside` column from 01_build_network.R if present.
od_edges <- function(edges) {
  inside <- if ("inside" %in% names(edges)) edges$inside else
    lengths(st_within(edges, st_union(st_geometry(study_polygon())))) > 0
  edges$edge_id[edges$highway %in% MAJOR_ROADS & inside]
}

# Line graph with the study-area settings (speeds, turn penalties)
study_line_graph <- function(net) {
  build_line_graph(net$edges, net$restrictions, nodes = net$nodes,
                   speeds = SPEEDS, turn_penalty = TURN_PARAMS)
}

# O-D pairs for the route counts (OD_MODE). For "all" returns NULL: the
# pairs are every combination of od_edges() and are made block by block.
# For "cells" returns list(pairs = data.table(o, d), cells = sf of the cells'
# minor links with their counts, boundary = data.table(cell, edge_id, node)).
study_od_pairs <- function(edges) {
  if (OD_MODE == "all") return(NULL)
  if (OD_MODE != "cells") stop("OD_MODE must be \"all\" or \"cells\"")
  mc <- major_road_cells(edges, MAJOR_ROADS)
  be <- cell_boundary_edges(mc, edges, od_edges(edges))
  list(pairs = cell_od_pairs(be), cells = cells_sf(mc, be, edges),
       boundary = be)
}
