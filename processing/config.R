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
#   config.R                this file
#   01_build_network.R      network + line graph for the study polygon
#   02_route_counts.R       route counts for all major-road O-D pairs
#   03_route_counts_links.R the same per link, both directions summed (maps)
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

# osmium-tool command. Through pixi it needs no installation:
#   pixi exec -s osmium-tool osmium ...
# If osmium is on the PATH, use OSMIUM <- "osmium"
OSMIUM <- c("pixi", "exec", "-s", "osmium-tool", "osmium")

# ---- Study area: the only place-specific settings ----------------------------
# Change these to run the pipeline somewhere else. Current values: Bogotá,
# cut from the Geofabrik extract for Colombia.
# Study areas: pick one with the STUDY environment variable (default "test"),
# e.g. in PowerShell  $env:STUDY = "city"; Rscript processing/01_build_network.R
#   name      used in output file names
#   polygon   study polygon, any CRS
#   buffer_m  the network is built for the polygon plus this buffer (metres),
#             so roads near its edge keep their connections outside it
STUDY_AREAS <- list(
  test = list(name = "bogota", polygon = "data/bogota_poly.geojson",
              buffer_m = 0),
  # urban Bogotá: OSM relation 7426387 "Bogotá ciudad" (no rural south)
  city = list(name = "bogota_city", polygon = "data/bogota_urban.geojson",
              buffer_m = 2000)
)
STUDY <- Sys.getenv("STUDY", "test")
if (!STUDY %in% names(STUDY_AREAS)) {
  stop("STUDY must be one of: ", paste(names(STUDY_AREAS), collapse = ", "))
}
AREA_NAME <- STUDY_AREAS[[STUDY]]$name
POLYGON <- STUDY_AREAS[[STUDY]]$polygon
NETWORK_BUFFER_M <- STUDY_AREAS[[STUDY]]$buffer_m
# OSM extract containing the polygon: a local .pbf file, or else a region
# that osmextract can match and download (once) from PBF_PROVIDER
PBF_FILE <- NULL
PBF_REGION <- "Colombia"
PBF_PROVIDER <- "geofabrik"
# Projected CRS in metres for buffers and maps (3116 = MAGNA-SIRGAS / Colombia
# Bogotá zone). NULL = the UTM zone of the study polygon.
CRS_M <- 3116
# km/h where maxspeed is missing (Colombia: 50 km/h general urban limit, the
# default table fits it). Pass your own named vector to change it.
SPEEDS <- default_speeds
# Per-edge speeds from another dataset (e.g. observed averages): NULL, a CSV
# path or a data.frame with speed_kmh and key columns way_id + from + to,
# edge_id or way_id (see add_edge_speeds()). They take precedence over
# maxspeed and SPEEDS; edges without one fall back to those.
EDGE_SPEEDS <- NULL
# Turn penalties; left_hand = TRUE for left-hand traffic
TURN_PARAMS <- osrm_turn_params(left_hand = FALSE)

# ---- Analysis ----------------------------------------------------------------
# Major roads: OSM highway classes whose directed edges are the origins and
# destinations of the O-D routability checks. Add e.g. "primary_link" to
# include slip roads.
MAJOR_ROADS <- c("motorway", "trunk", "primary", "secondary")
# Number of random O-D pairs drawn (pairs with o == d are then dropped)
OD_PAIRS <- 1000
# Route counts (02_route_counts.R): origins per block (each block routes to
# every major-road destination) and threads for cppRouting (NULL = all cores)
ROUTE_BLOCK_ORIGINS <- 250
THREADS <- NULL

# ---- Outputs -----------------------------------------------------------------
OUT_DIR <- "outputs"
NETWORK_RDS <- file.path(OUT_DIR, paste0(AREA_NAME, "_network.rds"))
ROUTE_COUNTS_CSV <- file.path(OUT_DIR, paste0(AREA_NAME, "_route_counts.csv"))
ROUTE_COUNTS_GPKG <- file.path(OUT_DIR, paste0(AREA_NAME, "_route_counts.gpkg"))
ROUTE_COUNTS_LINKS_CSV <- file.path(OUT_DIR, paste0(AREA_NAME, "_route_counts_links.csv"))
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
