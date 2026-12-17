# Route counts (a pseudo-betweenness) for every ordered pair of O-D edges:
# major-road edges (MAJOR_ROADS in config.R) fully inside the study polygon.
# For each road edge, how many of the fastest routes between them enter it.
# Routes may pass through the network buffer. See processing/route_counts.R.
# Needs processing/01_build_network.R.
# Outputs: ROUTE_COUNTS_CSV (outputs/<AREA_NAME>_route_counts.csv) and layer
# route_counts in ROUTE_COUNTS_GPKG (outputs/<AREA_NAME>_route_counts.gpkg)
source("processing/config.R")
if (!is.null(THREADS)) RcppParallel::setThreadOptions(numThreads = THREADS)
cat("study area:", STUDY, "\n")

x <- readRDS(NETWORK_RDS); net <- x$net; lg <- x$lg
od_v <- od_edges(net$edges)
pairs <- length(od_v) * (length(od_v) - 1)
cat("O-D edges: major roads (", paste(MAJOR_ROADS, collapse = ", "),
    ") inside the study polygon: ", length(od_v), " of ", nrow(net$edges),
    " directed edges -> ", format(pairs, big.mark = ","), " O-D pairs\n",
    sep = "")

t_graph <- system.time(rg <- route_count_graph(lg))[["elapsed"]]
cat("routing graph (contracted):", round(t_graph, 1), "s\n")

# Blocks of origins, each to every O-D destination (o != d)
blocks <- split(od_v, ceiling(seq_along(od_v) / ROUTE_BLOCK_ORIGINS))
counts <- list()
routed <- 0
t0 <- Sys.time()
for (k in seq_along(blocks)) {
  b <- blocks[[k]]
  p <- CJ(o = b, d = od_v, sorted = FALSE)[o != d]
  counts[[k]] <- route_counts(rg, p$o, p$d)
  routed <- routed + route_count_reachable(rg, b, od_v)
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  left <- el / k * (length(blocks) - k)
  cat(sprintf("  block %d/%d (%d origins): %.0f s elapsed, ~%.0f s left\n",
              k, length(blocks), length(b), el, left))
}
t_routes <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("routed pairs:", format(routed, big.mark = ","), "of",
    format(pairs, big.mark = ","), sprintf("(%.1f%%)", 100 * routed / pairs),
    "in", round(t_routes, 1), "s\n")

counts <- rbindlist(counts)[, .(n_routes = sum(n)), by = edge_id]
keep <- intersect(c("edge_id", "way_id", "highway", "name", "oneway",
                    "length_m", "inside"), names(net$edges))
e <- net$edges[, keep]
e <- merge(e, as.data.frame(counts), by = "edge_id", all.x = TRUE)
e$n_routes[is.na(e$n_routes)] <- 0
e$share <- e$n_routes / routed  # share of routed pairs that enter the edge
e$major <- e$highway %in% MAJOR_ROADS
e$od_edge <- e$edge_id %in% od_v
e <- e[order(-e$n_routes), ]

cat("edges entered by at least one route:", sum(e$n_routes > 0), "of", nrow(e), "\n")
cat("share of route counts on major roads:",
    sprintf("%.1f%%", 100 * sum(e$n_routes[e$major]) / sum(e$n_routes)), "\n")
cat("top edges:\n")
print(head(st_drop_geometry(e)[, c("edge_id", "highway", "name", "n_routes",
                                   "share")], 10), row.names = FALSE)

fwrite(st_drop_geometry(e), ROUTE_COUNTS_CSV)
st_write(e, ROUTE_COUNTS_GPKG, layer = "route_counts", quiet = TRUE,
         append = FALSE)
cat("saved", ROUTE_COUNTS_CSV, "and", ROUTE_COUNTS_GPKG, "\n")
