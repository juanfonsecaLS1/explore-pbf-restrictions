# Route counts (a pseudo-betweenness) for O-D pairs of major-road edges
# (MAJOR_ROADS in config.R) fully inside the study polygon: every ordered
# pair (OD_MODE = "all"), or pairs around the same cell of minor roads
# (OD_MODE = "cells", see processing/od_cells.R).
# For each road edge, how many of the fastest routes between them enter it.
# Routes may pass through the network buffer. See processing/route_counts.R.
# Needs processing/01_build_network.R.
# Outputs: ROUTE_COUNTS_CSV (outputs/<AREA_NAME>_route_counts[_cells].csv) and
# layer route_counts in ROUTE_COUNTS_GPKG (same name, .gpkg); in cells mode
# also layer od_cells (each cell's minor links, with its boundary edges and
# pairs). For maps, the same counts per link (both directions of a two-way
# road summed, route_counts_links()): layer route_counts_links and
# ROUTE_COUNTS_LINKS_CSV (<AREA_NAME>_route_counts[_cells]_links.csv)
source("processing/config.R")
if (!is.null(THREADS)) RcppParallel::setThreadOptions(numThreads = THREADS)
cat("study area:", STUDY, " O-D mode:", OD_MODE, "\n")

x <- readRDS(NETWORK_RDS); net <- x$net; lg <- x$lg
od_v <- od_edges(net$edges)
all_pairs <- length(od_v) * (length(od_v) - 1)
cat("O-D edges: major roads (", paste(MAJOR_ROADS, collapse = ", "),
    ") inside the study polygon: ", length(od_v), " of ", nrow(net$edges),
    " directed edges -> ", format(all_pairs, big.mark = ","),
    " ordered pairs\n", sep = "")
odp <- study_od_pairs(net$edges)
if (is.null(odp)) {
  pairs <- all_pairs
  origins <- od_v
} else {
  pairs <- nrow(odp$pairs)
  origins <- unique(odp$pairs$o)
  cells <- odp$cells
  thru <- cells$n_attach >= 2
  q <- function(v) paste(round(quantile(v, c(.5, .9, 1)), 1), collapse = " / ")
  cat("cells of minor roads:", nrow(cells), " with 2+ major-road nodes:",
      sum(thru), sprintf("(%.0f%% of minor-road km)",
                         100 * sum(cells$km[thru]) / sum(cells$km)),
      "\n  those cells, median / 90% / max: km", q(cells$km[thru]),
      "| boundary edges", q(cells$n_boundary_edges[thru]),
      "\n  O-D edges on a cell boundary:", length(unique(odp$boundary$edge_id)),
      "of", length(od_v),
      "\n  O-D pairs around the same cell:", format(pairs, big.mark = ","),
      sprintf("(%.2f%% of all pairs)\n", 100 * pairs / all_pairs))
}

t_graph <- system.time(rg <- route_count_graph(lg))[["elapsed"]]
cat("routing graph (contracted):", round(t_graph, 1), "s\n")

# "all": blocks of origins, each to every O-D destination (o != d), routed
# with PHAST (one search per origin, to the whole network).
# "cells": few destinations per origin, so one block of all pairs, each
# routed with its own bidirectional search ("bi"). Same routes; on the
# West Yorkshire cell pairs 12.6 s against 43.2 s with PHAST, and 221 s in
# blocks of 250 origins (each get_aon() call has a fixed cost).
blocks <- if (is.null(odp)) {
  split(origins, ceiling(seq_along(origins) / ROUTE_BLOCK_ORIGINS))
} else list(origins)
counts <- list()
routed <- 0
t0 <- Sys.time()
for (k in seq_along(blocks)) {
  b <- blocks[[k]]
  if (is.null(odp)) {
    p <- CJ(o = b, d = od_v, sorted = FALSE)[o != d]
    counts[[k]] <- route_counts(rg, p$o, p$d)
    routed <- routed + route_count_reachable(rg, b, od_v)
  } else {
    p <- odp$pairs
    counts[[k]] <- route_counts(rg, p$o, p$d, algorithm = "bi")
    routed <- routed + route_count_reachable_pairs(rg, p$o, p$d)
  }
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
if (!is.null(odp)) {
  st_write(cells, ROUTE_COUNTS_GPKG, layer = "od_cells", quiet = TRUE,
           append = FALSE)
}

# Per link, for maps
links <- route_counts_links(e)
stopifnot(isTRUE(all.equal(sum(links$n_routes), sum(e$n_routes))))
cat("links:", nrow(links), "(", sum(links$n_directions == 2), "two-way,",
    sum(links$n_directions == 1), "one-way )\n")
st_write(links, ROUTE_COUNTS_GPKG, layer = "route_counts_links", quiet = TRUE,
         append = FALSE)
fwrite(st_drop_geometry(links), ROUTE_COUNTS_LINKS_CSV)
cat("saved", ROUTE_COUNTS_CSV, ",", ROUTE_COUNTS_LINKS_CSV, "and",
    ROUTE_COUNTS_GPKG, "\n")
