# Simplified route counts for maps: the two directions of a two-way road are
# one feature with their route counts summed (route_counts_links()). The
# per-edge layer is kept; this adds layer route_counts_links to
# ROUTE_COUNTS_GPKG and writes ROUTE_COUNTS_LINKS_CSV
# (outputs/<AREA_NAME>_route_counts_links.csv).
# Needs processing/02_route_counts.R.
source("processing/config.R")
cat("study area:", STUDY, "\n")

e <- st_read(ROUTE_COUNTS_GPKG, "route_counts", quiet = TRUE)
links <- route_counts_links(e)

cat("directed edges:", nrow(e), "-> links:", nrow(links),
    "(", sum(links$n_directions == 2), "two-way,",
    sum(links$n_directions == 1), "one-way )\n")
stopifnot(isTRUE(all.equal(sum(links$n_routes), sum(e$n_routes))))
cat("route counts summed over links equal those over edges:",
    format(sum(links$n_routes), big.mark = ","), "\n")
cat("top links:\n")
print(head(st_drop_geometry(links)[, c("link_id", "highway", "name",
                                       "n_directions", "n_fwd", "n_bwd",
                                       "n_routes")], 10), row.names = FALSE)

st_write(links, ROUTE_COUNTS_GPKG, layer = "route_counts_links", quiet = TRUE,
         append = FALSE)
fwrite(st_drop_geometry(links), ROUTE_COUNTS_LINKS_CSV)
cat("saved layer route_counts_links in", ROUTE_COUNTS_GPKG, "and",
    ROUTE_COUNTS_LINKS_CSV, "\n")
