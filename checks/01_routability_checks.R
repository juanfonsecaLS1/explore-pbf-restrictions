# Routability checks on the line graph built by processing/01_build_network.R:
#   1. connectivity (largest strongly connected component)
#   2. a route through every turn restriction must avoid the banned movement
#   3. random O-D pairs between major roads (MAJOR_ROADS in config.R) inside
#      the study polygon: reachability, validity, comparison with a naive graph
#   4. edges outside the main component (sinks, sources, isolated)
# Writes layers routes, od_major_edges, od_routes, isolated_edges and
# sink_source_edges to EXAMPLES_GPKG
# (outputs/<AREA_NAME>_routability_examples.gpkg; each layer is replaced,
# other layers are kept), and one row per O-D pair to OD_CSV
# (outputs/<AREA_NAME>_od_major_roads.csv).
source("processing/config.R")

x <- readRDS(NETWORK_RDS); net <- x$net; lg <- x$lg
poly <- study_polygon()
g <- line_graph_igraph(lg)
e <- as.data.table(st_drop_geometry(net$edges))
tt <- edge_travel_time(net$edges, SPEEDS); names(tt) <- e$edge_id

cat("== 1. Connectivity ==\n")
cc <- components(g, mode = "strong")
inbig <- cc$membership == which.max(cc$csize)
orig_in <- tapply(inbig, sub("#.*", "", V(g)$name), any)
cat("vertices in largest strongly connected component:", sum(inbig), "of",
    vcount(g), sprintf("(%.1f%%)", 100 * mean(inbig)), "\n")
out_edges <- names(orig_in)[!orig_in]
edge_inside <- if ("inside" %in% names(net$edges)) net$edges$inside else
  lengths(st_within(net$edges, st_union(st_geometry(poly)))) > 0
names(edge_inside) <- e$edge_id
cat("road edges outside it:", length(out_edges),
    " of which fully inside the polygon:", sum(edge_inside[out_edges]), "\n")
oi <- e[edge_id %in% out_edges & edge_inside[edge_id]]
print(table(highway = oi$highway, oneway = oi$oneway))

cat("\n== 2. Routing through every restriction ==\n")
rx <- car_restrictions(net$restrictions)
rn <- rx[via_type == "node" & lengths(via) == 1,
         .(relation_id, restriction, kind, from = unlist(from),
           via = unlist(via), to = unlist(to))]
rn <- merge(merge(rn, e[, .(from = way_id, via = to, e1 = edge_id)],
                  by = c("from", "via")),
            e[, .(to = way_id, via = from, e2 = edge_id)], by = c("to", "via"))
# Banned (from, to) road-edge pairs: 'no' turns plus the turns 'only' excludes
all_turns <- merge(e[, .(e1 = edge_id, node = to, l1 = link_id)],
                   e[, .(e2 = edge_id, node = from, l2 = link_id)],
                   by = "node", allow.cartesian = TRUE)[e1 != e2]
only_ex <- merge(rn[kind == "only", .(relation_id, restriction, e1, keep = e2, node = via)],
                 all_turns, by = c("e1", "node"))[e2 != keep & l1 != l2]
tests <- rbind(rn[kind == "no", .(relation_id, restriction, e1, e2, type = "node")],
               only_ex[, .(relation_id, restriction, e1, e2, type = "node")])
way_paths <- lg$report$way_via_paths
tests <- rbind(tests, data.table(
  relation_id = as.numeric(names(way_paths)),
  restriction = rx$restriction[match(as.numeric(names(way_paths)), rx$relation_id)],
  e1 = sapply(way_paths, `[`, 1),
  e2 = sapply(way_paths, function(p) p[length(p)]),
  type = "way"
))
contains_seq <- function(r, s) {
  n <- length(s)
  if (length(r) < n) return(FALSE)
  any(sapply(seq_len(length(r) - n + 1), function(i) all(r[i:(i + n - 1)] == s)))
}
res <- rbindlist(lapply(seq_len(nrow(tests)), function(i) {
  t <- tests[i]
  r <- suppressWarnings(route_edges(g, t$e1, t$e2))
  banned <- if (t$type == "way") way_paths[[as.character(t$relation_id)]] else c(t$e1, t$e2)
  data.table(
    relation_id = t$relation_id, restriction = t$restriction, type = t$type,
    e1 = t$e1, e2 = t$e2, reachable = !is.null(r),
    uses_banned = !is.null(r) && contains_seq(r, banned),
    n_edges = if (is.null(r)) NA else length(r),
    cost = if (is.null(r)) NA else attr(r, "cost"),
    # travel time of the banned direct movement (edge times only)
    direct = if (t$type == "way") sum(tt[banned]) - 0.5 * (tt[t$e1] + tt[t$e2])
             else 0.5 * (tt[t$e1] + tt[t$e2])
  )
}))
res[, detour_s := cost - direct]
print(res[, .(tests = .N, reachable = sum(reachable),
              uses_banned = sum(uses_banned, na.rm = TRUE),
              median_detour_s = round(median(detour_s, na.rm = TRUE)),
              max_detour_s = round(max(detour_s, na.rm = TRUE))),
          by = .(type, kind = sub("_.*", "", restriction))])
cat("unreachable tests:\n")
print(res[reachable == FALSE, .(relation_id, restriction, e1, e2,
                                e1_in_scc = as.vector(orig_in[e1]),
                                e2_in_scc = as.vector(orig_in[e2]))])

cat("\n== 3. Random O-D pairs between major roads inside the study polygon ==\n")
set.seed(1)
# origins and destinations: directed edges on major roads fully inside the
# study polygon, od_edges() (line-graph vertices with the same id; via-way
# copies are reached through the original)
od_v <- od_edges(net$edges)
cat("major roads (", paste(MAJOR_ROADS, collapse = ", "), "): ", length(od_v),
    " inside the polygon, of ", nrow(e), " directed edges\n", sep = "")
if (length(od_v) < 2) stop("fewer than 2 edges on MAJOR_ROADS: check config.R")
od <- data.table(o = sample(od_v, OD_PAIRS, TRUE),
                 d = sample(od_v, OD_PAIRS, TRUE))[o != d]
# distances only to the destinations (and their via-way copies), so the
# matrix stays small on large networks
dest_v <- V(g)$name[sub("#.*", "", V(g)$name) %in% od$d]
D <- distances(g, v = unique(od$o), to = dest_v, mode = "out")
# reaching any copy of the destination edge counts
dest_cols <- split(seq_len(ncol(D)), sub("#.*", "", colnames(D)))
od[, cost := mapply(function(o, d) min(D[o, dest_cols[[d]]]), o, d)]
cat("reachable:", sum(is.finite(od$cost)), "of", nrow(od), "\n")
cat("unreachable explained by an edge outside the largest component:",
    sum(!is.finite(od$cost) & (!orig_in[od$o] | !orig_in[od$d])), "\n")
# Naive graph (all turns, U-turns everywhere, no restrictions, no penalties)
naive <- all_turns[, .(from = e1, to = e2, weight = 0.5 * tt[e1] + 0.5 * tt[e2])]
gn <- graph_from_data_frame(naive, directed = TRUE,
                            vertices = data.frame(name = e$edge_id))
Dn <- distances(gn, v = unique(od$o), to = unique(od$d), mode = "out")
od[, cost_naive := Dn[cbind(o, d)]]
ok <- is.finite(od$cost)
cat("routes longer than naive:", sum(od$cost[ok] > od$cost_naive[ok] + 1e-6),
    "of", sum(ok), " median extra:", round(median((od$cost - od$cost_naive)[ok]), 1),
    "s  max extra:", round(max((od$cost - od$cost_naive)[ok])), "s\n")
cat("never shorter than naive:", all(od$cost[ok] >= od$cost_naive[ok] - 1e-6), "\n")

# Fastest route of every reachable pair (road edge ids, copies collapsed)
od_routes <- lapply(seq_len(nrow(od)), function(i) {
  if (ok[i]) route_edges(g, od$o[i], od$d[i]) else character(0)
})

# Path validity: consecutive vertices are turns in the graph and no banned
# pair or sequence is used
tk <- paste(lg$turns$from, lg$turns$to)
banned_pairs <- paste(tests[type == "node", e1], tests[type == "node", e2])
bad <- 0
for (i in which(ok)) {
  r <- od_routes[[i]]; v <- attr(r, "vertices")
  if (length(v) > 1 && !all(paste(head(v, -1), v[-1]) %in% tk)) bad <- bad + 1
  if (length(r) > 1 && any(paste(head(r, -1), r[-1]) %in% banned_pairs)) bad <- bad + 1
  if (any(sapply(way_paths, function(p) contains_seq(r, p)))) bad <- bad + 1
}
cat("invalid routes in", sum(ok), "checked:", bad, "\n")

# One row per pair -> OD_CSV. Times in seconds (turn weights: half of the
# origin and destination edges, all of the edges between, turn penalties)
len_m <- setNames(e$length_m, e$edge_id)
od[, `:=`(
  od_id = .I,
  o_highway = e$highway[match(o, e$edge_id)],
  d_highway = e$highway[match(d, e$edge_id)],
  reachable = ok,
  cost_s = fifelse(ok, cost, NA_real_),
  naive_s = fifelse(is.finite(cost_naive), cost_naive, NA_real_),
  n_edges = fifelse(ok, lengths(od_routes), NA_integer_),
  length_km = fifelse(ok, vapply(od_routes, function(r) sum(len_m[r]), 0) / 1000,
                      NA_real_),
  o_in_scc = as.vector(orig_in[o]), d_in_scc = as.vector(orig_in[d]),
  o_inside_polygon = as.vector(edge_inside[o]),
  d_inside_polygon = as.vector(edge_inside[d])
)]
od[, extra_s := cost_s - naive_s]
od[, c("cost", "cost_naive") := NULL]
setcolorder(od, c("od_id", "o", "d", "o_highway", "d_highway", "reachable",
                  "cost_s", "naive_s", "extra_s", "n_edges", "length_km"))
fwrite(od, OD_CSV)
cat("saved", OD_CSV, "\n")

# Example routes for QGIS / checks/03_plot_routes.R: the longest detour of each
# restriction type plus the next four via-node ones
ex <- res[reachable == TRUE][order(-detour_s)][, .SD[1], by = type]
ex <- rbind(ex, res[reachable == TRUE & type == "node"][order(-detour_s)][2:5])
routes <- rbindlist(lapply(seq_len(nrow(ex)), function(i) {
  r <- route_edges(g, ex$e1[i], ex$e2[i])
  data.table(relation_id = ex$relation_id[i], restriction = ex$restriction[i],
             seq = seq_along(r), edge_id = as.character(r))
}))
rg <- merge(net$edges[, c("edge_id", "highway", "name")], routes, by = "edge_id")
rg <- rg[order(rg$relation_id, rg$seq), ]
st_write(rg, EXAMPLES_GPKG, layer = "routes", quiet = TRUE, append = FALSE)
cat("exported", nrow(ex), "example routes; relations:",
    paste(ex$relation_id, collapse = ", "), "\n")

# Major-road O-D layers: every major edge with how often it was drawn and how
# often its pairs failed, and the route of every reachable pair
ends <- rbind(od[, .(edge_id = o, origin = 1L, destination = 0L, reachable)],
              od[, .(edge_id = d, origin = 0L, destination = 1L, reachable)])
ends <- ends[, .(n_origin = sum(origin), n_destination = sum(destination),
                 n_unreachable = sum(!reachable)), by = edge_id]
me <- net$edges[net$edges$edge_id %in% od_v,
                c("edge_id", "way_id", "highway", "name", "oneway")]
me <- merge(me, as.data.frame(ends), by = "edge_id", all.x = TRUE)
for (v in c("n_origin", "n_destination", "n_unreachable")) me[[v]][is.na(me[[v]])] <- 0L
me$in_scc <- as.vector(orig_in[me$edge_id])
me$inside_polygon <- as.vector(edge_inside[me$edge_id])
st_write(me, EXAMPLES_GPKG, layer = "od_major_edges", quiet = TRUE, append = FALSE)
edge_geom <- st_geometry(net$edges)
od_geom <- do.call(c, lapply(od_routes[ok], function(r) {
  st_combine(edge_geom[match(r, e$edge_id)])
}))
od_lines <- st_sf(od[ok, .(od_id, o, d, cost_s, naive_s, extra_s, n_edges,
                           length_km)], geometry = od_geom)
st_write(od_lines, EXAMPLES_GPKG, layer = "od_routes", quiet = TRUE, append = FALSE)
cat("exported layers od_major_edges (", nrow(me), " edges) and od_routes (",
    nrow(od_lines), " routes)\n", sep = "")

cat("\n== 4. Edges outside the main component ==\n")
gv <- which(inbig)[1]
fwd <- names(subcomponent(g, gv, mode = "out"))
bwd <- names(subcomponent(g, gv, mode = "in"))
oe <- out_edges[edge_inside[out_edges]]
cls <- ifelse(oe %in% fwd, "can enter, cannot leave (sink)",
              ifelse(oe %in% bwd, "can leave, cannot enter (source)", "isolated"))
print(table(cls))
iso <- oe[cls == "isolated"]
cat("isolated component sizes:\n")
print(table(cc$csize[cc$membership[match(iso, V(g)$name)]]))
ways_cut <- e$way_id[!edge_inside]
cat("sink/source edges whose OSM way leaves the polygon:",
    sum(e$way_id[match(oe[cls != "isolated"], e$edge_id)] %in% ways_cut), "of",
    sum(cls != "isolated"), "\n")
st_write(net$edges[net$edges$edge_id %in% iso, ], EXAMPLES_GPKG,
         layer = "isolated_edges", quiet = TRUE, append = FALSE)
sink_e <- net$edges[net$edges$edge_id %in% oe[cls != "isolated"], ]
sink_e$class <- cls[cls != "isolated"][match(sink_e$edge_id, oe[cls != "isolated"])]
st_write(sink_e, EXAMPLES_GPKG, layer = "sink_source_edges", quiet = TRUE,
         append = FALSE)
cat("saved", EXAMPLES_GPKG, "\n")
