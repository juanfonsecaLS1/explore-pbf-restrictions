# Route counts per road edge (a pseudo-betweenness): how many of the fastest
# O-D routes enter each road edge.
#
# The line graph (build_line_graph()) already holds the turn restrictions and
# turn penalties, so a shortest-path engine run on its turn table only finds
# legal routes. cppRouting is used for its contraction hierarchies and its
# multithreaded all-or-nothing assignment. On the Bogota test area it gave
# the same counts as igraph routes; dodgr_flows_aggregate() did not (some
# pairs were routed on longer paths), so it is not used.
#
# Counting: a route enters every edge after its origin, so the origin edge is
# not counted and the destination edge is. Via-way copies add to their road
# edge. Each pair counts once, on one route (tied routes are not split as in
# Brandes' betweenness; with real-valued times ties are rare).

#' Routing graph for route counts
#' @param lg       output of build_line_graph()
#' @param weight   turn column that defines the fastest route
#' @param contract TRUE: contraction hierarchies (fast for many pairs)
#' @return list(graph = cppRouting graph, target = vertex to route to for
#'   each road edge, contracted)
route_count_graph <- function(lg, weight = "tt", contract = TRUE) {
  v <- data.table::as.data.table(lg$vertices)
  # A road edge with via-way copies is reached at a zero-cost sink entered
  # from the original and every copy; other edges are routed to directly
  multi <- v[, .N, by = edge_id][N > 1, edge_id]
  arcs <- rbind(
    data.table::data.table(from = lg$turns$from, to = lg$turns$to,
                           cost = lg$turns[[weight]]),
    v[edge_id %in% multi, .(from = vertex_id, to = paste0("S:", edge_id),
                            cost = 0)]
  )
  g <- cppRouting::makegraph(as.data.frame(arcs), directed = TRUE)
  if (contract) g <- cppRouting::cpp_contract(g, silent = TRUE)
  orig <- v[vertex_id == edge_id, edge_id]
  target <- stats::setNames(orig, orig)
  target[multi] <- paste0("S:", multi)
  list(graph = g, target = target, contracted = contract)
}

#' Route counts for O-D pairs of road edges
#' @param rg        output of route_count_graph()
#' @param o,d       origin and destination road edge ids (same length)
#' @param demand    weight of each pair (1 = count routes)
#' @param algorithm cppRouting get_aon() algorithm; default "phast" on a
#'                  contracted graph (many destinations per origin), "d"
#'                  otherwise. "bi" suits few, scattered pairs.
#' @param block     pairs per get_aon() call: larger is faster (each call
#'                  returns the flow on every turn) but uses more memory
#' @return data.table(edge_id, n): summed demand of the routes entering each
#'   road edge; edges no route enters are left out. Pairs with no route
#'   add nothing.
route_counts <- function(rg, o, d, demand = 1, algorithm = NULL, block = 5e6) {
  stopifnot(length(o) == length(d))
  if (!all(o %in% names(rg$target)) || !all(d %in% names(rg$target))) {
    stop("o and d must be road edge ids of the line graph")
  }
  if (is.null(algorithm)) algorithm <- if (rg$contracted) "phast" else "d"
  demand <- rep_len(demand, length(o))
  out <- list()
  for (s in seq(1, length(o), by = block)) {
    i <- s:min(s + block - 1, length(o))
    f <- data.table::as.data.table(cppRouting::get_aon(
      rg$graph, from = o[i], to = unname(rg$target[d[i]]), demand = demand[i],
      algorithm = algorithm
    ))
    f[, to := as.character(to)]
    f <- f[flow > 0 & !startsWith(to, "S:")]
    out[[length(out) + 1]] <- f[, .(n = sum(flow)), by = .(edge_id = orig_id(to))]
  }
  data.table::rbindlist(out)[, .(n = sum(n)), by = edge_id]
}

#' Route counts per link, for maps: the two directed edges of a two-way road
#' (`<link>_f` and `<link>_b`, same line in opposite directions) become one
#' feature with their counts summed. One-way links keep their single edge.
#' @param e sf with one row per directed edge: edge_id, n_routes, share and
#'          optionally way_id, highway, name, oneway, length_m, inside, major,
#'          od_edge (the route_counts layer of 02_route_counts.R)
#' @return sf with one row per link: link_id, n_routes (both directions),
#'   n_fwd / n_bwd (along / against the OSM way's direction), share (sum of
#'   the directions' shares; a pair using both directions counts twice),
#'   n_directions (1 or 2), the attributes, and the geometry in the OSM way's
#'   direction
route_counts_links <- function(e) {
  d <- data.table::as.data.table(sf::st_drop_geometry(e))
  d[, `:=`(link_id = sub("_[fb]$", "", edge_id),
           dir = sub("^.*_", "", edge_id), row = .I)]
  first <- intersect(c("way_id", "highway", "name", "oneway", "length_m",
                       "major"), names(d))
  anyof <- intersect(c("inside", "od_edge"), names(d))
  u <- d[, c(
    list(n_routes = sum(n_routes),
         n_fwd = sum(n_routes[dir == "f"]),
         n_bwd = sum(n_routes[dir == "b"]),
         share = sum(share),
         n_directions = .N,
         # geometry: the forward edge, or the backward one turned round
         row = if (any(dir == "f")) row[dir == "f"][1] else row[1],
         reverse = !any(dir == "f")),
    lapply(.SD[, first, with = FALSE], `[`, 1),
    lapply(.SD[, anyof, with = FALSE], any)
  ), by = link_id]
  geom <- sf::st_geometry(e)[u$row]
  if (any(u$reverse)) geom[u$reverse] <- sf::st_reverse(geom[u$reverse])
  u[, c("row", "reverse") := NULL]
  o <- order(-u$n_routes)
  sf::st_sf(as.data.frame(u[o]), geometry = geom[o])
}

#' Number of the pairs (o[i], d[i]) that have a route; o, d road edge ids.
#' One bidirectional search per pair (fast when origins have few
#' destinations)
route_count_reachable_pairs <- function(rg, o, d) {
  dd <- cppRouting::get_distance_pair(rg$graph, from = o,
                                      to = unname(rg$target[d]),
                                      algorithm = "bi")
  sum(is.finite(dd))
}

#' Number of pairs that have a route, for every origin x destination
#' combination of `from` and `to` (road edge ids), counting o == d pairs
#' only if `same` is TRUE
route_count_reachable <- function(rg, from, to, same = FALSE) {
  dm <- cppRouting::get_distance_matrix(rg$graph, from = from,
                                        to = unname(rg$target[to]),
                                        algorithm = if (rg$contracted) "phast")
  n <- sum(is.finite(dm))
  if (!same) n <- n - sum(from %in% to)  # o == d: distance 0
  n
}
