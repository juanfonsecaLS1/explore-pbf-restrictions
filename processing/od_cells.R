# O-D pairs around cells of major roads, for through routes.
#
# A cell is a group of minor roads that connect to each other without using a
# major road: remove the major roads (and their slip roads) and every node
# they touch from the network, and each connected component left is a cell.
# This uses the network's topology, not its geometry, so bridges and
# underpasses (roads that cross without meeting) do not split or join cells.
#
# A cell's attachment nodes are the major-road nodes its minor links reach,
# and its boundary edges are the O-D edges at those nodes. A route between
# two boundary edges at different attachment nodes either stays on the major
# roads or cuts through the cell; counting these routes shows which minor
# roads carry through traffic. Pairs between distant edges are left out:
# their fastest routes would use the major roads anyway.

#' Topological cells of the minor network
#' @param edges sf/data.frame of directed edges (osm_driving_network()$edges):
#'   edge_id, from, to, highway, length_m
#' @param major highway classes that bound the cells; their *_link classes
#'   bound them too (slip roads belong to the major junction)
#' @return list(links = data.table(link_id, cell) for the minor links,
#'   attach = data.table(cell, node), cells = data.table(cell, km, n_links,
#'   n_attach)). A minor link between two major nodes is a one-link cell.
major_road_cells <- function(edges, major) {
  e <- data.table::as.data.table(sf::st_drop_geometry(edges))
  e[, link_id := sub("_[fb]$", "", edge_id)]
  cut <- c(major, paste0(major, "_link"))
  l <- unique(e[, .(link_id, a = pmin(from, to), b = pmax(from, to), highway,
                    length_m)], by = "link_id")
  maj_nodes <- unique(l[highway %in% cut, c(a, b)])
  mn <- l[!highway %in% cut]
  mn[, `:=`(a_maj = a %in% maj_nodes, b_maj = b %in% maj_nodes)]
  # components of the minor links between non-major nodes
  inner <- mn[!a_maj & !b_maj]
  g <- igraph::graph_from_data_frame(
    inner[, .(as.character(a), as.character(b))], directed = FALSE)
  memb <- igraph::components(g)$membership
  mn[, cell := data.table::fcase(
    !a_maj, memb[as.character(a)],
    !b_maj, memb[as.character(b)],
    default = NA_real_)]
  nx <- if (length(memb)) max(memb) else 0
  mn[is.na(cell), cell := nx + seq_len(.N)]
  attach <- unique(rbind(mn[a_maj == TRUE, .(cell, node = a)],
                         mn[b_maj == TRUE, .(cell, node = b)]))
  cells <- mn[, .(km = sum(length_m) / 1000, n_links = .N), by = cell]
  cells <- merge(cells, attach[, .(n_attach = .N), by = cell], by = "cell",
                 all.x = TRUE)
  cells[is.na(n_attach), n_attach := 0L]
  list(links = mn[, .(link_id, cell)], attach = attach, cells = cells)
}

#' O-D edges at the attachment nodes of cells with 2+ attachment nodes
#' (cells with 1 are dead-end areas, with 0 isolated: no through route)
#' @param mc result of major_road_cells()
#' @param od_edge_ids edge_id of the candidate origins / destinations
#' @return data.table(cell, edge_id, node): one row per edge end at an
#'   attachment node
cell_boundary_edges <- function(mc, edges, od_edge_ids) {
  e <- data.table::as.data.table(sf::st_drop_geometry(edges))
  eo <- e[edge_id %in% od_edge_ids, .(edge_id, from, to)]
  att <- mc$attach[cell %in% mc$cells[n_attach >= 2, cell]]
  unique(rbind(att[eo, .(cell, edge_id, node), on = .(node = from), nomatch = 0],
               att[eo, .(cell, edge_id, node), on = .(node = to), nomatch = 0]))
}

#' Ordered O-D pairs between boundary edges of the same cell at different
#' attachment nodes
#' @param be result of cell_boundary_edges()
#' @return data.table(o, d), unique pairs with o != d, sorted by o
cell_od_pairs <- function(be) {
  p <- be[be, .(o = x.edge_id, d = i.edge_id, no = x.node, nd = i.node),
          on = "cell", allow.cartesian = TRUE][o != d & no != nd]
  unique(p[, .(o, d)])[order(o)]
}

#' Cells as an sf layer for maps: each cell's minor links combined into one
#' feature, with km, n_links, n_attach, n_boundary_edges and n_pairs (ordered
#' pairs of its boundary edges at different attachment nodes)
cells_sf <- function(mc, be, edges) {
  ed <- edges[!duplicated(sub("_[fb]$", "", edges$edge_id)), ]
  lid <- sub("_[fb]$", "", ed$edge_id)
  cl <- mc$links[data.table::data.table(link_id = lid, i = seq_along(lid)),
                 on = "link_id", nomatch = 0]
  geom <- sf::st_geometry(ed)
  g <- lapply(split(cl$i, cl$cell), function(i) {
    sf::st_multilinestring(lapply(geom[i], unclass))
  })
  out <- mc$cells[data.table::data.table(cell = as.numeric(names(g))),
                  on = "cell"]
  nb <- be[, .(n_boundary_edges = data.table::uniqueN(edge_id)), by = cell]
  np <- be[be, .(cell = x.cell, o = x.edge_id, d = i.edge_id, no = x.node,
                 nd = i.node),
           on = "cell", allow.cartesian = TRUE
           ][o != d & no != nd, .(n_pairs = data.table::uniqueN(paste(o, d))),
             by = cell]
  out <- merge(merge(out, nb, by = "cell", all.x = TRUE), np, by = "cell",
               all.x = TRUE)
  out[is.na(n_boundary_edges), n_boundary_edges := 0L]
  out[is.na(n_pairs), n_pairs := 0L]
  out <- out[match(as.numeric(names(g)), cell)]
  sf::st_sf(as.data.frame(out),
            geometry = sf::st_sfc(g, crs = sf::st_crs(edges)))
}
