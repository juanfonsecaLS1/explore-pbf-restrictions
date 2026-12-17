# explore-pbf-restrictions

Build a routable, directed road network with OSM turn restrictions from a
`.pbf` file (no Overpass API limits), and check that it routes correctly. The
case studies are Bogotá (a small test polygon and the urban area of the
city) and West Yorkshire, UK, to test how well the workflow transfers (see
"Study areas").

The network is turned into a **line graph** (each directed road edge is a
vertex, each allowed turn is an edge), in the same way as OSRM:

- via-node restrictions: the banned turn is left out (`only_*` keeps just the
  one allowed turn);
- via-way restrictions: the via edges are copied so that only the banned
  sequence is removed;
- U-turns: allowed at dead ends, turning circles and unsignalised junctions
  (`uturn_rules()`);
- turn costs: OSRM car-profile penalties for turn angle, traffic signals and
  U-turns (`osrm_turn_params()`).

## Structure

```
processing/   functions and the network build
  restriction_members.R   restriction relations from a .pbf
  osm_network.R           directed driving network from a .pbf
  line_graph.R            line graph, restrictions, U-turns, turn penalties
  route_counts.R          routes entering each road edge (cppRouting)
  od_cells.R              O-D pairs around cells of minor roads
  config.R                shared settings; loads areas/<STUDY>.R
  01_build_network.R      -> outputs/<AREA_NAME>_network.rds
  02_route_counts.R       -> outputs/<AREA_NAME>_route_counts[_cells].csv
                             / .gpkg; also per link, both directions summed
                             (layer route_counts_links, *_links.csv)
checks/       checks and results
  01_routability_checks.R -> outputs/<AREA_NAME>_routability_examples.gpkg,
                             outputs/<AREA_NAME>_od_major_roads.csv
  02_buffer_check.R       -> layer cut_off_with_buffer
  03_plot_routes.R        -> outputs/<AREA_NAME>_route_plots/*.png
  04_network_size.R       primal vs line graph size
                          -> outputs/<AREA_NAME>_network_size.*
  turn_restriction_schematics.qmd  how OTP, OSRM, GraphHopper and this
                          project apply restrictions, on toy networks
areas/        one settings file per study area
data/         study polygons: bogota_poly.geojson (test),
              bogota_urban.geojson (urban Bogotá),
              west_yorkshire.geojson
outputs/      generated files
```

## Requirements

- R with `sf`, `data.table`, `igraph`, `sfheaders`, `osmextract`;
  `cppRouting` and `RcppParallel` for the route counts; `tmap` and
  `maptiles` for the route maps; `sfnetworks`, `ggplot2` and `patchwork` for
  the schematics.
- [osmium-tool](https://osmcode.org/osmium-tool/). By default it is run
  through [pixi](https://pixi.sh) (`pixi exec -s osmium-tool osmium`), so it
  needs no installation; set `OSMIUM` in `processing/config.R` to use another
  one.
- [Quarto](https://quarto.org) to render the schematics page.

## Run

From the repository root:

```bash
Rscript processing/01_build_network.R
Rscript processing/02_route_counts.R
Rscript checks/01_routability_checks.R
Rscript checks/02_buffer_check.R
Rscript checks/03_plot_routes.R
Rscript checks/04_network_size.R
quarto render checks/turn_restriction_schematics.qmd
```

The first run of an area downloads its OSM extract with `osmextract`. This
runs the Bogotá test polygon; see "Study areas" for the others.

## Study areas

Each study area has its own settings file in `areas/`; the environment
variable `STUDY` picks one (default `bogota_test`). `processing/config.R`
holds the shared defaults and loads `areas/<STUDY>.R` on top of them.

| `STUDY` | polygon | buffer | extract | outputs |
|---|---|---|---|---|
| `bogota_test` | `data/bogota_poly.geojson`, 18.7 km² | none | Colombia | `outputs/bogota_*` |
| `bogota_city` | `data/bogota_urban.geojson`, 393.6 km² | 2 km | Colombia | `outputs/bogota_city_*` |
| `west_yorkshire` | `data/west_yorkshire.geojson`, 2,029 km² | 2 km | West Yorkshire | `outputs/west_yorkshire_*` |

Boundaries, exported from the extracts (© OpenStreetMap contributors, ODbL):

- urban Bogotá: OSM relation 7426387, "Bogotá ciudad", the urban part of the
  Distrito Capital without the rural south (Sumapaz);
- West Yorkshire: OSM relation 14212258, the West Yorkshire Combined
  Authority (Bradford, Calderdale, Kirklees, Leeds, Wakefield). The
  Geofabrik extract stops close to the county boundary, so its 2 km buffer
  adds few roads.

The network is built for the polygon plus the buffer, so roads near its edge
keep their connections; edges fully inside the polygon get `inside = TRUE`.
Origins and destinations of the O-D analyses are major-road edges inside the
polygon (`od_edges()`); routes may use the buffer. In PowerShell:

```powershell
$env:STUDY = "west_yorkshire"
Rscript processing/01_build_network.R
Rscript processing/02_route_counts.R
```

`checks/04_network_size.R` is meant for the test polygon: around a larger
area its buffer is very large.

## Another study area

The functions in `processing/` have no place built in. Copy a file in
`areas/` and set:

- `AREA_NAME` (used in output file names) and `POLYGON` (any CRS), both
  required;
- `NETWORK_BUFFER_M`: network buffer around the polygon (default 0);
- `PBF_FILE` (a local `.osm.pbf`) or `PBF_REGION` / `PBF_PROVIDER` (an
  extract that `osmextract` downloads);
- `CRS_M`: projected CRS in metres for buffers and maps (default `NULL` = the
  UTM zone of the polygon);
- `SPEEDS`: km/h per highway class where `maxspeed` is missing
  (`west_yorkshire.R` gives UK values in mph);
- `EDGE_SPEEDS`: optional per-edge speeds from another dataset (see below);
- `TURN_PARAMS`: OSRM turn penalties (`left_hand = TRUE` for left-hand
  traffic, as in West Yorkshire).

Any other setting in `processing/config.R` (e.g. `MAJOR_ROADS`) can also be
overridden there.

## Major roads

`MAJOR_ROADS` in `processing/config.R` lists the OSM `highway` classes whose
directed edges are origins and destinations in the O-D check of
`checks/01_routability_checks.R` and of the route counts (now: motorway,
trunk, primary, secondary; no tertiary roads, no links). `major_edges(edges)`
returns their `edge_id`s; `od_edges(edges)` keeps those fully inside the
study polygon, the origins and destinations. `OD_PAIRS` random pairs are
drawn (1000). Outputs:

- `outputs/<AREA_NAME>_od_major_roads.csv`: one row per pair: origin and destination
  edge and road class, `reachable`, travel time (`cost_s`), time on a naive
  graph with no restrictions or turn penalties (`naive_s`), `extra_s`, route
  `n_edges` and `length_km`, and whether each end is in the largest strongly
  connected component and fully inside the polygon;
- layer `od_major_edges` in `<AREA_NAME>_routability_examples.gpkg`: every major edge with
  how often it was an origin / destination and how many of its pairs failed;
- layer `od_routes`: the route of every reachable pair.

## Route counts

`processing/02_route_counts.R` routes O-D pairs of major-road edges inside
the study polygon and counts, for each road edge, how many of the fastest
routes enter it: a betweenness restricted to major-road O-D pairs. A route enters every edge after its origin, so the
origin edge is not counted and the destination is; via-way copies add to their
road edge; each pair counts once, on one route.

The routes are found on the line graph, so they respect the turn restrictions
and penalties. The engine is `cppRouting` (contraction hierarchies, PHAST,
multithreaded), run on the line graph's turn table. On the test area it gives
the same counts as igraph routes. `dodgr::dodgr_flows_aggregate()` did not
(it routed some pairs on longer paths) and is not used.

### O-D pairs: cells of minor roads

`OD_MODE` in `processing/config.R` picks the pairs:

- `"cells"` (default): through routes across blocks of minor roads. Remove
  the major roads and their slip roads (`*_link`), and every node they touch,
  from the network; each connected group of minor roads left is a cell. This
  uses the network's topology, not its geometry, so bridges and underpasses
  (roads that cross without meeting) are handled. A cell's attachment nodes
  are the major-road nodes its minor roads reach, and its boundary edges are
  the O-D edges at those nodes. Pairs are the ordered pairs of boundary
  edges of the same cell at different attachment nodes. Cells with fewer
  than 2 attachment nodes (dead-end areas) have no through routes and give
  no pairs. A minor road joining two major-road nodes directly is a cell of
  its own. Functions in `processing/od_cells.R`.
- `"all"`: every ordered pair of O-D edges. Most of these pairs are far
  apart, and their routes would use major roads anyway.

| area | O-D edges | all pairs | cell pairs |
|---|---|---|---|
| Bogotá test | 917 | 839,972 | 15,338 (1.8%) |
| urban Bogotá | 16,973 | 288 million | 608,034 (0.21%) |
| West Yorkshire | 37,566 | 1.41 billion | 1.52 million (0.11%) |

Outputs of `"cells"` mode are named `<AREA_NAME>_route_counts_cells.*`, so
they sit next to `"all"`-mode results. Its GeoPackage also has layer
`od_cells`: each cell's minor roads as one feature, with `km`, `n_links`,
`n_attach` (attachment nodes), `n_boundary_edges` and `n_pairs`.

### Outputs

Outputs, one row per directed road edge: `edge_id`, `way_id`, `highway`,
`name`, `oneway`, `length_m`, `inside` (fully inside the study polygon),
`n_routes`, `share` (of routed pairs), `major` (on a major road) and
`od_edge` (an origin / destination), in
`outputs/<AREA_NAME>_route_counts[_cells].csv` and as layer
`route_counts` of the GeoPackage of the same name. Settings:
`ROUTE_BLOCK_ORIGINS` (origins per block, to limit memory) and `THREADS`;
`route_counts()` sends up to 5 million pairs per `get_aon()` call (`block`),
which was about 3 times faster than 500,000 on the city graph.
The functions (`route_count_graph()`, `route_counts()`,
`route_count_reachable()`, `route_count_reachable_pairs()`) take any O-D
pairs and demands.

For maps, `processing/02_route_counts.R` also writes a simplified version
next to the per-edge one. A two-way road has two directed edges with
the same line in opposite directions (`<link>_f`, `<link>_b`), which overlap
on a map; `route_counts_links()` makes them one feature per link with:

- `n_routes`: routes in both directions (the sum of the two edges);
- `n_fwd`, `n_bwd`: routes along / against the OSM way's direction;
- `share`: the sum of the two edges' shares;
- `n_directions`: 2 for two-way links, 1 for one-way;
- the geometry in the OSM way's direction.

Outputs: layer `route_counts_links` of the route-count GeoPackage (next to
`route_counts`) and `outputs/<AREA_NAME>_route_counts[_cells]_links.csv`.
Separate carriageways are separate OSM ways and stay separate features.

## Edge speeds

Each directed edge takes its speed from the first of these that is set:

1. `speed_kmh`, per-edge speeds from another dataset (e.g. observed averages);
2. the OSM `maxspeed` tag;
3. `SPEEDS` for its `highway` class.

To use your own speeds, set `EDGE_SPEEDS` in `processing/config.R` to a CSV
(or a data.frame) with a `speed_kmh` column and one set of keys:

- `way_id`, `from`, `to`: OSM way and the OSM node ids at the start and end of
  the edge, in the direction of travel. Preferred: it does not depend on the
  study area. Edges run junction to junction, so map the dataset's segments
  to those first;
- `edge_id`: this pipeline's ids (`<way>_<segment>_f` / `_b`), which change
  with the extract and the area;
- `way_id`: one speed for the whole way, both directions.

Edges without a match keep the `maxspeed` / `SPEEDS` value.
`01_build_network.R` prints how many edges use each source.

## License

AGPL-3.0, see [LICENSE](LICENSE).
