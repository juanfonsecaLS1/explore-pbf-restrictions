# explore-pbf-restrictions

Build a routable, directed road network with OSM turn restrictions from a
`.pbf` file (no Overpass API limits), and check that it routes correctly. The
test case is a polygon in Bogotá, cut from the Geofabrik extract for Colombia.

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
  config.R                settings: osmium command, paths, input .pbf
  01_build_network.R      -> outputs/<AREA_NAME>_network.rds
  02_route_counts.R       -> outputs/<AREA_NAME>_route_counts.csv / .gpkg
checks/       checks and results
  01_routability_checks.R -> outputs/routability_examples.gpkg,
                             outputs/od_major_roads.csv
  02_buffer_check.R       -> layer cut_off_with_buffer
  03_plot_routes.R        -> outputs/route_plots/*.png
  04_network_size.R       primal vs line graph size -> outputs/network_size.*
  turn_restriction_schematics.qmd  how OTP, OSRM, GraphHopper and this
                          project apply restrictions, on toy networks
data/         study polygon (bogota_poly.geojson)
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

The first run downloads the Colombia extract with `osmextract`.

## Another study area

The functions in `processing/` have no place built in. Everything specific to
Bogotá is in the "Study area" block of `processing/config.R`:

- `AREA_NAME`: used in output file names;
- `POLYGON`: the study polygon (any CRS);
- `PBF_FILE` (a local `.osm.pbf`) or `PBF_REGION` / `PBF_PROVIDER` (an
  extract that `osmextract` downloads);
- `CRS_M`: projected CRS in metres for buffers and maps (`NULL` = the UTM zone
  of the polygon);
- `SPEEDS`: km/h per highway class where `maxspeed` is missing;
- `EDGE_SPEEDS`: optional per-edge speeds from another dataset (see below);
- `TURN_PARAMS`: OSRM turn penalties (`left_hand = TRUE` for left-hand
  traffic).

## Major roads

`MAJOR_ROADS` in `processing/config.R` lists the OSM `highway` classes whose
directed edges are origins and destinations in the O-D check of
`checks/01_routability_checks.R` (now: motorway, trunk, primary, secondary,
tertiary; links not included). `major_edges(edges)` returns their `edge_id`s.
`OD_PAIRS` random pairs are drawn (1000). Outputs:

- `outputs/od_major_roads.csv`: one row per pair: origin and destination
  edge and road class, `reachable`, travel time (`cost_s`), time on a naive
  graph with no restrictions or turn penalties (`naive_s`), `extra_s`, route
  `n_edges` and `length_km`, and whether each end is in the largest strongly
  connected component and fully inside the polygon;
- layer `od_major_edges` in `routability_examples.gpkg`: every major edge with
  how often it was an origin / destination and how many of its pairs failed;
- layer `od_routes`: the route of every reachable pair.

## Route counts

`processing/02_route_counts.R` routes every ordered pair of major-road edges
(about 4 million pairs in the Bogotá test area) and counts, for each road
edge, how many of the fastest routes enter it: a betweenness restricted to
major-road O-D pairs. A route enters every edge after its origin, so the
origin edge is not counted and the destination is; via-way copies add to their
road edge; each pair counts once, on one route.

The routes are found on the line graph, so they respect the turn restrictions
and penalties. The engine is `cppRouting` (contraction hierarchies, PHAST,
multithreaded), run on the line graph's turn table. On the test area it gives
the same counts as igraph routes. `dodgr::dodgr_flows_aggregate()` did not
(it routed some pairs on longer paths) and is not used.

Outputs, one row per directed road edge: `edge_id`, `way_id`, `highway`,
`name`, `oneway`, `length_m`, `n_routes`, `share` (of routed pairs) and
`major`, in `outputs/<AREA_NAME>_route_counts.csv` and as layer
`route_counts` of `outputs/<AREA_NAME>_route_counts.gpkg`. Settings:
`ROUTE_BLOCK_ORIGINS` (origins per block, to limit memory) and `THREADS`.
The functions (`route_count_graph()`, `route_counts()`,
`route_count_reachable()`) take any O-D pairs and demands.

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
