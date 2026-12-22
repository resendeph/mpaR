# mpaR (development version)

# mpaR 0.6.0

## Breaking changes in `main_path()`

These changes bring the main paths closer to Pajek and to the original
definitions. On the Pajek test networks (10 and 50,000 nodes), the global and
key-route (k = 1) main paths are identical to Pajek's.

* Tied arcs and paths are now kept by default (`ties = "all"`), as in Pajek,
  in the global, local and key-route methods and in `key_route_sweep()`.
  Before, one branch was picked by the lowest edge id; `ties = "first"` keeps
  that behaviour. In the key-route method, `ties = "all"` also keeps the arcs
  tied with the k-th key route.
* The local main path now starts from the highest-weight arc leaving a
  source (`start = "max"`), as in Pajek's forward local search and Batagelj
  (2003). Before, it started from every source and returned the union of all
  these searches, which covered most of the network (41,883 arcs instead of
  26 on the 50,000-node test network). `start = "all_sources"` keeps the old
  behaviour.
* `threshold` now only applies to the local search, where it works as a
  tolerance (arcs within `1 - threshold` of the best outgoing arc are also
  followed). For the global and key-route methods, and in
  `key_route_sweep()`, it is ignored with a warning: the total weight of a
  path is dominated by a few high-weight arcs, so `threshold = 0.99` already
  kept 11,818 arcs instead of 26 on the 50,000-node test network, and in the
  key-route method it was the same as a larger `k`.
* `mpa()` gains the `ties`, `start`, `direction`, `search` and `normalize`
  arguments.

## New features

* `main_path(type = "local", direction = "backward")` runs the local search
  from the sinks to the sources (Pajek's Local Search > Backward, the backward
  local main path of Liu and Lu, 2012). It starts from the highest-weight arc
  going into a sink; `start = "all_sinks"` starts from every sink.
* `main_path(type = "key_route", search = "local")` extends the key routes
  with the local rule instead of the best global paths (Pajek's Local
  Search > Key-Route). `threshold` works as a tolerance in both new searches.
  Both are identical to Pajek: the backward search on a 10,000-node network
  at tolerances 0, 0.05 and 0.5, and the local key-route on the same network
  (k = 1 and 5, tolerances 0 and 0.05) and on a test network built to
  separate the possible tolerance rules (tolerances 0 to 0.1).
* `traversal_weights(normalize = TRUE)` divides the weights by the totals
  Pajek uses (SPC by the number of source-to-sink paths, SPLC and SPNP by
  their own totals, isolated vertices left out), so the values are the same as
  Pajek's (checked on two networks). Also in `edge_weights()`, `node_weights()` and `mpa()`.
* `check_dag(method = "eades")` reports the much shorter set of edges that
  `remove_cycles()` would remove instead of all the DFS back-edges. The
  printed message now shows at most ten edges (the full list is still in
  `$cycle_edges`).
* `read_pajek()` reads every relation of a multi-relational file (several
  `*Arcs :k` / `*Edges :k` sections, or lines starting with `k:`), stores it
  in the edge attribute `relation`, and warns when the same arc is in more
  than one relation. The new argument `relation` keeps only some of them, by
  number or label.
* `remove_cycles()` turns a cyclic directed graph into a DAG ready for
  `traversal_weights()`. The default `method = "eades"` runs the
  Eades-Lin-Smyth heuristic inside each strongly connected component, then
  restores every removed arc that does not close a cycle, so the removed set is
  minimal. `method = "dfs"` removes exactly the back-edges `check_dag()`
  reports. The removed arcs are returned in `attr(<result>, "removed_edges")`.
  On a 30,000-node citation network with 50 reversed citations, `"eades"`
  removed 74 arcs and `"dfs"` 1,277.
* `export_mpa_gexf()` and `export_mpa_graphml()` write the network for Gephi
  with the main path flagged (`on_main_path`) on vertices and arcs, plus
  topological `depth` and node-level traversal weights. The GEXF file carries
  positions: by default the main path is a straight vertical spine and the rest
  of the network fans out by depth. The package could already read Gephi files
  but not write them.

## Bug fixes

* `traversal_weights()`, `edge_weights()`, `node_weights()` and the Gephi
  export returned `Inf` for every arc when the number of paths went above
  1e308, without any warning, and the main paths were then empty. This
  happens quickly in dense citation networks (for instance 50,000 papers with
  10 references each). The weights are now computed on a log scale in that
  case and returned normalized, with a warning; the main paths are the same.
* `read_pajek()` did not read the labelled section headers Pajek writes
  (`*Arcs :1 "SPC"`), read only the first `*Arcs` section of a file, and
  dropped lines starting with a relation number (`2: 1 5`).
* `plot_mpa()` no longer aborts R on large networks. It laid out the entire
  graph with Sugiyama whatever the `scope`, and on citation networks
  Sugiyama's dummy vertices grow far faster than the graph (about 2.5 million
  for a 45,000-node network). It now estimates that cost first. Small graphs
  are drawn exactly as before; on large graphs only the plotted part is laid
  out, with a fast O(V + E) layered layout when even that is too big. New
  argument `layout_method` (`"auto"`, `"sugiyama"`, `"layered"`); the returned
  list gains `plotted_layout`, and `layout` is `NULL` when no full-graph layout
  was computed. On a 45,000-node / 241,000-arc network, `scope = "path"` now
  takes about 0.3 s; before, it had not finished after four minutes.
* `plot_mpa(vertex_label_cex = 0)` now hides the labels, as documented;
  igraph was drawing them at the default size.
* `read_gephi_export()` now reads vertex positions and sizes from GEXF files
  written by Gephi (the `viz:`-prefixed elements were missed and came back as
  `NA`), and converts `<attvalue>` columns to their declared type (boolean,
  integer, double) instead of leaving them as character.
* Removed `tests/testthat/setup.R`. It used `%||%`, which base R only has from
  4.4.0, so the test suite failed on R 4.1 to 4.3 despite
  `Depends: R (>= 4.1.0)`; it also called the undeclared package `pkgload`.
  `devtools::test()` and `R CMD check` both load the package already.

# mpaR 0.5.0

## Performance

* Rewrote the core dynamic-programming routines to be vectorised and layered.
  `traversal_weights()`, `node_weights()`, and all three `main_path()` types
  (global, local, key-route) now run one vectorised step per topological layer
  instead of one interpreted igraph call per vertex. On a 50,000-vertex /
  300,000-arc citation network the key-route extraction drops from tens of
  minutes to a few seconds, with identical results (verified against Pajek and
  by exhaustive path enumeration on small graphs).
* `read_pajek()` now parses arcs in a single vectorised pass. The previous
  version built one data frame per arc and was effectively O(E^2), taking
  minutes on large networks; it is now sub-second.

## New features

* `key_route_sweep()`: computes the key-route main path for many values of `k`
  in a single shared DP pass, returning a tidy `k` / `n_nodes` / `n_arcs` table
  (and optionally the subgraphs). This is the efficient way to choose `k` by
  looking for a plateau, replacing a slow loop over `main_path()`.
* `main_path(type = "key_route")` gains a `k_range = c(start, end)` argument to
  seed from a slice of key routes ranked `start` to `end` by weight, mirroring
  Pajek's key-route range option.

# mpaR 0.4.0

Initial CRAN release.

## Features

* Implements Main Path Analysis (MPA) as introduced by Hummon and Doreian
  (1989), computing traversal weights (SPC, SPLC, SPNP) for each edge of a
  directed acyclic graph (DAG) and extracting the global, local, and
  key-route main paths.
* `check_dag()` validates that a graph is acyclic and reports the
  back-edges responsible for any cycles.
* `classify_nodes()` labels vertices by role (source/terminal/user, or
  source/sink/user under the graph-theory convention).
* `check_scale_free()` fits a discrete power-law to the degree distribution
  and tests for scale-free behaviour.
* `edge_weights()` and `node_weights()` compute traversal weights at the
  edge and node level.
* Readers for Pajek (`read_pajek()`) and Gephi export
  (`read_gephi_export()`, supporting `.gexf` and `.graphml`) files.
* `plot_mpa()` visualizes main paths, with a `scope` argument for
  restricting the plot to a subgraph.
* Per-component path extraction for disconnected networks.
* Accepts `igraph` objects or edge-list data frames as input throughout.
