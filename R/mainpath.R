#' Extract the main path(s) from a traversal-weighted DAG
#'
#' @description
#' Given a DAG with computed edge-traversal weights as edge attribute (see
#' [traversal_weights()]), extracts its main path(s) using one of three
#' methods:
#'
#' * **`"global"`** – source-to-sink path with the highest cumulative edge
#'   weight for the whole graph.
#' * **`"local"`** – a forward search starting from the highest-weight edge leaving a source: from each node,
#'   follow the highest-weight outgoing edge until a sink is reached.
#' * **`"key_route"`** – selects the \eqn{k} highest weight edge routes
#'   (*key routes*), then, for each of its edges, finds the best incoming path to it
#'   starting from a source node, and the best outgoing path going to a sink node from it; the union of all such
#'   paths forms the *key-route* main path.
#'
#' ## Backward and local key-route searches
#'
#' Pajek has two more local searches, which we also include here:
#'
#' * With \code{type = "local"} and \code{direction = "backward"}, the local
#'   search runs from the sinks to the sources: it starts from the
#'   highest-weight edge going into a sink and, from each node, follows the
#'   highest-weight incoming edge until a source is reached (the backward local
#'   main path of Liu and Lu, 2012). This is Pajek's Local Search > Backward.
#' * With \code{type = "key_route"} and \code{search = "local"}, the key routes
#'   are the same as above, but they are extended with the local rule instead
#'   of the best global paths: from the end of each key route we follow the
#'   highest-weight outgoing edge until a sink, and from its start the
#'   highest-weight incoming edge until a source. This is Pajek's Local
#'   Search > Key-Route.
#'
#' ## Ties
#'
#' When two edges (or two paths) have exactly the same weight, the default
#' \code{ties = "all"} keeps all of them, which is also what Pajek does, so
#' the main path can branch. If you want a single path, use
#' \code{ties = "first"}, which keeps only the first one.
#'
#' ## Managing the path with a \code{threshold}
#'
#' The classic main path algorithms produce one single path.  By inserting a
#' \code{threshold} argument, we relax the selection to then include near-optimal edges,
#' which produces a wider subgraph and captures alternative paths.
#' Set \code{threshold} to a value in \code{(0, 1)}:
#'
#' * **`"local"`** – at each node, follows every outgoing edge whose weight is
#'   \eqn{\ge threshold \times \max(\text{outgoing weights})}, instead of only
#'   the single highest-weight edge. The branches are explored via BFS until all reachable sinks
#'   are counted.
#'
#' The \code{threshold} is only used in the local searches (forward, backward
#' and local key-route), at each step of the search, and it works like the
#' tolerance in Pajek's local searches: \code{threshold = 0.95} gives the same
#' main path as a tolerance of 0.05 in Pajek. For the global searches
#' (\code{"global"} and \code{"key_route"} with \code{search = "global"}) it
#' is ignored, with a warning, so to get a wider path in these cases use a
#' larger \code{k} instead.
#'
#' @param g An \code{igraph} DAG object with edge attributes
#'   \code{SPC}, \code{SPLC}, or \code{SPNP} (produced using
#'   [traversal_weights()]).
#' @param type Character; one of \code{"global"} (default), \code{"local"}, or
#'   \code{"key_route"}.
#' @param weight Character; which traversal-weight computed edge attribute to use.
#'   Defaults to the first of \code{SPC}, \code{SPLC}, \code{SPNP} found on
#'   \code{g}.
#' @param k Integer; number of key-route seed edges to use.  Only used for
#'   \code{type = "key_route"}.  Defaults to \code{1L}.
#' @param threshold Numeric in \code{(0, 1]}.  \code{1.0} (default) gives the
#'   paths computed with the classic algorithms.  Values below \code{1.0} broaden the path, including
#'   sub-optimal edges in the selection. Only used in the local searches
#'   (\code{type = "local"}, or \code{"key_route"} with
#'   \code{search = "local"}).
#' @param k_range Optional integer vector \code{c(start, end)}; only used when
#'   \code{type = "key_route"}.  Key routes ranked \code{start}
#'   to \code{end} by their weights, instead of the top \code{k}.  This mirrors Pajek's
#'   approach of computing a `slice' of key routes (e.g. \code{c(5, 25)}), which can be
#'   useful for isolating the contribution of mid-tier routes, excluding
#'   dominant branches and including marginal branches.
#' @param ties Character; what to do with ties: \code{"all"} (default) keeps
#'   all the tied edges and paths, and \code{"first"} keeps only one of them
#'   (see **Ties** above).
#' @param start Character; where the local search starts. With \code{"max"}
#'   (default) it starts from the highest-weight edge leaving a source (or,
#'   going backward, entering a sink), as in Pajek. With \code{"all_sources"}
#'   the forward search starts from every source node, and with
#'   \code{"all_sinks"} the backward search starts from every sink (both
#'   usually return a much bigger subgraph, be careful). Only used for
#'   \code{type = "local"}.
#' @param direction Character; direction of the local search,
#'   \code{"forward"} (default) or \code{"backward"} (see **Backward and local
#'   key-route searches** above). Only used for \code{type = "local"}.
#' @param search Character; how the key routes are extended, \code{"global"}
#'   (default), with the best paths to a source and to a sink, or
#'   \code{"local"}, with the local rule. Only used for
#'   \code{type = "key_route"}.
#' @return An \code{igraph} subgraph containing the vertices and edges
#'   in the main path(s).  Retains vertex
#'   \code{name} attribute and the traversal-weights.
#'
#' @seealso [mpa()] for a one-call wrapper, [traversal_weights()] to compute
#'   edge weights, [plot_mpa()] to visualise the main paths.
#'
#' @references
#' Hummon, N. P., & Doreian, P. (1989). Connectivity in a citation network:
#' The development of DNA theory. *Social Networks*, **11**(1), 39–63.
#' \doi{10.1016/0378-8733(89)90017-8}
#'
#' Batagelj, V. (2003). Efficient algorithms for citation network analysis.
#' arXiv preprint cs/0309023. \url{https://arxiv.org/abs/cs/0309023}
#'
#' Liu, J. S., & Lu, L. Y. Y. (2012). An integrated approach for main path
#' analysis: Development of the Hirsch index as an example. *Journal of the
#' American Society for Information Science and Technology*, **63**(3),
#' 528–542. \doi{10.1002/asi.21692}
#'
#' Liu, J. S., Lu, L. Y. Y., & Ho, M. H.-C. (2019). A few notes on main path
#' analysis. *Scientometrics*, **119**(1), 379–391.
#' \doi{10.1007/s11192-019-03034-x}
#'
#' @examples
#' library(igraph)
#'
#' # Small network with three routes from node 1 to node 5
#' el <- data.frame(
#'   from = c(1, 1, 2, 3, 2, 4),
#'   to   = c(2, 3, 4, 4, 5, 5)
#' )
#' g_w <- traversal_weights(el, method = "SPC")
#'
#' # Global main path, the path with the highest total SPC
#' mp_global <- main_path(g_w, type = "global", weight = "SPC")
#' as_edgelist(mp_global)
#'
#' # Local main path, starting from the highest SPC edge leaving a source
#' mp_local <- main_path(g_w, type = "local", weight = "SPC")
#' as_edgelist(mp_local)
#'
#' # Key-route main paths with 1 and with 3 key routes
#' mp_kr1 <- main_path(g_w, type = "key_route", weight = "SPC", k = 1)
#' mp_kr3 <- main_path(g_w, type = "key_route", weight = "SPC", k = 3)
#' c(k1 = vcount(mp_kr1), k3 = vcount(mp_kr3))
#'
#' # Two routes with exactly the same weight: by default both are kept
#' diamond <- traversal_weights(data.frame(from = c(1, 1, 2, 3),
#'                                         to   = c(2, 3, 4, 4)))
#' ecount(main_path(diamond, type = "global"))                  # both routes
#' ecount(main_path(diamond, type = "global", ties = "first"))  # one route
#'
#' # Local search with a 10% tolerance (same as tolerance 0.1 in Pajek)
#' mp_tol <- main_path(g_w, type = "local", weight = "SPC", threshold = 0.9)
#' as_edgelist(mp_tol)
#'
#' # Local search starting from every source
#' mp_all <- main_path(g_w, type = "local", weight = "SPC",
#'                     start = "all_sources")
#' ecount(mp_all)
#'
#' # Backward local search, from the sinks to the sources
#' mp_back <- main_path(g_w, type = "local", weight = "SPC",
#'                      direction = "backward")
#' as_edgelist(mp_back)
#'
#' # Key-route main path extended with the local rule
#' mp_krl <- main_path(g_w, type = "key_route", weight = "SPC", k = 2,
#'                     search = "local")
#' as_edgelist(mp_krl)
#'
#' @export
main_path <- function(g, type = c("global", "local", "key_route"),
                      weight = NULL, k = 1L, threshold = 1.0,
                      k_range = NULL, ties = c("all", "first"),
                      start = c("max", "all_sources", "all_sinks"),
                      direction = c("forward", "backward"),
                      search = c("global", "local")) {
  if (!inherits(g, "igraph")) {
    rlang::abort("`g` must be an igraph object.  Run traversal_weights() first.")
  }
  type      <- match.arg(type)
  ties      <- match.arg(ties)
  start     <- match.arg(start)
  direction <- match.arg(direction)
  search    <- match.arg(search)
  .check_search_args(type, start, direction, search)
  local     <- type == "local" || (type == "key_route" && search == "local")
  threshold <- .check_threshold(threshold, type, local)

  # Resolve weight attribute ---------------------------------------------------
  weight <- .resolve_weight(g, weight)
  w      <- igraph::edge_attr(g, weight)   # numeric vector, length = E

  # Dispatch -------------------------------------------------------------------
  edge_ids <- switch(
    type,
    global    = .global_main_path(g, w, ties),
    local     = .local_main_path(g, w, threshold, ties, start, direction),
    key_route = if (search == "local")
                  .local_key_route_main_path(g, w, k, threshold, ties, k_range)
                else
                  .key_route_main_path(g, w, k, ties, k_range)
  )

  .sub_edges(g, edge_ids)
}


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

#' @noRd
.resolve_weight <- function(g, weight) {
  available <- c("SPC", "SPLC", "SPNP")
  present   <- available[available %in% igraph::edge_attr_names(g)]

  if (is.null(weight)) {
    if (length(present) == 0L) {
      rlang::abort(
        "No traversal weight found on `g`. Run traversal_weights() first."
      )
    }
    return(present[1L])
  }

  if (!weight %in% igraph::edge_attr_names(g)) {
    rlang::abort(
      paste0("Edge attribute '", weight, "' not found on `g`.")
    )
  }
  weight
}


#' Validate `threshold`; outside the local searches it is ignored with a
#' warning.
#' @noRd
.check_threshold <- function(threshold, type, local = type == "local") {
  threshold <- suppressWarnings(as.numeric(threshold))
  if (length(threshold) != 1L || is.na(threshold) ||
      threshold <= 0 || threshold > 1) {
    rlang::abort("`threshold` must be a number in (0, 1].")
  }
  if (!local && threshold < 1) {
    rlang::warn(paste0(
      "`threshold` only applies to the local searches (type = \"local\", or ",
      "type = \"key_route\" with search = \"local\") and is ignored for the ",
      "global search. ",
      "Use a larger `k` with type = \"key_route\" to widen the main path."
    ))
    threshold <- 1
  }
  threshold
}


#' `direction` belongs to the local search, `search` to the key-route path,
#' and the "all" starts to one direction each.
#' @noRd
.check_search_args <- function(type, start, direction, search) {
  if (direction == "backward" && type != "local") {
    rlang::abort('`direction = "backward"` is only used with type = "local".')
  }
  if (search == "local" && type != "key_route") {
    rlang::abort('`search = "local"` is only used with type = "key_route".')
  }
  if (start == "all_sources" && direction == "backward") {
    rlang::abort('Use start = "all_sinks" (or "max") with direction = "backward".')
  }
  if (start == "all_sinks" && direction == "forward") {
    rlang::abort('start = "all_sinks" is only used with direction = "backward".')
  }
  invisible(TRUE)
}


#' Tolerance used to decide that two weights (or two path totals) are tied:
#' absolute for small values, relative for large ones, where floating-point
#' sums are no longer exact.
#' @noRd
.tie_tol <- function(x) {
  pmax(1e-10, 1e-12 * abs(x))
}


#' Local search.  Forward: start at the highest-weight arc(s) leaving a
#' source (`start = "max"`) or at every source (`"all_sources"`), then at each
#' reached vertex keep the outgoing arcs with weight >= threshold * (best
#' outgoing), or only the first best one when ties = "first" and
#' threshold = 1.  Backward: the same from the sinks, along incoming arcs.
#' @noRd
.local_main_path <- function(g, w, threshold = 1.0, ties = "all",
                             start = "max", direction = "forward") {
  L       <- .dag_layers(g)
  pick    <- .local_pick(w, threshold, ties)
  edge_in <- logical(length(w))
  fwd     <- direction == "forward"
  ends    <- if (fwd) L$sources else L$sinks

  if (start == "max") {
    adj   <- if (fwd) L$out_e else L$in_e
    first <- pick(unlist(adj[ends], use.names = FALSE))
    edge_in[first] <- TRUE
    from  <- if (fwd) L$to_v[first] else L$from_v[first]
  } else {
    from  <- ends
  }
  .local_sweep(L, pick, unique(from), direction, edge_in)
}


#' Local key-route main path: the key routes (as in the global key-route
#' path), each extended forward to a sink and backward to a source by the
#' local rule instead of the best global path.
#' @noRd
.local_key_route_main_path <- function(g, w, k = 1L, threshold = 1.0,
                                       ties = "all", k_range = NULL) {
  L <- .dag_layers(g)
  if (length(w) == 0L) return(integer(0))
  seeds <- .kr_seeds(w, k, ties, k_range)
  pick  <- .local_pick(w, threshold, ties)
  none  <- logical(length(w))
  fw    <- .local_sweep(L, pick, unique(L$to_v[seeds]),   "forward",  none)
  bw    <- .local_sweep(L, pick, unique(L$from_v[seeds]), "backward", none)
  sort(unique(c(seeds, fw, bw)))
}


#' The local choice at one vertex: among `arcs`, those with weight >=
#' threshold * max, or the first best one with ties = "first" and no
#' tolerance.
#' @noRd
.local_pick <- function(w, threshold, ties) {
  function(arcs) {
    if (length(arcs) == 0L) return(integer(0))
    mx <- max(w[arcs])
    if (ties == "first" && threshold >= 1) {
      return(arcs[order(-w[arcs], arcs)][1L])
    }
    arcs[w[arcs] >= threshold * mx - .tie_tol(mx)]
  }
}


#' Greedy sweep from the vertices `from`: forward along outgoing arcs (in
#' topological order) or backward along incoming arcs (in reverse order), so
#' each vertex is decided before the ones it leads to.  Returns the ids of the
#' arcs in `edge_in` plus the ones added.
#' @noRd
.local_sweep <- function(L, pick, from, direction, edge_in) {
  fwd    <- direction == "forward"
  adj    <- if (fwd) L$out_e else L$in_e
  nxt_v  <- if (fwd) L$to_v  else L$from_v
  active <- logical(L$n)
  active[from] <- TRUE
  for (v in order(L$layer_of, decreasing = !fwd)) {
    if (!active[v]) next
    keep <- pick(adj[[v]])
    edge_in[keep]       <- TRUE
    active[nxt_v[keep]] <- TRUE
  }
  which(edge_in)
}


#' Proper backward trace that also tracks the vertex.
#' `prev_e`: integer vector, `prev_e[v]` = edge id leading to `v` (0 = source).
#' `from_v`: integer vector mapping edge id to its from-vertex.
#' @noRd
.trace_path <- function(prev_e, v, from_v = NULL) {
  if (is.null(from_v)) {
    # the path cannot be walked back without the tail of each edge
    return(integer(0))
  }
  edges <- integer(0)
  repeat {
    eid <- prev_e[v]
    if (eid == 0L) break
    edges <- c(eid, edges)
    v <- from_v[eid]
  }
  edges
}


#' Global main path.  ties = "first": the single best path (ties broken by
#' edge id).  ties = "all": every arc on some optimal source-to-sink path,
#' i.e. `dp_fwd[u] + w + dp_bwd[v]` equal to the optimum.
#' @noRd
.global_main_path <- function(g, w, ties = "all") {
  L  <- .dag_layers(g)
  lp <- .longest_paths(L, w)

  best_sink <- L$sinks[which.max(lp$dp_fwd[L$sinks])]
  if (ties == "first") {
    return(.trace_path(lp$pe_fwd, best_sink, L$from_v))
  }

  best    <- lp$dp_fwd[best_sink]
  through <- lp$dp_fwd[L$from_v] + w + lp$dp_bwd[L$to_v]
  as.integer(which(through >= best - .tie_tol(best)))
}


#' Key-route main path (global extension of each key route).
#' @noRd
.key_route_main_path <- function(g, w, k = 1L, ties = "all", k_range = NULL) {
  L  <- .dag_layers(g)
  m  <- length(w)
  if (m == 0L) return(integer(0))
  lp  <- .longest_paths(L, w)
  ord <- order(w, decreasing = TRUE)   # arcs from most to least important

  seeds <- .kr_seeds(w, k, ties, k_range, ord)

  st <- .kr_state(L, lp, w, ties)
  .kr_add(st, seeds, L, lp, ties)
  which(st$edge_in)
}


#' Key-route seeds.
#'  * k_range = c(start, end): the key routes ranked start..end by weight
#'    (Pajek-style slice; a decomposition tool, not the cumulative main path).
#'  * otherwise the top k arcs; with ties = "all", also every arc tied with
#'    the k-th one.
#' @noRd
.kr_seeds <- function(w, k, ties, k_range = NULL,
                      ord = order(w, decreasing = TRUE)) {
  m <- length(w)
  if (!is.null(k_range)) {
    r     <- as.integer(k_range)
    start <- max(1L, min(r)); end <- min(m, max(r))
    return(ord[start:end])
  }
  k <- min(m, max(1L, as.integer(k)))
  if (ties == "all") {
    kth_w <- w[ord[k]]
    return(which(w >= kth_w - .tie_tol(kth_w)))
  }
  ord[seq_len(k)]
}


#' State shared by the key-route extension steps.  For ties = "all" it marks
#' the "tight" arcs, i.e. arcs on an optimal path from a source to their head
#' (tight_in) or from their tail to a sink (tight_out), and keeps track of the
#' vertices whose optimal paths were already added.  For ties = "first" it
#' memoises the single traces.
#' @noRd
.kr_state <- function(L, lp, w, ties) {
  st <- new.env(parent = emptyenv())
  st$edge_in <- logical(length(w))
  if (ties == "all") {
    f_from <- lp$dp_fwd[L$from_v]; f_to <- lp$dp_fwd[L$to_v]
    b_from <- lp$dp_bwd[L$from_v]; b_to <- lp$dp_bwd[L$to_v]
    st$tight_in  <- is.finite(f_from) & f_from + w >= f_to   - .tie_tol(f_to)
    st$tight_out <- is.finite(b_to)   & b_to   + w >= b_from - .tie_tol(b_from)
    st$seen_b <- logical(L$n)
    st$seen_f <- logical(L$n)
  } else {
    st$cb <- new.env(hash = TRUE, parent = emptyenv())
    st$cf <- new.env(hash = TRUE, parent = emptyenv())
  }
  st
}


#' Add key-route seed arcs and their extensions to a source and to a sink.
#' @noRd
.kr_add <- function(st, seeds, L, lp, ties) {
  if (length(seeds) == 0L) return(invisible(st))
  st$edge_in[seeds] <- TRUE
  if (ties == "all") {
    .kr_closure(st, unique(L$from_v[seeds]), L$in_e,  st$tight_in,
                L$from_v, "seen_b")
    .kr_closure(st, unique(L$to_v[seeds]),   L$out_e, st$tight_out,
                L$to_v,   "seen_f")
  } else {
    for (e in seeds) {
      u <- as.character(L$from_v[e]); v <- as.character(L$to_v[e])
      tb <- st$cb[[u]]
      if (is.null(tb)) {
        tb <- .trace_path(lp$pe_fwd, L$from_v[e], L$from_v); st$cb[[u]] <- tb
      }
      tf <- st$cf[[v]]
      if (is.null(tf)) {
        tf <- .trace_fwd(lp$pe_bwd, L$to_v[e], L$to_v); st$cf[[v]] <- tf
      }
      st$edge_in[c(tb, tf)] <- TRUE
    }
  }
  invisible(st)
}


#' Breadth-first closure over tight arcs: from the `frontier` vertices, add
#' every tight arc in `adj` and move to `next_v` of those arcs.  Vertices
#' already in `st[[seen]]` were expanded before, so they are skipped.
#' @noRd
.kr_closure <- function(st, frontier, adj, ok, next_v, seen) {
  vis      <- st[[seen]]
  frontier <- frontier[!vis[frontier]]
  vis[frontier] <- TRUE
  while (length(frontier) > 0L) {
    es <- unlist(adj[frontier], use.names = FALSE)
    es <- es[ok[es]]
    st$edge_in[es] <- TRUE
    nv <- unique(next_v[es])
    nv <- nv[!vis[nv]]
    vis[nv]  <- TRUE
    frontier <- nv
  }
  st[[seen]] <- vis
  invisible(st)
}


#' Key-route main paths for several values of k
#'
#' @description
#' This function computes the key-route main path (global search, the default
#' of [main_path()]) for several values of \code{k} at once. The forward and
#' backward passes that find the best paths don't depend on \code{k}, so we
#' compute them only once, which is much faster than calling [main_path()] in
#' a loop. This is useful for choosing \code{k}:
#' usually we increase \code{k} and look for the point where the number of
#' nodes and arcs stops growing (a plateau).
#'
#' @param g An \code{igraph} DAG with a computed traversal weight (see
#'   [traversal_weights()]).
#' @param weight Character; which traversal weight to use. Defaults to the
#'   first of \code{SPC}, \code{SPLC}, \code{SPNP} found on \code{g}.
#' @param k_values Integer vector with the values of \code{k} to compute.
#' @param threshold Not used for key-route paths. If it is different from
#'   \code{1} it is ignored, with a warning (see [main_path()]).
#' @param return_graphs Logical; if \code{TRUE}, the key-route subgraph for each
#'   \code{k} is also returned, as \code{attr(result, "graphs")} (a list, in
#'   the same order as the rows of the data frame).
#' @param ties Character; \code{"all"} (default) or \code{"first"}, same as in
#'   [main_path()].
#'
#' @return A data frame with columns \code{k}, \code{n_nodes} and
#'   \code{n_arcs}. For each \code{k}, the numbers are the same as
#'   \code{main_path(type = "key_route", k = k)} with the same \code{ties}.
#'
#' @seealso [main_path()]
#'
#' @examples
#' library(igraph)
#' el <- data.frame(from = c(1,1,2,3,2,4), to = c(2,3,4,4,5,5))
#' g  <- traversal_weights(el, method = "SPC")
#'
#' # Size of the key-route main path for k = 1, 2 and 3
#' key_route_sweep(g, weight = "SPC", k_values = c(1, 2, 3))
#'
#' @export
key_route_sweep <- function(g, weight = NULL,
                            k_values = c(1, 10, 20, 30, 40, 50),
                            threshold = 1.0, return_graphs = FALSE,
                            ties = c("all", "first")) {
  if (!inherits(g, "igraph")) {
    rlang::abort("`g` must be an igraph object.  Run traversal_weights() first.")
  }
  ties   <- match.arg(ties)
  .check_threshold(threshold, "key_route")
  weight <- .resolve_weight(g, weight)
  w      <- igraph::edge_attr(g, weight)
  m      <- length(w)

  L  <- .dag_layers(g)
  lp <- .longest_paths(L, w)
  from_v <- L$from_v; to_v <- L$to_v

  ord         <- order(w, decreasing = TRUE)
  sorted_wval <- w[ord]
  k_values    <- sort(unique(as.integer(k_values)))

  n_nodes <- integer(length(k_values))
  n_arcs  <- integer(length(k_values))
  graphs  <- vector("list", length(k_values))
  st      <- .kr_state(L, lp, w, ties)

  pos <- 0L                              # seed arcs added so far (monotone in k)
  for (i in seq_along(k_values)) {
    k <- min(m, max(1L, k_values[i]))
    target <- if (m == 0L) 0L
              else if (ties == "all") {
                bw <- sorted_wval[k]     # k-th largest weight
                sum(sorted_wval >= bw - .tie_tol(bw))
              } else k
    if (target > pos) {
      .kr_add(st, ord[(pos + 1L):target], L, lp, ties)
      pos <- target
    }
    inc_e      <- which(st$edge_in)
    n_arcs[i]  <- length(inc_e)
    n_nodes[i] <- length(unique(c(from_v[inc_e], to_v[inc_e])))
    if (return_graphs) graphs[[i]] <- .sub_edges(g, inc_e)
  }

  res <- data.frame(k = k_values, n_nodes = n_nodes, n_arcs = n_arcs)
  if (return_graphs) attr(res, "graphs") <- graphs
  res
}
