#' Converts input igraph object or edgelist dataframe to an igraph DAG, attaching a standardised vertex name attribute.
#'
#' Accepts either an \pkg{igraph} graph object or a data frame with at least two
#' columns (first two columns = \code{from}, \code{to}).  Additional columns are
#' treated as edge attributes.
#'
#' @param x An \code{igraph} object or a data frame / matrix.
#' @param directed Logical; force directed graph when coercing from data frame.
#' @return A directed \code{igraph} object whose vertices carry a
#'   \code{"name"} attribute.
#' @keywords internal
#' @noRd
.to_dag <- function(x, directed = TRUE) {
  if (inherits(x, "igraph")) {
    g <- x
  } else if (is.data.frame(x) || is.matrix(x)) {
    df <- as.data.frame(x)
    if (ncol(df) < 2L) {
      rlang::abort("`x` must have at least two columns (from, to).")
    }
    g <- igraph::graph_from_data_frame(df, directed = directed)
  } else {
    rlang::abort(
      paste0(
        "`x` must be an igraph object or a data frame / matrix, ",
        "not <", class(x)[1L], ">."
      )
    )
  }

  if (!igraph::is_directed(g)) {
    rlang::abort("The graph must be directed.")
  }
  if (!igraph::is_dag(g)) {
    rlang::abort(
      "The graph must be a directed acyclic graph (DAG). ",
      "Check for cycles with `igraph::is_dag()`."
    )
  }

  # Ensure vertex names exist
  if (is.null(igraph::V(g)$name)) {
    igraph::V(g)$name <- as.character(seq_len(igraph::vcount(g)))
  }

  g
}


#' Return a topological ordering of vertex indices (1-based).
#' @keywords internal
#' @noRd
.topo_order <- function(g) {
  igraph::topo_sort(g, mode = "out")
}


#' Identify source vertices (in-degree 0) and sink vertices (out-degree 0).
#' Returns a list with integer vectors \code{sources} and \code{sinks}.
#' @keywords internal
#' @noRd
.sources_sinks <- function(g) {
  indeg  <- igraph::degree(g, mode = "in")
  outdeg <- igraph::degree(g, mode = "out")
  list(
    sources = which(indeg  == 0L),
    sinks   = which(outdeg == 0L)
  )
}


#' Compute the forward/backward path-count vectors shared by
#' \code{traversal_weights()}, \code{edge_weights()}, and \code{node_weights()}.
#'
#' \code{f[v]}  = # paths from any global source to \code{v}.
#' \code{fa[v]} = 1 + sum of fa over predecessors of v; paths from any ancestor
#'   of \code{v} (including \code{v} itself).
#' \code{b[v]}  = # paths from \code{v} to any global sink.
#' \code{ba[v]} = 1 + sum of ba over successors of v; paths from \code{v} to any
#'   descendant (including \code{v} itself).
#'
#' @param g An \code{igraph} DAG (already validated by \code{.to_dag()}).
#' @return A list with numeric vectors \code{f}, \code{fa}, \code{b}, \code{ba},
#'   each indexed by vertex id.
#' @keywords internal
#' @noRd
.path_counts <- function(g) {
  L      <- .dag_layers(g)
  n      <- L$n
  from_v <- L$from_v
  to_v   <- L$to_v

  # Forward pass: f (paths from sources), fa (paths from ancestors incl. self)
  f  <- numeric(n); fa <- numeric(n)
  f[L$sources] <- 1.0; fa[L$sources] <- 1.0
  for (lay in seq_len(L$maxlayer)) {
    vs <- L$by_layer[[lay + 1L]]
    es <- unlist(L$in_e[vs], use.names = FALSE)
    if (length(es) == 0L) next
    tv  <- to_v[es]; fv <- from_v[es]
    ag  <- rowsum(cbind(f[fv], fa[fv]), group = tv, reorder = FALSE)
    idx <- as.integer(rownames(ag))
    f[idx]  <- ag[, 1L]
    fa[idx] <- 1.0 + ag[, 2L]
  }

  # Backward pass: b (paths to sinks), ba (paths to descendants incl. self)
  b  <- numeric(n); ba <- numeric(n)
  b[L$sinks] <- 1.0; ba[L$sinks] <- 1.0
  if (L$maxlayer >= 1L) for (lay in (L$maxlayer - 1L):0L) {
    vs <- L$by_layer[[lay + 1L]]
    es <- unlist(L$out_e[vs], use.names = FALSE)
    if (length(es) == 0L) next
    fv  <- from_v[es]; tv <- to_v[es]
    ag  <- rowsum(cbind(b[tv], ba[tv]), group = fv, reorder = FALSE)
    idx <- as.integer(rownames(ag))
    b[idx]  <- ag[, 1L]
    ba[idx] <- 1.0 + ag[, 2L]
  }

  list(f = f, fa = fa, b = b, ba = ba)
}


#' Same as .path_counts(), on a natural-log scale, for networks where the
#' number of paths does not fit in a double (above ~1e308).  Every vertex of a
#' DAG is reached from a source and reaches a sink, so all logs are finite.
#' @keywords internal
#' @noRd
.path_counts_log <- function(g) {
  L      <- .dag_layers(g)
  n      <- L$n
  from_v <- L$from_v
  to_v   <- L$to_v

  lf <- numeric(n); lfa <- numeric(n)          # log(1) = 0 at the sources
  for (lay in seq_len(L$maxlayer)) {
    es <- unlist(L$in_e[L$by_layer[[lay + 1L]]], use.names = FALSE)
    if (length(es) == 0L) next
    a <- .group_lse(lf[from_v[es]],  to_v[es])
    lf[a$idx]  <- a$val
    a <- .group_lse(lfa[from_v[es]], to_v[es])
    lfa[a$idx] <- a$val + log1p(exp(-a$val))   # log(1 + sum)
  }

  lb <- numeric(n); lba <- numeric(n)          # log(1) = 0 at the sinks
  if (L$maxlayer >= 1L) for (lay in (L$maxlayer - 1L):0L) {
    es <- unlist(L$out_e[L$by_layer[[lay + 1L]]], use.names = FALSE)
    if (length(es) == 0L) next
    a <- .group_lse(lb[to_v[es]],  from_v[es])
    lb[a$idx]  <- a$val
    a <- .group_lse(lba[to_v[es]], from_v[es])
    lba[a$idx] <- a$val + log1p(exp(-a$val))
  }

  list(f = lf, fa = lfa, b = lb, ba = lba)
}


#' log(sum(exp(x))) within each group of `grp`.  Returns the groups (`idx`)
#' and their values (`val`).
#' @keywords internal
#' @noRd
.group_lse <- function(x, grp) {
  o     <- order(grp, -x)
  grp   <- grp[o]; x <- x[o]
  first <- !duplicated(grp)
  mx    <- x[first]
  gid   <- cumsum(first)
  s     <- rowsum(exp(x - mx[gid]), gid, reorder = FALSE)[, 1L]
  list(idx = grp[first], val = mx + log(s))
}


#' log(sum(exp(x))) of a vector.
#' @keywords internal
#' @noRd
.lse <- function(x) {
  if (length(x) == 0L) return(-Inf)
  mx <- max(x)
  mx + log(sum(exp(x - mx)))
}


#' SPC / SPLC / SPNP values for the arcs (level = "edge") or the vertices
#' (level = "node") of a DAG.
#'
#' Raw path counts by default.  With normalize = TRUE they are divided by the
#' totals Pajek uses, leaving isolated vertices out: SPC by the number of
#' source-to-sink paths, SPLC by sum_v b(v) + 1 and SPNP by sum_v fa(v) + 1.
#' When the raw counts overflow a double, the values are
#' computed on a log scale and returned normalised, with a warning.
#' @return list of numeric vectors named by `method`, with attribute
#'   "normalized" (logical).
#' @keywords internal
#' @noRd
.traversal_values <- function(g, method, normalize = FALSE, level = "edge") {
  n    <- igraph::vcount(g)
  el   <- igraph::as_edgelist(g, names = FALSE)
  from <- as.integer(el[, 1L]); to <- as.integer(el[, 2L])
  if (level == "edge") { i <- from; j <- to } else { i <- j <- seq_len(n) }

  combine <- function(pc, op) {
    out <- list(SPC  = op(pc$f[i],  pc$b[j]),
                SPLC = op(pc$fa[i], pc$b[j]),
                SPNP = op(pc$fa[i], pc$ba[j]))
    out[method]
  }

  pc  <- .path_counts(g)
  out <- combine(pc, `*`)
  overflow <- !all(is.finite(unlist(out, use.names = FALSE)))
  if (!normalize && !overflow) {
    attr(out, "normalized") <- FALSE
    return(out)
  }

  outdeg <- tabulate(from, n)
  live   <- (outdeg + tabulate(to, n)) > 0L     # isolated vertices left out
  sinks  <- live & outdeg == 0L

  if (!overflow) {
    tot <- c(SPC  = sum(pc$f[sinks]),
             SPLC = sum(pc$b[live])  + 1,
             SPNP = sum(pc$fa[live]) + 1)
    tot[tot == 0] <- 1                           # graph without arcs
    for (m in method) out[[m]] <- out[[m]] / tot[[m]]
  } else {
    lp   <- .path_counts_log(g)
    ltot <- c(SPC  = .lse(lp$f[sinks]),
              SPLC = .lse(c(lp$b[live],  0)),
              SPNP = .lse(c(lp$fa[live], 0)))
    lo   <- combine(lp, `+`)
    for (m in method) out[[m]] <- exp(lo[[m]] - ltot[[m]])
    if (!normalize) {
      rlang::warn(paste0(
        "The numbers of paths in this network are too large to be stored ",
        "(above 1e308), so the weights were computed on a log scale and ",
        "normalized, that is, divided by the total number of paths, as Pajek ",
        "does. The main paths are the same. Use normalize = TRUE to get ",
        "normalized weights without this warning."
      ))
    }
  }
  attr(out, "normalized") <- TRUE
  out
}


#' Build the shared DAG structure used by all MPA routines.
#'
#' Constructs edge-id adjacency lists with base-R \code{split()} (one pass, no
#' per-vertex igraph calls) and a longest-path topological layering (Kahn
#' peeling): \code{layer_of[v]} is the length of the longest path from any
#' source to \code{v}.  Because every arc goes from a strictly lower layer to a
#' higher one, all vertices in a layer can be relaxed together, which lets the
#' DP routines run one vectorised step per layer instead of one per vertex.
#' @return list(n, m, from_v, to_v, in_e, out_e, sources, sinks, layer_of,
#'   maxlayer, by_layer), where `by_layer[[l + 1]]` holds the vertices of layer l
#' @keywords internal
#' @noRd
.dag_layers <- function(g) {
  n  <- igraph::vcount(g)
  m  <- igraph::ecount(g)
  el <- igraph::as_edgelist(g, names = FALSE)
  from_v <- as.integer(el[, 1L])
  to_v   <- as.integer(el[, 2L])

  out_e <- split(seq_len(m), factor(from_v, levels = seq_len(n)))
  in_e  <- split(seq_len(m), factor(to_v,   levels = seq_len(n)))
  indeg   <- tabulate(to_v,   nbins = n)
  outdeg  <- tabulate(from_v, nbins = n)
  sources <- which(indeg  == 0L)
  sinks   <- which(outdeg == 0L)

  layer_of  <- integer(n)
  processed <- logical(n)
  remaining <- indeg
  q <- sources; processed[q] <- TRUE
  cur <- 0L
  repeat {
    es <- unlist(out_e[q], use.names = FALSE)
    if (length(es) == 0L) break
    remaining <- remaining - tabulate(to_v[es], nbins = n)
    nxt <- which(remaining == 0L & !processed)
    if (length(nxt) == 0L) break
    cur <- cur + 1L
    layer_of[nxt]  <- cur
    processed[nxt] <- TRUE
    q <- nxt
  }

  by_layer <- split(seq_len(n), factor(layer_of, levels = 0:cur))

  list(n = n, m = m, from_v = from_v, to_v = to_v, in_e = in_e, out_e = out_e,
       sources = sources, sinks = sinks, layer_of = layer_of, maxlayer = cur,
       by_layer = by_layer)
}


#' Forward and backward longest-path DP on a layered DAG.
#'
#' Returns best cumulative weights and predecessor-edge pointers in both
#' directions.  Ties are broken toward the smallest edge id (stable sort), which
#' reproduces the classic single-path trace.
#' @return list(dp_fwd, pe_fwd, dp_bwd, pe_bwd)
#' @keywords internal
#' @noRd
.longest_paths <- function(L, w) {
  n <- L$n; from_v <- L$from_v; to_v <- L$to_v

  dp_fwd <- rep(-Inf, n); pe_fwd <- integer(n); dp_fwd[L$sources] <- 0
  for (lay in seq_len(L$maxlayer)) {
    vs <- L$by_layer[[lay + 1L]]
    es <- unlist(L$in_e[vs], use.names = FALSE)
    if (length(es) == 0L) next
    val <- dp_fwd[from_v[es]] + w[es]; tv <- to_v[es]
    o   <- order(tv, -val); es <- es[o]; tv <- tv[o]; val <- val[o]
    keep <- !duplicated(tv)
    dp_fwd[tv[keep]] <- val[keep]; pe_fwd[tv[keep]] <- es[keep]
  }

  dp_bwd <- rep(-Inf, n); pe_bwd <- integer(n); dp_bwd[L$sinks] <- 0
  if (L$maxlayer >= 1L) for (lay in (L$maxlayer - 1L):0L) {
    vs <- L$by_layer[[lay + 1L]]
    es <- unlist(L$out_e[vs], use.names = FALSE)
    if (length(es) == 0L) next
    val <- dp_bwd[to_v[es]] + w[es]; fv <- from_v[es]
    o   <- order(fv, -val); es <- es[o]; fv <- fv[o]; val <- val[o]
    keep <- !duplicated(fv)
    dp_bwd[fv[keep]] <- val[keep]; pe_bwd[fv[keep]] <- es[keep]
  }

  list(dp_fwd = dp_fwd, pe_fwd = pe_fwd, dp_bwd = dp_bwd, pe_bwd = pe_bwd)
}


#' Trace v -> sink using backward predecessor edges (pe_bwd).
#' @keywords internal
#' @noRd
.trace_fwd <- function(pe_bwd, v, to_v) {
  edges <- integer(0)
  repeat {
    eid <- pe_bwd[v]
    if (eid == 0L) break
    edges <- c(edges, eid)
    v <- to_v[eid]
  }
  edges
}


#' Version-safe edge-induced subgraph (igraph 2.1 renamed the function).
#' @keywords internal
#' @noRd
.sub_edges <- function(g, eids) {
  f <- tryCatch(getExportedValue("igraph", "subgraph_from_edges"),
                error = function(e) NULL)
  if (is.null(f)) f <- getExportedValue("igraph", "subgraph.edges")
  f(g, eids, delete.vertices = TRUE)
}
