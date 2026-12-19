#' Remove cycles to obtain a DAG
#'
#' @description
#' This function deletes a set of edges from a directed graph so that the
#' result is a directed acyclic graph (DAG), which can then be used in
#' [traversal_weights()]. Use it when [check_dag()] finds cycles that can't
#' be corrected in the source data.
#'
#' There are two methods:
#'
#' * \code{"eades"} (default) runs the heuristic of Eades, Lin and Smyth
#'   (1993) ([igraph::feedback_arc_set()] with \code{algo = "approx_eades"})
#'   in each strongly connected component, and then puts back every removed
#'   edge that doesn't close a cycle. This way the set of removed edges is
#'   *minimal*: none of them can be put back without creating a cycle.
#' * \code{"dfs"} removes the back-edges found by a DFS (depth-first search),
#'   which are exactly the edges listed in \code{check_dag(x)$cycle_edges}.
#'
#' Neither of them guarantees the *minimum* number of removed edges (finding
#' it is an NP-hard problem). In citation networks, however, \code{"eades"}
#' usually removes several times fewer edges than \code{"dfs"}, whose result
#' also depends on the order in which the vertices are visited.
#'
#' Cycles in citation and patent data usually come from data errors, mutual
#' citations between documents published around the same time or
#' self-citations. If you have the publication dates, removing the edges that
#' go against time (an older document citing a newer one) is often a better
#' correction than any rule based only on the network structure, so we
#' recommend checking the removed edges before using the result.
#'
#' @param x An \code{igraph} object, or a data frame or matrix with the edge
#'   list (\code{from}, \code{to}). The other columns of a data frame are kept
#'   as edge attributes.
#' @param method Character; \code{"eades"} (default) or \code{"dfs"} (see
#'   Description).
#' @param verbose Logical. If \code{TRUE} (default), prints how many edges
#'   were removed and shows up to ten of them.
#'
#' @return The input as a directed acyclic \code{igraph} object, without the
#'   removed edges and keeping all vertex and edge attributes. The removed
#'   edges are saved as a data frame (columns \code{from} and \code{to}) in
#'   \code{attr(result, "removed_edges")}, with zero rows if the input was
#'   already a DAG.
#'
#' @seealso [check_dag()] to find the cycles without changing the graph.
#'
#' @references
#' Eades, P., Lin, X., & Smyth, W. F. (1993). A fast and effective heuristic
#' for the feedback arc set problem. *Information Processing Letters*,
#' **47**(6), 319–323. \doi{10.1016/0020-0190(93)90079-O}
#'
#' @examples
#' # 1 -> 2 -> 3 -> 1 is a cycle, and 3 -> 4 is not part of it
#' el <- data.frame(from = c(1, 2, 3, 3), to = c(2, 3, 1, 4))
#' g  <- remove_cycles(el)
#' igraph::is_dag(g)
#' attr(g, "removed_edges")
#'
#' # The result can be used directly in the next steps
#' mp <- main_path(traversal_weights(g), type = "global")
#'
#' # With "dfs", the removed edges are the same ones check_dag() reports
#' check_dag(el, verbose = FALSE)$cycle_edges
#' attr(remove_cycles(el, method = "dfs", verbose = FALSE), "removed_edges")
#'
#' @export
remove_cycles <- function(x, method = c("eades", "dfs"), verbose = TRUE) {

  method <- match.arg(method)

  if (inherits(x, "igraph")) {
    g <- x
  } else if (is.data.frame(x) || is.matrix(x)) {
    df <- as.data.frame(x)
    if (ncol(df) < 2L) {
      rlang::abort("`x` must have at least two columns (from, to).")
    }
    g <- igraph::graph_from_data_frame(df, directed = TRUE)
  } else {
    rlang::abort(paste0(
      "`x` must be an igraph object or a data frame / matrix, ",
      "not <", class(x)[1L], ">."
    ))
  }

  if (!igraph::is_directed(g)) {
    rlang::abort("The graph must be directed.")
  }

  if (igraph::is_dag(g)) {
    attr(g, "removed_edges") <- data.frame(from = character(0),
                                           to   = character(0),
                                           stringsAsFactors = FALSE)
    if (verbose) message("The graph is already a DAG; no arcs removed.")
    return(g)
  }

  removed <- switch(method,
    dfs   = .find_back_edges(g),
    eades = .minimal_feedback_arcs(g)
  )
  removed <- sort(as.integer(removed))

  el <- igraph::as_edgelist(g, names = TRUE)
  removed_df <- data.frame(from = el[removed, 1L], to = el[removed, 2L],
                           stringsAsFactors = FALSE)

  out <- igraph::delete_edges(g, removed)
  attr(out, "removed_edges") <- removed_df

  if (verbose) {
    n_show <- min(10L, nrow(removed_df))
    message(sprintf(
      "Removed %d of %d arcs to break all cycles (method = \"%s\"):\n%s%s",
      nrow(removed_df), igraph::ecount(g), method,
      paste0("  ", removed_df$from[seq_len(n_show)], " -> ",
             removed_df$to[seq_len(n_show)], collapse = "\n"),
      if (nrow(removed_df) > n_show)
        sprintf("\n  ... and %d more; see attr(<result>, \"removed_edges\").",
                nrow(removed_df) - n_show)
      else ""
    ))
  }

  out
}


# ── Internal: minimal feedback arc set ───────────────────────────────────────

#' Edge ids of a minimal feedback arc set of `g`.  Arcs between different
#' strongly connected components never lie on a cycle, so each non-trivial
#' component is handled on its own: Eades–Lin–Smyth, then .restore_arcs().
#' @keywords internal
#' @noRd
.minimal_feedback_arcs <- function(g) {
  memb   <- igraph::components(g, mode = "strong")$membership
  el     <- igraph::as_edgelist(g, names = FALSE)
  inside <- which(memb[el[, 1L]] == memb[el[, 2L]])   # incl. self-loops
  if (length(inside) == 0L) return(integer(0))

  by_comp <- split(inside, memb[el[inside, 1L]])
  removed <- vector("list", length(by_comp))

  for (i in seq_along(by_comp)) {
    eids <- by_comp[[i]]
    vs   <- sort(unique(c(el[eids, 1L], el[eids, 2L])))
    if (length(vs) == 1L) {           # only self-loops on a single vertex
      removed[[i]] <- eids
      next
    }
    loc <- cbind(match(el[eids, 1L], vs), match(el[eids, 2L], vs))
    sg  <- igraph::make_graph(as.vector(t(loc)), n = length(vs),
                              directed = TRUE)
    fas <- as.integer(igraph::feedback_arc_set(sg, algo = "approx_eades"))
    removed[[i]] <- eids[.restore_arcs(sg, fas)]
  }

  unlist(removed, use.names = FALSE)
}


#' Given a feedback arc set `fas` (edge ids of `g`), put back each arc u -> v
#' for which v cannot reach u once the others are removed.  The graph stays
#' acyclic throughout and the returned subset of `fas` is minimal.
#' @keywords internal
#' @noRd
.restore_arcs <- function(g, fas) {
  if (length(fas) == 0L) return(integer(0))
  el   <- igraph::as_edgelist(g, names = FALSE)
  cur  <- igraph::delete_edges(g, fas)
  keep <- logical(length(fas))
  for (i in seq_along(fas)) {
    u <- el[fas[i], 1L]
    v <- el[fas[i], 2L]
    if (u == v ||
        u %in% as.integer(igraph::subcomponent(cur, v, mode = "out"))) {
      keep[i] <- TRUE
    } else {
      cur <- igraph::add_edges(cur, c(u, v))
    }
  }
  fas[keep]
}
