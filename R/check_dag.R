#' Check DAG structure
#'
#' @description
#' Verifies if a directed graph is also a directed acyclic graph (DAG). If cycles
#' exist in the network, the function identifies back-edges - edges that point back to ancestor nodes under a DFS (depth-first 
#' search) - responsible for the cycles, and reports
#' them, so the user can correct or verify the underlying network data in detail. 
#'
#' Cycles in citation or patent networks typically indicate data errors,
#' self-citations, or mutual-citation pairs. Silently dropping edges should be
#' avoided, as it distorts the network topology. Best course of action is to review and correct the source
#' data before proceeding.
#'
#' In large networks the DFS can flag many more edges than the ones that are
#' actually wrong, because which edge closes a cycle depends on the order the
#' nodes are visited. With \code{method = "eades"} the function reports
#' instead the much shorter list of edges that [remove_cycles()] would remove.
#' Be careful, though: neither list tells you which citations are wrong in the
#' data, they are only sets of edges whose removal breaks all the cycles. If
#' you have the publication dates, the edges going against time (an older
#' document citing a newer one) are the first ones to check.
#'
#' @param x An \code{igraph} object or a data frame / matrix with edge-list
#'   columns (\code{from}, \code{to}).
#' @param verbose Logical. If \code{TRUE} (default), print a summary of the
#'   check result to the console (at most ten edges are printed, the full list
#'   is in the result).
#' @param method Character; how the cycle-creating edges are found:
#'   \code{"dfs"} (default), the DFS back-edges described above, or
#'   \code{"eades"}, the minimal set used by [remove_cycles()].
#'
#' @return A list with elements:
#' \describe{
#'   \item{\code{is_dag}}{Logical; \code{TRUE} if the graph is a valid DAG.}
#'   \item{\code{cycle_edges}}{An edgelist data frame, with columns \code{from} and
#'     \code{to}, listing the edges that create cycles, or \code{NULL} if
#'     the graph is a DAG.}
#'   \item{\code{n_cycle_edges}}{Integer; number of cycle-creating edges.}
#' }
#'
#' @examples
#' library(igraph)
#'
#' # Clean DAG — should pass
#' el_clean <- data.frame(from = c(1, 2, 3), to = c(2, 3, 4))
#' check_dag(el_clean)
#'
#' # Graph with a cycle: 1->2->3->1
#' el_cycle <- data.frame(
#'   from = c(1, 2, 3, 3),
#'   to   = c(2, 3, 1, 4)
#' )
#' result <- check_dag(el_cycle)
#' result$is_dag       # FALSE
#' result$cycle_edges  # the cycle edge(s) — fix these in your source data
#'
#' # Shorter list of edges to check, the same ones remove_cycles() would drop
#' check_dag(el_cycle, method = "eades")$cycle_edges
#'
#' @export
check_dag <- function(x, verbose = TRUE, method = c("dfs", "eades")) {

  method <- match.arg(method)

  # Coerce to igraph
  if (inherits(x, "igraph")) {
    g <- x
  } else if (is.data.frame(x) || is.matrix(x)) {
    g <- igraph::graph_from_data_frame(as.data.frame(x), directed = TRUE)
  } else {
    rlang::abort(paste0(
      "`x` must be an igraph object or a data frame / matrix, ",
      "not <", class(x)[1L], ">."
    ))
  }

  if (!igraph::is_directed(g)) {
    rlang::abort("The graph must be directed.")
  }

  # ── Fast path: already a DAG ───────────────────────────────────────────────
  if (igraph::is_dag(g)) {
    result <- list(is_dag = TRUE, cycle_edges = NULL, n_cycle_edges = 0L)
    if (verbose) message("The graph is a valid DAG (no cycles detected).")
    return(result)
  }

  # ── Detect back-edges via DFS (depth-first search), or the minimal set ─────
  back_edges <- switch(method,
    dfs   = .find_back_edges(g),
    eades = sort(as.integer(.minimal_feedback_arcs(g)))
  )

  el      <- igraph::as_edgelist(g, names = TRUE)
  back_df <- data.frame(
    from = el[back_edges, 1L],
    to   = el[back_edges, 2L],
    stringsAsFactors = FALSE
  )

  result <- list(
    is_dag        = FALSE,
    cycle_edges   = back_df,
    n_cycle_edges = nrow(back_df)
  )

  if (verbose) {
    n_show <- min(10L, nrow(back_df))
    message(sprintf(
      "The graph contains %d cycle-creating edge(s) (method = \"%s\"):\n%s%s\n  Correct these in your data before proceeding.%s",
      nrow(back_df), method,
      paste0("  ", back_df$from[seq_len(n_show)], " -> ",
             back_df$to[seq_len(n_show)], collapse = "\n"),
      if (nrow(back_df) > n_show)
        sprintf("\n  ... and %d more; see $cycle_edges.", nrow(back_df) - n_show)
      else "",
      if (method == "dfs" && nrow(back_df) > n_show)
        "\n  method = \"eades\" usually gives a much shorter list."
      else ""
    ))
  }

  result
}


# ── Internal: DFS-based back-edge detection ──────────────────────────────────

#' Identify back-edges.
#' Returns integer vector of edge IDs.
#' @noRd
.find_back_edges <- function(g) {
  n        <- igraph::vcount(g)
  el       <- igraph::as_edgelist(g, names = FALSE)
  from_v   <- el[, 1L]
  to_v     <- el[, 2L]

  # Build adjacency list: successors per vertex
  adj <- vector("list", n)
  for (v in seq_len(n)) adj[[v]] <- integer(0)
  # Also store which edge id corresponds to each (u,v)
  edge_of  <- vector("list", n)
  for (v in seq_len(n)) edge_of[[v]] <- list()

  for (eid in seq_len(nrow(el))) {
    u <- from_v[eid]
    v <- to_v[eid]
    adj[[u]]    <- c(adj[[u]], v)
    edge_of[[u]] <- c(edge_of[[u]], list(c(v, eid)))
  }

  # DFS: colour = 0 (white/unvisited), 1 (grey/in stack), 2 (black/done)
  colour     <- integer(n)
  back_eids  <- integer(0)

  dfs_stack <- vector("list", 0)  # stack of (vertex, iterator_index)

  for (start in seq_len(n)) {
    if (colour[start] != 0L) next
    # Push start
    colour[start] <- 1L
    dfs_stack <- c(dfs_stack, list(list(v = start, i = 1L)))

    while (length(dfs_stack) > 0L) {
      top   <- dfs_stack[[length(dfs_stack)]]
      v     <- top$v
      nbrs  <- edge_of[[v]]

      if (top$i > length(nbrs)) {
        # All neighbours processed
        colour[v] <- 2L
        dfs_stack <- dfs_stack[-length(dfs_stack)]
      } else {
        # Update iterator
        dfs_stack[[length(dfs_stack)]]$i <- top$i + 1L
        pair <- nbrs[[top$i]]
        w    <- pair[1L]
        eid  <- pair[2L]

        if (colour[w] == 1L) {
          # Back edge found
          back_eids <- c(back_eids, eid)
        } else if (colour[w] == 0L) {
          colour[w] <- 1L
          dfs_stack <- c(dfs_stack, list(list(v = w, i = 1L)))
        }
        # colour[w] == 2 → cross/forward edge, ignore
      }
    }
  }

  unique(back_eids)
}
