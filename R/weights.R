#' Compute traversal weights for the edges of a citation DAG
#'
#' @description
#' This function computes the traversal weights used in Main Path Analysis
#' for every edge of a directed acyclic graph (DAG). Three weights are
#' available:
#'
#' * **SPC** (*Search Path Count*): number of paths from a source to a sink
#'   that go through the edge. Proposed by Batagelj (2003).
#' * **SPLC** (*Search Path Link Count*): for an edge \eqn{(i \to j)}, number
#'   of paths through the edge that start at any ancestor of \eqn{i} (or at
#'   \eqn{i} itself) and end at a sink. Proposed by Hummon and Doreian (1989).
#' * **SPNP** (*Search Path Node Pair*): for an edge \eqn{(i \to j)}, number
#'   of paths through the edge that start at any ancestor of \eqn{i} (or at
#'   \eqn{i}) and end at any descendant of \eqn{j} (or at \eqn{j}). Also
#'   proposed by Hummon and Doreian (1989).
#'
#' In formulas:
#' \deqn{SPC(i \to j)  = f(i) \cdot b(j)}
#' \deqn{SPLC(i \to j) = f_a(i) \cdot b(j)}
#' \deqn{SPNP(i \to j) = f_a(i) \cdot b_a(j)}
#' where \eqn{f(i)} is the number of paths from the sources to \eqn{i},
#' \eqn{f_a(i) = 1 + \sum_{u \to i} f_a(u)} counts the paths that start at
#' any ancestor of \eqn{i} (\eqn{i} included), \eqn{b(j)} is the number of
#' paths from \eqn{j} to the sinks and
#' \eqn{b_a(j) = 1 + \sum_{j \to w} b_a(w)}.
#'
#' We compute the three weights with one forward and one backward pass over
#' the topological order of the network, so the computation time grows
#' linearly with the size of the network, \eqn{O(V + E)}. Be careful when
#' comparing the values with Pajek: Pajek normalizes the weights (it divides
#' them by a total for the whole network), so its values differ from ours by
#' a constant factor. The ranking of the edges is the same, and so are the
#' main paths. If you want the same values as Pajek, use
#' \code{normalize = TRUE}.
#'
#' ## Large networks
#'
#' The number of paths grows very fast with the size of the network, and in
#' large or dense citation networks it can go above 1e308, the largest number
#' R can store. In this case the function computes the weights on a log scale
#' and returns them normalized, with a warning. Since dividing all the
#' weights by the same number doesn't change their ranking, the main paths are
#' the same. Isolated nodes are not a problem, they don't change the weights
#' or the main paths.
#'
#' @param x An \code{igraph} DAG, or a data frame or matrix where the first
#'   two columns are the edge list (\code{from}, \code{to}). The other columns
#'   are kept as edge attributes.
#' @param method Character vector with one or more of \code{"SPC"},
#'   \code{"SPLC"} and \code{"SPNP"}, or \code{"all"} (default) for the three
#'   of them. Upper and lower case both work.
#' @param normalize Logical. If \code{FALSE} (default), the weights are the
#'   numbers of paths. If \code{TRUE}, they are divided by the total number of
#'   paths, as Pajek does (SPC by the number of source-to-sink paths, SPLC and
#'   SPNP by their own totals; isolated nodes are left out), which gives the
#'   same values as Pajek.
#'
#' @return The network as an \code{igraph} object, with the weights added as
#'   edge attributes (\code{SPC}, \code{SPLC}, \code{SPNP}). When the weights
#'   are normalized, the graph attribute \code{mpaR_normalized} is
#'   \code{TRUE}.
#'
#' @references
#' Hummon, N. P., & Doreian, P. (1989). Connectivity in a citation network:
#' The development of DNA theory. *Social Networks*, **11**(1), 39–63.
#' \doi{10.1016/0378-8733(89)90017-8}
#'
#' Batagelj, V. (2003). Efficient algorithms for citation network analysis.
#' arXiv preprint cs/0309023. \url{https://arxiv.org/abs/cs/0309023}
#'
#' @examples
#' library(igraph)
#'
#' # Small citation network: 1 -> 2, then 2 -> 3 -> 5 and 2 -> 4 -> 5
#' el <- data.frame(
#'   from = c(1, 2, 2, 3, 4),
#'   to   = c(2, 3, 4, 5, 5)
#' )
#' g_w <- traversal_weights(el)
#'
#' # Edge 1 -> 2 is on both paths from the source to the sink, so its SPC is 2
#' igraph::as_data_frame(g_w)
#'
#' # Computing only SPLC
#' E(traversal_weights(el, method = "SPLC"))$SPLC
#'
#' # Normalized as in Pajek (SPC divided by the 2 source-to-sink paths)
#' E(traversal_weights(el, method = "SPC", normalize = TRUE))$SPC
#'
#' @export
traversal_weights <- function(x, method = "all", normalize = FALSE) {
  g <- .to_dag(x)

  method <- toupper(method)
  if ("ALL" %in% method) method <- c("SPC", "SPLC", "SPNP")
  method <- match.arg(method, c("SPC", "SPLC", "SPNP"), several.ok = TRUE)
  .check_flag(normalize, "normalize")

  # Edge scores, from the forward/backward path counts (see .path_counts()):
  #   SPC (i->j)  = f[i]  * b[j]
  #   SPLC(i->j)  = fa[i] * b[j]
  #   SPNP(i->j)  = fa[i] * ba[j]
  # .traversal_values() also normalizes them, and falls back to a log scale
  # when the counts are too large for a double.
  vals <- .traversal_values(g, method, normalize, level = "edge")
  for (m in method) g <- igraph::set_edge_attr(g, m, value = vals[[m]])
  if (attr(vals, "normalized")) {
    g <- igraph::set_graph_attr(g, "mpaR_normalized", TRUE)
  }

  g
}


#' Check a single TRUE/FALSE argument.
#' @keywords internal
#' @noRd
.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    rlang::abort(paste0("`", name, "` must be TRUE or FALSE."))
  }
  invisible(x)
}
