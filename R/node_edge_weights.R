#' Table of edge traversal weights
#'
#' @description
#' This function computes the SPC, SPLC and/or SPNP traversal weights for
#' every edge of a DAG (with [traversal_weights()]) and returns them as a data
#' frame instead of a graph, which is more practical for sorting, merging
#' with other data or exporting (to a csv file, for instance).
#'
#' @param x An \code{igraph} DAG, or a data frame or matrix where the first
#'   two columns are the edge list (\code{from}, \code{to}).
#' @param method Character vector with one or more of \code{"SPC"},
#'   \code{"SPLC"} and \code{"SPNP"}, or \code{"all"} (default) for the three
#'   of them. Upper and lower case both work.
#' @param normalize Logical; if \code{TRUE}, the weights are divided by the
#'   total number of paths, as in [traversal_weights()].
#'
#' @return A data frame with the columns \code{from} and \code{to}, and one
#'   column for each weight computed (\code{SPC}, \code{SPLC}, \code{SPNP}).
#'
#' @seealso [traversal_weights()] to add the weights to the graph itself and
#'   [node_weights()] for the same weights computed for the nodes.
#'
#' @references
#' Hummon, N. P., & Doreian, P. (1989). Connectivity in a citation network:
#' The development of DNA theory. *Social Networks*, **11**(1), 39–63.
#' \doi{10.1016/0378-8733(89)90017-8}
#'
#' @examples
#' el <- data.frame(
#'   from = c(1, 2, 2, 3, 4),
#'   to   = c(2, 3, 4, 5, 5)
#' )
#' edge_weights(el)
#'
#' # Only SPC, sorted from the most to the least traversed edge
#' w <- edge_weights(el, method = "SPC")
#' w[order(w$SPC, decreasing = TRUE), ]
#'
#' @export
edge_weights <- function(x, method = "all", normalize = FALSE) {
  g <- traversal_weights(x, method = method, normalize = normalize)

  method <- toupper(method)
  if ("ALL" %in% method) method <- c("SPC", "SPLC", "SPNP")
  method <- match.arg(method, c("SPC", "SPLC", "SPNP"), several.ok = TRUE)

  el <- igraph::as_edgelist(g, names = TRUE)

  out <- data.frame(
    from = el[, 1L],
    to   = el[, 2L],
    stringsAsFactors = FALSE
  )

  for (m in method) {
    out[[m]] <- igraph::edge_attr(g, m)
  }

  out
}


#' Table of node traversal weights
#'
#' @description
#' This function computes the node version of the SPC, SPLC and SPNP
#' traversal weights, that is, the number of search paths that go
#' **through** each node instead of through an edge. We use the same forward
#' and backward path counts described in [traversal_weights()] (\eqn{f(v)},
#' \eqn{f_a(v)}, \eqn{b(v)} and \eqn{b_a(v)}), and the node weights are:
#' \deqn{SPC(v)  = f(v)   \cdot b(v)}
#' \deqn{SPLC(v) = f_a(v) \cdot b(v)}
#' \deqn{SPNP(v) = f_a(v) \cdot b_a(v)}
#'
#' This is basically the edge formula \eqn{SPC(i \to j) = f(i) \cdot b(j)}
#' applied to a single node (with \eqn{i = j = v}), so it counts every
#' source-to-sink path that goes through \eqn{v}, no matter which edges it
#' uses to arrive or to leave. Apart from Pajek's normalization, these are the
#' same node weights Pajek saves in the vector it creates along with the
#' weighted network. They are useful, for instance, to rank the documents by
#' importance or to set the size of the nodes in a plot.
#'
#' @param x An \code{igraph} DAG, or a data frame or matrix where the first
#'   two columns are the edge list (\code{from}, \code{to}).
#' @param method Character vector with one or more of \code{"SPC"},
#'   \code{"SPLC"} and \code{"SPNP"}, or \code{"all"} (default) for the three
#'   of them. Upper and lower case both work.
#' @param normalize Logical; if \code{TRUE}, the weights are divided by the
#'   total number of paths, as in [traversal_weights()].
#'
#' @return A data frame with a \code{name} column and one column for each
#'   weight computed (\code{SPC}, \code{SPLC}, \code{SPNP}).
#'
#' @seealso [edge_weights()] for the same weights computed for the edges and
#'   [traversal_weights()] for how they are computed.
#'
#' @references
#' Hummon, N. P., & Doreian, P. (1989). Connectivity in a citation network:
#' The development of DNA theory. *Social Networks*, **11**(1), 39–63.
#' \doi{10.1016/0378-8733(89)90017-8}
#'
#' @examples
#' el <- data.frame(
#'   from = c(1, 2, 2, 3, 4),
#'   to   = c(2, 3, 4, 5, 5)
#' )
#' node_weights(el)
#'
#' # Nodes 1, 2 and 5 are on both source-to-sink paths, so their SPC is 2
#' node_weights(el, method = "SPC")
#'
#' @export
node_weights <- function(x, method = "all", normalize = FALSE) {
  g <- .to_dag(x)

  method <- toupper(method)
  if ("ALL" %in% method) method <- c("SPC", "SPLC", "SPNP")
  method <- match.arg(method, c("SPC", "SPLC", "SPNP"), several.ok = TRUE)

  .check_flag(normalize, "normalize")
  vals <- .traversal_values(g, method, normalize, level = "node")

  out <- data.frame(
    name = igraph::V(g)$name,
    stringsAsFactors = FALSE
  )
  for (m in method) out[[m]] <- vals[[m]]

  out
}
