#' Main Path Analysis 
#'
#' @description
#' This function runs the whole Main Path Analysis in one step: it converts
#' the input into an \code{igraph} DAG, computes the traversal weight and
#' extracts the main path(s). It is a wrapper around [traversal_weights()]
#' and [main_path()], so if you need more control over each step (for
#' instance, to compute the weights only once and then try different types of
#' main path), use these two functions separately.
#'
#' @param x An \code{igraph} DAG, or a data frame or matrix where the first
#'   two columns are the edge list (\code{from}, \code{to}).
#' @param type Which main path to extract: \code{"global"} (default),
#'   \code{"local"} or \code{"key_route"}. See [main_path()] for how each one
#'   works.
#' @param weight Which traversal weight to compute and use: \code{"SPC"}
#'   (default), \code{"SPLC"} or \code{"SPNP"}.
#' @param k Integer; number of key routes. Only used for
#'   \code{type = "key_route"}. Defaults to \code{1L}.
#' @param threshold Numeric in \code{(0, 1]}; only used in the local
#'   searches. \code{1} (default) gives the classic local main path and lower
#'   values make it wider, for instance \code{0.95} gives the same path as a
#'   5% tolerance in Pajek. See [main_path()].
#' @param ties Character; \code{"all"} (default) keeps all the tied edges and
#'   paths and \code{"first"} keeps only one of them. See [main_path()].
#' @param start Character; where the local search starts, \code{"max"}
#'   (default), \code{"all_sources"} or \code{"all_sinks"}. See [main_path()].
#' @param direction Character; \code{"forward"} (default) or
#'   \code{"backward"} local search. See [main_path()].
#' @param search Character; \code{"global"} (default) or \code{"local"}
#'   extension of the key routes. See [main_path()].
#' @param normalize Logical; if \code{TRUE}, the weights are normalized as in
#'   Pajek. The main paths are the same. See [traversal_weights()].
#'
#' @return An \code{igraph} subgraph with the main path(s), keeping the
#'   traversal weight as an edge attribute.
#'
#' @seealso [main_path()] for the details of each method and argument,
#'   [traversal_weights()] to compute the weights and [plot_mpa()] to plot
#'   the results.
#'
#' @references
#' Hummon, N. P., & Doreian, P. (1989). Connectivity in a citation network:
#' The development of DNA theory. *Social Networks*, **11**(1), 39–63.
#' \doi{10.1016/0378-8733(89)90017-8}
#'
#' @examples
#' library(igraph)
#'
#' # Small toy citation network
#' el <- data.frame(
#'   from = c(1, 1, 2, 3, 3, 4, 5, 6),
#'   to   = c(2, 3, 4, 4, 5, 6, 6, 7)
#' )
#'
#' # Global main path using SPC
#' mp_global <- mpa(el, type = "global", weight = "SPC")
#' as_edgelist(mp_global)
#'
#' # Local main path, starting from the highest SPC edge leaving a source
#' mp_local <- mpa(el, type = "local", weight = "SPC")
#' as_edgelist(mp_local)
#'
#' # Key-route main path with 2 key routes, this time using SPLC
#' mp_kr <- mpa(el, type = "key_route", weight = "SPLC", k = 2)
#' vcount(mp_kr)
#'
#' # Local search with a 10% tolerance (the path can only get wider)
#' mp_tol <- mpa(el, type = "local", weight = "SPC", threshold = 0.9)
#' c(classic = ecount(mp_local), tolerance = ecount(mp_tol))
#'
#' @export
mpa <- function(x,
                type      = c("global", "local", "key_route"),
                weight    = c("SPC", "SPLC", "SPNP"),
                k         = 1L,
                threshold = 1.0,
                ties      = c("all", "first"),
                start     = c("max", "all_sources", "all_sinks"),
                direction = c("forward", "backward"),
                search    = c("global", "local"),
                normalize = FALSE) {
  type      <- match.arg(type)
  weight    <- match.arg(weight)
  ties      <- match.arg(ties)
  start     <- match.arg(start)
  direction <- match.arg(direction)
  search    <- match.arg(search)

  g  <- traversal_weights(x, method = weight, normalize = normalize)
  main_path(g, type = type, weight = weight, k = k, threshold = threshold,
            ties = ties, start = start, direction = direction,
            search = search)
}


#' Package-level documentation
#' @keywords internal
"_PACKAGE"
