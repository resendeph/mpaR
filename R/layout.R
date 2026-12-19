# ── Internal layout helpers shared by plot_mpa() and export_mpa_gexf() ────────
#
# igraph::layout_with_sugiyama() inserts one dummy vertex for every layer an
# arc skips. The helpers below estimate the computation cost
# before calling the Sugiyama function, and provide a layered layout to use
# instead when the estimate is too large and would potentially crash R.


#' Default size budget (vertices + dummy vertices) for a Sugiyama layout.
#' About 2 s for 50,000 nodes; you can override it with options(mpaR.sugiyama_max =).
#' @keywords internal
#' @noRd
.sugiyama_max <- function() {
  getOption("mpaR.sugiyama_max", 50000)
}


#' Size of the layered Sugiyama graph: vertices plus one dummy per
#' skipped layer of the longest-path layering from .dag_layers().  Returns
#' NA for graphs that are not DAGs.
#' @keywords internal
#' @noRd
.sugiyama_size <- function(g) {
  if (!igraph::is_directed(g) || !igraph::is_dag(g)) return(NA_real_)
  L <- .dag_layers(g)
  if (L$m == 0L) return(as.numeric(L$n))
  span <- L$layer_of[L$to_v] - L$layer_of[L$from_v]
  as.numeric(L$n) + sum(pmax(span - 1, 0))
}


#' TRUE if a Sugiyama layout of `g` is within the size threshold.
#' @keywords internal
#' @noRd
.sugiyama_fits <- function(g) {
  size <- .sugiyama_size(g)
  is.na(size) || size <= .sugiyama_max()
}


#' Fast layered layout for a DAG: y is minus the longest-path layer (source nodes at
#' the top), x is the position within the layer after one
#' top-down sweep.  Weak components are laid out side by side.
#' O(V + E); returns a V x 2 matrix.
#' @keywords internal
#' @noRd
.layered_layout <- function(g) {
  n <- igraph::vcount(g)
  if (n == 0L) return(matrix(numeric(0), 0L, 2L))
  if (!igraph::is_dag(g)) {
    rlang::abort("The layered layout requires a directed acyclic graph.")
  }

  L     <- .dag_layers(g)
  layer <- L$layer_of
  comp  <- igraph::components(g, mode = "weak")$membership
  ncomp <- max(comp)

  key   <- numeric(n)   # sort key within a layer (barycentre of predecessors)
  pos   <- numeric(n)   # centred position within (component, layer)
  width <- integer(ncomp)

  for (lay in 0:L$maxlayer) {
    vs <- which(layer == lay)
    if (length(vs) == 0L) next
    if (lay == 0L) {
      key[vs] <- vs
    } else {
      # every vertex above layer 0 has at least one predecessor
      es  <- unlist(L$in_e[vs], use.names = FALSE)
      tv  <- L$to_v[es]
      ag  <- rowsum(pos[L$from_v[es]], group = tv, reorder = FALSE)
      idx <- as.integer(rownames(ag))
      key[idx] <- ag[, 1L] / tabulate(tv, nbins = n)[idx]
    }
    o     <- vs[order(comp[vs], key[vs], vs)]
    grp   <- comp[o]
    rk    <- seq_along(o) - match(grp, grp) + 1L
    tc    <- tabulate(grp, nbins = ncomp)
    pos[o] <- rk - (tc[grp] + 1) / 2
    width  <- pmax(width, tc)
  }

  # Place components side by side, one unit apart
  span   <- pmax(width, 1L) + 1
  centre <- cumsum(span) - span / 2
  cbind(pos + centre[comp], -layer)
}


#' Lay out `g` with Sugiyama when it fits the threshold (or forced), else
#' with the layered layout.  `method` is "auto", "sugiyama" or "layered".
#' @keywords internal
#' @noRd
.auto_layout <- function(g, method = "auto", caller = "plot_mpa") {
  if (method == "layered") return(.layered_layout(g))
  if (method == "sugiyama") return(igraph::layout_with_sugiyama(g)$layout)

  size <- .sugiyama_size(g)
  if (is.na(size) || size <= .sugiyama_max()) {
    return(igraph::layout_with_sugiyama(g)$layout)
  }
  message(sprintf(paste0(
    "%s(): graph too large for a Sugiyama layout (%s vertices incl. dummies;",
    " limit %s). Using a fast layered layout instead.\n",
    "  Pass `layout_method = \"sugiyama\"` to force it, or supply `layout`."),
    caller, formatC(size, format = "f", digits = 0, big.mark = ","),
    formatC(.sugiyama_max(), format = "f", digits = 0, big.mark = ",")))
  .layered_layout(g)
}
