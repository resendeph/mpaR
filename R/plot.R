#' Plot a network with its main path highlighted
#'
#' @description
#' This function plots a DAG with the main path drawn on top of it in a
#' different color. The \code{scope} argument sets which nodes are drawn:
#'
#' * \code{"full"} (default): the whole graph, with the main path nodes and
#'   edges highlighted and the rest of the network in a lighter color.
#' * \code{"component"}: only the weakly connected component(s) that have at
#'   least one main path node. This is useful for large networks with many
#'   components, where most of them have nothing to do with the main path.
#' * \code{"path"}: only the main path, without the other nodes.
#'
#' The default layout is [igraph::layout_with_sugiyama()], which follows the
#' topological order of the DAG and works well for citation networks (and
#' precedence networks in general).
#'
#' @section Large networks:
#' The Sugiyama layout adds a dummy vertex for every layer an edge skips. In
#' citation networks, where new documents often cite much older ones, there
#' can be many more dummies than real vertices, and with tens of thousands of
#' nodes the layout runs out of memory and crashes R. For this reason, with
#' the default \code{layout_method = "auto"}, \code{plot_mpa()} first
#' estimates this cost and then decides how to compute the layout:
#'
#' * If the whole graph fits the limit (50,000 vertices counting the dummies,
#'   about two seconds), it uses Sugiyama.
#' * If not, only the part that is drawn is laid out: the main path for
#'   \code{scope = "path"} and its component(s) for
#'   \code{scope = "component"}. Sugiyama is used if this part fits the
#'   limit, and otherwise we use a fast layered layout (\eqn{O(V + E)}, with
#'   the vertices placed by topological depth and the weak components side by
#'   side), with a message.
#'
#' The limit can be changed with \code{options(mpaR.sugiyama_max = )}. To plot
#' a very large network as a whole, another option is to give a
#' force-directed layout, such as [igraph::layout_with_drl()], in
#' \code{layout}. We don't recommend [igraph::layout_with_kk()] for this,
#' because it needs a \eqn{V \times V} distance matrix.
#'
#' @param graph An \code{igraph} DAG, usually the output of
#'   [traversal_weights()].
#' @param path An \code{igraph} subgraph with the main path (the output of
#'   [main_path()] or [mpa()]).
#' @param scope Character; which part of the graph is drawn: \code{"full"}
#'   (default), \code{"component"} or \code{"path"}.
#' @param path_col Color of the main path nodes and edges. Defaults to
#'   \code{"#E63946"} (red).
#' @param bg_col Color of the other nodes and edges. Defaults to
#'   \code{"#AAAAAA"} (grey).
#' @param path_label_col Color of the labels of the main path nodes. Defaults
#'   to \code{"white"}. Use \code{NA} to hide them.
#' @param bg_label_col Color of the labels of the other nodes. Defaults to
#'   \code{"#555555"}. Only matters when \code{scope = "full"} or
#'   \code{"component"}.
#' @param layout A numeric matrix (\eqn{V \times 2}) with the vertex
#'   coordinates of the full \code{graph}. If \code{NULL} (default), the
#'   layout is computed according to \code{layout_method}. With
#'   \code{scope = "component"} or \code{"path"}, only the rows of the
#'   vertices that are drawn are used.
#' @param layout_method Character; how the layout is computed when
#'   \code{layout = NULL}: \code{"auto"} (default; Sugiyama when the graph is
#'   small enough, see **Large networks**), \code{"sugiyama"} (always
#'   Sugiyama on the full graph, which can crash R on large graphs) or \code{"layered"} (the fast layered layout, only for
#'   the vertices that are drawn).
#' @param vertex_size Size of the vertices. Defaults to \code{20}.
#' @param vertex_label_cex Size of the vertex labels. Defaults to \code{0.7}.
#'   Use \code{0} to hide all labels.
#' @param edge_width_path Width of the main path edges. Defaults to \code{3}.
#' @param edge_width_bg Width of the other edges. Defaults to \code{1}.
#' @param arrow_size Size of the arrows, passed to [igraph::plot.igraph()].
#'   Defaults to \code{0.4}.
#' @param vertex_label_dist Distance between the center of a vertex and its
#'   label, passed to [igraph::plot.igraph()] as \code{vertex.label.dist}.
#'   Defaults to \code{0} (label in the middle of the node). A positive value
#'   (\code{1.5}, for instance) moves the labels out of the nodes, which is
#'   usually easier to read in dense graphs.
#' @param ... Other arguments passed to [igraph::plot.igraph()], for instance
#'   \code{main} for a title or \code{vertex.label} for your own labels (short
#'   names instead of the node ids, for example).
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{\code{layout}}{The coordinates of the full graph, or \code{NULL}
#'       if only the drawn subgraph was laid out (large graphs with
#'       \code{scope = "component"} or \code{"path"}, or
#'       \code{layout_method = "layered"}).}
#'     \item{\code{plotted_layout}}{The coordinates of the vertices that were
#'       drawn, in the same order as in \code{plotted_graph}.}
#'     \item{\code{path_vertices}}{Indices (in \code{graph}) of the main path
#'       vertices.}
#'     \item{\code{plotted_graph}}{The \code{igraph} object that was drawn (a
#'       subgraph when \code{scope} is not \code{"full"}).}
#'   }
#'
#' @examples
#' library(igraph)
#'
#' el <- data.frame(
#'   from = c(1, 1, 2, 3, 3, 4, 5, 6),
#'   to   = c(2, 3, 4, 4, 5, 6, 6, 7)
#' )
#' g  <- traversal_weights(el)
#' mp <- main_path(g, type = "global", weight = "SPC")
#'
#' # Whole network, with the main path in red
#' plot_mpa(g, mp)
#'
#' # Only the component(s) with the main path
#' plot_mpa(g, mp, scope = "component")
#'
#' # Only the main path, usually the clearest option for large networks
#' plot_mpa(g, mp, scope = "path")
#'
#' # Other colors, smaller nodes and a title
#' plot_mpa(g, mp, scope = "path",
#'          path_col         = "#1D3557",
#'          vertex_size      = 18,
#'          vertex_label_cex = 0.6,
#'          main             = "Global main path (SPC)")
#'
#' # Using your own labels
#' plot_mpa(g, mp, scope = "path",
#'          vertex.label = paste0("Doc ", V(mp)$name))
#'
#' # Dense networks: small nodes with the labels outside them. We compute the
#' # layout once and give it to the function, so it is not computed again
#' lay <- layout_with_sugiyama(g)$layout
#' plot_mpa(g, mp,
#'          layout            = lay,
#'          vertex_size       = 5,
#'          vertex_label_cex  = 0.8,
#'          vertex_label_dist = 1.5,
#'          path_label_col    = "red",
#'          arrow_size        = 0.5)
#'
#' # The fast layered layout, which "auto" uses for very large networks
#' plot_mpa(g, mp, layout_method = "layered")
#'
#' # A wider main path: key-route main path with 3 key routes
#' mp_kr <- main_path(g, type = "key_route", weight = "SPC", k = 3)
#' plot_mpa(g, mp_kr, scope = "path",
#'          path_col = "#457B9D",
#'          main     = "Key-route main path, k = 3")
#'
#' @export
plot_mpa <- function(graph,
                     path,
                     scope             = c("full", "component", "path"),
                     path_col          = "#E63946",
                     bg_col            = "#AAAAAA",
                     path_label_col    = "white",
                     bg_label_col      = "#555555",
                     layout            = NULL,
                     vertex_size       = 20,
                     vertex_label_cex  = 0.7,
                     edge_width_path   = 3,
                     edge_width_bg     = 1,
                     arrow_size        = 0.4,
                     vertex_label_dist = 0,
                     layout_method     = c("auto", "sugiyama", "layered"),
                     ...) {

  scope         <- match.arg(scope)
  layout_method <- match.arg(layout_method)

  if (!inherits(graph, "igraph")) {
    rlang::abort("`graph` must be an igraph object.")
  }
  if (!inherits(path, "igraph")) {
    rlang::abort("`path` must be an igraph object (output of main_path() or mpa()).")
  }

  # Auto-set vertex names if missing so labels always render correctly
  if (is.null(igraph::V(graph)$name)) {
    igraph::V(graph)$name <- as.character(seq_len(igraph::vcount(graph)))
  }
  if (is.null(igraph::V(path)$name)) {
    igraph::V(path)$name <- as.character(seq_len(igraph::vcount(path)))
  }

  # ── Identify main-path vertices and edges in the full graph ────────────────
  path_vnames <- igraph::V(path)$name
  path_el     <- igraph::as_edgelist(path, names = TRUE)
  path_enames <- if (nrow(path_el) > 0L)
                   paste0(path_el[, 1], "|", path_el[, 2])
                 else
                   character(0)

  full_vnames <- igraph::V(graph)$name
  full_el     <- igraph::as_edgelist(graph, names = TRUE)
  full_enames <- paste0(full_el[, 1], "|", full_el[, 2])

  on_path_v <- full_vnames %in% path_vnames
  on_path_e <- full_enames %in% path_enames

  # ── Full-graph layout ──────────────────────────────────────────────────────
  # Computed on the whole graph (and subsetted below) only when it is cheap
  # enough or forced; otherwise just the plotted subgraph is laid out, below.
  if (!is.null(layout)) {
    if (is.data.frame(layout)) layout <- as.matrix(layout)
    if (!is.matrix(layout) || nrow(layout) != igraph::vcount(graph) ||
        ncol(layout) < 2L) {
      rlang::abort(paste0(
        "`layout` must be a numeric matrix with one row per vertex of ",
        "`graph` (", igraph::vcount(graph), ") and at least two columns."
      ))
    }
  } else if (layout_method == "sugiyama" ||
             (layout_method == "auto" && .sugiyama_fits(graph))) {
    layout <- igraph::layout_with_sugiyama(graph)$layout
  }

  # ── Determine the graph to actually plot ──────────────────────────────────
  if (scope == "full") {

    plot_g         <- graph
    if (is.null(layout)) layout <- .auto_layout(graph, layout_method)
    plot_lay       <- layout
    plot_on_path_v <- on_path_v
    plot_on_path_e <- on_path_e

  } else if (scope == "component") {

    memb       <- igraph::components(graph, mode = "weak")$membership
    path_v_ids <- which(on_path_v)
    keep_comps <- unique(memb[path_v_ids])
    keep_v     <- which(memb %in% keep_comps)

    plot_g   <- igraph::induced_subgraph(graph, keep_v)
    plot_lay <- if (!is.null(layout)) layout[keep_v, , drop = FALSE]
                else .auto_layout(plot_g, layout_method)

    sub_vnames     <- igraph::V(plot_g)$name
    sub_el         <- igraph::as_edgelist(plot_g, names = TRUE)
    sub_enames     <- paste0(sub_el[, 1], "|", sub_el[, 2])
    plot_on_path_v <- sub_vnames %in% path_vnames
    plot_on_path_e <- sub_enames %in% path_enames

  } else {   # scope == "path"

    plot_g   <- path
    path_idx <- match(igraph::V(path)$name, full_vnames)
    path_idx <- path_idx[!is.na(path_idx)]
    plot_lay <- if (!is.null(layout) && length(path_idx) > 0L)
                  layout[path_idx, , drop = FALSE]
                else if (is.null(layout))
                  .auto_layout(path, layout_method)
                else
                  igraph::layout_with_sugiyama(path)$layout
    plot_on_path_v <- rep(TRUE, igraph::vcount(path))
    plot_on_path_e <- rep(TRUE, igraph::ecount(path))

  }

  # ── Visual attributes ──────────────────────────────────────────────────────
  v_color       <- ifelse(plot_on_path_v, path_col, bg_col)
  v_frame       <- ifelse(plot_on_path_v, path_col, bg_col)
  v_label_color <- ifelse(plot_on_path_v, path_label_col, bg_label_col)
  e_color       <- ifelse(plot_on_path_e, path_col, bg_col)
  e_width       <- ifelse(plot_on_path_e, edge_width_path, edge_width_bg)

  # ── Plot ───────────────────────────────────────────────────────────────────
  plot_args <- list(
    plot_g,
    layout             = plot_lay,
    vertex.color       = v_color,
    vertex.frame.color = v_frame,
    vertex.label.color = v_label_color,
    vertex.label.cex   = vertex_label_cex,
    vertex.size        = vertex_size,
    edge.color         = e_color,
    edge.width         = e_width,
    edge.arrow.size    = arrow_size,
    vertex.label.dist  = vertex_label_dist
  )
  # igraph draws labels at the default size when cex is 0, so hide them
  # explicitly, as documented (unless the caller supplied vertex.label)
  dots <- list(...)
  if (is.numeric(vertex_label_cex) && all(vertex_label_cex == 0) &&
      !"vertex.label" %in% names(dots)) {
    plot_args$vertex.label <- NA
  }
  do.call(igraph::plot.igraph, c(plot_args, dots))

  invisible(list(
    layout         = layout,
    plotted_layout = plot_lay,
    path_vertices  = which(on_path_v),
    plotted_graph  = plot_g
  ))
}