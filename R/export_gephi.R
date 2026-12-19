#' Export a network with its main path for Gephi
#'
#' @description
#' Write the whole network to a Gephi file, with the main
#' path flagged on vertices and edges, for convenience.
#'
#' * \code{export_mpa_gexf()} writes GEXF 1.2 with vertex positions, sizes
#'   and colors already set.  With the default \code{layout = "spine"}, the
#'   main path drawn as a straight vertical spine (some refer to it as backbone) at \eqn{x = 0}, ordered
#'   by topological depth, with the rest of the network fanning out on both
#'   sides.
#' * \code{export_mpa_graphml()} writes GraphML without positions, for laying
#'   the network out in Gephi (this can be used with *Ordered Layout* by
#'   \code{depth}, for instance).
#'
#' Both exports use the same attributes:
#'
#' * vertices: \code{on_main_path} (logical), \code{depth} (length of the
#'   longest path from a source), the
#'   node-level traversal weights (see [node_weights()]) for each of
#'   \code{SPC}, \code{SPLC}, \code{SPNP} as edge attributes, and all
#'   other vertex attributes of \code{graph};
#' * arcs: \code{on_main_path} (logical) and all edge attributes of
#'   \code{graph} (including the computed traversal weights).
#'
#' In Gephi, color by the \code{on_main_path} partition and size vertices
#' by ranking on \code{SPLC} (or another weight).
#'
#' @param graph An \code{igraph} DAG, typically the output of
#'   [traversal_weights()].
#' @param path An \code{igraph} subgraph containing the main path, the
#'   output of [main_path()], [mpa()] or [key_route_sweep()] (with
#'   \code{return_graphs = TRUE}).  Vertices are matched to the \code{graph} object by
#'   name.
#' @param file Path of the file to write.
#' @param layout Vertex positions written into the GEXF file: \code{"spine"}
#'   (default; see Description), \code{"layered"} (all vertices by
#'   topological depth, weak components laid out side by side, as in [plot_mpa()]'s
#'   alternative for very large networks), \code{"none"} (no positions, leaving it to
#'   Gephi), or a numeric matrix with one row per vertex of \code{graph}
#'   (e.g. \code{plot_mpa(...)$layout}).
#' @param weight Name of the edge attribute written in the GEXF as arc
#'   \code{weight}, which Gephi uses for arc width.  If \code{NULL}
#'   (default), the first of \code{SPC}, \code{SPLC}, \code{SPNP} present on
#'   \code{graph} is used; if none is present, no weight is written.  With
#'   \code{layout = "spine"}, background vertices of higher node weight are
#'   also placed closer to the graph's spine.
#' @param path_col,bg_col Colors for main-path and background vertices and
#'   arcs.  Defaults match [plot_mpa()].
#'
#' @return The path of the written file, invisibly.
#'
#' @seealso [read_gephi_export()] to read GEXF/GraphML files,
#'   [plot_mpa()] to plot the main path in R.
#'
#' @examples
#' el <- data.frame(
#'   from = c(1, 1, 2, 3, 3, 4, 5, 6),
#'   to   = c(2, 3, 4, 4, 5, 6, 6, 7)
#' )
#' g  <- traversal_weights(el)
#' mp <- main_path(g, type = "global", weight = "SPC")
#'
#' f <- tempfile(fileext = ".gexf")
#' export_mpa_gexf(g, mp, f)
#'
#' # Round trip: flags and weights come back as attributes
#' g2 <- read_gephi_export(f)
#' igraph::V(g2)$on_main_path
#'
#' # GraphML, to lay the network out in Gephi instead
#' export_mpa_graphml(g, mp, tempfile(fileext = ".graphml"))
#'
#' @name export_mpa_gephi
NULL


#' @rdname export_mpa_gephi
#' @export
export_mpa_gexf <- function(graph, path, file,
                            layout   = "spine",
                            weight   = NULL,
                            path_col = "#E63946",
                            bg_col   = "#AAAAAA") {

  a <- .mpa_annotations(graph, path, caller = "export_mpa_gexf")
  graph <- a$graph
  n <- igraph::vcount(graph)
  m <- igraph::ecount(graph)

  weight <- .export_weight(graph, weight)

  # ── Positions ──────────────────────────────────────────────────────────────
  pos <- if (is.matrix(layout) || is.data.frame(layout)) {
    layout <- as.matrix(layout)
    if (!is.numeric(layout) || nrow(layout) != n || ncol(layout) < 2L) {
      rlang::abort(paste0(
        "`layout` must be a numeric matrix with one row per vertex of ",
        "`graph` (", n, ") and at least two columns."
      ))
    }
    layout[, 1:2, drop = FALSE]
  } else {
    layout <- match.arg(layout, c("spine", "layered", "none"))
    switch(layout,
      spine   = .spine_layout(a$depth, a$on_v,
                              order_by = if (!is.null(weight) &&
                                             weight %in% names(a$node_w))
                                           a$node_w[[weight]] else NULL),
      layered = .layered_layout(graph) * c(rep(40, n), rep(60, n)),
      none    = NULL
    )
  }

  # ── Attribute tables ───────────────────────────────────────────────────────
  v_tab <- c(list(on_main_path = a$on_v, depth = a$depth), a$node_w)
  v_tab <- c(v_tab, .atomic_attrs(igraph::vertex_attr(graph),
                                  drop = c("name", "label", names(v_tab))))
  e_tab <- list(on_main_path = a$on_e)
  e_tab <- c(e_tab, .atomic_attrs(igraph::edge_attr(graph),
                                  drop = names(e_tab)))

  # ── Ids and labels ─────────────────────────────────────────────────────────
  vname <- igraph::V(graph)$name
  ids   <- if (!anyNA(vname) && !anyDuplicated(vname)) vname
           else paste0("n", seq_len(n))
  label <- igraph::vertex_attr(graph, "label")
  if (is.null(label) || !is.atomic(label)) label <- vname
  label <- as.character(label)
  label[is.na(label)] <- ids[is.na(label)]

  el <- igraph::as_edgelist(graph, names = FALSE)

  # ── Viz ────────────────────────────────────────────────────────────────────
  pc <- grDevices::col2rgb(path_col)[, 1L]
  bc <- grDevices::col2rgb(bg_col)[, 1L]
  viz_col <- function(on, alpha_bg) {
    sprintf('<viz:color r="%d" g="%d" b="%d" a="%s"/>',
            ifelse(on, pc[1L], bc[1L]), ifelse(on, pc[2L], bc[2L]),
            ifelse(on, pc[3L], bc[3L]), ifelse(on, "1", alpha_bg))
  }
  v_viz <- paste0(
    viz_col(a$on_v, "0.6"),
    sprintf('<viz:size value="%s"/>', ifelse(a$on_v, "8", "2")),
    if (!is.null(pos))
      sprintf('<viz:position x="%s" y="%s" z="0"/>',
              .xml_num(pos[, 1L]), .xml_num(pos[, 2L]))
    else ""
  )
  e_viz <- viz_col(a$on_e, "0.4")

  # ── Assemble ───────────────────────────────────────────────────────────────
  e_weight <- if (!is.null(weight)) {
    w <- igraph::edge_attr(graph, weight)
    ifelse(is.na(w), "", sprintf(' weight="%s"', .xml_num(w)))
  } else ""

  nodes_xml <- paste0(
    '      <node id="', .xml_esc(ids), '" label="', .xml_esc(label), '">',
    .attvalues_xml(v_tab, n), v_viz, '</node>'
  )
  edges_xml <- if (m > 0L) paste0(
    '      <edge id="e', seq_len(m), '" source="', .xml_esc(ids[el[, 1L]]),
    '" target="', .xml_esc(ids[el[, 2L]]), '"', e_weight, '>',
    .attvalues_xml(e_tab, m), e_viz, '</edge>'
  ) else character(0)

  version <- tryCatch(as.character(getNamespaceVersion("mpaR")),
                      error = function(e) "")
  lines <- c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    paste0('<gexf xmlns="http://www.gexf.net/1.2draft" ',
           'xmlns:viz="http://www.gexf.net/1.2draft/viz" version="1.2">'),
    paste0('  <meta lastmodifieddate="', format(Sys.Date()), '">'),
    paste0('    <creator>mpaR ', version, '</creator>'),
    '    <description>Network with main path flagged (on_main_path)</description>',
    '  </meta>',
    '  <graph mode="static" defaultedgetype="directed">',
    .attr_decls_xml(v_tab, "node"),
    .attr_decls_xml(e_tab, "edge"),
    '    <nodes>', nodes_xml, '    </nodes>',
    '    <edges>', edges_xml, '    </edges>',
    '  </graph>',
    '</gexf>'
  )

  con <- file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(enc2utf8(lines), con, sep = "\n", useBytes = TRUE)

  .export_message(file, a)
  invisible(file)
}


#' @rdname export_mpa_gephi
#' @export
export_mpa_graphml <- function(graph, path, file) {

  a <- .mpa_annotations(graph, path, caller = "export_mpa_graphml")
  g <- a$graph

  # GraphML can only hold atomic attributes: drop the rest, and say so
  dropped <- character(0)
  for (nm in igraph::graph_attr_names(g)) {
    val <- igraph::graph_attr(g, nm)
    if (!is.atomic(val) || length(val) != 1L) {
      g <- igraph::delete_graph_attr(g, nm); dropped <- c(dropped, nm)
    }
  }
  for (nm in igraph::vertex_attr_names(g)) {
    if (!is.atomic(igraph::vertex_attr(g, nm))) {
      g <- igraph::delete_vertex_attr(g, nm); dropped <- c(dropped, nm)
    }
  }
  for (nm in igraph::edge_attr_names(g)) {
    if (!is.atomic(igraph::edge_attr(g, nm))) {
      g <- igraph::delete_edge_attr(g, nm); dropped <- c(dropped, nm)
    }
  }
  if (length(dropped) > 0L) {
    message("Skipped non-atomic attribute(s) GraphML cannot store: ",
            paste(unique(dropped), collapse = ", "))
  }

  igraph::V(g)$on_main_path <- a$on_v
  igraph::V(g)$depth        <- a$depth
  for (nm in names(a$node_w)) g <- igraph::set_vertex_attr(g, nm, value = a$node_w[[nm]])
  if (is.null(igraph::V(g)$label)) igraph::V(g)$label <- igraph::V(g)$name
  igraph::E(g)$on_main_path <- a$on_e

  igraph::write_graph(g, file, format = "graphml")

  .export_message(file, a)
  invisible(file)
}


# ── Internal helpers ─────────────────────────────────────────────────────────

#' Validate inputs and compute the shared annotations: path flags on vertices
#' and arcs, topological depth, node-level traversal weights.
#' @keywords internal
#' @noRd
.mpa_annotations <- function(graph, path, caller) {
  if (!inherits(graph, "igraph")) {
    rlang::abort("`graph` must be an igraph object.")
  }
  if (!inherits(path, "igraph")) {
    rlang::abort("`path` must be an igraph object (output of main_path() or mpa()).")
  }
  if (!igraph::is_directed(graph) || !igraph::is_dag(graph)) {
    rlang::abort(paste0(
      "`graph` must be a directed acyclic graph (DAG). ",
      "See check_dag() and remove_cycles()."
    ))
  }
  if (is.null(igraph::V(graph)$name)) {
    igraph::V(graph)$name <- as.character(seq_len(igraph::vcount(graph)))
  }
  if (is.null(igraph::V(path)$name)) {
    igraph::V(path)$name <- as.character(seq_len(igraph::vcount(path)))
  }

  key <- function(h) {
    m <- igraph::as_edgelist(h, names = TRUE)
    if (nrow(m) > 0L) paste(m[, 1L], m[, 2L], sep = "\r") else character(0)
  }
  on_v <- igraph::V(graph)$name %in% igraph::V(path)$name
  on_e <- key(graph) %in% key(path)

  L     <- .dag_layers(graph)
  depth <- L$layer_of

  present <- intersect(c("SPC", "SPLC", "SPNP"), igraph::edge_attr_names(graph))
  node_w  <- list()
  if (length(present) > 0L) {
    # same scale as the arc weights (normalized if traversal_weights() did)
    norm   <- isTRUE(igraph::graph_attr(graph, "mpaR_normalized"))
    node_w <- suppressWarnings(
      .traversal_values(graph, present, normalize = norm, level = "node"))
    attr(node_w, "normalized") <- NULL
  }

  list(graph = graph, on_v = on_v, on_e = on_e, depth = depth,
       node_w = node_w)
}


#' Resolve the GEXF arc weight: NULL -> first traversal weight present.
#' @keywords internal
#' @noRd
.export_weight <- function(graph, weight) {
  if (is.null(weight)) {
    present <- intersect(c("SPC", "SPLC", "SPNP"), igraph::edge_attr_names(graph))
    return(if (length(present) > 0L) present[1L] else NULL)
  }
  if (!is.character(weight) || length(weight) != 1L ||
      !weight %in% igraph::edge_attr_names(graph)) {
    rlang::abort(paste0("Edge attribute '", weight, "' not found on `graph`."))
  }
  if (!is.numeric(igraph::edge_attr(graph, weight))) {
    rlang::abort(paste0("Edge attribute '", weight, "' must be numeric."))
  }
  weight
}


#' Spine layout: main-path vertices centred on x = 0 at each depth, the
#' others alternating left and right beyond them (closest first, ordered by
#' `order_by` descending when given).  Units of 40 (x) and 60 (y).
#' @keywords internal
#' @noRd
.spine_layout <- function(depth, on_path, order_by = NULL) {
  n <- length(depth)
  if (n == 0L) return(matrix(numeric(0), 0L, 2L))
  x <- numeric(n)
  if (is.null(order_by)) order_by <- -seq_len(n)

  p_per_layer <- tabulate(depth[on_path] + 1L, nbins = max(depth) + 1L)

  # main path: centred within its layer
  pv <- which(on_path)
  if (length(pv) > 0L) {
    o   <- pv[order(depth[pv], pv)]
    d   <- depth[o]
    rk  <- seq_along(o) - match(d, d) + 1L
    x[o] <- rk - (p_per_layer[d + 1L] + 1) / 2
  }

  # background: alternate sides, beyond the path's half-width in the layer
  bv <- which(!on_path)
  if (length(bv) > 0L) {
    o    <- bv[order(depth[bv], -order_by[bv], bv)]
    d    <- depth[o]
    k    <- seq_along(o) - match(d, d) + 1L
    half <- pmax(p_per_layer[d + 1L] - 1, 0) / 2
    x[o] <- ifelse(k %% 2L == 0L, 1, -1) * (half + ceiling(k / 2))
  }

  cbind(x * 40, -depth * 60)
}


#' Keep the atomic (vector) attributes from a named attribute list, minus
#' `drop`; factors become character.
#' @keywords internal
#' @noRd
.atomic_attrs <- function(attrs, drop = character(0)) {
  attrs <- attrs[setdiff(names(attrs), drop)]
  attrs <- attrs[vapply(attrs, is.atomic, logical(1))]
  lapply(attrs, function(v) if (is.factor(v)) as.character(v) else v)
}


#' GEXF type of an R vector.
#' @keywords internal
#' @noRd
.gexf_type <- function(v) {
  if (is.logical(v)) "boolean"
  else if (is.integer(v)) "integer"
  else if (is.numeric(v)) "double"
  else "string"
}


#' <attributes> block declaring each column of `tab`; ids are the names, so
#' read_gephi_export() returns them under the same names.
#' @keywords internal
#' @noRd
.attr_decls_xml <- function(tab, class) {
  if (length(tab) == 0L) return(character(0))
  c(
    paste0('    <attributes class="', class, '">'),
    paste0('      <attribute id="', .xml_esc(names(tab)), '" title="',
           .xml_esc(names(tab)), '" type="',
           vapply(tab, .gexf_type, character(1)), '"/>'),
    '    </attributes>'
  )
}


#' One <attvalues> string per element; NA values are left out.
#' @keywords internal
#' @noRd
.attvalues_xml <- function(tab, n) {
  if (length(tab) == 0L || n == 0L) return(character(n))
  parts <- lapply(names(tab), function(nm) {
    v   <- tab[[nm]]
    val <- if (is.logical(v)) ifelse(v, "true", "false")
           else if (is.numeric(v)) .xml_num(v)
           else .xml_esc(as.character(v))
    ifelse(is.na(v), "",
           paste0('<attvalue for="', .xml_esc(nm), '" value="', val, '"/>'))
  })
  inner <- do.call(paste0, parts)
  ifelse(nzchar(inner), paste0("<attvalues>", inner, "</attvalues>"), "")
}


#' Numbers as XML-schema doubles/integers (15 significant digits).
#' @keywords internal
#' @noRd
.xml_num <- function(x) {
  out <- formatC(x, digits = 15, format = "g")
  out <- trimws(out)
  out[is.infinite(x) & x > 0] <- "INF"
  out[is.infinite(x) & x < 0] <- "-INF"
  out[is.nan(x)] <- "NaN"
  out
}


#' Escape text for XML attribute values; drop characters XML 1.0 forbids.
#' @keywords internal
#' @noRd
.xml_esc <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("[\x01-\x08\x0B\x0C\x0E-\x1F]", "", x, perl = TRUE)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}


#' @keywords internal
#' @noRd
.export_message <- function(file, a) {
  message(sprintf(
    "Wrote %s: %d vertices (%d on main path), %d arcs (%d on main path).",
    file, length(a$on_v), sum(a$on_v), length(a$on_e), sum(a$on_e)
  ))
}
