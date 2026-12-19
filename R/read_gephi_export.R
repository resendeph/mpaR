#' Read a Gephi export file (GEXF or GraphML)
#'
#' @description
#' This function reads a network exported from Gephi in GEXF (`.gexf`) or
#' GraphML (`.graphml` or `.xml`) format and returns it as an \code{igraph}
#' object. GEXF files are read directly from their XML structure (with the
#' \pkg{xml2} package) and GraphML files with \code{igraph::read_graph()}.
#'
#' Gephi's own project files (`.gephi`) are binary files that can't be read
#' reliably outside Gephi, so first export the network in Gephi
#' (**File > Export > Graph File**, choosing `.gexf` or `.graphml`) and then
#' use this function.
#'
#' @param file Path to the `.gexf` or `.graphml` file exported from Gephi.
#' @param directed Logical or \code{NULL}. If \code{NULL} (default), we use
#'   the direction declared in the file. Use \code{TRUE} or \code{FALSE} to
#'   override it.
#'
#' @return An \code{igraph} object. For GEXF files, the vertex attributes
#'   include \code{name} (the node id), \code{label} (if there is one),
#'   \code{x}, \code{y}, \code{size} and all the \code{<attvalue>} columns in
#'   the file. The edge attributes include \code{weight} and any other edge
#'   attribute in the file. The values are converted according to their GEXF
#'   type: \code{boolean} to logical, \code{integer} to integer, \code{long},
#'   \code{float} and \code{double} to numeric, and the other types are kept
#'   as character.
#'
#' @seealso [export_mpa_gexf()] and [export_mpa_graphml()] to write files
#'   that can be opened in Gephi.
#'
#' @examples
#' # Export a small network with export_mpa_gexf() and read it back
#' el <- data.frame(from = c(1, 1, 2, 3, 3, 4, 5, 6),
#'                  to   = c(2, 3, 4, 4, 5, 6, 6, 7))
#' g  <- traversal_weights(el)
#' mp <- main_path(g, type = "global")
#' f  <- tempfile(fileext = ".gexf")
#' export_mpa_gexf(g, mp, f)
#'
#' g2 <- read_gephi_export(f)
#' igraph::vertex_attr_names(g2)
#' igraph::V(g2)$on_main_path
#'
#' \dontrun{
#' # A file exported from Gephi (File > Export > Graph File)
#' g <- read_gephi_export("my_project.gexf")
#' g <- read_gephi_export("my_project.graphml")
#' }
#'
#' @importFrom stats setNames
#' @export
read_gephi_export <- function(file, directed = NULL) {

  if (!file.exists(file)) {
    rlang::abort(paste0("File not found: ", file))
  }

  ext <- tolower(tools::file_ext(file))

  if (ext == "gephi") {
    rlang::abort(paste(
      "`.gephi` files use Gephi's internal binary format and cannot be",
      "parsed directly. In Gephi, use File -> Export -> Graph File",
      "and export as `.gexf` or `.graphml`, then pass that file here."
    ))
  }

  if (!ext %in% c("gexf", "graphml", "xml")) {
    rlang::abort(paste0(
      "Unsupported file extension '.", ext, "'. ",
      "Expected .gexf, .graphml, or .xml."
    ))
  }

  if (ext == "gexf") {
    g <- .read_gexf(file, directed)
  } else {
    g <- igraph::read_graph(file, format = "graphml")
    if (!is.null(directed)) {
      g <- .apply_directed(g, directed)
    }
  }

  n_v     <- igraph::vcount(g)
  n_e     <- igraph::ecount(g)
  v_attrs <- igraph::vertex_attr_names(g)
  e_attrs <- igraph::edge_attr_names(g)

  message(sprintf(
    "Loaded %s: %d vertices, %d edges (%s)\n  Vertex attrs: %s\n  Edge attrs:   %s",
    basename(file), n_v, n_e,
    if (igraph::is_directed(g)) "directed" else "undirected",
    if (length(v_attrs) > 0L) paste(v_attrs, collapse = ", ") else "(none)",
    if (length(e_attrs) > 0L) paste(e_attrs, collapse = ", ") else "(none)"
  ))

  g
}


# ── Internal: parse GEXF via xml2 ────────────────────────────────────────────

#' @noRd
.read_gexf <- function(file, directed_override = NULL) {

  if (!requireNamespace("xml2", quietly = TRUE)) {
    rlang::abort(
      "Package `xml2` is required to read GEXF files. Install it with: install.packages(\"xml2\")"
    )
  }

  doc  <- xml2::read_xml(file)
  # Strip namespaces for simpler XPath
  xml2::xml_ns_strip(doc)

  graph_node <- xml2::xml_find_first(doc, ".//graph")
  if (is.na(graph_node)) {
    rlang::abort("No <graph> element found in GEXF file.")
  }

  # Directionality from file
  edge_type <- tolower(xml2::xml_attr(graph_node, "defaultedgetype"))
  is_directed_file <- !identical(edge_type, "undirected")
  is_directed <- if (!is.null(directed_override)) directed_override else is_directed_file

  # ── Attribute declarations ─────────────────────────────────────────────────
  .parse_attr_decls <- function(class) {
    nodes <- xml2::xml_find_all(doc, paste0(".//attributes[@class='", class, "']/attribute"))
    if (length(nodes) == 0L) return(list())
    ids    <- xml2::xml_attr(nodes, "id")
    titles <- xml2::xml_attr(nodes, "title")
    types  <- xml2::xml_attr(nodes, "type")
    setNames(as.list(types), ids)   # id -> type
  }

  node_attr_decls <- .parse_attr_decls("node")
  edge_attr_decls <- .parse_attr_decls("edge")

  # ── Nodes ──────────────────────────────────────────────────────────────────
  node_nodes <- xml2::xml_find_all(doc, ".//nodes/node")

  node_ids    <- xml2::xml_attr(node_nodes, "id")
  node_labels <- xml2::xml_attr(node_nodes, "label")
  node_labels[is.na(node_labels)] <- node_ids[is.na(node_labels)]

  # viz attributes.  These are prefixed (<viz:size>, <viz:position>) in files
  # written by Gephi and keep their namespace after xml_ns_strip(), so match
  # on the local name.
  sizes <- vapply(node_nodes, function(n) {
    v <- xml2::xml_attr(xml2::xml_find_first(n, ".//*[local-name()='size']"), "value")
    if (is.na(v)) NA_real_ else as.numeric(v)
  }, numeric(1))

  pos_x <- vapply(node_nodes, function(n) {
    v <- xml2::xml_attr(xml2::xml_find_first(n, ".//*[local-name()='position']"), "x")
    if (is.na(v)) NA_real_ else as.numeric(v)
  }, numeric(1))

  pos_y <- vapply(node_nodes, function(n) {
    v <- xml2::xml_attr(xml2::xml_find_first(n, ".//*[local-name()='position']"), "y")
    if (is.na(v)) NA_real_ else as.numeric(v)
  }, numeric(1))

  vertices_df <- data.frame(
    name  = node_ids,
    label = node_labels,
    x     = pos_x,
    y     = pos_y,
    size  = sizes,
    stringsAsFactors = FALSE
  )

  # Extra node attvalues
  if (length(node_attr_decls) > 0L) {
    for (attr_id in names(node_attr_decls)) {
      vals <- vapply(node_nodes, function(n) {
        av <- xml2::xml_find_first(n, paste0(".//attvalue[@for='", attr_id, "']"))
        if (is.na(av)) NA_character_ else xml2::xml_attr(av, "value")
      }, character(1))
      vertices_df[[attr_id]] <- .coerce_gexf(vals, node_attr_decls[[attr_id]])
    }
  }

  # ── Edges ──────────────────────────────────────────────────────────────────
  edge_nodes <- xml2::xml_find_all(doc, ".//edges/edge")

  if (length(edge_nodes) == 0L) {
    edges_df <- data.frame(from = character(0), to = character(0),
                           weight = numeric(0), stringsAsFactors = FALSE)
  } else {
    from_ids <- xml2::xml_attr(edge_nodes, "source")
    to_ids   <- xml2::xml_attr(edge_nodes, "target")
    weights  <- suppressWarnings(as.numeric(xml2::xml_attr(edge_nodes, "weight")))
    weights[is.na(weights)] <- 1.0

    edges_df <- data.frame(from = from_ids, to = to_ids, weight = weights,
                           stringsAsFactors = FALSE)

    # Extra edge attvalues
    if (length(edge_attr_decls) > 0L) {
      for (attr_id in names(edge_attr_decls)) {
        vals <- vapply(edge_nodes, function(e) {
          av <- xml2::xml_find_first(e, paste0(".//attvalue[@for='", attr_id, "']"))
          if (is.na(av)) NA_character_ else xml2::xml_attr(av, "value")
        }, character(1))
        edges_df[[attr_id]] <- .coerce_gexf(vals, edge_attr_decls[[attr_id]])
      }
    }

    # For undirected files forced to directed: add reverse edges
    if (is_directed && !is_directed_file) {
      rev_df   <- edges_df
      rev_df$from <- edges_df$to
      rev_df$to   <- edges_df$from
      edges_df <- rbind(edges_df, rev_df)
    }
  }

  igraph::graph_from_data_frame(
    d        = edges_df,
    directed = is_directed,
    vertices = vertices_df
  )
}


# ── Internal: convert <attvalue> strings to their declared GEXF type ─────────

#' @noRd
.coerce_gexf <- function(vals, type) {
  type <- tolower(if (is.null(type) || is.na(type)) "string" else type)
  switch(type,
    boolean = as.logical(vals),
    integer = suppressWarnings(as.integer(vals)),
    long    = ,
    float   = ,
    double  = suppressWarnings(as.numeric(vals)),
    vals
  )
}


# ── Internal: apply directed override ────────────────────────────────────────

#' @noRd
.apply_directed <- function(g, directed) {
  if (directed && !igraph::is_directed(g)) {
    igraph::as.directed(g, mode = "arbitrary")
  } else if (!directed && igraph::is_directed(g)) {
    igraph::as.undirected(g, mode = "collapse")
  } else {
    g
  }
}
