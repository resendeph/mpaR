#' Read a Pajek network file (.net)
#'
#' @description
#' This function reads a Pajek `.net` file and returns it as an \code{igraph}
#' object (directed or undirected). It reads the following Pajek sections:
#'
#' * `*Vertices`: the vertex ids, plus the labels and x/y/z coordinates when
#'   the file has them, which are saved as vertex attributes.
#' * `*Arcs`: directed edges, with or without weights.
#' * `*Edges`: undirected edges, with or without weights. If
#'   \code{directed = TRUE}, each one is added in both directions.
#' * `*Arcslist` and `*Edgeslist`: the adjacency list versions of the two
#'   sections above.
#'
#' Section headers with a relation number and label, like the ones Pajek
#' writes (`*Arcs :1 "SPC"`, for instance), are also read. When the file has
#' more than one relation (several `*Arcs :k` sections, or lines starting with
#' `k:`), all of them are read and the relation of each edge is saved in the
#' edge attribute \code{relation}. Be careful with this in main path analysis:
#' if the same arc is in two relations it appears twice in the graph, which
#' changes the path counts, so in that case use \code{relation} to keep only
#' one of them (the function warns you when this happens). Lines starting with
#' `%` are comments and are skipped.
#'
#' @param file Path to the `.net` file.
#' @param directed Logical. If \code{TRUE} (default), the graph is directed:
#'   \code{*Arcs} are read as directed edges and \code{*Edges} are added in
#'   both directions. Use \code{FALSE} for an undirected graph.
#' @param weight_attr Character; name of the edge attribute where the weights
#'   are saved (default \code{"weight"}). Use \code{NULL} to drop the weights.
#' @param relation Which relations to read, by number (\code{1}, \code{2})
#'   or by label (\code{"SPC"}). \code{NULL} (default) reads all of them.
#'
#' @return An \code{igraph} graph with:
#' \describe{
#'   \item{Vertex attributes}{\code{name} (the label in the file, or the
#'     vertex id if there is no label) and \code{x}, \code{y}, \code{z} (the
#'     coordinates, \code{NA} if the file doesn't have them).}
#'   \item{Edge attributes}{\code{weight} (numeric; \code{1} if the file has
#'     no weights) and, when more than one relation is read, \code{relation}
#'     (the label of the relation, or its number if it has no label).}
#' }
#'
#' @examples
#' # Sample network included in the package
#' net_file <- system.file("extdata", "sample_network_pajek.net",
#'                         package = "mpaR")
#' g <- read_pajek(net_file)
#' c(vertices = igraph::vcount(g), arcs = igraph::ecount(g))
#' head(igraph::V(g)$name)
#'
#' # A file with two relations, and how to keep only one of them
#' f <- tempfile(fileext = ".net")
#' writeLines(c('*Vertices 3', '1 "a"', '2 "b"', '3 "c"',
#'              '*Arcs :1 "cites"',   '1 2', '2 3',
#'              '*Arcs :2 "coauthor"', '1 3'), f)
#' g2 <- read_pajek(f)
#' igraph::E(g2)$relation
#' g_cites <- read_pajek(f, relation = "cites")
#' igraph::ecount(g_cites)
#'
#' @export
read_pajek <- function(file,
                       directed    = TRUE,
                       weight_attr = "weight",
                       relation    = NULL) {

  if (!file.exists(file)) {
    rlang::abort(paste0("File not found: ", file))
  }

  raw   <- readLines(file, warn = FALSE)
  lines <- trimws(raw)

  # Drop comment lines (start with %)
  lines <- lines[!grepl("^%", lines)]
  # Drop blank lines
  lines <- lines[nchar(lines) > 0L]

  # ── Section splitting ──────────────────────────────────────────────────────
  # Section headers start with *  (case-insensitive)
  is_header <- grepl("^\\*", lines)
  headers   <- which(is_header)

  .section_lines <- function(name_pattern) {
    idx <- grep(name_pattern, lines, ignore.case = TRUE)
    if (length(idx) == 0L) return(character(0))
    start <- idx[1L] + 1L
    end   <- if (length(headers[headers > idx[1L]]) > 0L)
               min(headers[headers > idx[1L]]) - 1L
             else
               length(lines)
    if (start > end) return(character(0))
    lines[start:end]
  }

  # ── *Vertices ──────────────────────────────────────────────────────────────
  v_header <- grep("^\\*Vertices", lines, ignore.case = TRUE)
  if (length(v_header) == 0L) {
    rlang::abort("No *Vertices section found in the file.")
  }

  n_vertices <- as.integer(
    sub("^\\*Vertices\\s+", "", lines[v_header[1L]], ignore.case = TRUE)
  )

  v_lines <- .section_lines("^\\*Vertices")

  # Parse each vertex line:  ID  ["label"]  [x  y  z]
  vnames <- character(n_vertices)
  vx     <- rep(NA_real_, n_vertices)
  vy     <- rep(NA_real_, n_vertices)
  vz     <- rep(NA_real_, n_vertices)

  for (ln in v_lines) {
    # Extract quoted label if present
    label   <- NA_character_
    rest    <- ln
    q_match <- regmatches(rest, regexpr('"[^"]*"', rest))
    if (length(q_match) > 0L) {
      label <- gsub('"', '', q_match)
      rest  <- gsub('"[^"]*"', '', rest)
    }

    tokens <- strsplit(trimws(rest), "\\s+")[[1L]]
    tokens <- tokens[nchar(tokens) > 0L]
    id     <- as.integer(tokens[1L])

    vnames[id] <- if (!is.na(label) && label != "null") label else as.character(id)

    if (length(tokens) >= 4L) {
      vx[id] <- suppressWarnings(as.numeric(tokens[2L]))
      vy[id] <- suppressWarnings(as.numeric(tokens[3L]))
      vz[id] <- suppressWarnings(as.numeric(tokens[4L]))
    } else if (length(tokens) == 3L) {
      vx[id] <- suppressWarnings(as.numeric(tokens[2L]))
      vy[id] <- suppressWarnings(as.numeric(tokens[3L]))
    }
  }

  # Fill any un-set names with integer ids
  blank <- vnames == "" | is.na(vnames)
  vnames[blank] <- as.character(which(blank))

  # ── Edge parsing helper ────────────────────────────────────────────────────
  # Returns data.frame(from, to, weight) from raw edge lines
  # Vectorised: the whole block is parsed in one pass.
  .parse_edge_lines <- function(edge_lines, list_format = FALSE) {
    empty <- data.frame(from = integer(0), to = integer(0), weight = numeric(0))
    if (length(edge_lines) == 0L) return(empty)

    if (!list_format) {
      # Fast path: fixed 2 (from to) or 3 (from to weight) columns.
      nums <- suppressWarnings(scan(text = edge_lines, what = numeric(),
                                    quiet = TRUE))
      k    <- length(nums) / length(edge_lines)
      if (length(nums) > 0L && k == round(k) && k >= 2) {
        mm     <- matrix(nums, ncol = k, byrow = TRUE)
        weight <- if (k >= 3L) mm[, 3L] else rep(1.0, nrow(mm))
        weight[is.na(weight)] <- 1.0
        return(data.frame(from = as.integer(mm[, 1L]),
                          to   = as.integer(mm[, 2L]),
                          weight = weight, stringsAsFactors = FALSE))
      }
    }

    # List format, or ragged edge lines: split once, expand vectorised.
    tok   <- strsplit(trimws(edge_lines), "\\s+")
    from1 <- suppressWarnings(as.integer(vapply(tok, `[`, "", 1L)))
    if (list_format) {
      targets <- lapply(tok, function(x) suppressWarnings(as.integer(x[-1L])))
      len     <- lengths(targets)
      keep    <- len > 0L & !is.na(from1)
      if (!any(keep)) return(empty)
      data.frame(from   = rep(from1[keep], len[keep]),
                 to     = unlist(targets[keep], use.names = FALSE),
                 weight = 1.0, stringsAsFactors = FALSE)
    } else {
      to1 <- suppressWarnings(as.integer(vapply(tok, `[`, "", 2L)))
      w1  <- suppressWarnings(as.numeric(vapply(
               tok, function(x) if (length(x) >= 3L) x[3L] else NA_character_, "")))
      w1[is.na(w1)] <- 1.0
      keep <- !is.na(from1) & !is.na(to1)
      if (!any(keep)) return(empty)
      data.frame(from = from1[keep], to = to1[keep], weight = w1[keep],
                 stringsAsFactors = FALSE)
    }
  }

  # ── Collect all edge sections, of every relation ──────────────────────────
  # Headers: *Arcs, *Edges, *Arcslist, *Edgeslist, optionally followed by a
  # relation number and label, e.g. *Arcs :2 "SPLC". Sections without a
  # number belong to relation 1, as in Pajek. A line can also give its own
  # relation as a prefix ("2: 1 5 0.3").
  sec_re  <- "^\\*(arcs?|edges?)(list)?(\\s|:|$)"
  sec_idx <- headers[grepl(sec_re, lines[headers], ignore.case = TRUE)]
  if (length(sec_idx) == 0L) {
    rlang::abort("No edge sections (*Arcs, *Edges, *Arcslist, *Edgeslist) found.")
  }

  rel_label <- character(0)              # relation number -> label
  el_parts  <- list()
  for (h_i in sec_idx) {
    h       <- lines[h_i]
    m       <- regmatches(h, regexec("^\\*(arcs?|edges?)(list)?", h,
                                     ignore.case = TRUE))[[1L]]
    is_arc  <- startsWith(tolower(m[2L]), "arc")
    is_list <- nzchar(m[3L])
    rel_no  <- regmatches(h, regexec(":\\s*([0-9]+)", h))[[1L]]
    rel_no  <- if (length(rel_no)) as.integer(rel_no[2L]) else 1L
    lab     <- regmatches(h, regexec('"([^"]*)"', h))[[1L]]
    if (length(lab) && is.na(rel_label[as.character(rel_no)])) {
      rel_label[as.character(rel_no)] <- lab[2L]
    }

    nxt  <- headers[headers > h_i]
    end  <- if (length(nxt)) nxt[1L] - 1L else length(lines)
    body <- if (end > h_i) lines[(h_i + 1L):end] else character(0)
    if (length(body) == 0L) next

    line_rel <- rep(rel_no, length(body))
    has_pre  <- grepl("^[0-9]+\\s*:", body)
    if (any(has_pre)) {
      line_rel[has_pre] <- as.integer(sub("^([0-9]+)\\s*:.*$", "\\1",
                                          body[has_pre]))
      body[has_pre] <- sub("^[0-9]+\\s*:\\s*", "", body[has_pre])
    }

    for (r in unique(line_rel)) {
      df <- .parse_edge_lines(body[line_rel == r], list_format = is_list)
      if (!is_arc && directed && nrow(df) > 0L) {
        # undirected edges are added in both directions for directed output
        df <- rbind(df, data.frame(from = df$to, to = df$from,
                                   weight = df$weight,
                                   stringsAsFactors = FALSE))
      }
      df$relation <- rep(r, nrow(df))
      el_parts[[length(el_parts) + 1L]] <- df
    }
  }

  el_all <- do.call(rbind, el_parts)
  if (is.null(el_all) || nrow(el_all) == 0L) {
    rlang::abort("The edge sections of the file are empty.")
  }

  rel_name <- function(r) {
    lab <- unname(rel_label[as.character(r)])
    ifelse(is.na(lab), as.character(r), lab)
  }
  rel_show <- function(r) {
    lab <- unname(rel_label[as.character(r)])
    ifelse(is.na(lab), as.character(r), sprintf('%d "%s"', r, lab))
  }
  rels_file <- sort(unique(el_all$relation))

  if (!is.null(relation)) {
    relation <- as.character(relation)
    rels <- rels_file[as.character(rels_file) %in% relation |
                      rel_name(rels_file) %in% relation]
    if (length(rels) == 0L) {
      rlang::abort(paste0(
        "None of the relations in `relation` is in the file. Relations ",
        "found: ", paste(rel_show(rels_file), collapse = ", "), "."
      ))
    }
    el_all <- el_all[el_all$relation %in% rels, , drop = FALSE]
  } else {
    rels <- rels_file
  }

  multi <- length(rels) > 1L
  if (multi) {
    key <- if (directed) paste(el_all$from, el_all$to) else
      paste(pmin(el_all$from, el_all$to), pmax(el_all$from, el_all$to))
    kr       <- unique(data.frame(key = key, rel = el_all$relation))
    n_shared <- length(unique(kr$key[duplicated(kr$key)]))
    if (n_shared > 0L) {
      rlang::warn(paste0(
        n_shared, " arc(s) appear in more than one relation, so they are ",
        "repeated in the graph. For main path analysis keep only one ",
        "relation with `relation =` (for instance relation = \"",
        rel_name(rels[1L]), "\")."
      ))
    }
  }

  # ── Build igraph ───────────────────────────────────────────────────────────
  vertices_df <- data.frame(
    name = vnames,
    x    = vx,
    y    = vy,
    z    = vz,
    stringsAsFactors = FALSE
  )

  # Replace integer ids with vertex names in edge list
  el_named <- data.frame(
    from   = vnames[el_all$from],
    to     = vnames[el_all$to],
    stringsAsFactors = FALSE
  )
  if (!is.null(weight_attr)) {
    el_named[[weight_attr]] <- el_all$weight
  }
  if (multi) {
    el_named$relation <- rel_name(el_all$relation)
  }

  g <- igraph::graph_from_data_frame(
    d        = el_named,
    directed = directed,
    vertices = vertices_df
  )

  message(sprintf(
    "Parsed Pajek file: %d vertices, %d edges (%s)%s",
    igraph::vcount(g),
    igraph::ecount(g),
    if (directed) "directed" else "undirected",
    if (length(rels_file) > 1L)
      paste0("; relations in the file: ",
             paste(rel_show(rels_file), collapse = ", "),
             if (multi) "" else paste0("; read: ", rel_show(rels)))
    else ""
  ))

  g
}
