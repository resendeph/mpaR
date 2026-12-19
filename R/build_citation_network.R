#' Build a citation network from bibliographic data
#'
#' @description
#' This function converts a data frame of papers (returned by [fetch_openalex()]
#' or similar functions) into an \code{igraph} object for a
#' citation network.
#'
#' An edge A \eqn{\to} B means "paper A cites paper B". Under
#' citation network convention (see [classify_nodes()]),
#' \itemize{
#'   \item Old foundational papers accumulate in-edges and are called
#'     \code{"source"} nodes.
#'   \item Recent papers not cited yet by other papers are called \code{"terminal"} nodes. These nodes are called source nodes in graph-theory terms.
#' }
#'
#' After building the network, use [check_dag()] to verify its acyclicity,
#' then run [traversal_weights()] and [mpa()] for the Main Path Analysis.
#'
#' @param data A data frame as returned by [fetch_openalex()], containing at
#'   least the columns \code{id} and \code{referenced_works}.
#' @param closed Logical. If \code{TRUE} (default), only citation links between
#'   papers present in \code{data} are included, producing a consistent
#'   network. If \code{FALSE}, all referenced works become nodes even if they
#'   do not appear in the \code{data}.
#'
#' @return A directed network \code{igraph} object. Vertex attributes include
#'   \code{name} (the paper ID), its \code{title}, \code{doi}, \code{year},
#'   the \code{first_author}, the \code{journal}, and \code{cited_by_count} when
#'   available.
#'
#' @seealso [fetch_openalex()], [check_dag()], [traversal_weights()], [mpa()]
#'
#' @examples
#' \dontrun{
#' papers <- fetch_openalex("main path analysis", n = 200)
#' g_raw  <- build_citation_network(papers)
#'
#' # Check for cycles and remove if needed. The presence of cycles usually
#' # indicate a problem with the data, for this kind of network.
#' check_dag(g_raw)
#' g_dag <- remove_cycles(g_raw)
#'
#' # Run MPA
#' g      <- traversal_weights(g_dag)
#' result <- mpa(g)
#' plot_mpa(g, result, scope = "full")
#' }
#'
#' @export
build_citation_network <- function(data, closed = TRUE) {

  if (is.null(data) || !is.data.frame(data) || nrow(data) == 0L) {
    rlang::abort("`data` must be a non-empty data frame from fetch_openalex() or similar.")
  }

  missing_cols <- setdiff(c("id", "referenced_works"), names(data))
  if (length(missing_cols) > 0L) {
    rlang::abort(sprintf(
      "Required column(s) missing from `data`: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }

  if (!is.list(data$referenced_works)) {
    rlang::abort("`referenced_works` must be a list column (each element is a character vector).")
  }

  all_ids <- data$id

  # --- Build edge list --------------------------------------------------------
  edge_list <- lapply(seq_len(nrow(data)), function(i) {
    refs <- data$referenced_works[[i]]
    if (length(refs) == 0L) return(NULL)
    if (closed) refs <- refs[refs %in% all_ids]
    if (length(refs) == 0L) return(NULL)
    data.frame(from = data$id[i], to = refs, stringsAsFactors = FALSE)
  })

  edge_df <- do.call(rbind, Filter(Negate(is.null), edge_list))

  if (is.null(edge_df) || nrow(edge_df) == 0L) {
    hint <- if (closed)
      " Try closed = FALSE to include references outside the dataset."
    else
      ""
    rlang::abort(paste0("No citation links found in the data.", hint))
  }

  # --- Vertex attribute table -------------------------------------------------
  attr_cols <- intersect(
    c("id", "title", "doi", "year", "first_author",
      "journal", "abstract", "cited_by_count"),
    names(data)
  )
  vattr <- data[, attr_cols, drop = FALSE]

  # When closed = FALSE, add stub rows for external referenced works
  extra_ids <- setdiff(unique(c(edge_df$from, edge_df$to)), vattr$id)
  if (length(extra_ids) > 0L) {
    stub <- data.frame(
      id             = extra_ids,
      title          = NA_character_,
      doi            = NA_character_,
      year           = NA_integer_,
      first_author   = NA_character_,
      journal        = NA_character_,
      abstract       = NA_character_,
      cited_by_count = NA_integer_,
      stringsAsFactors = FALSE
    )
    stub <- stub[, intersect(names(stub), attr_cols), drop = FALSE]
    vattr <- rbind(vattr, stub)
  }

  # --- Build igraph -----------------------------------------------------------
  g <- igraph::graph_from_data_frame(
    d        = edge_df,
    directed = TRUE,
    vertices = vattr
  )

  message(sprintf(
    "Citation network: %d nodes, %d edges%s.",
    igraph::vcount(g),
    igraph::ecount(g),
    if (closed) " (closed)" else " (open - includes external references)"
  ))

  g
}
