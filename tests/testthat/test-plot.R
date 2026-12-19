# Tests for plot_mpa() and the layout helpers in R/layout.R

# Draw into a null device so tests leave no Rplots.pdf behind
quiet_plot <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot_mpa(...)
}

# Citation-style DAG: vertex i cites a few earlier vertices (i -> j, j < i)
citation_dag <- function(n, refs = 3L, seed = 1L) {
  set.seed(seed)
  from <- integer(0); to <- integer(0)
  for (i in 2:n) {
    tg   <- unique(sample.int(i - 1L, min(i - 1L, refs), replace = TRUE))
    from <- c(from, rep(i, length(tg))); to <- c(to, tg)
  }
  igraph::graph_from_edgelist(cbind(from, to), directed = TRUE)
}

el_small <- data.frame(from = c(1, 1, 2, 3, 3, 4, 5, 6),
                       to   = c(2, 3, 4, 4, 5, 6, 6, 7))


test_that("small graphs keep the full-graph Sugiyama layout", {
  g  <- traversal_weights(el_small)
  mp <- main_path(g, type = "global", weight = "SPC")
  ref <- igraph::layout_with_sugiyama(g)$layout

  for (sc in c("full", "component", "path")) {
    res <- quiet_plot(g, mp, scope = sc)
    expect_equal(res$layout, ref)
    expect_equal(nrow(res$plotted_layout), igraph::vcount(res$plotted_graph))
  }
  res <- quiet_plot(g, mp, scope = "path")
  idx <- match(igraph::V(mp)$name, igraph::V(g)$name)
  expect_equal(res$plotted_layout, ref[idx, , drop = FALSE])
})

test_that("a user-supplied layout is used and subsetted", {
  g   <- traversal_weights(el_small)
  mp  <- main_path(g, type = "global", weight = "SPC")
  lay <- cbind(seq_len(igraph::vcount(g)), 0)
  res <- quiet_plot(g, mp, scope = "path", layout = lay)
  idx <- match(igraph::V(mp)$name, igraph::V(g)$name)
  expect_equal(res$plotted_layout, lay[idx, , drop = FALSE])
  expect_error(quiet_plot(g, mp, layout = lay[-1, ]), "one row per vertex")
})

test_that("large graphs lay out only the plotted part", {
  g  <- traversal_weights(citation_dag(300L), method = "SPC")
  mp <- main_path(g, type = "key_route", weight = "SPC", k = 3)
  old <- options(mpaR.sugiyama_max = 100)
  on.exit(options(old))

  # path: laid out on its own, no full layout, no message for a tiny path
  expect_silent(res <- quiet_plot(g, mp, scope = "path"))
  expect_null(res$layout)
  expect_equal(nrow(res$plotted_layout), igraph::vcount(mp))

  # full: falls back to the layered layout, with a message
  expect_message(res <- quiet_plot(g, mp, scope = "full"), "layered layout")
  expect_equal(dim(res$layout), c(igraph::vcount(g), 2L))
  expect_equal(res$layout, mpaR:::.layered_layout(g))
})

test_that("layout_method = 'layered' never calls Sugiyama on the full graph", {
  g  <- traversal_weights(el_small)
  mp <- main_path(g, type = "global", weight = "SPC")
  res <- quiet_plot(g, mp, scope = "path", layout_method = "layered")
  expect_null(res$layout)
  expect_equal(res$plotted_layout, mpaR:::.layered_layout(mp))
})

test_that(".sugiyama_size is close to the vertices plus dummies Sugiyama creates", {
  # an estimate: igraph versions differ slightly in how they assign layers
  g   <- citation_dag(120L, seed = 4L)
  sug <- igraph::layout_with_sugiyama(g)
  n_dummy <- if (is.null(sug$layout.dummy)) 0L else nrow(sug$layout.dummy)
  expect_equal(mpaR:::.sugiyama_size(g), igraph::vcount(g) + n_dummy,
               tolerance = 0.1)
  expect_true(is.na(mpaR:::.sugiyama_size(igraph::make_ring(4, directed = TRUE))))
})

test_that(".layered_layout respects topological order and separates components", {
  g   <- igraph::disjoint_union(citation_dag(60L, seed = 1L),
                                citation_dag(40L, seed = 2L))
  lay <- mpaR:::.layered_layout(g)
  expect_equal(dim(lay), c(igraph::vcount(g), 2L))

  el <- igraph::as_edgelist(g, names = FALSE)
  expect_true(all(lay[el[, 1], 2] > lay[el[, 2], 2]))   # arcs point downwards

  comp <- igraph::components(g)$membership
  r1 <- range(lay[comp == 1, 1]); r2 <- range(lay[comp == 2, 1])
  expect_true(r1[2] < r2[1] || r2[2] < r1[1])            # no horizontal overlap

  # no two vertices share a position
  expect_equal(anyDuplicated(paste(lay[, 1], lay[, 2])), 0L)
})
