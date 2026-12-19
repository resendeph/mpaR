# Tests for remove_cycles()

el_cycle <- data.frame(from = c(1, 2, 3, 3), to = c(2, 3, 1, 4))

test_that("a single cycle loses exactly one arc and the rest is kept", {
  g <- remove_cycles(el_cycle, verbose = FALSE)
  expect_true(igraph::is_dag(g))
  expect_equal(igraph::ecount(g), 3L)
  rem <- attr(g, "removed_edges")
  expect_equal(nrow(rem), 1L)
  expect_named(rem, c("from", "to"))
})

test_that("method = 'dfs' removes exactly what check_dag() reports", {
  set.seed(7)
  g0 <- igraph::sample_gnp(40, 0.08, directed = TRUE)
  igraph::V(g0)$name <- paste0("v", seq_len(igraph::vcount(g0)))
  g  <- remove_cycles(g0, method = "dfs", verbose = FALSE)
  expect_true(igraph::is_dag(g))
  ref <- check_dag(g0, verbose = FALSE)$cycle_edges
  rem <- attr(g, "removed_edges")
  expect_setequal(paste(rem$from, rem$to), paste(ref$from, ref$to))
})

test_that("the 'eades' removal set is minimal and gives a DAG", {
  set.seed(11)
  g0 <- igraph::sample_gnp(60, 0.06, directed = TRUE)
  g  <- remove_cycles(g0, verbose = FALSE)
  expect_true(igraph::is_dag(g))

  # putting back any single removed arc must recreate a cycle
  rem <- attr(g, "removed_edges")
  expect_gt(nrow(rem), 0L)
  for (i in seq_len(nrow(rem))) {
    g_back <- igraph::add_edges(g, c(rem$from[i], rem$to[i]))
    expect_false(igraph::is_dag(g_back))
  }
})

test_that("'eades' removes no more arcs than 'dfs' on a citation network", {
  set.seed(3)
  n <- 400L
  from <- integer(0); to <- integer(0)
  for (i in 2:n) {
    tg <- unique(sample.int(i - 1L, min(i - 1L, 4L), replace = TRUE))
    from <- c(from, rep(i, length(tg))); to <- c(to, tg)
  }
  pick <- sample(length(from), 15)
  el   <- data.frame(from = c(from, to[pick]), to = c(to, from[pick]))

  n_eades <- nrow(attr(remove_cycles(el, verbose = FALSE), "removed_edges"))
  n_dfs   <- nrow(attr(remove_cycles(el, method = "dfs", verbose = FALSE),
                       "removed_edges"))
  expect_lte(n_eades, n_dfs)
})

test_that("self-loops and mutual citations are handled", {
  el <- data.frame(from = c(1, 2, 3, 4, 5), to = c(2, 1, 3, 5, 6))
  g  <- remove_cycles(el, verbose = FALSE)
  expect_true(igraph::is_dag(g))
  expect_equal(nrow(attr(g, "removed_edges")), 2L)   # one of 1<->2, and 3->3
  expect_true(any(attr(g, "removed_edges")$from == "3" &
                  attr(g, "removed_edges")$to == "3"))
})

test_that("edge attributes survive and a DAG is returned unchanged", {
  el <- cbind(el_cycle, w = c(10, 20, 30, 40))
  g  <- remove_cycles(el, verbose = FALSE)
  expect_true("w" %in% igraph::edge_attr_names(g))
  expect_length(igraph::E(g)$w, 3L)

  dag <- data.frame(from = c(1, 2), to = c(2, 3))
  expect_message(g2 <- remove_cycles(dag), "already a DAG")
  expect_equal(igraph::ecount(g2), 2L)
  expect_equal(nrow(attr(g2, "removed_edges")), 0L)
})

test_that("the output feeds traversal_weights()", {
  g  <- remove_cycles(el_cycle, verbose = FALSE)
  gw <- traversal_weights(g)
  expect_true(all(c("SPC", "SPLC", "SPNP") %in% igraph::edge_attr_names(gw)))
})

test_that("verbose output reports the count", {
  expect_message(remove_cycles(el_cycle), "Removed 1 of 4 arcs")
})

test_that("bad input is rejected", {
  expect_error(remove_cycles("x"), "igraph object or a data frame")
  expect_error(remove_cycles(igraph::make_ring(3)), "must be directed")
  expect_error(remove_cycles(el_cycle, method = "nope"))
})
