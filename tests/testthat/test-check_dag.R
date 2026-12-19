library(igraph)

test_that("a DAG passes", {
  el <- data.frame(from = c(1, 2, 3), to = c(2, 3, 4))
  r  <- check_dag(el, verbose = FALSE)
  expect_true(r$is_dag)
  expect_null(r$cycle_edges)
  expect_identical(r$n_cycle_edges, 0L)
  expect_identical(check_dag(el, verbose = FALSE, method = "eades"), r)
})

test_that("both methods report edges whose removal gives a DAG", {
  el <- data.frame(from = c(1, 2, 3, 3), to = c(2, 3, 1, 4))
  for (m in c("dfs", "eades")) {
    r <- check_dag(el, verbose = FALSE, method = m)
    expect_false(r$is_dag)
    expect_equal(r$n_cycle_edges, nrow(r$cycle_edges))
    drop <- paste(el$from, el$to) %in%
      paste(r$cycle_edges$from, r$cycle_edges$to)
    expect_true(is_dag(graph_from_data_frame(el[!drop, ])))
  }
})

test_that("method = 'eades' lists what remove_cycles() removes", {
  set.seed(7)
  n  <- 300
  el <- data.frame(from = sample(n, 900, TRUE), to = sample(n, 900, TRUE))
  el <- el[el$from != el$to, ]
  el <- el[!duplicated(el), ]
  r  <- check_dag(el, verbose = FALSE, method = "eades")
  rc <- attr(remove_cycles(el, verbose = FALSE), "removed_edges")
  expect_equal(r$cycle_edges, rc, ignore_attr = TRUE)
  expect_lte(r$n_cycle_edges,
             check_dag(el, verbose = FALSE, method = "dfs")$n_cycle_edges)
})

test_that("the message prints at most ten edges", {
  # ten disjoint 2-cycles plus two more
  el <- data.frame(from = c(seq(1, 23, 2), seq(2, 24, 2)),
                   to   = c(seq(2, 24, 2), seq(1, 23, 2)))
  msg <- tryCatch(check_dag(el), message = function(m) conditionMessage(m))
  expect_match(msg, "12 cycle-creating")
  expect_match(msg, "and 2 more")
  expect_equal(lengths(regmatches(msg, gregexpr("->", msg))), 10L)
})

test_that("unknown method is an error", {
  el <- data.frame(from = 1, to = 2)
  expect_error(check_dag(el, method = "exact"))
})
