library(igraph)

# Shared fixture -------------------------------------------------------------
#
#   1 --> 2 --> 3 --> 5
#         |
#         2 --> 4 --> 5
#
# SPC:  1->2 = 2, 2->3 = 1, 2->4 = 1, 3->5 = 1, 4->5 = 1
# Both source-to-sink paths have the same total SPC (2 + 1 + 1 = 4), so the
# global main path is tied: ties = "all" keeps both branches and
# ties = "first" keeps one of them.

make_weighted_dag <- function(method = "SPC") {
  el <- data.frame(from = c(1L, 2L, 2L, 3L, 4L),
                   to   = c(2L, 3L, 4L, 5L, 5L))
  traversal_weights(el, method = method)
}

# -----------------------------------------------------------------------
test_that("global main path with ties = 'first' is a single source-to-sink path", {
  g  <- make_weighted_dag()
  mp <- main_path(g, type = "global", weight = "SPC", ties = "first")

  deg_in  <- igraph::degree(mp, mode = "in")
  deg_out <- igraph::degree(mp, mode = "out")

  sources <- sum(deg_in  == 0L)
  sinks   <- sum(deg_out == 0L)

  expect_equal(sources, 1L)
  expect_equal(sinks,   1L)
  # Path graph: every node has in-degree <= 1 and out-degree <= 1
  expect_true(all(deg_in  <= 1L))
  expect_true(all(deg_out <= 1L))
})


test_that("global main path keeps both tied branches by default", {
  g  <- make_weighted_dag()
  mp <- main_path(g, type = "global", weight = "SPC")
  expect_equal(igraph::ecount(mp), 5L)
  expect_equal(sum(igraph::degree(mp, mode = "in")  == 0L), 1L)
  expect_equal(sum(igraph::degree(mp, mode = "out") == 0L), 1L)
})


test_that("global main path subgraph contains only valid edges", {
  g      <- make_weighted_dag()
  mp     <- main_path(g, type = "global")
  mp_el  <- igraph::as_edgelist(mp, names = TRUE)

  valid_edges <- c("1->2", "2->3", "2->4", "3->5", "4->5")
  found_edges <- paste0(mp_el[, 1], "->", mp_el[, 2])
  expect_true(all(found_edges %in% valid_edges))
})


test_that("local main path covers all sources", {
  g      <- make_weighted_dag()
  mp     <- main_path(g, type = "local")
  # With a single source (vertex 1), local = same start vertex as global
  deg_in <- igraph::degree(mp, mode = "in")
  expect_equal(sum(deg_in == 0L), 1L)
})


test_that("key_route main path with k=1 returns a connected subgraph", {
  g  <- make_weighted_dag()
  mp <- main_path(g, type = "key_route", k = 1L)
  expect_true(igraph::is_connected(mp, mode = "weak"))
})


test_that("key_route with k > number of edges clips to all edges", {
  g  <- make_weighted_dag()
  # k=100 should not error; it just uses all edges as seeds
  expect_no_error(main_path(g, type = "key_route", k = 100L))
})


test_that("main_path errors without traversal weights", {
  g_bare <- igraph::graph_from_edgelist(
    matrix(c(1,2,2,3), ncol = 2, byrow = TRUE), directed = TRUE
  )
  expect_error(main_path(g_bare), regexp = "traversal_weights")
})


test_that("mpa() convenience wrapper returns same result as two-step call", {
  el <- data.frame(from = c(1L, 2L, 2L, 3L, 4L),
                   to   = c(2L, 3L, 4L, 5L, 5L))

  mp_wrapper   <- mpa(el, type = "global", weight = "SPC")
  g_w          <- traversal_weights(el, method = "SPC")
  mp_two_step  <- main_path(g_w, type = "global", weight = "SPC")

  expect_equal(
    sort(igraph::E(mp_wrapper)$SPC),
    sort(igraph::E(mp_two_step)$SPC)
  )
})


test_that("all three weight methods produce a valid global path", {
  el <- data.frame(from = c(1L, 2L, 2L, 3L, 4L),
                   to   = c(2L, 3L, 4L, 5L, 5L))
  for (w in c("SPC", "SPLC", "SPNP")) {
    g  <- traversal_weights(el, method = w)
    mp <- main_path(g, type = "global", weight = w)
    expect_true(igraph::vcount(mp) >= 2L,
                label = paste("vcount >= 2 for weight", w))
  }
})



# --- Pajek reference results ------------------------------------------------
# A 10-node citation network (arcs citing -> cited) and Pajek's results:
# Pajek 'Standard Global Main Path' and 'Key-Route Global Main Path' with one
# key route, both on SPC: 2 -> 1, 4 -> 2, 6 -> 4, 9 -> 6.
pajek_n10 <- function() {
  el <- data.frame(
    from = c(2, 3, 3, 4, 4, 5, 6, 6, 6, 7, 7, 8, 8, 9, 9, 9, 10, 10, 10),
    to   = c(1, 1, 2, 1, 2, 1, 5, 2, 4, 1, 2, 2, 1, 5, 6, 4,  2,  1,  5)
  )
  traversal_weights(el, method = "SPC")
}
arc_set <- function(h) {
  e <- igraph::as_edgelist(h, names = TRUE)
  sort(paste(e[, 1], e[, 2], sep = "|"))
}
pajek_global <- sort(c("2|1", "4|2", "6|4", "9|6"))

test_that("global and key-route (k = 1) main paths match Pajek", {
  g <- pajek_n10()
  for (ti in c("all", "first")) {
    expect_identical(arc_set(main_path(g, "global", "SPC", ties = ti)),
                     pajek_global)
    expect_identical(arc_set(main_path(g, "key_route", "SPC", k = 1,
                                       ties = ti)),
                     pajek_global)
  }
})


# --- Ties -------------------------------------------------------------------
diamond <- function() {
  traversal_weights(data.frame(from = c(1, 1, 2, 3), to = c(2, 3, 4, 4)))
}

test_that("ties = 'all' keeps tied routes in every method", {
  g <- diamond()
  expect_equal(igraph::ecount(main_path(g, "global")), 4L)
  expect_equal(igraph::ecount(main_path(g, "local")), 4L)
  expect_equal(igraph::ecount(main_path(g, "key_route", k = 1)), 4L)
})

test_that("ties = 'first' keeps a single route in every method", {
  g <- diamond()
  expect_equal(igraph::ecount(main_path(g, "global", ties = "first")), 2L)
  expect_equal(igraph::ecount(main_path(g, "local", ties = "first")), 2L)
  expect_equal(igraph::ecount(main_path(g, "key_route", k = 1,
                                        ties = "first")), 2L)
})

test_that("tied global main path is the union of all optimal paths", {
  # three routes from 1 to 6; two of them tie for the best total
  el <- data.frame(from = c(1, 1, 1, 2, 3, 4, 5),
                   to   = c(2, 3, 4, 5, 5, 6, 6))
  g  <- traversal_weights(el, method = "SPC")
  w  <- igraph::E(g)$SPC
  L  <- .dag_layers(g)
  lp <- .longest_paths(L, w)
  best <- max(lp$dp_fwd[L$sinks])
  on_opt <- lp$dp_fwd[L$from_v] + w + lp$dp_bwd[L$to_v] == best
  expect_identical(arc_set(main_path(g, "global", "SPC")),
                   arc_set(.sub_edges(g, which(on_opt))))
})


# --- Local search start rule and tolerance -------------------------------------
test_that("local search starts from the strongest source arc by default", {
  g  <- pajek_n10()
  mp <- main_path(g, "local", "SPC")
  # a single start: exactly one source in the result
  expect_equal(sum(igraph::degree(mp, mode = "in") == 0L), 1L)
  expect_identical(arc_set(mp), sort(c("2|1", "4|1", "4|2", "6|4", "9|6")))

  # starting from every source covers far more of the network
  mp_all <- main_path(g, "local", "SPC", start = "all_sources")
  expect_gt(igraph::ecount(mp_all), igraph::ecount(mp))
})

test_that("local threshold widens the path and 1 gives the classic search", {
  g  <- pajek_n10()
  m1 <- main_path(g, "local", "SPC", threshold = 1)
  m5 <- main_path(g, "local", "SPC", threshold = 0.5)
  expect_true(all(arc_set(m1) %in% arc_set(m5)))
  expect_gte(igraph::ecount(m5), igraph::ecount(m1))
})


# --- threshold outside the local search ----------------------------------------
test_that("threshold below 1 is ignored with a warning for global and key-route", {
  g <- pajek_n10()
  expect_warning(m <- main_path(g, "global", "SPC", threshold = 0.8),
                 "only applies to the local")
  expect_identical(arc_set(m), arc_set(main_path(g, "global", "SPC")))
  expect_warning(main_path(g, "key_route", "SPC", threshold = 0.8),
                 "only applies to the local")
  expect_error(main_path(g, "local", threshold = 1.5), "\\(0, 1\\]")
})

test_that("mpa() passes ties and start on to main_path()", {
  el <- data.frame(from = c(1, 1, 2, 3), to = c(2, 3, 4, 4))
  expect_equal(igraph::ecount(mpa(el, type = "global")), 4L)
  expect_equal(igraph::ecount(mpa(el, type = "global", ties = "first")), 2L)
})


# ── Backward local search and local key-route ──────────────────────────────

kr_toy <- function() {
  # key route a -> b; locally b -> c looks best, globally b -> d -> t2 is better
  el <- data.frame(from = c("s1", "s2", "a", "b", "b", "c", "d"),
                   to   = c("a",  "a",  "b", "c", "d", "t1", "t2"),
                   w    = c(5,    4,    10,  6,   5,   1,    9))
  igraph::graph_from_data_frame(el)
}
arcs_of <- function(h) {
  e <- igraph::as_edgelist(h)
  sort(paste(e[, 1], e[, 2], sep = "->"))
}

test_that("local key-route extends the key route with the local rule", {
  g <- kr_toy()
  expect_equal(arcs_of(main_path(g, "key_route", weight = "w", search = "local")),
               c("a->b", "b->c", "c->t1", "s1->a"))
  expect_equal(arcs_of(main_path(g, "key_route", weight = "w")),
               c("a->b", "b->d", "d->t2", "s1->a"))
  # tolerance: 5 >= 0.8 * 6 at b and 4 >= 0.8 * 5 at a, so everything is kept
  expect_no_warning(
    h <- main_path(g, "key_route", weight = "w", search = "local", threshold = 0.8))
  expect_equal(igraph::ecount(h), 7L)
})

test_that("backward local search starts from the strongest arc into a sink", {
  g <- kr_toy()
  expect_equal(arcs_of(main_path(g, "local", weight = "w", direction = "backward")),
               c("a->b", "b->d", "d->t2", "s1->a"))
  expect_equal(arcs_of(main_path(g, "local", weight = "w")),
               c("a->b", "b->c", "c->t1", "s1->a"))
  all_sinks <- main_path(g, "local", weight = "w", direction = "backward",
                         start = "all_sinks")
  expect_equal(arcs_of(all_sinks),
               c("a->b", "b->c", "b->d", "c->t1", "d->t2", "s1->a"))
})

test_that("backward search is the forward search of the reversed network", {
  set.seed(42)
  for (rep in 1:15) {
    n  <- 40
    el <- unique(data.frame(from = sample(2:n, 120, TRUE), to = NA))
    el$to <- vapply(el$from, function(f) sample.int(f - 1, 1), 1L)
    el <- unique(el)
    g  <- traversal_weights(el)
    gr <- traversal_weights(el[, c("to", "from")])
    flip <- function(h) {
      e <- igraph::as_edgelist(h)
      sort(paste(e[, 2], e[, 1], sep = "->"))
    }
    for (ti in c("all", "first")) for (th in c(1, 0.7)) {
      for (st in c("max", "all")) {
        b <- main_path(g, "local", weight = "SPC", direction = "backward",
                       ties = ti, threshold = th,
                       start = if (st == "max") "max" else "all_sinks")
        f <- main_path(gr, "local", weight = "SPC", ties = ti, threshold = th,
                       start = if (st == "max") "max" else "all_sources")
        expect_equal(arcs_of(b), flip(f))
      }
    }
  }
})

test_that("local key-route contains the key routes and reaches sources and sinks", {
  g  <- traversal_weights(data.frame(from = c(1, 1, 2, 3, 2, 4, 5, 6),
                                     to   = c(2, 3, 4, 4, 5, 5, 6, 7)))
  for (k in 1:4) {
    h <- main_path(g, "key_route", weight = "SPC", k = k, search = "local")
    top <- order(igraph::E(g)$SPC, decreasing = TRUE)[seq_len(k)]
    e <- igraph::as_edgelist(g)[top, , drop = FALSE]
    expect_true(all(paste(e[, 1], e[, 2]) %in%
                    paste(igraph::as_edgelist(h)[, 1], igraph::as_edgelist(h)[, 2])))
    expect_true(all(igraph::degree(h, mode = "in")[
      igraph::degree(h, mode = "in") == 0] == 0))
    src_h <- igraph::V(h)$name[igraph::degree(h, mode = "in") == 0]
    snk_h <- igraph::V(h)$name[igraph::degree(h, mode = "out") == 0]
    expect_true(all(igraph::degree(g, src_h, mode = "in") == 0))
    expect_true(all(igraph::degree(g, snk_h, mode = "out") == 0))
  }
  # k_range works with the local search too
  expect_s3_class(main_path(g, "key_route", search = "local", k_range = c(2, 3)),
                  "igraph")
})

test_that("direction, search and start are checked", {
  g <- kr_toy()
  expect_error(main_path(g, "global", weight = "w", direction = "backward"),
               "only used with type")
  expect_error(main_path(g, "local", weight = "w", search = "local"),
               "only used with type")
  expect_error(main_path(g, "local", weight = "w", start = "all_sinks"),
               "only used with direction")
  expect_error(main_path(g, "local", weight = "w", direction = "backward",
                         start = "all_sources"), "all_sinks")
  expect_warning(main_path(g, "key_route", weight = "w", threshold = 0.9),
                 "local searches")
})

test_that("mpa() passes the new arguments on", {
  el <- data.frame(from = c(1, 1, 2, 3, 3, 4, 5, 6),
                   to   = c(2, 3, 4, 4, 5, 6, 6, 7))
  g  <- traversal_weights(el, method = "SPC")
  expect_equal(arcs_of(mpa(el, "local", direction = "backward")),
               arcs_of(main_path(g, "local", direction = "backward")))
  expect_equal(arcs_of(mpa(el, "key_route", k = 2, search = "local")),
               arcs_of(main_path(g, "key_route", k = 2, search = "local")))
  expect_equal(arcs_of(mpa(el, normalize = TRUE)), arcs_of(mpa(el)))
})

test_that("local key-route matches Pajek on a network built to test the tolerance", {
  # small.net has hand-set arc values (no traversal weights) and branches
  # within several tolerances; the other files are Pajek's Local Search >
  # Key-Route results (1 key route) at four tolerances.
  dir <- test_path("fixtures", "pajek_small")
  g <- suppressMessages(read_pajek(file.path(dir, "small.net"), weight_attr = "value"))
  for (t in c("000", "002", "005", "010")) {
    pj <- suppressMessages(read_pajek(file.path(dir, paste0("keyroute_k1_tol", t, ".net"))))
    mp <- main_path(g, "key_route", weight = "value", k = 1, search = "local",
                    threshold = 1 - as.integer(t) / 100)
    expect_equal(arcs_of(mp), arcs_of(pj), label = paste("tolerance", t))
  }
})
