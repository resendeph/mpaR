# Tests for export_mpa_gexf(), export_mpa_graphml() and read_gephi_export()

el_small <- data.frame(from = c(1, 1, 2, 3, 3, 4, 5, 6),
                       to   = c(2, 3, 4, 4, 5, 6, 6, 7))

setup_mp <- function() {
  g  <- traversal_weights(el_small)
  mp <- main_path(g, type = "global", weight = "SPC")
  list(g = g, mp = mp)
}

test_that("GEXF export is well-formed and round-trips through read_gephi_export()", {
  s <- setup_mp()
  f <- tempfile(fileext = ".gexf")
  on.exit(unlink(f))
  expect_message(export_mpa_gexf(s$g, s$mp, f), "5 on main path")
  expect_silent(xml2::read_xml(f))

  g2 <- suppressMessages(read_gephi_export(f))
  expect_equal(igraph::vcount(g2), igraph::vcount(s$g))
  expect_equal(igraph::ecount(g2), igraph::ecount(s$g))
  expect_equal(igraph::V(g2)$name, igraph::V(s$g)$name)

  on_v <- igraph::V(s$g)$name %in% igraph::V(s$mp)$name
  expect_identical(igraph::V(g2)$on_main_path, on_v)
  expect_equal(sum(igraph::E(g2)$on_main_path), igraph::ecount(s$mp))

  # depth is the longest-path layer; node weights match node_weights()
  expect_equal(igraph::V(g2)$depth, c(0L, 1L, 1L, 2L, 2L, 3L, 4L))
  nw <- node_weights(el_small)
  expect_equal(igraph::V(g2)$SPLC, nw$SPLC)

  # edge weights survive, and the GEXF weight is SPC (first present)
  expect_equal(igraph::E(g2)$SPLC, igraph::E(s$g)$SPLC)
  expect_equal(igraph::E(g2)$weight, igraph::E(s$g)$SPC)
})

test_that("the spine layout puts the main path on x = 0", {
  s <- setup_mp()
  f <- tempfile(fileext = ".gexf")
  on.exit(unlink(f))
  suppressMessages(export_mpa_gexf(s$g, s$mp, f))
  g2 <- suppressMessages(read_gephi_export(f))
  on <- igraph::V(g2)$on_main_path
  expect_true(all(igraph::V(g2)$x[on] == 0))    # a single chain: all at 0
  expect_true(all(igraph::V(g2)$x[!on] != 0))
  expect_equal(igraph::V(g2)$y, -igraph::V(g2)$depth * 60)
})

test_that("spine layout spreads branching main paths without overlaps", {
  g  <- traversal_weights(el_small)
  mp <- main_path(g, type = "key_route", weight = "SPC", k = 3)
  a  <- mpaR:::.mpa_annotations(g, mp, "test")
  pos <- mpaR:::.spine_layout(a$depth, a$on_v)
  expect_equal(anyDuplicated(paste(pos[, 1], pos[, 2])), 0L)
  # within each depth, main-path vertices are the ones nearest the centre
  for (d in unique(a$depth)) {
    i <- a$depth == d
    if (any(a$on_v[i]) && any(!a$on_v[i])) {
      expect_lt(max(abs(pos[i & a$on_v, 1])), min(abs(pos[i & !a$on_v, 1])))
    }
  }
})

test_that("layout options: none, layered, matrix", {
  s <- setup_mp()
  f <- tempfile(fileext = ".gexf")
  on.exit(unlink(f))

  suppressMessages(export_mpa_gexf(s$g, s$mp, f, layout = "none"))
  expect_false(any(grepl("viz:position", readLines(f))))

  lay <- cbind(seq_len(7) * 10, seq_len(7))
  suppressMessages(export_mpa_gexf(s$g, s$mp, f, layout = lay))
  g2 <- suppressMessages(read_gephi_export(f))
  expect_equal(igraph::V(g2)$x, lay[, 1])

  suppressMessages(export_mpa_gexf(s$g, s$mp, f, layout = "layered"))
  expect_silent(xml2::read_xml(f))

  expect_error(export_mpa_gexf(s$g, s$mp, f, layout = lay[-1, ]),
               "one row per vertex")
  expect_error(export_mpa_gexf(s$g, s$mp, f, layout = "circle"))
})

test_that("labels with XML special characters and other attributes are escaped", {
  g <- traversal_weights(el_small)
  igraph::V(g)$title <- c("A & B", "<i>x</i>", "say \"hi\"", "ok", NA,
                          "café", "f")
  igraph::V(g)$year  <- 2001:2007
  mp <- main_path(g, type = "global", weight = "SPC")
  f  <- tempfile(fileext = ".gexf")
  on.exit(unlink(f))
  suppressMessages(export_mpa_gexf(g, mp, f, weight = "SPLC"))
  g2 <- suppressMessages(read_gephi_export(f))
  expect_equal(igraph::V(g2)$title, igraph::V(g)$title)
  expect_identical(igraph::V(g2)$year, 2001:2007)
  expect_equal(igraph::E(g2)$weight, igraph::E(g)$SPLC)
})

test_that("graphs without names or weights still export", {
  g  <- igraph::graph_from_edgelist(cbind(c(1, 2, 2), c(2, 3, 4)))
  mp <- igraph::induced_subgraph(g, 1:3)
  f  <- tempfile(fileext = ".gexf")
  on.exit(unlink(f))
  suppressMessages(export_mpa_gexf(g, mp, f))
  expect_false(any(grepl('weight="', readLines(f))))
  g2 <- suppressMessages(read_gephi_export(f))
  expect_equal(sum(igraph::V(g2)$on_main_path), 3L)
})

test_that("GraphML export carries the same flags", {
  s <- setup_mp()
  f <- tempfile(fileext = ".graphml")
  on.exit(unlink(f))
  suppressMessages(export_mpa_graphml(s$g, s$mp, f))
  g2 <- suppressMessages(read_gephi_export(f))
  on_v <- igraph::V(s$g)$name %in% igraph::V(s$mp)$name
  expect_identical(as.logical(igraph::V(g2)$on_main_path), on_v)
  expect_equal(sum(as.logical(igraph::E(g2)$on_main_path)),
               igraph::ecount(s$mp))
  expect_equal(as.numeric(igraph::V(g2)$depth), c(0, 1, 1, 2, 2, 3, 4))
})

test_that("export rejects bad input", {
  s <- setup_mp()
  f <- tempfile(fileext = ".gexf")
  expect_error(export_mpa_gexf("x", s$mp, f), "igraph object")
  expect_error(export_mpa_gexf(s$g, "x", f), "igraph object")
  expect_error(export_mpa_gexf(s$g, s$mp, f, weight = "nope"), "not found")
  cyc <- igraph::make_ring(3, directed = TRUE)
  expect_error(export_mpa_gexf(cyc, cyc, f), "remove_cycles")
})

test_that("read_gephi_export() reads Gephi's prefixed viz elements and types", {
  # Shape of a file written by Gephi itself: numeric attribute ids,
  # viz: prefixed elements, typed attvalues
  gexf <- c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<gexf xmlns="http://gexf.net/1.3" xmlns:viz="http://gexf.net/1.3/viz" version="1.3">',
    '  <graph defaultedgetype="directed" mode="static">',
    '    <attributes class="node" mode="static">',
    '      <attribute id="0" title="year" type="integer"/>',
    '      <attribute id="1" title="core" type="boolean"/>',
    '    </attributes>',
    '    <nodes>',
    '      <node id="a" label="A"><attvalues><attvalue for="0" value="1999"/>',
    '        <attvalue for="1" value="true"/></attvalues>',
    '        <viz:size value="10.0"/><viz:position x="1.5" y="-2.0" z="0.0"/></node>',
    '      <node id="b" label="B"><attvalues><attvalue for="0" value="2004"/>',
    '        <attvalue for="1" value="false"/></attvalues>',
    '        <viz:size value="4.0"/><viz:position x="3.0" y="7.25" z="0.0"/></node>',
    '    </nodes>',
    '    <edges><edge id="0" source="b" target="a" weight="2.0"/></edges>',
    '  </graph>',
    '</gexf>'
  )
  f <- tempfile(fileext = ".gexf")
  on.exit(unlink(f))
  writeLines(gexf, f)
  g <- suppressMessages(read_gephi_export(f))
  expect_equal(igraph::V(g)$x, c(1.5, 3.0))
  expect_equal(igraph::V(g)$y, c(-2.0, 7.25))
  expect_equal(igraph::V(g)$size, c(10, 4))
  expect_identical(igraph::vertex_attr(g, "0"), c(1999L, 2004L))
  expect_identical(igraph::vertex_attr(g, "1"), c(TRUE, FALSE))
  expect_equal(igraph::E(g)$weight, 2)
})
