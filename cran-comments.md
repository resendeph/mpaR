# CRAN submission comments

## Summary

This is an update of mpaR (0.5.0 to 0.6.0), which is already on CRAN. The
details are in NEWS.md.

* `main_path()` now keeps tied arcs and paths by default, its local search
  starts from the highest-weight arc leaving a source, and `threshold` only
  applies to the local searches. This changes the default results of
  `main_path()` and `mpa()`, which now give the same main paths as Pajek. The
  previous results are still available with `ties = "first"` and
  `start = "all_sources"`.
* `main_path()` gains two searches: backward local search and local
  key-route.
* New functions `remove_cycles()`, `export_mpa_gexf()` and
  `export_mpa_graphml()`.
* `traversal_weights()` gains `normalize`, and now also works on networks
  where the number of paths is too large to store as a double.
* Bug fixes in `plot_mpa()`, `read_pajek()` and `read_gephi_export()`.

## Test environments

* Local Windows 11, R (FILL IN)
* win-builder, R-devel
* win-builder, R release
* R-hub: Ubuntu (R-devel), macOS Apple Silicon (R-devel), Windows (R-devel)

## R CMD check results

FILL IN after the checks (target: 0 errors | 0 warnings | 0 notes)

The incoming-check "Possibly misspelled words in DESCRIPTION" note, if it
appears, refers to words that are correct as written: author surnames from
the cited reference (Hummon, Doreian), the method's abbreviation (MPA) and
its three traversal-weight measures (SPC, SPLC, SPNP), supported file formats
(Pajek, Gephi, gexf, graphml), and the imported package name (igraph).

## Downstream dependencies

There are currently no reverse dependencies on CRAN.
