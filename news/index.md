# Changelog

## rgi2lab 0.1.1

- [`rgi_heatmap()`](https://bjklab.github.io/rgi2lab/reference/rgi_heatmap.md)
  gains `feature_label_wrap` (`TRUE` by default), which wraps feature
  labels longer than 40 characters, such as CARD’s longer gene names,
  onto two lines. This leaves more of the plot’s width for the tiles, so
  that narrow panels’ labels and the sample labels fit. Set it to
  `FALSE` to keep each label on one line.
- The heatmaps in
  [`vignette("rgi-heatmap")`](https://bjklab.github.io/rgi2lab/articles/rgi-heatmap.md)
  are taller, to fit the two-line labels.

## rgi2lab 0.1.0

- First version, with four core functions, following the design of
  sylph2lab and funprofiler2lab:
  [`rgi_aggregate()`](https://bjklab.github.io/rgi2lab/reference/rgi_aggregate.md),
  [`rgi_timeline()`](https://bjklab.github.io/rgi2lab/reference/rgi_timeline.md),
  [`rgi_heatmap()`](https://bjklab.github.io/rgi2lab/reference/rgi_heatmap.md)
  and
  [`rgi_feature_plot()`](https://bjklab.github.io/rgi2lab/reference/rgi_feature_plot.md)
  (with
  [`rgi_feature_abundance()`](https://bjklab.github.io/rgi2lab/reference/rgi_feature_abundance.md)
  for its values).
- [`rgi_aggregate()`](https://bjklab.github.io/rgi2lab/reference/rgi_aggregate.md)
  filters genes by coverage (`min_coverage`, 50% by default) and reads,
  and adds RPKM (from each sample’s total reads) and each gene’s share
  of the resistome. Samples with no resistance genes are kept, as a
  single row with `aro_term` `NA`.
- [`rgi_mapping_stats()`](https://bjklab.github.io/rgi2lab/reference/rgi_mapping_stats.md)
  reads each sample’s `overall_mapping_stats.txt`.
- [`rgi_timeline()`](https://bjklab.github.io/rgi2lab/reference/rgi_timeline.md)
  is the cohort sampling timeline of `sylph2lab::sylph_timeline()` and
  `funprofiler2lab::funprofiler_timeline()`, for users working with RGI
  results alone.
- Example `rgi bwt` results of 18 runs and the run table from BioProject
  PRJNA1556220
  ([`rgi_example()`](https://bjklab.github.io/rgi2lab/reference/rgi_example.md)).
- A pkgdown website, <https://bjklab.github.io/rgi2lab/>, built and
  deployed to the `gh-pages` branch by a GitHub Actions workflow on
  every push to `main`.
