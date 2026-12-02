test_that("rgi_feature_abundance() sums matching genes per sample", {
  g <- fixture_genes()
  a <- rgi_feature_abundance(g, "tet(Q)")
  expect_equal(a$sample_id, c("A", "B", "C"))
  expect_equal(a$abundance, c(250, 0, 200))
  expect_equal(a$n_genes, c(1L, 0L, 1L))

  # case-insensitive exact match, several features
  a <- rgi_feature_abundance(g, c("ermb", "TET(Q)"))
  expect_equal(a$abundance, c(1000 / 0.75 + 250, 0, 200))

  # multi-valued columns match one of their values
  a <- rgi_feature_abundance(g, "tetracycline antibiotic",
                             level = "drug_class")
  expect_equal(a$abundance, c(250, 0, 600))
  expect_equal(a$n_genes, c(1L, 0L, 2L))
  expect_warning(a <- rgi_feature_abundance(g, "macrolide",
                                            level = "drug_class"),
                 "matched no genes")
  expect_equal(a$abundance, c(0, 0, 0))

  # regex and fixed
  a <- rgi_feature_abundance(g, "^t", match = "regex")
  expect_equal(a$abundance, c(250, 0, 600))
  a <- rgi_feature_abundance(g, "(Q)", match = "fixed")
  expect_equal(a$abundance, c(250, 0, 200))
  expect_warning(rgi_feature_abundance(g, "nope"), "matched no genes")
  expect_error(rgi_feature_abundance(g, c("a", "b"), match = "regex"),
               "single string")
})

test_that("rgi_feature_abundance() CLR over the resistome", {
  g <- fixture_genes()
  expect_message(a <- rgi_feature_abundance(g, "ErmB", clr = TRUE,
                                            pseudocount = 1),
                 "no composition")
  # A: ErmB, tet(Q), and TolC absent (pseudocount)
  x <- c(1000 / 0.75, 250, 1)
  expect_equal(a$clr[1], log(x[1]) - mean(log(x)))
  expect_true(is.na(a$clr[2]))
  y <- c(1, 200, 400)
  expect_equal(a$clr[3], log(1) - mean(log(y)))
})

test_that("rgi_feature_abundance() keeps per-sample columns", {
  g <- example_genes()
  a <- rgi_feature_abundance(g, "ErmB", keep = c("host_subject_id",
                                                 "isolation_source"))
  expect_equal(nrow(a), 18)
  expect_equal(names(a), c("sample_id", "host_subject_id",
                           "isolation_source", "abundance", "n_genes"))
  expect_error(rgi_feature_abundance(g, "ErmB", keep = "aro_term"),
               "one value per sample")
})

test_that("rgi_feature_plot() draws box, trajectory and change plots", {
  g <- example_genes()
  p <- rgi_feature_plot(g, "ErmB", group = "isolation_source")
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 18)
  expect_silent(ggplot2::ggplot_build(p))

  p <- rgi_feature_plot(g, "tetracycline antibiotic", level = "drug_class",
                        log10 = TRUE)
  expect_silent(ggplot2::ggplot_build(p))

  p <- rgi_feature_plot(g, "ErmB", group = "isolation_source", clr = TRUE)
  expect_match(p$labels$y, "CLR")

  p <- rgi_feature_plot(g, "ErmB", subject = "host_subject_id",
                        time = "collection_date")
  expect_s3_class(p$data$.x, "Date")
  expect_silent(ggplot2::ggplot_build(p))

  # subjects with one sample in a panel get no line, and no warning
  p <- rgi_feature_plot(g, "ErmB", subject = "host_subject_id",
                        time = "collection_date", group = "isolation_source")
  expect_silent(ggplot2::ggplot_build(p))

  expect_message(
    p <- rgi_feature_plot(g, "ErmB", subject = "host_subject_id",
                          time = "collection_date", type = "both",
                          italic = TRUE),
    "single sample"
  )
  expect_s3_class(p, "patchwork")

  one <- g[g$host_subject_id %in% c("GOL_018", "GOL_034"), ]
  expect_error(
    suppressMessages(rgi_feature_plot(one, "ErmB",
                                      subject = "host_subject_id",
                                      type = "change")),
    "No subject has more than one sample"
  )
})

test_that("log_breaks gives 0 and readable steps", {
  expect_equal(rgi2lab:::log_breaks(c(0, 1000)), c(0, 1, 10, 100, 1000))
  b <- rgi2lab:::log_breaks(c(15, 800))
  expect_true(length(b) >= 4)
  expect_equal(rgi2lab:::log_breaks(c(0, 0)), 0)
  expect_equal(rgi2lab:::log_breaks(c(0, 0.4)), pretty(c(0, 0.4)))
})
