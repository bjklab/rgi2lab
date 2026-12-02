test_that("rgi_timeline() plots one point per sample", {
  p <- example_genes()
  g <- rgi_timeline(p, site = "isolation_source")
  expect_s3_class(g, "ggplot")
  expect_equal(nrow(g$data), length(unique(p$sample_id)))
  expect_silent(ggplot2::ggplot_build(g))

  runs <- utils::read.csv(rgi_example("runs"))
  g <- rgi_timeline(runs, sample = "run_accession", x_axis = "calendar-day")
  expect_equal(nrow(g$data), nrow(runs))
  expect_s3_class(g$data$x, "Date")
  # same-day samples are spread vertically, not stacked
  expect_equal(anyDuplicated(g$data[c("subject", "x", "y")]), 0)
  expect_true(any(grepl("GOL_001<br>\\(6 samples\\)", g$data$label)))
  expect_true(any(grepl("GOL_034<br>\\(1 sample\\)", g$data$label)))
  expect_silent(ggplot2::ggplot_build(g))
})

test_that("rgi_timeline() x_axis sets day 0 per subject or per study", {
  d <- toy_cohort()   # A: Jan 1, Jan 8; B: Feb 1, Mar 1; C: Jan 15
  x_of <- function(g) {
    x <- unique(g$data[c("sample", "x")])
    stats::setNames(x$x, x$sample)
  }

  g <- rgi_timeline(d, subject = "subject")
  expect_equal(x_of(g)[c("a1", "a2", "b1", "b2", "c1")],
               c(a1 = 0, a2 = 7, b1 = 0, b2 = 28, c1 = 0))
  expect_equal(g$labels$x, "Days since subject's first sample")

  g <- rgi_timeline(d, subject = "subject", x_axis = "study-day")
  expect_equal(x_of(g)[c("a1", "a2", "b1", "b2", "c1")],
               c(a1 = 0, a2 = 7, b1 = 31, b2 = 59, c1 = 14))
  expect_equal(g$labels$x, "Days since study's first sample")
  expect_silent(ggplot2::ggplot_build(g))

  g <- rgi_timeline(d, subject = "subject", x_axis = "calendar")
  expect_s3_class(g$data$x, "Date")
  expect_equal(g$labels$x, "Collection date")

  expect_error(rgi_timeline(d, subject = "subject", x_axis = "week"),
               "should be one of")
})

test_that("rgi_timeline() colours by site, subject or a subject feature", {
  d <- toy_cohort()
  d$site <- rep(c("stool", "skin", "stool", "skin", "stool"), each = 2)
  d$age <- c(a = 40, b = 65, c = 52)[substr(d$sample_id, 1, 1)]

  # default: the site column, or the subject without one
  g <- rgi_timeline(d, subject = "subject", site = "site")
  expect_equal(rlang::as_label(g$layers[[2]]$mapping$fill), "site")
  expect_equal(g$labels$fill, "Site")
  g <- rgi_timeline(d, subject = "subject")
  expect_equal(rlang::as_label(g$layers[[2]]$mapping$fill), "subject")

  # a subject-level column
  g <- rgi_timeline(d, subject = "subject", site = "site",
                      color_var = "group")
  expect_equal(rlang::as_label(g$layers[[2]]$mapping$fill), "feature")
  expect_equal(g$labels$fill, "Group")
  fs <- unique(g$data[c("subject", "feature")])
  expect_equal(fs$feature[order(fs$subject)], c("case", "control", "control"))
  expect_silent(ggplot2::ggplot_build(g))

  # numeric features get a continuous scale
  g <- rgi_timeline(d, subject = "subject", color_var = "age",
                      color_label = "Age (years)")
  expect_equal(g$labels$fill, "Age (years)")
  expect_true(inherits(g$scales$get_scales("fill"), "ScaleContinuous"))
  expect_silent(ggplot2::ggplot_build(g))

  # a vector, one value per row
  arm <- ifelse(d$subject == "A", "drug", "placebo")
  g <- rgi_timeline(d, subject = "subject", color_var = arm)
  expect_equal(g$labels$fill, "Subject feature")
  expect_equal(unique(g$data$feature[g$data$subject == "A"]), "drug")
  g <- rgi_timeline(d, subject = "subject", color_var = arm,
                      color_label = "Arm")
  expect_equal(g$labels$fill, "Arm")

  # errors and warnings
  expect_error(rgi_timeline(d, subject = "subject", color_var = "site"),
               NA)
  expect_error(rgi_timeline(d, subject = "subject", color_var = "nope"),
               "not found")
  expect_error(rgi_timeline(d, subject = "subject", color_var = arm[-1]),
               "one value per row")
  expect_error(rgi_timeline(d, subject = "subject", color_var = "aro_term"),
               "varies within 3 subject")
  expect_warning(rgi_timeline(d, subject = "subject", color_label = "X"),
                 "ignored")
})

test_that("rgi_timeline() facets by site or a subject feature", {
  d <- toy_cohort()   # A: case; B, C: control
  d$site <- rep(c("stool", "skin", "stool", "skin", "stool"), each = 2)
  panels <- function(g) {
    b <- ggplot2::ggplot_build(g)
    as.character(b$layout$layout$facet)
  }
  rows_in <- function(g, panel) {
    r <- unique(g$data[g$data$facet == panel, c("subject", "row")])
    r$subject[order(-r$row)]
  }

  # no facets by default
  g <- rgi_timeline(d, subject = "subject")
  expect_s3_class(g$facet, "FacetNull")

  # a subject-level column: one panel per value, one column
  g <- rgi_timeline(d, subject = "subject", facet_var = "group")
  expect_s3_class(g$facet, "FacetWrap")
  expect_equal(g$facet$params$ncol, 1)
  expect_equal(panels(g), c("case", "control"))
  expect_equal(rows_in(g, "case"), "A")
  expect_equal(rows_in(g, "control"), c("C", "B"))   # by first sample
  expect_s3_class(g$theme$strip.background, "element_blank")
  expect_silent(ggplot2::ggplot_build(g))

  # "site": a subject sampled at two sites appears in both panels
  g <- rgi_timeline(d, subject = "subject", site = "site",
                      facet_var = "site")
  expect_equal(panels(g), c("skin", "stool"))
  expect_equal(rows_in(g, "skin"), c("A", "B"))
  expect_equal(rows_in(g, "stool"), c("A", "C", "B"))
  expect_equal(nrow(g$data), 5)
  expect_error(rgi_timeline(d, subject = "subject", facet_var = "site"),
               "needs a `site`")

  # a vector, with factor levels setting the panel order and NA last
  arm <- factor(ifelse(d$subject == "A", "drug", "placebo"),
                levels = c("placebo", "drug"))
  arm[d$subject == "C"] <- NA
  g <- rgi_timeline(d, subject = "subject", facet_var = arm,
                      color_var = "group")
  expect_equal(panels(g), c("placebo", "drug", "(missing)"))
  expect_equal(rows_in(g, "(missing)"), "C")
  expect_silent(ggplot2::ggplot_build(g))

  # errors
  expect_error(rgi_timeline(d, subject = "subject", facet_var = "nope"),
               "`facet_var`.*not found")
  expect_error(rgi_timeline(d, subject = "subject", facet_var = "aro_term"),
               "`facet_var` must be a subject feature")
  expect_error(rgi_timeline(d, subject = "subject", facet_var = 1:3),
               "one value per row")
})

test_that("rgi_timeline() drops undated samples with a warning", {
  d <- toy_cohort()
  d$collection_date[d$sample_id == "c1"] <- "missing"
  expect_warning(g <- rgi_timeline(d, subject = "subject"), "left out")
  expect_false("c1" %in% g$data$sample)
  expect_equal(g$data$day[g$data$sample == "a2"], 7)
  expect_error(rgi_timeline(d, subject = "nope"), "not found")
})

