test_that("rgi_heatmap() plots the top genes, keeping empty samples", {
  g <- fixture_genes()
  p <- rgi_heatmap(g)
  expect_s3_class(p, "ggplot")
  expect_equal(levels(p$data$sample), c("A", "B", "C"))
  expect_equal(sort(levels(p$data$feature)), sort(c("ErmB", "tet(Q)", "TolC")))
  # log10 by default; B and undetected genes are NA
  v <- p$data[p$data$sample == "A" & p$data$feature == "tet(Q)", ]
  expect_equal(v$value, log10(250))
  expect_true(all(is.na(p$data$value[p$data$sample == "B"])))
  expect_equal(p$labels$fill, "log10 RPKM")
  expect_silent(ggplot2::ggplot_build(p))

  p <- rgi_heatmap(g, top_n = 1)
  expect_equal(levels(p$data$feature), "ErmB")
  p <- rgi_heatmap(g, transform = "none", abundance = "all_mapped_reads")
  expect_equal(p$labels$fill, "Mapped reads")
})

test_that("rgi_heatmap() splits drug classes and shows presence", {
  g <- fixture_genes()
  p <- rgi_heatmap(g, feature = "drug_class", transform = "none")
  v <- p$data[p$data$sample == "A", ]
  expect_equal(v$abundance[v$feature == "macrolide antibiotic"], 1000 / 0.75)
  expect_equal(v$abundance[v$feature == "tetracycline antibiotic"], 250)
  # C: TolC counts towards both its classes
  v <- p$data[p$data$sample == "C", ]
  expect_equal(v$abundance[v$feature == "tetracycline antibiotic"], 600)

  p <- rgi_heatmap(g, transform = "presence")
  expect_equal(levels(p$data$value), c("Detected", "Not detected"))
  # tet(Q) is in two samples, so first
  expect_equal(rev(levels(p$data$feature))[1], "tet(Q)")
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("rgi_heatmap() CLR, clustering, groups and labels", {
  g <- example_genes()
  p <- rgi_heatmap(g, transform = "clr", cluster = "both",
                   group = "isolation_source", top_n = 10)
  expect_equal(length(levels(p$data$feature)), 10)
  expect_silent(ggplot2::ggplot_build(p))

  g$label <- paste(g$host_subject_id, g$sample_id)
  p <- rgi_heatmap(g, sample_label = "label", feature = "amr_gene_family")
  expect_silent(ggplot2::ggplot_build(p))

  # empty samples are NA under CLR
  f <- fixture_genes()
  p <- rgi_heatmap(f, transform = "clr")
  expect_true(all(is.na(p$data$value[p$data$sample == "B"])))
  expect_false(anyNA(p$data$value[p$data$sample == "A"]))
})

test_that("rgi_heatmap() checks its arguments", {
  g <- fixture_genes()
  expect_error(rgi_heatmap(g, feature = "nope"), "not found")
  expect_error(rgi_heatmap(g, top_n = 0), "positive")
  g$rpkm <- NA_real_
  expect_error(rgi_heatmap(g), "RPKM needs each sample's total reads")
  expect_s3_class(rgi_heatmap(g, abundance = "relative_abundance"), "ggplot")
})

test_that("rgi_heatmap() wraps long labels unless feature_label_wrap = FALSE", {
  long <- "Staphylococcus aureus mupA conferring resistance to mupirocin"
  g <- tibble::tibble(sample_id = c("A", "A", "B"),
                      aro_term = c(long, "ErmB", "ErmB"),
                      rpkm = c(5, 10, 20))
  y_labels <- function(p) {
    sc <- ggplot2::ggplot_build(p)$layout$panel_scales_y[[1]]
    sc$get_labels()
  }

  labs <- y_labels(rgi_heatmap(g))
  expect_true(paste(strwrap(long, 41), collapse = "\n") %in% labs)
  expect_true("ErmB" %in% labs)
  expect_true(all(nchar(unlist(strsplit(labs, "\n"))) <= 40))
  expect_true(all(lengths(strsplit(labs, "\n")) <= 2))

  labs <- y_labels(rgi_heatmap(g, feature_label_wrap = FALSE))
  expect_true(long %in% labs)

  # feature_label is wrapped too
  g$short <- ifelse(g$aro_term == long, paste(long, "(mupA)"), g$aro_term)
  labs <- y_labels(rgi_heatmap(g, feature_label = "short"))
  expect_true(any(grepl("\n.*\\(mupA\\)$", labs)))
  expect_false(paste(long, "(mupA)") %in% labs)

  expect_error(rgi_heatmap(g, feature_label_wrap = NA), "TRUE or FALSE")
})

test_that("wrap_label() leaves short labels, NAs and long words alone", {
  expect_equal(rgi2lab:::wrap_label(c("ErmB", NA), 40), c("ErmB", NA))
  w <- paste(rep("x", 50), collapse = "")
  expect_equal(rgi2lab:::wrap_label(w, 40), w)
  expect_equal(rgi2lab:::wrap_label("aaa bbb ccc", 7), "aaa bbb\nccc")

  # never more than two lines: wider lines instead
  ripp <- paste("ribosomally synthesized and post-translationally modified",
                "peptide antibiotics")
  w <- strsplit(rgi2lab:::wrap_label(ripp, 40), "\n")[[1]]
  expect_length(w, 2)
  expect_equal(paste(w, collapse = " "), ripp)
  expect_length(strsplit(rgi2lab:::wrap_label(ripp, 20, max_lines = 3),
                         "\n")[[1]], 3)
})
