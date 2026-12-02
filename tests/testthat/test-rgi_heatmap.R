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
