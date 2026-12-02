test_that("snake_case handles column names", {
  expect_equal(rgi2lab:::snake_case(c("ANI_5-95_percentile", "Eff_cov",
                                        "Sample_file")),
               c("ani_5_95_percentile", "eff_cov", "sample_file"))
})

test_that("dates are parsed in common forms", {
  d <- rgi2lab:::as_date(c("2025-09-10", "2025/09/10", "09/10/2025",
                             "missing", NA, "2025"))
  expect_equal(d[1:3], rep(as.Date("2025-09-10"), 3))
  expect_true(all(is.na(d[4:6])))
  expect_error(rgi2lab:::as_date(45000), "ambiguous")
})

test_that("clr_rows centres log abundances with a pseudocount", {
  m <- rbind(a = c(10, 90, 0), b = c(50, 50, 0))
  out <- rgi2lab:::clr_rows(m, 1)
  expect_equal(rowSums(out), c(a = 0, b = 0))
  expect_equal(unname(out[1, 1]), log(10) - mean(log(c(10, 90, 1))))
})

test_that("md_escape protects markdown characters", {
  expect_equal(rgi2lab:::md_escape("a_b*c"), "a\\_b\\*c")
})

test_that("long_to_matrix keeps samples with no features", {
  d <- data.frame(s = c("a", "a", "b"), f = c("x", "y", NA), v = c(1, 2, 0))
  m <- rgi2lab:::long_to_matrix(d, "s", "f", "v")
  expect_equal(dim(m), c(2, 2))
  expect_equal(unname(m["b", ]), c(0, 0))
})

test_that("rgi_names keeps percent columns distinct", {
  expect_equal(
    rgi2lab:::rgi_names(c("ARO Term", "Mate Pair Linkage (# reads)",
                          "Number of reads mapping to baits and mapping to complete gene",
                          "Number of reads mapping to baits and mapping to complete gene (%)")),
    c("aro_term", "mate_pair_linkage_reads",
      "number_of_reads_mapping_to_baits_and_mapping_to_complete_gene",
      "number_of_reads_mapping_to_baits_and_mapping_to_complete_gene_percent")
  )
})
