test_that("rgi_aggregate() reads, filters and normalises gene mapping files", {
  g <- fixture_genes()
  expect_s3_class(g, "tbl_df")
  expect_equal(names(g)[1:4], c("sample_id", "aro_term", "gene_label",
                                "aligner"))
  # TolC in A is below 50% coverage
  a <- g[g$sample_id == "A", ]
  expect_equal(a$aro_term, c("ErmB", "tet(Q)"))
  expect_equal(a$rpkm, c(1000 / 0.75, 500 / 2))
  expect_equal(sum(a$relative_abundance), 100)
  expect_equal(a$relative_abundance[1], 100 * (1000 / 0.75) / (1000 / 0.75 + 250))
  expect_equal(unique(a$total_reads), 1e6)
  expect_equal(unique(g$aligner), "kma")
  expect_false(any(g$include_wildcard))
  # CRLF line endings are not left in the last column
  expect_equal(a$resistance_mechanism[1], "antibiotic target alteration")
  expect_equal(a$drug_class[1], "macrolide antibiotic; lincosamide antibiotic")
  expect_type(g$average_percent_coverage, "double")
  expect_type(g$aro_accession, "character")

  # C: depth 500,000
  c_ <- g[g$sample_id == "C", ]
  expect_equal(c_$aro_term, c("TolC", "tet(Q)"))
  expect_equal(c_$rpkm, c(400, 200))

  # B has no genes, and keeps one placeholder row
  b <- g[g$sample_id == "B", ]
  expect_equal(nrow(b), 1)
  expect_true(is.na(b$aro_term))
  expect_equal(b$rpkm, 0)
  expect_equal(b$all_mapped_reads, 0)
})

test_that("rgi_aggregate() reports filtering and empty samples", {
  files <- file.path(fixture_dir(), c("A_kma.gene_mapping_data.txt",
                                      "B_kma.gene_mapping_data.txt"))
  msgs <- capture_messages(rgi_aggregate(files))
  expect_match(msgs, "1 of 3 gene detections", all = FALSE)
  expect_match(msgs, "1 sample\\(s\\) have no resistance genes", all = FALSE)
  g <- suppressMessages(rgi_aggregate(files, min_coverage = 0))
  expect_true("TolC" %in% g$aro_term)
  g <- suppressMessages(rgi_aggregate(files, min_coverage = 0,
                                      min_reads = 600))
  expect_equal(g$aro_term[g$sample_id == "A"], "ErmB")
  # everything filtered: A becomes a placeholder too
  g <- suppressMessages(rgi_aggregate(files, min_reads = 1e6))
  expect_equal(nrow(g), 2)
  expect_true(all(is.na(g$aro_term)))
  expect_error(rgi_aggregate(files, min_coverage = -1), "non-negative")
})

test_that("rgi_aggregate() parses settings and keeps one on request", {
  msgs <- capture_messages(g <- rgi_aggregate(fixture_dir()))
  expect_match(msgs, "more than one setting", all = FALSE)
  expect_match(msgs, "rpkm` is NA: C", all = FALSE)
  s <- unique(g[g$sample_id == "C", c("aligner", "include_wildcard",
                                      "include_other_models")])
  expect_equal(nrow(s), 2)
  bt <- g[g$aligner == "bowtie2", ]
  expect_true(all(bt$include_wildcard))
  expect_false(any(bt$include_other_models))
  # no mapping statistics: rpkm is NA but relative abundance is not
  expect_true(all(is.na(bt$rpkm)))
  expect_equal(bt$relative_abundance, 100)

  g <- suppressMessages(rgi_aggregate(fixture_dir(), aligner = "kma"))
  expect_equal(sort(unique(g$sample_id)), c("A", "B", "C"))
  g <- suppressMessages(rgi_aggregate(fixture_dir(), include_wildcard = TRUE))
  expect_equal(unique(g$sample_id), "C")
  expect_error(suppressMessages(rgi_aggregate(fixture_dir(), aligner = "bwa")),
               "No results with the requested settings")
  # plotting stops with two settings per sample
  g <- suppressMessages(rgi_aggregate(fixture_dir()))
  expect_error(rgi_heatmap(g, abundance = "relative_abundance"),
               "more than one aligner")
})

test_that("rgi_aggregate() parses file names", {
  info <- rgi2lab:::rgi_file_info(
    c("x/SRR1_kma.gene_mapping_data.txt",
      "x/S-01_bwa_wildcard_other_models.gene_mapping_data.txt",
      "x/S_02_kma_other_models.gene_mapping_data.txt",
      "x/odd.gene_mapping_data.txt"),
    suffix = "gene_mapping_data\\.txt"
  )
  expect_equal(info$sample_id, c("SRR1", "S-01", "S_02", "odd"))
  expect_equal(info$aligner, c("kma", "bwa", "kma", NA))
  expect_equal(info$include_wildcard, c(FALSE, TRUE, FALSE, NA))
  expect_equal(info$include_other_models, c(FALSE, TRUE, TRUE, NA))

  g <- suppressMessages(rgi_aggregate(
    file.path(fixture_dir(), "A_kma.gene_mapping_data.txt"),
    sample_pattern = "(?<=rgi/)[A-Z]"
  ))
  expect_equal(unique(g$sample_id), "A")
  expect_warning(
    suppressMessages(rgi_aggregate(
      file.path(fixture_dir(), "A_kma.gene_mapping_data.txt"),
      sample_pattern = "nomatch"
    )),
    "did not match"
  )
})

test_that("rgi_aggregate() joins metadata", {
  meta <- data.frame(specimen = c("A", "C"), subject = c("s1", "s2"),
                     aro_term = c("x", "y"))
  expect_warning(g <- fixture_genes(metadata = meta, metadata_id = "specimen"),
                 "1 sample\\(s\\) have no row")
  expect_equal(unique(g$subject[g$sample_id == "A"]), "s1")
  expect_true(is.na(g$subject[g$sample_id == "B"]))
  expect_true("aro_term_metadata" %in% names(g))
  expect_equal(names(g)[ncol(g)], "aro_term_metadata")

  meta2 <- rbind(meta, meta)
  expect_error(fixture_genes(metadata = meta2, metadata_id = "specimen"),
               "more than one row")
  expect_error(fixture_genes(metadata = "nope.csv"), "not found")

  g <- example_genes()
  expect_equal(length(unique(g$sample_id)), 18)
  expect_false(anyNA(g$host_subject_id))
  expect_false(anyNA(g$rpkm))
})

test_that("rgi_aggregate() accepts a data frame and errors usefully", {
  raw <- utils::read.delim(
    file.path(fixture_dir(), "A_kma.gene_mapping_data.txt"),
    check.names = FALSE
  )
  raw$run_accession <- "A"
  raw$total_reads <- 1e6
  g <- suppressMessages(rgi_aggregate(raw))
  expect_equal(g$rpkm, c(1000 / 0.75, 250))
  expect_true(all(is.na(g$aligner)))
  expect_error(rgi_aggregate(raw[, 1:3]), "not found in `results`")
  expect_error(rgi_aggregate(new_tempdir()), "No RGI gene mapping files")
  expect_error(rgi_aggregate(c("nope.txt")), "not found")
  expect_error(rgi_aggregate(1), "must be a directory")
})

test_that("rgi_mapping_stats() reads total and mapped reads", {
  s <- rgi_mapping_stats(rgi_example("results"))
  expect_equal(nrow(s), 18)
  expect_equal(s$total_reads[s$sample_id == "SRR41520873"], 12741930)
  expect_equal(s$mapped_reads[s$sample_id == "SRR41520873"], 972846)
  expect_equal(s$percent_mapped, 100 * s$mapped_reads / s$total_reads)
  expect_equal(unique(s$aligner), "kma")
})
