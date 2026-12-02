example_genes <- function() {
  suppressMessages(rgi_aggregate(rgi_example("results"),
                                 metadata = rgi_example("runs")))
}

fixture_dir <- function() test_path("fixtures", "rgi")

# The KMA results of the fixtures: A (ErmB, tet(Q), and TolC at 20%
# coverage), B (no genes) and C (tet(Q), TolC).
fixture_genes <- function(...) {
  suppressMessages(rgi_aggregate(
    file.path(fixture_dir(), c("A_kma.gene_mapping_data.txt",
                               "B_kma.gene_mapping_data.txt",
                               "C_kma.gene_mapping_data.txt")),
    ...
  ))
}

# A tiny two-sample-per-subject cohort, in the shape of rgi_aggregate()'s
# output.
toy_cohort <- function() {
  tibble::tibble(
    sample_id = rep(c("a1", "a2", "b1", "b2", "c1"), each = 2),
    subject = rep(c("A", "A", "B", "B", "C"), each = 2),
    group = rep(c("case", "case", "control", "control", "control"), each = 2),
    collection_date = rep(c("2025-01-01", "2025-01-08", "2025-02-01",
                            "2025-03-01", "2025-01-15"), each = 2),
    aro_term = rep(c("ErmB", "tet(Q)"), 5),
    drug_class = rep(c("macrolide antibiotic; lincosamide antibiotic",
                       "tetracycline antibiotic"), 5),
    rpkm = c(10, 90, 0.5, 99.5, 50, 50, 1, 99, 20, 80)
  )
}

new_tempdir <- function() {
  d <- tempfile("rgi2lab-")
  dir.create(d)
  d
}
