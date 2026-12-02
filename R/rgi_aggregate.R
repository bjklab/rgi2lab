#' Combine RGI gene mapping results and join sample metadata
#'
#' Reads the gene-level results of RGI's read-mapping command, `rgi bwt` (one
#' `<id>_<aligner>[_wildcard][_other_models].gene_mapping_data.txt` file per
#' sample, as written by `sra2lab::rgi_runs()` and `sra2lab::rgi_local()`),
#' combines them into one tibble with a row per sample and resistance gene
#' (CARD ARO term), filters out weakly supported genes, normalises the read
#' counts, and joins sample metadata.
#'
#' The steps are:
#' \enumerate{
#'   \item **Read.** Every gene mapping file is read and the tables are
#'     stacked. Column names are converted to snake_case: `ARO Term` becomes
#'     `aro_term`, `All Mapped Reads` `all_mapped_reads`, `Average Percent
#'     Coverage` `average_percent_coverage`, `Drug Class` `drug_class`, and
#'     so on.
#'   \item **Sample IDs and settings.** `sample_id`, `aligner`,
#'     `include_wildcard` and `include_other_models` are taken from each file
#'     name: `SRR41520873_kma.gene_mapping_data.txt` gives `SRR41520873`,
#'     `"kma"`, `FALSE` and `FALSE`, and
#'     `S-01_bowtie2_wildcard.gene_mapping_data.txt` gives `S-01`,
#'     `"bowtie2"`, `TRUE` and `FALSE`. For files named otherwise,
#'     `sample_id` is the file name without `.gene_mapping_data.txt` and the
#'     settings are `NA`. Give `sample_pattern`, a regular expression, to
#'     extract the ID from the file path instead.
#'   \item **Sequencing depth.** Each sample's `total_reads` (both reads of a
#'     pair count) is read from the `overall_mapping_stats.txt` file next to
#'     its gene mapping file, if there is one (see [rgi_mapping_stats()]).
#'   \item **Filter.** Reads from short stretches that a gene shares with
#'     other genes can map to it without the gene being present. Genes with
#'     an `average_percent_coverage` below `min_coverage` (50% by default, as
#'     in the sra2lab RGI vignette) or fewer than `min_reads` mapped reads
#'     are dropped, with a message saying how many.
#'   \item **Normalise.** `rgi bwt` reports raw read counts, which grow with
#'     sequencing depth and gene length. Two normalised abundances are
#'     added: `rpkm`, reads per kilobase of reference gene per million
#'     sequenced reads (`all_mapped_reads / (reference_length / 1000) /
#'     (total_reads / 1e6)`), comparable between samples and genes; and
#'     `relative_abundance`, each gene's share (%) of the sample's
#'     length-normalised resistance gene reads, so that a sample's genes sum
#'     to 100%. `rpkm` is `NA` for samples without mapping statistics.
#'   \item **Samples without genes.** A sample in which no gene passes the
#'     filter (or no read mapped to CARD at all) keeps a single row with
#'     `aro_term` `NA` and abundances of 0, so it is not lost: it counts as
#'     a sample with zero resistance genes in [rgi_heatmap()] and
#'     [rgi_feature_abundance()], and still appears in [rgi_timeline()].
#'     These samples are listed in a message.
#'   \item **Settings.** A sample mapped with several aligners, or with and
#'     without `include_wildcard` or `include_other_models`, has results for
#'     each, and those rows are kept, each with its own settings. Choose one
#'     with the `aligner`, `include_wildcard` and `include_other_models`
#'     arguments before plotting: the plotting functions stop if a sample
#'     has more than one.
#'   \item **Metadata.** With `metadata`, sample metadata is left-joined by
#'     `sample_id` = `metadata[[metadata_id]]`, so every gene carries its
#'     sample's subject, collection date, site, and so on. Samples without a
#'     metadata row are kept (with `NA`s) and reported with a warning.
#' }
#'
#' CARD's classification columns, `amr_gene_family`, `drug_class` and
#' `resistance_mechanism`, often hold several values separated by `"; "`
#' (a gene can confer resistance to several drug classes);
#' [rgi_heatmap()] and [rgi_feature_abundance()] split them.
#'
#' @param results The `rgi bwt` results: a directory (all files in it
#'   matching `pattern` are read), a character vector of
#'   `gene_mapping_data.txt` files, or a data frame already read from them,
#'   with columns `ARO Term` (or `aro_term`), `All Mapped Reads`, `Average
#'   Percent Coverage` and `Reference Length`, the sample in `sample_id` (or
#'   `run_accession`), and optionally `total_reads`, `aligner`,
#'   `include_wildcard` and `include_other_models`.
#' @param metadata Optional sample metadata: a data frame, or the path to a
#'   CSV or TSV file, with one row per sample. The run table from
#'   `sra2lab::get_bioproject_runs()` works directly.
#' @param metadata_id Column of `metadata` holding the sample IDs that match
#'   `sample_id`. Defaults to `"run_accession"`, as in an sra2lab run table;
#'   for `sra2lab::rgi_local()` results, use the specimen ID column.
#' @param min_coverage Minimum `average_percent_coverage` (0 to 100) for a
#'   gene to be kept. Defaults to 50. Use 0 to keep every gene.
#' @param min_reads Minimum `all_mapped_reads` for a gene to be kept.
#'   Defaults to 0.
#' @param aligner,include_wildcard,include_other_models Optional settings to
#'   keep, for samples mapped in several ways: aligner(s) (`"kma"`,
#'   `"bowtie2"`, `"bwa"`), and `TRUE` or `FALSE`. `NULL` (the default)
#'   keeps all.
#' @param sample_pattern Optional regular expression (Perl-compatible) that
#'   extracts the sample ID from each file's path. Files where it does not
#'   match get `sample_id` `NA`, with a warning.
#' @param pattern Regular expression for the gene mapping files when
#'   `results` is a directory. Defaults to files ending in
#'   `.gene_mapping_data.txt` (or `.txt.gz`).
#'
#' @return A tibble with one row per sample and gene, holding `sample_id`,
#'   `aro_term`, `gene_label` (equal to `aro_term`), the settings,
#'   `all_mapped_reads`, `rpkm`, `relative_abundance` (%),
#'   `average_percent_coverage`, `reference_length`, `total_reads`, CARD's
#'   classification (`aro_accession`, `amr_gene_family`, `drug_class`,
#'   `resistance_mechanism`), the other `rgi bwt` columns, `rgi_file`, and
#'   the `metadata` columns.
#' @seealso [rgi_mapping_stats()] for the per-sample mapping statistics, and
#'   [rgi_timeline()], [rgi_heatmap()] and [rgi_feature_plot()], which plot
#'   the result.
#' @export
#' @examples
#' genes <- rgi_aggregate(rgi_example("results"),
#'                        metadata = rgi_example("runs"))
#' genes
#'
#' # resistance genes detected per sample
#' table(genes$sample_id)
#'
#' # keep every gene with at least one read, however little of it is covered
#' all_genes <- rgi_aggregate(rgi_example("results"), min_coverage = 0)
#' nrow(all_genes)
#'
#' \dontrun{
#' # results mapped with two aligners: keep KMA's
#' genes <- rgi_aggregate("data/rgi", aligner = "kma")
#'
#' # local reads, with sample metadata keyed by specimen ID
#' genes <- rgi_aggregate("data/rgi", metadata = "tabs/specimens.csv",
#'                        metadata_id = "specimen_id")
#' }
rgi_aggregate <- function(results, metadata = NULL,
                          metadata_id = "run_accession", min_coverage = 50,
                          min_reads = 0, aligner = NULL,
                          include_wildcard = NULL,
                          include_other_models = NULL,
                          sample_pattern = NULL,
                          pattern = "\\.gene_mapping_data\\.txt(\\.gz)?$") {
  check_string(metadata_id, "metadata_id")
  check_string(sample_pattern, "sample_pattern", null_ok = TRUE)
  check_number(min_coverage, "min_coverage")
  check_number(min_reads, "min_reads")
  if (!is.null(aligner) &&
      (!is.character(aligner) || length(aligner) == 0 || anyNA(aligner))) {
    stop("`aligner` must be NULL or aligner names, e.g. \"kma\".",
         call. = FALSE)
  }
  for (arg in c("include_wildcard", "include_other_models")) {
    x <- get(arg)
    if (!is.null(x)) check_flag(x, arg)
  }

  out <- read_gene_mapping(results, pattern, sample_pattern)

  # settings
  keep <- (is.null(aligner) | out$aligner %in% aligner) &
    (is.null(include_wildcard) | out$include_wildcard %in% include_wildcard) &
    (is.null(include_other_models) |
       out$include_other_models %in% include_other_models)
  if (!any(keep)) {
    stop("No results with the requested settings; the results have ",
         describe_settings(out), ".", call. = FALSE)
  }
  out <- out[keep, ]
  if (nrow(unique(out[rgi_setting_cols])) > 1) {
    message("The results were made with more than one setting (",
            describe_settings(out), "). Choose one with `aligner`, ",
            "`include_wildcard` and `include_other_models` before plotting.")
  }
  files_per_sample <- unique(out[c("sample_id", rgi_setting_cols, "rgi_file")])
  if (anyDuplicated(files_per_sample[c("sample_id", rgi_setting_cols)])) {
    stop("Some samples have more than one results file with the same ",
         "settings. Are two files named with the same sample ID?",
         call. = FALSE)
  }

  # every sample (and setting), before filtering, to keep those left empty
  samples <- unique(out[c("sample_id", rgi_setting_cols, "rgi_file",
                          "total_reads")])

  # filter
  genes <- out[!is.na(out$aro_term), ]
  pass <- !is.na(genes$all_mapped_reads) &
    genes$all_mapped_reads >= min_reads &
    genes$all_mapped_reads > 0 &
    !is.na(genes$average_percent_coverage) &
    genes$average_percent_coverage >= min_coverage
  if (any(!pass)) {
    message(sum(!pass), " of ", nrow(genes), " gene detections were below ",
            "`min_coverage` = ", min_coverage, "% or `min_reads` = ",
            min_reads, " and were left out.")
  }
  genes <- genes[pass, ]

  # normalise
  rpk <- genes$all_mapped_reads / (genes$reference_length / 1e3)
  genes$rpkm <- rpk / (genes$total_reads / 1e6)
  genes$.rpk <- rpk
  genes <- dplyr::mutate(
    genes,
    relative_abundance = 100 * .data$.rpk / sum(.data$.rpk),
    .by = dplyr::all_of(c("sample_id", rgi_setting_cols))
  )
  genes$.rpk <- NULL
  if (anyNA(genes$rpkm)) {
    no_depth <- unique(genes$sample_id[is.na(genes$rpkm)])
    message(length(no_depth), " sample(s) have no total read count (no ",
            "overall_mapping_stats.txt), so their `rpkm` is NA: ",
            paste(utils::head(no_depth, 5), collapse = ", "),
            if (length(no_depth) > 5) ", ...")
  }

  # samples with no genes left
  empty <- dplyr::anti_join(samples, genes,
                            by = c("sample_id", rgi_setting_cols))
  if (nrow(empty) > 0) {
    message(nrow(empty), " sample(s) have no resistance genes passing the ",
            "filters, and are kept with a single row with `aro_term` NA: ",
            paste(utils::head(empty$sample_id, 5), collapse = ", "),
            if (nrow(empty) > 5) ", ...")
    empty$all_mapped_reads <- 0
    empty$relative_abundance <- 0
    empty$rpkm <- ifelse(is.na(empty$total_reads), NA_real_, 0)
    genes <- dplyr::bind_rows(genes, empty)
  }
  out <- genes
  out$gene_label <- out$aro_term
  first <- intersect(
    c("sample_id", "aro_term", "gene_label", rgi_setting_cols,
      "all_mapped_reads", "rpkm", "relative_abundance",
      "average_percent_coverage", "reference_length", "total_reads",
      "aro_accession", "amr_gene_family", "drug_class",
      "resistance_mechanism"),
    names(out)
  )
  out <- dplyr::relocate(out, dplyr::all_of(first))
  out <- dplyr::relocate(out, "rgi_file", .after = dplyr::last_col())

  if (!is.null(metadata)) {
    out <- join_metadata(out, metadata, metadata_id)
  }
  dplyr::arrange(out, .data$sample_id, .data$aligner, .data$include_wildcard,
                 .data$include_other_models, dplyr::desc(.data$rpkm),
                 dplyr::desc(.data$all_mapped_reads))
}

#' Read RGI's mapping statistics for each sample
#'
#' Reads the `overall_mapping_stats.txt` files written by `rgi bwt` (via
#' `sra2lab::rgi_runs()` or `sra2lab::rgi_local()`), one per sample, into a
#' tibble with one row per sample: how many reads were sequenced, and how
#' many mapped to CARD's reference sequences. [rgi_aggregate()] uses
#' `total_reads` to compute RPKM; on its own, the table is a quick quality
#' check: a sample with very few reads, or an unusually low or high share
#' mapped, deserves a look.
#'
#' @inheritParams rgi_aggregate
#' @param results A directory (all files in it matching `pattern` are read)
#'   or a character vector of `overall_mapping_stats.txt` files.
#' @param pattern Regular expression for the statistics files when `results`
#'   is a directory.
#'
#' @return A tibble with `sample_id`, `aligner`, `include_wildcard`,
#'   `include_other_models`, `total_reads` (both reads of a pair count),
#'   `mapped_reads`, `percent_mapped` and `stats_file`.
#' @seealso [rgi_aggregate()].
#' @export
#' @examples
#' rgi_mapping_stats(rgi_example("results"))
rgi_mapping_stats <- function(results, sample_pattern = NULL,
                              pattern = "\\.overall_mapping_stats\\.txt$") {
  check_string(sample_pattern, "sample_pattern", null_ok = TRUE)
  files <- list_results(results, pattern, "mapping statistics")
  info <- rgi_file_info(files, sample_pattern,
                        suffix = "overall_mapping_stats\\.txt")
  counts <- lapply(files, read_mapping_stats)
  info$total_reads <- vapply(counts, `[[`, numeric(1), "total")
  info$mapped_reads <- vapply(counts, `[[`, numeric(1), "mapped")
  info$percent_mapped <- 100 * info$mapped_reads / info$total_reads
  info$stats_file <- files
  info
}

# Internal helpers ---------------------------------------------------------

rgi_setting_cols <- c("aligner", "include_wildcard", "include_other_models")

# Numeric columns of gene_mapping_data.txt, after snake_case().
rgi_numeric_cols <- c(
  "alleles_with_mapped_reads", "completely_mapped_reads",
  "mapped_reads_with_flanking_sequence", "all_mapped_reads",
  "average_percent_coverage", "average_length_coverage_bp",
  "average_mapq_completely_mapped_reads", "number_of_mapped_baits",
  "number_of_mapped_baits_with_reads", "average_number_of_reads_per_bait",
  "number_of_reads_per_bait_coefficient_of_variation_percent",
  "number_of_reads_mapping_to_baits_and_mapping_to_complete_gene",
  "number_of_reads_mapping_to_baits_and_mapping_to_complete_gene_percent",
  "mate_pair_linkage_reads", "reference_length", "total_reads"
)

# RGI column names to snake_case, with "%" spelled out so that e.g.
# "... complete gene" and "... complete gene (%)" stay distinct.
rgi_names <- function(x) snake_case(gsub("%", "percent", x, fixed = TRUE))

check_number <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 0) {
    stop("`", arg, "` must be a single non-negative number.", call. = FALSE)
  }
  invisible(x)
}

# Files from a directory (matching `pattern`) or a vector of paths.
list_results <- function(results, pattern, what) {
  if (!is.character(results) || length(results) == 0 || anyNA(results)) {
    stop("`results` must be a directory or file paths",
         if (what == "gene mapping") ", or a data frame", ".", call. = FALSE)
  }
  files <- if (length(results) == 1 && dir.exists(results)) {
    list.files(results, pattern = pattern, full.names = TRUE)
  } else {
    results
  }
  if (length(files) == 0) {
    stop("No RGI ", what, " files matching `pattern` found in ", results,
         ".", call. = FALSE)
  }
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) {
    stop("File", if (length(missing) > 1) "s", " not found: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  files
}

read_gene_mapping <- function(results, pattern, sample_pattern = NULL) {
  if (is.data.frame(results)) {
    tab <- tibble::as_tibble(results)
    names(tab) <- rgi_names(names(tab))
    if (!"sample_id" %in% names(tab) && "run_accession" %in% names(tab)) {
      tab$sample_id <- tab$run_accession
    }
    check_cols(tab, c("sample_id", "aro_term", "all_mapped_reads",
                      "average_percent_coverage", "reference_length"),
               "results")
    if (!is.null(sample_pattern)) {
      warning("`sample_pattern` is ignored when `results` is a data frame.",
              call. = FALSE)
    }
    for (col in setdiff(rgi_setting_cols, names(tab))) tab[[col]] <- NA
    if (!"total_reads" %in% names(tab)) tab$total_reads <- NA_real_
    tab$rgi_file <- NA_character_
    tab$sample_id <- as.character(tab$sample_id)
    tab$aligner <- as.character(tab$aligner)
    tab$include_wildcard <- as.logical(tab$include_wildcard)
    tab$include_other_models <- as.logical(tab$include_other_models)
  } else {
    files <- list_results(results, pattern, "gene mapping")
    info <- rgi_file_info(files, sample_pattern,
                          suffix = "gene_mapping_data\\.txt(\\.gz)?")
    stats <- stats_for(files)
    tabs <- lapply(seq_along(files), function(i) {
      t <- readr::read_tsv(
        files[i], col_types = readr::cols(.default = readr::col_character()),
        na = c("", "NA", "N/A"), quote = "", show_col_types = FALSE,
        progress = FALSE
      )
      names(t) <- rgi_names(names(t))
      check_cols(t, c("aro_term", "all_mapped_reads",
                      "average_percent_coverage", "reference_length"),
                 paste0("results` file `", basename(files[i])))
      if (nrow(t) == 0) {
        # no read mapped: one placeholder row keeps the sample
        t <- tibble::tibble(aro_term = NA_character_)
      }
      t$sample_id <- info$sample_id[i]
      t$aligner <- info$aligner[i]
      t$include_wildcard <- info$include_wildcard[i]
      t$include_other_models <- info$include_other_models[i]
      t$total_reads <- stats[i]
      t$rgi_file <- files[i]
      t
    })
    tab <- dplyr::bind_rows(tabs)
  }
  tab$aro_term <- as.character(tab$aro_term)
  if ("aro_accession" %in% names(tab)) {
    tab$aro_accession <- as.character(tab$aro_accession)
  }
  for (col in intersect(rgi_numeric_cols, names(tab))) {
    tab[[col]] <- suppressWarnings(as.numeric(tab[[col]]))
  }
  tab
}

# Sample ID and settings from file names such as
# "SRR123_kma_wildcard.gene_mapping_data.txt".
rgi_file_info <- function(files, sample_pattern = NULL, suffix) {
  base <- basename(files)
  rx <- paste0("^(.*)_(kma|bowtie2|bwa)(_wildcard)?(_other_models)?\\.",
               suffix, "$")
  std <- grepl(rx, base)
  id <- sub(paste0("\\.", suffix, "$"), "", base)
  id[std] <- sub(rx, "\\1", base[std])
  aligner <- rep(NA_character_, length(base))
  wildcard <- other <- rep(NA, length(base))
  aligner[std] <- sub(rx, "\\2", base[std])
  wildcard[std] <- nzchar(sub(rx, "\\3", base[std]))
  other[std] <- nzchar(sub(rx, "\\4", base[std]))
  if (!is.null(sample_pattern)) {
    id <- regmatches_first(files, sample_pattern, perl = TRUE)
    if (anyNA(id)) {
      warning("`sample_pattern` did not match ", sum(is.na(id)),
              " file(s); their `sample_id` is NA.", call. = FALSE)
    }
  }
  tibble::tibble(sample_id = id, aligner = aligner,
                 include_wildcard = wildcard, include_other_models = other)
}

# Total reads for each gene mapping file, from the overall_mapping_stats.txt
# beside it (NA where there is none).
stats_for <- function(files) {
  stats_files <- sub("gene_mapping_data\\.txt(\\.gz)?$",
                     "overall_mapping_stats.txt", files)
  vapply(stats_files, function(f) {
    if (file.exists(f)) read_mapping_stats(f)$total else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
}

# "Total reads:       12741930" and "Mapped reads:      972846	(7.635%)"
read_mapping_stats <- function(file) {
  lines <- readLines(file, warn = FALSE)
  count <- function(label) {
    line <- grep(paste0("^\\s*", label, ":"), lines, value = TRUE)[1]
    if (is.na(line)) return(NA_real_)
    as.numeric(sub(paste0("^\\s*", label, ":\\s*([0-9]+).*$"), "\\1", line))
  }
  total <- count("Total reads")
  if (is.na(total)) {
    warning("No \"Total reads\" line in ", basename(file), ".",
            call. = FALSE)
  }
  list(total = total, mapped = count("Mapped reads"))
}

describe_settings <- function(out) {
  s <- unique(out[rgi_setting_cols])
  paste0("aligner = ", s$aligner, ", include_wildcard = ",
         s$include_wildcard, ", include_other_models = ",
         s$include_other_models, collapse = "; ")
}

join_metadata <- function(out, metadata, metadata_id) {
  if (is.character(metadata) && length(metadata) == 1) {
    if (!file.exists(metadata)) {
      stop("Metadata file not found: ", metadata, call. = FALSE)
    }
    metadata <- read_table(metadata)
  }
  check_data(metadata, "metadata")
  check_cols(metadata, metadata_id, "metadata")
  metadata <- tibble::as_tibble(metadata)
  metadata[[metadata_id]] <- as.character(metadata[[metadata_id]])
  if (anyDuplicated(metadata[[metadata_id]][!is.na(metadata[[metadata_id]])])) {
    stop("`metadata` has more than one row for some `", metadata_id,
         "` values; it must have one row per sample.", call. = FALSE)
  }
  # Keep the results' columns when names clash, except for the join key.
  clash <- setdiff(intersect(names(metadata), names(out)), metadata_id)
  if (length(clash) > 0) {
    names(metadata)[match(clash, names(metadata))] <-
      paste0(clash, "_metadata")
  }
  if (metadata_id != "sample_id") {
    metadata <- dplyr::rename(metadata, sample_id = dplyr::all_of(metadata_id))
  }
  unmatched <- setdiff(unique(out$sample_id), metadata$sample_id)
  if (length(unmatched) > 0) {
    warning(length(unmatched), " sample(s) have no row in `metadata`: ",
            paste(utils::head(unmatched, 5), collapse = ", "),
            if (length(unmatched) > 5) ", ...", call. = FALSE)
  }
  dplyr::left_join(out, metadata, by = "sample_id")
}
