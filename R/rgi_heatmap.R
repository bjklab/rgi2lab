#' Plot a heatmap of resistance gene abundances
#'
#' Draws a samples x features heatmap with [ggplot2::geom_tile()].
#' Abundances are first summed within each sample at the chosen `feature`
#' level (each resistance gene, or all genes of a CARD AMR gene family, drug
#' class or resistance mechanism), and the `top_n` features with the highest
#' mean abundance across samples are shown.
#'
#' **Gene families, drug classes and mechanisms.** CARD gives many genes
#' several values for these (e.g. a multidrug efflux pump confers resistance
#' to several drug classes), separated by `"; "`. A gene counts towards each
#' of its values, so a drug class's abundance is the summed abundance of all
#' genes conferring resistance to it, and a sample's drug class abundances
#' add up to more than its total.
#'
#' `transform` sets what the tiles show:
#' \describe{
#'   \item{`"log10"` (the default)}{log10 of the abundance. Resistance gene
#'     abundances span several orders of magnitude, so this is usually the
#'     most readable. Features not detected in a sample are drawn in grey.}
#'   \item{`"none"`}{the abundance itself. Features not detected in a sample
#'     are drawn in grey.}
#'   \item{`"clr"`}{the centred log-ratio (CLR) of the abundance, computed
#'     per sample over *all* features at `feature` (not only the `top_n`
#'     shown), after replacing zeros with `pseudocount`. The composition is
#'     the sample's resistance genes only (the resistome), not the whole
#'     metagenome. Undetected features get a (low) CLR value rather than
#'     grey; samples with no resistance genes are grey.}
#'   \item{`"presence"`}{whether the feature was detected (passed the
#'     filters of [rgi_aggregate()]) in the sample. Features are then chosen
#'     and ordered by the number of samples they were detected in.}
#' }
#'
#' Samples with no resistance genes (rows with `aro_term` `NA` from
#' [rgi_aggregate()]) are kept as empty columns.
#'
#' @param data A data frame from [rgi_aggregate()], or any data frame with
#'   sample, feature and abundance columns, one row per sample and gene,
#'   with a single set of results per sample.
#' @param feature Column to aggregate and label the rows by: `"aro_term"`
#'   (the default, each gene), `"amr_gene_family"`, `"drug_class"` or
#'   `"resistance_mechanism"`; any other column works too. Rows with a
#'   missing `feature` are left out.
#' @param abundance Abundance column: `"rpkm"` (reads per kilobase per
#'   million, the default), `"relative_abundance"` (% of the sample's
#'   resistance gene content) or `"all_mapped_reads"` (raw read counts).
#' @param sample Column identifying the sample. Defaults to `"sample_id"`.
#' @param group Optional column of sample groups (e.g. `"isolation_source"`
#'   or `"host_subject_id"`). Samples are split into side-by-side panels by
#'   group.
#' @param sample_label Optional column to label the samples with on the x
#'   axis, instead of `sample`. It must have one value per sample.
#' @param feature_label Optional column to label the features with on the y
#'   axis, with one value per feature.
#' @param feature_label_wrap If `TRUE` (the default), feature labels on the
#'   y axis that are longer than 40 characters, such as CARD's longer gene
#'   names ("Staphylococcus aureus mupA conferring resistance to
#'   mupirocin"), are wrapped onto two lines (at about 40 characters, or
#'   wider for labels too long to fit two lines of 40). This leaves more of
#'   the plot's width for the tiles, so that narrow panels and sample labels
#'   fit, but two-line labels need taller rows: if neighbouring labels
#'   overlap, make the plot taller. `FALSE` keeps each label on one line.
#'   Applies to any `feature`, and to `feature_label`.
#' @param top_n Number of features to show, those with the highest mean
#'   abundance across samples (for `transform = "presence"`, those detected
#'   in the most samples). `Inf` shows all.
#' @param transform `"log10"`, `"none"`, `"clr"` or `"presence"`; see
#'   Details.
#' @param pseudocount Value that replaces zeros before the CLR transform.
#'   Defaults to half the smallest non-zero summed abundance.
#' @param cluster Order features and/or samples by hierarchical clustering
#'   ([stats::hclust()] on Euclidean distances of the plotted values):
#'   `"none"` (the default), `"features"`, `"samples"` or `"both"`.
#'   Unclustered features are ordered by mean abundance (or prevalence), and
#'   unclustered samples as they appear in `data`. With `group`, samples are
#'   clustered within each panel.
#' @param split Separator of multiple values in a `feature` cell, each of
#'   which gets the gene's abundance. `NULL` (the default) uses `"; "` for
#'   `"amr_gene_family"`, `"drug_class"` and `"resistance_mechanism"` and no
#'   splitting otherwise; `FALSE` never splits.
#' @param palette A viridis palette option for the fill scale.
#'
#' @return A ggplot object. The plotted values are in its `data` element,
#'   with columns `sample`, `feature`, `abundance` and `value`.
#' @seealso [rgi_aggregate()] to make `data`, and [rgi_feature_plot()] to
#'   focus on a single gene, family or drug class.
#' @export
#' @examples
#' genes <- rgi_aggregate(rgi_example("results"),
#'                        metadata = rgi_example("runs"))
#'
#' rgi_heatmap(genes, group = "isolation_source", top_n = 20)
#'
#' # drug classes
#' rgi_heatmap(genes, feature = "drug_class", group = "isolation_source")
#'
#' # presence or absence of the most widespread genes
#' rgi_heatmap(genes, transform = "presence", group = "isolation_source")
#'
#' # CLR-transformed, clustered, samples labelled by subject
#' genes$label <- paste(genes$host_subject_id, genes$sample_id)
#' rgi_heatmap(genes, transform = "clr", sample_label = "label",
#'             cluster = "both")
rgi_heatmap <- function(data, feature = "aro_term", abundance = "rpkm",
                        sample = "sample_id", group = NULL,
                        sample_label = NULL, feature_label = NULL,
                        feature_label_wrap = TRUE, top_n = 30,
                        transform = c("log10", "none", "clr", "presence"),
                        pseudocount = NULL,
                        cluster = c("none", "features", "samples", "both"),
                        split = NULL, palette = "viridis") {
  check_data(data)
  check_flag(feature_label_wrap, "feature_label_wrap")
  for (arg in c("feature", "abundance", "sample")) {
    check_string(get(arg), arg)
  }
  check_string(group, "group", null_ok = TRUE)
  check_string(sample_label, "sample_label", null_ok = TRUE)
  check_string(feature_label, "feature_label", null_ok = TRUE)
  check_cols(data, list(feature, abundance, sample, group, sample_label,
                        feature_label))
  transform <- match.arg(transform)
  cluster <- match.arg(cluster)
  if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n < 1) {
    stop("`top_n` must be a positive number.", call. = FALSE)
  }
  check_one_setting(data, sample)
  check_abundance(data, abundance, feature)
  split <- feature_split(feature, split)

  long <- tibble::tibble(
    sample = as.character(data[[sample]]),
    feature = as.character(data[[feature]]),
    abundance = as.numeric(data[[abundance]]),
    label = if (is.null(feature_label)) NA_character_ else
      as.character(data[[feature_label]])
  )
  long <- long[!is.na(long$sample), ]
  if (nrow(long) == 0) stop("`data` has no rows to plot.", call. = FALSE)
  samples <- unique(long$sample)
  long <- split_features(long, split)
  if (all(is.na(long$feature))) {
    stop("No sample in `data` has a `", feature, "`.", call. = FALSE)
  }

  m <- long_to_matrix(long, "sample", "feature", "abundance",
                      samples = samples)
  empty <- rowSums(m) == 0

  # values to plot, over all features
  values <- switch(transform,
    none = replace(m, m <= 0, NA),
    log10 = replace(log10(m), m <= 0, NA),
    presence = ifelse(m > 0, 1, NA),
    clr = {
      if (is.null(pseudocount)) pseudocount <- default_pseudocount(m)
      v <- clr_rows(m, pseudocount)
      v[empty, ] <- NA
      v
    }
  )

  score <- if (transform == "presence") {
    colSums(m > 0) + colMeans(m) / (max(colMeans(m)) + 1)
  } else {
    colMeans(m)
  }
  features <- names(sort(score, decreasing = TRUE))
  features <- utils::head(features, min(top_n, length(features)))
  m <- m[, features, drop = FALSE]
  values <- values[, features, drop = FALSE]

  # sample groups and labels, one per sample
  sample_info <- tibble::tibble(sample = rownames(m))
  extra <- unique(c(group, sample_label))
  if (length(extra) > 0) {
    info <- dplyr::distinct(tibble::tibble(
      sample = as.character(data[[sample]]),
      !!!lapply(stats::setNames(extra, extra),
                function(col) as.character(data[[col]]))
    ))
    if (anyDuplicated(info$sample)) {
      stop("`group` and `sample_label` must have one value per sample.",
           call. = FALSE)
    }
    sample_info <- dplyr::left_join(sample_info, info, by = "sample")
  }

  # orders
  filled <- values
  filled[is.na(filled)] <- if (transform %in% c("clr", "presence")) 0 else
    min(values, na.rm = TRUE) - 1
  feature_order <- if (cluster %in% c("features", "both") && ncol(m) > 2) {
    features[stats::hclust(stats::dist(t(filled)))$order]
  } else {
    features
  }
  sample_order <- rownames(m)
  if (cluster %in% c("samples", "both")) {
    groups <- if (is.null(group)) rep("all", nrow(m)) else
      sample_info[[group]]
    sample_order <- unlist(lapply(split(rownames(m), groups), function(s) {
      if (length(s) > 2) {
        s[stats::hclust(stats::dist(filled[s, , drop = FALSE]))$order]
      } else {
        s
      }
    }), use.names = FALSE)
  }

  plot_data <- tibble::tibble(
    sample = rep(rownames(m), times = ncol(m)),
    feature = rep(colnames(m), each = nrow(m)),
    abundance = as.vector(m),
    value = as.vector(values)
  )
  plot_data <- dplyr::left_join(plot_data, sample_info, by = "sample")
  plot_data$feature <- factor(plot_data$feature, levels = rev(feature_order))
  plot_data$sample <- factor(plot_data$sample, levels = sample_order)

  x_labels <- ggplot2::waiver()
  if (!is.null(sample_label)) {
    x_labels <- stats::setNames(sample_info[[sample_label]],
                                sample_info$sample)
  }
  y_labels <- function(x) x
  if (!is.null(feature_label)) {
    labs_tab <- dplyr::distinct(long[!is.na(long$label) &
                                       !is.na(long$feature),
                                     c("feature", "label")])
    if (anyDuplicated(labs_tab$feature)) {
      stop("`feature_label` must have one value per feature.", call. = FALSE)
    }
    label_map <- stats::setNames(labs_tab$label, labs_tab$feature)
    y_labels <- function(x) {
      lab <- unname(label_map[x])
      ifelse(is.na(lab), x, lab)
    }
  }
  if (feature_label_wrap) {
    unwrapped <- y_labels
    y_labels <- function(x) wrap_label(unwrapped(x), width = 40)
  }

  if (transform == "presence") {
    plot_data$value <- factor(
      ifelse(is.na(plot_data$value), "Not detected", "Detected"),
      levels = c("Detected", "Not detected")
    )
    fill_scale <- ggplot2::scale_fill_manual(
      values = c(Detected = scales_viridis(1, palette),
                 "Not detected" = "grey92")
    )
    fill_label <- NULL
  } else {
    fill_scale <- ggplot2::scale_fill_viridis_c(option = palette,
                                                na.value = "grey92")
    fill_label <- switch(transform,
      none = abundance_title(abundance),
      log10 = paste0("log10 ", abundance_label(abundance)),
      clr = paste0(abundance_label(abundance), "\n(CLR)")
    )
  }

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$sample, y = .data$feature,
                                    fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    fill_scale +
    ggplot2::scale_x_discrete(labels = x_labels, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = y_labels, expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, fill = fill_label) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                          colour = "black"),
      axis.text.y = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_rect(fill = "white"),
      legend.position = "right"
    )
  if (!is.null(group)) {
    p <- p + ggplot2::facet_grid(
      cols = ggplot2::vars(.data[[group]]), scales = "free_x",
      space = "free_x", labeller = ggplot2::label_wrap_gen(width = 10)
    )
  }
  p
}

# Internal helpers ---------------------------------------------------------

# Wraps labels longer than `width` characters at spaces onto two lines (or
# `max_lines`). Labels that would need more lines at `width` are wrapped
# more widely instead, so no label has more than `max_lines` lines. A label
# with no space to break at is left whole.
wrap_label <- function(x, width = 40, max_lines = 2) {
  vapply(x, function(s) {
    if (is.na(s) || nchar(s) <= width) return(s)
    w <- width
    repeat {
      # strwrap() keeps lines shorter than its `width`; allow `w` itself
      lines <- strwrap(s, width = w + 1)
      if (length(lines) <= max_lines) break
      w <- w + 1
    }
    paste(lines, collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# CARD classification columns that hold several values, separated by "; ".
card_multi_cols <- c("amr_gene_family", "drug_class", "resistance_mechanism")

# The separator to split `feature` values by, or NULL for none.
feature_split <- function(feature, split) {
  if (is.null(split)) {
    return(if (feature %in% card_multi_cols) "; " else NULL)
  }
  if (isFALSE(split)) return(NULL)
  check_string(split, "split")
  split
}

# One row per value of a multi-valued `feature`; empty values become NA.
split_features <- function(long, split) {
  if (!is.null(split)) {
    parts <- strsplit(long$feature, split, fixed = TRUE)
    n <- lengths(parts)
    n[is.na(long$feature)] <- 1L
    parts[is.na(long$feature)] <- list(NA_character_)
    long <- long[rep(seq_len(nrow(long)), n), ]
    long$feature <- trimws(unlist(parts, use.names = FALSE))
    long$label <- NA_character_
  }
  long$feature[!is.na(long$feature) & !nzchar(long$feature)] <- NA
  long
}

# Stop if a sample has results from more than one aligner or mapping option.
check_one_setting <- function(data, sample) {
  cols <- intersect(rgi_setting_cols, names(data))
  if (length(cols) == 0) return(invisible())
  s <- unique(data.frame(sample = as.character(data[[sample]]), data[cols]))
  multi <- unique(s$sample[duplicated(s$sample)])
  if (length(multi) > 0) {
    stop(length(multi), " sample(s) have results from more than one aligner ",
         "or mapping option (e.g. ", multi[1], "); keep one first, e.g. ",
         "rgi_aggregate(..., aligner = \"kma\", include_wildcard = FALSE).",
         call. = FALSE)
  }
  invisible()
}

# Stop if the abundance column is missing for detected genes (e.g. `rpkm`
# without mapping statistics).
check_abundance <- function(data, abundance, feature) {
  x <- data[[abundance]]
  if (!is.numeric(x)) {
    stop("`", abundance, "` must be a numeric column.", call. = FALSE)
  }
  if (all(is.na(x))) {
    stop("`", abundance, "` is missing for every row",
         if (abundance == "rpkm") paste0(
           " (RPKM needs each sample's total reads, from its ",
           "overall_mapping_stats.txt file); use `abundance = ",
           "\"relative_abundance\"` or `\"all_mapped_reads\"` instead"),
         ".", call. = FALSE)
  }
  if (anyNA(x)) {
    warning(sum(is.na(x)), " row(s) with a missing `", abundance, "` are ",
            "counted as 0.", call. = FALSE)
  }
  invisible()
}

abundance_label <- function(abundance) {
  switch(abundance,
    rpkm = "RPKM",
    relative_abundance = "Relative abundance",
    all_mapped_reads = "Mapped reads",
    pretty_name(abundance)
  )
}

# Axis or legend title with unit.
abundance_title <- function(abundance) {
  switch(abundance,
    rpkm = "RPKM",
    relative_abundance = "Relative abundance\n(% of resistome)",
    all_mapped_reads = "Mapped reads",
    pretty_name(abundance)
  )
}
