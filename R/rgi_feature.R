#' Abundance of one resistance gene, gene family or drug class in each sample
#'
#' Sums the abundance of the genes matching `feature` in each sample,
#' optionally as a centred log-ratio (CLR). Samples where no matching gene
#' was detected (including samples with no resistance genes at all) get an
#' abundance of 0. This is the table behind [rgi_feature_plot()], and is
#' useful for modelling on its own.
#'
#' Genes match when `feature` is found in their `level` column. How it is
#' found depends on `match`:
#' \describe{
#'   \item{`"exact"` (the default)}{`feature` must equal the whole value,
#'     or, for CARD's multi-valued columns (`amr_gene_family`, `drug_class`,
#'     `resistance_mechanism`), one of its `"; "`-separated values, ignoring
#'     case. Several features can be given as a vector, e.g.
#'     `c("mecA", "mecC")`. Best for ARO terms such as `"tet(Q)"` or
#'     `"APH(3')-IIIa"`, whose brackets are special in regular expressions.}
#'   \item{`"regex"`}{`feature` is a regular expression, matched anywhere in
#'     the value, ignoring case: `"^tet"` matches all genes whose ARO term
#'     starts with "tet", and `"beta-lactamase"` with `level =
#'     "amr_gene_family"` all beta-lactamase families.}
#'   \item{`"fixed"`}{`feature` is found anywhere in the value, exactly as
#'     written (case-sensitive).}
#' }
#' With `level = "aro_term"` (the default), `feature = "ErmB"` picks one
#' gene. With `level = "drug_class"`, `feature = "carbapenem"` sums all
#' genes conferring resistance to carbapenems; each gene is counted once,
#' however many of its values match.
#'
#' **CLR.** With `clr = TRUE`, each sample's composition is built from the
#' matching genes, added together into one part, and every other gene (by
#' default; see `clr_level`) as a part of its own; genes not detected in a
#' sample are 0 there. Zeros are replaced with `pseudocount`, and the CLR of
#' the feature is
#' \deqn{\log(x_{feature}) - \frac{1}{D}\sum_{j=1}^{D} \log(x_j)}
#' over the sample's \eqn{D} parts. The composition is the resistome (the
#' resistance genes detected anywhere in `data`), not the whole metagenome,
#' so the CLR says how prominent the feature is among the sample's
#' resistance genes; it depends on which samples are included and on the
#' pseudocount, so report both. Samples with no resistance genes have no
#' composition, and their `clr` is `NA`. For depth-normalised abundance
#' comparable between samples, use `rpkm` without CLR.
#'
#' @inheritParams rgi_heatmap
#' @param feature The gene, family, drug class or mechanism to look for in
#'   `level`, e.g. `"ErmB"` or `"carbapenem"`. With `match = "exact"`, may
#'   be a vector of several.
#' @param level Column to search for `feature`. Defaults to `"aro_term"`.
#'   Any column works, e.g. `"amr_gene_family"`, `"drug_class"` or
#'   `"resistance_mechanism"`.
#' @param match How `feature` is matched: `"exact"`, `"regex"` or `"fixed"`;
#'   see Details.
#' @param clr If `TRUE`, also return the CLR-transformed abundance; see
#'   Details.
#' @param clr_level Column defining the other parts of the composition for
#'   the CLR, with one value per gene. Defaults to `"aro_term"` (each gene).
#' @param pseudocount Value that replaces zeros before the CLR. Defaults to
#'   half the smallest non-zero abundance in `data`.
#' @param keep Other columns to carry into the result, e.g. subject, group or
#'   date. They must have one value per sample.
#'
#' @return A tibble with one row per sample: the `sample` column, the `keep`
#'   columns, `abundance` (the summed abundance, in the units of the
#'   `abundance` column), `n_genes` (the number of matching genes detected),
#'   and with `clr = TRUE`, `clr`.
#' @seealso [rgi_feature_plot()] to plot it.
#' @export
#' @examples
#' genes <- rgi_aggregate(rgi_example("results"),
#'                        metadata = rgi_example("runs"))
#'
#' # ErmB, a macrolide resistance gene
#' rgi_feature_abundance(genes, "ErmB",
#'                       keep = c("host_subject_id", "isolation_source"),
#'                       clr = TRUE)
#'
#' # all genes conferring resistance to tetracyclines
#' rgi_feature_abundance(genes, "tetracycline antibiotic",
#'                       level = "drug_class")
#'
#' # all tet genes, by regular expression
#' rgi_feature_abundance(genes, "^tet", match = "regex")
rgi_feature_abundance <- function(data, feature, level = "aro_term",
                                  abundance = "rpkm", sample = "sample_id",
                                  match = c("exact", "regex", "fixed"),
                                  clr = FALSE, clr_level = "aro_term",
                                  pseudocount = NULL, keep = NULL) {
  check_data(data)
  match <- match.arg(match)
  if (!is.character(feature) || length(feature) == 0 || anyNA(feature) ||
      !all(nzchar(feature)) || (match != "exact" && length(feature) != 1)) {
    stop("`feature` must be a single string",
         if (match == "exact") " (or several, with `match = \"exact\"`)",
         ".", call. = FALSE)
  }
  for (arg in c("level", "abundance", "sample")) {
    check_string(get(arg), arg)
  }
  check_flag(clr, "clr")
  if (clr) check_string(clr_level, "clr_level")
  if (!is.null(keep) && !is.character(keep)) {
    stop("`keep` must be a character vector of column names.", call. = FALSE)
  }
  keep <- setdiff(keep, sample)
  check_cols(data, list(level, abundance, sample, if (clr) clr_level, keep))
  check_one_setting(data, sample)
  check_abundance(data, abundance, level)

  values <- as.character(data[[level]])
  d <- tibble::tibble(
    sample = as.character(data[[sample]]),
    abundance = as.numeric(data[[abundance]]),
    match = match_feature(values, feature, match,
                          multi = level %in% card_multi_cols),
    part = if (clr) as.character(data[[clr_level]]) else NA_character_
  )
  d$abundance[is.na(d$abundance)] <- 0
  if (!any(d$match)) {
    warning("`feature` \"", paste(feature, collapse = "\", \""),
            "\" matched no genes in `", level, "`.", call. = FALSE)
  }

  samples <- unique(d$sample[!is.na(d$sample)])
  out <- tibble::tibble(sample = samples)
  if (length(keep) > 0) {
    info <- dplyr::distinct(dplyr::bind_cols(
      tibble::tibble(sample = d$sample),
      tibble::as_tibble(data[keep])
    ))
    if (anyDuplicated(info$sample)) {
      stop("Each `keep` column must have one value per sample.",
           call. = FALSE)
    }
    out <- dplyr::left_join(out, info, by = "sample")
  }
  hits <- dplyr::summarise(
    d[d$match, ],
    n_genes = sum(.data$abundance > 0),
    abundance = sum(.data$abundance, na.rm = TRUE),
    .by = "sample"
  )
  out <- dplyr::left_join(out, hits[c("sample", "abundance", "n_genes")],
                          by = "sample")
  out$abundance[is.na(out$abundance)] <- 0
  out$n_genes[is.na(out$n_genes)] <- 0L

  if (clr) {
    if (is.null(pseudocount)) pseudocount <- default_pseudocount(d$abundance)
    target <- "..feature.."
    d$part[d$match] <- target
    d <- d[!is.na(d$sample), ]
    # rows with no gene (samples without resistance genes) add no part
    d <- d[!(is.na(d$part) & d$abundance == 0), ]
    d$part[is.na(d$part)] <- "..unassigned.."
    m <- long_to_matrix(d, "sample", "part", "abundance", samples = samples)
    if (!target %in% colnames(m)) {
      m <- cbind(m, 0)
      colnames(m)[ncol(m)] <- target
    }
    clr_m <- clr_rows(m, pseudocount)
    clr_m[rowSums(m) == 0, ] <- NA
    out$clr <- unname(clr_m[out$sample, target])
    n_empty <- sum(rowSums(m) == 0)
    if (n_empty > 0) {
      message(n_empty, " sample(s) with no resistance genes have no ",
              "composition, so their `clr` is NA.")
    }
  }
  names(out)[1] <- sample
  out
}

#' Plot the abundance of one resistance gene, gene family or drug class
#'
#' Focused plots of the abundance of a single feature (a resistance gene, or
#' all genes of a CARD AMR gene family, drug class or resistance mechanism)
#' across samples, as RPKM (or another abundance) or CLR-transformed (see
#' [rgi_feature_abundance()] for how it is computed).
#'
#' What is drawn depends on whether repeated samples are linked by `subject`:
#' \describe{
#'   \item{Without `subject`}{a box plot of the samples' abundance in each
#'     `group` (or all together), with the samples as points.}
#'   \item{With `subject`, `type = "trajectory"`}{each subject's samples
#'     joined by a line, in order. The x axis is `time` (a date or number,
#'     e.g. days since first sample) when given, otherwise the sample's
#'     position in the subject's series ("Sample 1", "Sample 2", ...),
#'     ordered by `time` or else by `sample`. With `group`, one panel per
#'     group.}
#'   \item{With `subject`, `type = "change"`}{the change in abundance from
#'     each subject's first to last sample, per `group`. Subjects with a
#'     single sample are left out.}
#'   \item{With `subject`, `type = "both"`}{the trajectory and change plots
#'     side by side (combined with patchwork).}
#' }
#'
#' With `log10 = TRUE`, the abundance axis is on a log10 scale (with zeros
#' drawn at the bottom of the axis), which suits RPKM's wide range; it is
#' ignored with `clr = TRUE` and for the change plot.
#'
#' @inheritParams rgi_feature_abundance
#' @param subject Optional column identifying the subject, to link a
#'   subject's repeated samples.
#' @param group Optional column of subject or sample groups (e.g. cases and
#'   controls, or sampling sites), for colours and panels.
#' @param time Optional column giving each sample's time (a `Date`, date
#'   text, or number), used to order and place a subject's samples.
#' @param type With `subject`: `"trajectory"`, `"change"` or `"both"`. Ignored
#'   without `subject`.
#' @param log10 If `TRUE`, show the abundance on a log10 axis (pseudo-log, so
#'   zeros are kept). Defaults to `FALSE`.
#' @param label Name of the feature for the axis title. Defaults to
#'   `feature`.
#' @param italic If `TRUE`, `label` is set in italics (e.g. for a gene
#'   symbol). Defaults to `FALSE`.
#' @param palette A viridis palette option for the group colours.
#'
#' @return A ggplot object (for `type = "both"`, a patchwork object). The
#'   per-sample values are in the `data` element of the (first) plot.
#' @seealso [rgi_feature_abundance()] for the values, and [rgi_heatmap()]
#'   for many features at once.
#' @export
#' @examples
#' genes <- rgi_aggregate(rgi_example("results"),
#'                        metadata = rgi_example("runs"))
#'
#' # one gene by swab type
#' rgi_feature_plot(genes, "ErmB", group = "isolation_source",
#'                  italic = TRUE)
#'
#' # a drug class, on a log10 axis
#' rgi_feature_plot(genes, "tetracycline antibiotic", level = "drug_class",
#'                  group = "isolation_source", log10 = TRUE,
#'                  label = "Tetracycline resistance")
#'
#' # CLR-transformed: ErmB's share of each resistome
#' rgi_feature_plot(genes, "ErmB", group = "isolation_source", clr = TRUE,
#'                  italic = TRUE)
#'
#' # repeated samples per subject, over time
#' rgi_feature_plot(genes, "ErmB", subject = "host_subject_id",
#'                  time = "collection_date", type = "both", italic = TRUE)
rgi_feature_plot <- function(data, feature, level = "aro_term",
                             abundance = "rpkm", sample = "sample_id",
                             subject = NULL, group = NULL, time = NULL,
                             type = c("trajectory", "change", "both"),
                             clr = FALSE, clr_level = "aro_term",
                             pseudocount = NULL,
                             match = c("exact", "regex", "fixed"),
                             log10 = FALSE,
                             label = paste(feature, collapse = ", "),
                             italic = FALSE, palette = "turbo") {
  check_string(subject, "subject", null_ok = TRUE)
  check_string(group, "group", null_ok = TRUE)
  check_string(time, "time", null_ok = TRUE)
  check_string(label, "label")
  check_flag(italic, "italic")
  check_flag(log10, "log10")
  type <- match.arg(type)
  match <- match.arg(match)

  vals <- rgi_feature_abundance(
    data, feature = feature, level = level, abundance = abundance,
    sample = sample, match = match, clr = clr, clr_level = clr_level,
    pseudocount = pseudocount, keep = unique(c(subject, group, time))
  )
  vals$.sample <- vals[[sample]]
  vals$.y <- if (clr) vals$clr else vals$abundance
  vals$.group <- if (is.null(group)) "All samples" else
    as.character(vals[[group]])
  if (clr) vals <- vals[!is.na(vals$.y), ]

  name <- md_escape(label)
  if (italic) name <- md_italic(name)
  y_lab <- if (clr) {
    paste0(name, " abundance<br>(CLR-transformed)")
  } else {
    paste0(name, "<br>", gsub("\n", " ", abundance_title(abundance)))
  }
  colour_scale <- ggplot2::scale_colour_viridis_d(option = palette,
                                                  begin = 0.1, end = 0.9)
  y_scale <- if (log10 && !clr) {
    ggplot2::scale_y_continuous(
      transform = scales::transform_pseudo_log(sigma = 1, base = 10),
      breaks = log_breaks, labels = scales::label_comma(),
      minor_breaks = NULL
    )
  }

  if (is.null(subject)) {
    p <- ggplot2::ggplot(vals, ggplot2::aes(x = .data$.group, y = .data$.y,
                                            colour = .data$.group)) +
      ggplot2::geom_boxplot(outlier.shape = NA, width = 0.5) +
      ggplot2::geom_point(position = ggplot2::position_jitter(
        width = 0.15, height = 0, seed = 16
      )) +
      colour_scale +
      y_scale +
      ggplot2::labs(x = NULL, y = y_lab)
    return(feature_theme(p))
  }

  vals$.subject <- as.character(vals[[subject]])
  vals <- vals[!is.na(vals$.subject), ]
  if (!is.null(time)) {
    vals$.time <- vals[[time]]
    if (!is.numeric(vals$.time)) vals$.time <- as_date(vals$.time)
  } else {
    vals$.time <- NA
  }
  vals <- dplyr::arrange(vals, .data$.subject, .data$.time, .data$.sample)
  vals <- dplyr::mutate(vals, .order = dplyr::row_number(),
                        .n = dplyr::n(), .by = ".subject")
  groups_per_subject <- dplyr::summarise(
    vals, n = dplyr::n_distinct(.data$.group), .by = ".subject"
  )
  if (any(groups_per_subject$n > 1) && type != "trajectory") {
    warning("Some subjects have samples in more than one `group`; the ",
            "change plot uses each subject's first sample's group.",
            call. = FALSE)
  }

  # trajectory
  use_time <- !is.null(time) && !all(is.na(vals$.time))
  traj_data <- vals
  traj_data$.x <- if (use_time) traj_data$.time else
    factor(paste("Sample", traj_data$.order),
           levels = paste("Sample", seq_len(max(traj_data$.order))))
  p_traj <- ggplot2::ggplot(
    traj_data,
    ggplot2::aes(x = .data$.x, y = .data$.y, colour = .data$.group)
  ) +
    # lines only where a subject has several samples (in a panel), as
    # geom_line() warns about single points
    ggplot2::geom_line(
      data = traj_data[
        stats::ave(seq_len(nrow(traj_data)),
                   traj_data$.subject, traj_data$.group,
                   FUN = length) > 1, , drop = FALSE],
      ggplot2::aes(group = .data$.subject), alpha = 0.3
    ) +
    ggplot2::geom_point() +
    colour_scale +
    y_scale +
    ggplot2::labs(x = if (use_time) pretty_name(time) else NULL, y = y_lab)
  if (!is.null(group)) {
    p_traj <- p_traj + ggplot2::facet_wrap(ggplot2::vars(.data$.group))
  }
  p_traj <- feature_theme(p_traj)
  if (type == "trajectory") return(p_traj)

  # change, first to last sample
  change <- dplyr::summarise(
    vals[vals$.n > 1, ],
    .group = dplyr::first(.data$.group),
    .change = dplyr::last(.data$.y) - dplyr::first(.data$.y),
    .by = ".subject"
  )
  n_single <- length(unique(vals$.subject[vals$.n == 1]))
  if (n_single > 0) {
    message(n_single, " subject(s) with a single sample were left out of ",
            "the change plot.")
  }
  if (nrow(change) == 0) {
    stop("No subject has more than one sample, so there is no change to ",
         "plot. Use `type = \"trajectory\"`.", call. = FALSE)
  }
  change_lab <- if (clr) {
    paste0("Change in ", name, "<br>abundance (CLR)")
  } else if (abundance == "relative_abundance") {
    paste0("Change in ", name, "<br>relative abundance (percentage points)")
  } else {
    paste0("Change in ", name, "<br>",
           gsub("\n", " ", abundance_title(abundance)))
  }
  p_change <- ggplot2::ggplot(
    change, ggplot2::aes(x = .data$.group, y = .data$.change,
                         colour = .data$.group)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey50") +
    change_points() +
    colour_scale +
    ggplot2::labs(x = NULL, y = change_lab)
  p_change <- feature_theme(p_change)
  if (type == "change") return(p_change)

  patchwork::wrap_plots(p_traj, p_change, widths = c(2, 1))
}

# Internal helpers ---------------------------------------------------------

# Which `values` match `feature`. With `multi`, values are "; "-separated
# lists, and exact matching compares each element.
match_feature <- function(values, feature, match, multi = FALSE) {
  hit <- switch(match,
    regex = grepl(feature, values, ignore.case = TRUE),
    fixed = grepl(feature, values, fixed = TRUE),
    exact = {
      target <- tolower(feature)
      if (multi) {
        parts <- strsplit(tolower(values), "; ", fixed = TRUE)
        vapply(parts, function(p) any(trimws(p) %in% target), logical(1))
      } else {
        tolower(values) %in% target
      }
    }
  )
  hit[is.na(values)] <- FALSE
  hit
}

# 0 and powers of 10 spanning the data, with 1-2-5 steps for narrow ranges.
log_breaks <- function(limits) {
  limits <- limits[is.finite(limits)]
  if (length(limits) == 0 || max(limits) <= 0) return(0)
  hi <- max(limits)
  # the pseudo-log axis is near-linear below 1
  if (hi < 1) return(pretty(c(0, hi)))
  lo <- max(min(limits), 1)
  powers <- 10^seq(floor(log10(lo)) - 1, ceiling(log10(hi)) + 1)
  b <- powers[powers >= lo / 1.5 & powers <= hi * 1.5]
  if (length(b) < 3) {
    b <- sort(as.vector(outer(c(1, 2, 5), powers)))
    b <- b[b >= lo / 1.5 & b <= hi * 1.5]
  }
  c(0, b)
}

change_points <- function() {
  if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    ggbeeswarm::geom_beeswarm(shape = 21, size = 2)
  } else {
    ggplot2::geom_point(
      shape = 21, size = 2,
      position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 16)
    )
  }
}

feature_theme <- function(p) {
  p +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "none",
      axis.title.y = ggtext::element_markdown(colour = "black"),
      axis.title.x = ggtext::element_markdown(colour = "black"),
      axis.text = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_rect(fill = "white")
    )
}
