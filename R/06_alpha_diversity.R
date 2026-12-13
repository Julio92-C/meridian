# 06_alpha_diversity.R — alpha diversity per sample, tested across groups with
# Kruskal-Wallis and visualised as violin (+ inner boxplot) and an optional
# per-sample bar plot faceted by group. Mirrors alpha_diversity_violinPlot.R
# from the reference chicken_batch1 scripts but parameterised by config — no
# hardcoded sample IDs, treatments, palettes, or metric names.
#
# Data source priority:
#   1. cfg$inputs$diversity_csv — pre-computed indices (e.g. Oxford Nanopore
#      wf-metagenomics output). Each row is a metric, each non-Indices column
#      is a sample, optionally a trailing summary column ("total") that's
#      dropped before joining metadata.
#   2. Fallback: compute richness/shannon/simpson on the fly from
#      cleaned$noncontaminants using vegan.
#
# Selection is forced via cfg$alpha_diversity$source ("auto"|"precomputed"|"computed").

`%||%` <- function(a, b) if (is.null(a)) b else a

# Build a named palette for the group levels. Mirrors group_palette() in R/04
# but lives here to avoid coupling stages. Falls back to ggsci::default_nejm.
alpha_palette <- function(levels, cfg) {
  # 1. Top-level cfg$colors[[group_var]] (centralised resolver)
  group_var <- cfg$metadata$group_cols[[1]]
  top <- resolve_top_level_colors(group_var, levels, cfg)
  if (!is.null(top)) return(top)
  # 2. Legacy per-stage / taxonomy fallback
  user_map <- cfg$alpha_diversity$group_colors %||%
              cfg$taxonomy$treatment_colors
  if (!is.null(user_map)) {
    pal <- unlist(user_map[levels])
    if (length(pal) == length(levels) && all(!is.na(pal))) {
      names(pal) <- levels
      return(pal)
    }
  }
  name <- cfg$alpha_diversity$palette %||% "ggsci::default_nejm"
  pal <- tryCatch(
    as.character(paletteer::paletteer_d(name)),
    error = function(e) NULL
  )
  if (is.null(pal) || length(pal) == 0) {
    pal <- grDevices::hcl.colors(length(levels), palette = "Dark 3")
  }
  pal <- rep_len(pal, length(levels))
  names(pal) <- levels
  pal
}

# Reshape the precomputed diversity table into a wide per-sample tibble.
# Input shape: first column "Indices" (metric names), remaining columns one
# per sample (+ optional "total" trailing column). Returns NULL if the file
# is missing or the metric column isn't recognisable.
load_precomputed_diversity <- function(cfg) {
  src <- cfg$inputs$diversity_csv
  if (is.null(src)) return(NULL)
  path <- file.path(cfg$project_root, src)
  if (!file.exists(path)) return(NULL)

  raw <- readr::read_csv(path, show_col_types = FALSE)
  idx_col <- intersect(c("Indices", "Index", "Metric"), colnames(raw))
  if (length(idx_col) == 0) return(NULL)
  idx_col <- idx_col[[1]]

  # Drop trailing summary columns (e.g. "total") — not real samples.
  drop_cols <- intersect(c("total", "Total", "TOTAL"), colnames(raw))
  # Also drop negative-control columns. R/02 strips controls from the
  # cleaned counts table during baseline subtraction, but this loader
  # reads the precomputed diversity CSV directly from disk and bypasses
  # that. Leaving controls in produces two problems: (1) wf-metagenomics
  # emits string sentinels like "None" for some indices on controls,
  # which makes pivot_longer fail with a "Can't combine <character> and
  # <double>" vctrs error; (2) even if it didn't, controls don't belong
  # in alpha-diversity comparisons.
  ctrl_cols <- intersect(cfg$metadata$controls %||% character(0),
                         colnames(raw))
  drop_cols <- unique(c(drop_cols, ctrl_cols))
  if (length(drop_cols) > 0) raw <- raw[, setdiff(colnames(raw), drop_cols)]

  long <- raw |>
    tidyr::pivot_longer(cols = -dplyr::all_of(idx_col),
                        names_to = "sample", values_to = "value") |>
    dplyr::mutate(value = suppressWarnings(as.numeric(value)))
  wide <- tidyr::pivot_wider(long, names_from = dplyr::all_of(idx_col),
                             values_from = value)
  wide
}

# Compute richness/shannon/simpson from a long-form count table.
compute_diversity_from_counts <- function(df) {
  mat <- counts_to_matrix(df)
  data.frame(
    sample   = rownames(mat),
    richness = rowSums(mat > 0),
    shannon  = vegan::diversity(mat, index = "shannon"),
    simpson  = vegan::diversity(mat, index = "simpson")
  )
}

# (sample × species) integer matrix from the long-form count table. Shared
# between compute_diversity_from_counts and the Chao1 augmentation step
# (PIPELINE_V2_GAPS C2) so both see the same per-sample integer counts.
counts_to_matrix <- function(df) {
  wide <- df |>
    dplyr::filter(!is.na(name)) |>
    dplyr::group_by(sample, name) |>
    dplyr::summarise(count = sum(count, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(names_from = name, values_from = count, values_fill = 0)
  mat <- as.matrix(wide[, -1])
  rownames(mat) <- wide$sample
  # vegan::estimateR requires non-negative integers.
  storage.mode(mat) <- "integer"
  mat
}

# Per-sample Chao1 from a long-form count table via vegan::estimateR.
# Returns a (sample, chao1) tibble. Used to augment div_wide regardless of
# whether the rest of the alpha metrics came from a precomputed CSV or the
# vegan fallback path — wf-metagenomics doesn't ship Chao1, so this is the
# only way to satisfy the v1.2 fig2_alpha_diversity slot's Chao1 panel.
compute_chao1_from_counts <- function(df) {
  mat <- counts_to_matrix(df)
  est <- tryCatch(
    suppressWarnings(vegan::estimateR(mat)),
    error = function(e) NULL
  )
  if (is.null(est)) return(NULL)
  tibble::tibble(
    sample = colnames(est),
    chao1  = as.numeric(est["S.chao1", ])
  )
}

# Convert "Shannon diversity index" -> "shannon_diversity_index" so metric
# names survive as ggplot2 column refs without quoting.
slugify_metric <- function(x) {
  s <- tolower(trimws(x))
  s <- gsub("[^a-z0-9]+", "_", s)
  s <- gsub("^_|_$", "", s)
  s
}

# Kruskal-Wallis (or patient-permutation) test per metric, family-adjusted over
# the metrics, plus the violin / bar figures and alpha_stats.txt, written to
# `fig_dir`. `div` is the per-sample table joined to metadata. `lab_sfx` is
# appended to titles and log lines (e.g. " (rarefied to 5000 reads)") so the
# rarefied run is clearly labelled. Returns the stats lines.
alpha_stats_and_figures <- function(div, metrics, pretty_labels, cfg, fig_dir, lab_sfx = "") {
  ad_cfg <- cfg$alpha_diversity %||% list()
  group  <- cfg$metadata$group_cols[[1]]
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  # ---- Kruskal-Wallis + plots per metric ---------------------------------
  group_levels <- setdiff(sort(unique(as.character(div[[group]]))), "")
  pal          <- alpha_palette(group_levels, cfg)
  show_bar     <- ad_cfg$bar_plot %||% TRUE
  stats_lines  <- character()

  # Pre-pass: run KW once per metric and collect raw p-values into one
  # vector so we can family-adjust across all metrics (richness / Shannon
  # / Simpson / Chao1 / ...) before annotating any plot. Without this the
  # 9-metric grid effectively performs 9 uncorrected tests of the same
  # "treatment shifted alpha diversity" claim. Method via
  # cfg$stats$padjust_method (default BH; flip to BY for the
  # arbitrary-dependence variant).
  pad_method <- padjust_method(cfg)
  kw_p_raw   <- setNames(rep(NA_real_, length(metrics)), metrics)
  # Patient-aware mode (cfg$stats$random_effect_tests): same KW H statistic,
  # p from a cluster-respecting permutation null (R/utils_cluster_perm.R).
  use_cl <- cluster_tests_enabled(cfg)
  kw_tag <- NULL
  # Rows tested and plotted for one metric: a value and a group level (a sample
  # without a level, NA or blank, is not a group of its own).
  alpha_rows <- function(m) {
    g <- as.character(div[[group]])
    div[!is.na(div[[m]]) & !is.na(g) & nzchar(trimws(g)), , drop = FALSE]
  }
  n_no_level <- sum(is.na(div[[group]]) | !nzchar(trimws(as.character(div[[group]]))))
  if (n_no_level > 0)
    pipeline_log(cfg, sprintf("Alpha diversity%s: %d sample(s) without a %s level left out of the tests and plots",
                              lab_sfx, n_no_level, group))
  for (m in metrics) {
    sub <- alpha_rows(m)
    if (nrow(sub) < 2 || dplyr::n_distinct(sub[[group]]) < 2) next
    # No formula: kruskal.test(x, g) works for any group column name.
    kw <- tryCatch(
      if (use_cl) {
        cluster_kw(sub[[m]], sub[[group]], cluster_vector(cfg, sub$sample),
                   nperm = cluster_nperm(cfg), seed = cluster_seed(cfg))
      } else {
        stats::kruskal.test(x = sub[[m]], g = factor(sub[[group]]))
      },
      error = function(e) {
        pipeline_log(cfg, sprintf("Alpha diversity%s: KW for %s failed (p = NA): %s",
                                  lab_sfx, m, conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(kw)) kw_p_raw[[m]] <- kw$p.value
    if (use_cl && !is.null(kw)) kw_tag <- cluster_tag(kw)
  }
  if (!is.null(kw_tag)) {
    pipeline_log(cfg, sprintf("Alpha diversity: KW p-values via %s (%s)",
                              kw_tag, cfg$metadata$random_effect))
  }
  kw_p_adj <- padjust_p(kw_p_raw, cfg)

  # Short display labels: precomputed wf-metagenomics CSV ships
  # "Shannon diversity index" / "Simpson diversity index" — long form
  # collides with the shorter axis labels used by the GE-side violins
  # ("Shannon"). Trim the redundant " diversity index" suffix for
  # display only; the slug (e.g. shannon_diversity_index) and the
  # manifest label remain unchanged.
  display_label <- function(s) sub("\\s+diversity index$", "", s)

  for (m in metrics) {
    label <- pretty_labels[[m]] %||% m
    label_disp <- display_label(label)
    sub   <- alpha_rows(m)
    if (nrow(sub) < 2 || dplyr::n_distinct(sub[[group]]) < 2) {
      pipeline_log(cfg, sprintf("Alpha diversity: %s — not enough data for KW", label))
      next
    }
    p_val     <- kw_p_raw[[m]]
    p_val_adj <- kw_p_adj[[m]]
    label_kw <- sprintf(
      "%s = %s   |   p_adj (%s) = %s",
      if (use_cl) "KW p (patient perm)" else "KW p",
      if (is.na(p_val))     "NA" else format(p_val,     digits = 3),
      pad_method,
      if (is.na(p_val_adj)) "NA" else format(p_val_adj, digits = 3)
    )
    line <- sprintf(
      "%s ~ %s: p_raw = %s, p_adj (%s) = %s",
      label, group,
      if (is.na(p_val))     "NA" else format(p_val,     digits = 4),
      pad_method,
      if (is.na(p_val_adj)) "NA" else format(p_val_adj, digits = 4)
    )
    stats_lines <- c(stats_lines, line)
    pipeline_log(cfg, paste0("Alpha diversity", lab_sfx, ": ", line))

    # Boxplot + jittered dots (violin removed per the 2026-06-12 polish
    # spec — the per-sample dots already communicate distribution shape
    # without the extra visual weight of the violin envelope). KW
    # annotation parked in the upper-right corner with a small inset.
    p_violin <- ggplot2::ggplot(sub,
        ggplot2::aes(x = .data[[group]], y = .data[[m]], fill = .data[[group]])) +
      ggplot2::geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.55) +
      ggplot2::geom_jitter(width = 0.12, size = 1.7, alpha = 0.85) +
      ggplot2::scale_fill_manual(values = pal) +
      ggplot2::scale_y_continuous(expand = stats_headroom(1)) +
      ggplot2::annotate("text", x = Inf, y = Inf, label = label_kw,
                        hjust = 1.05, vjust = 1.4,
                        size = 4.2, colour = "black") +
      ggplot2::labs(x = pretty_var(group), y = pretty_var(label_disp), fill = pretty_var(group),
                    title = paste0(pretty_var(label_disp), " by ", tolower(pretty_var(group)), lab_sfx)) +
      ggplot2::theme_classic() +
      ggplot2::theme(legend.position = "top",
                     plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                     text       = ggplot2::element_text(size = 13))

    save_panel_ggplot(file.path(fig_dir, paste0(m, "_violin.png")),
                    p_violin, width = 7, height = 5, dpi = 300)

    # Per-sample bar plot, faceted by group, with overall mean line +
    # per-group mean line (PIPELINE_V2_GAPS A1). facet_wrap matches the
    # group column on the geom_hline tibble so each panel gets its own
    # group mean.
    if (isTRUE(show_bar)) {
      mean_val <- mean(sub[[m]], na.rm = TRUE)
      group_means <- sub |>
        dplyr::group_by(.data[[group]]) |>
        dplyr::summarise(grp_mean = mean(.data[[m]], na.rm = TRUE),
                         .groups = "drop")
      p_bar <- ggplot2::ggplot(sub,
          ggplot2::aes(x = sample, y = .data[[m]], fill = .data[[group]])) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::geom_hline(yintercept = mean_val,
                            linetype = "dashed", colour = "red") +
        ggplot2::geom_hline(data = group_means,
                            ggplot2::aes(yintercept = .data$grp_mean),
                            linetype = "dashed", colour = "black",
                            linewidth = 0.7) +
        ggplot2::geom_text(
          ggplot2::aes(label = round(.data[[m]], 2)),
          vjust = -0.5, size = 3
        ) +
        ggplot2::scale_fill_manual(values = pal) +
        ggplot2::labs(
          title = sprintf("%s by %s%s (%s)", label_disp, group, lab_sfx, label_kw),
          x = "Sample", y = label_disp
        ) +
        ggplot2::theme_classic() +
        ggplot2::theme(
          legend.position = "none",
          plot.title      = ggplot2::element_text(hjust = 0.5, face = "bold"),
          axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1),
          text            = ggplot2::element_text(size = 13)
        ) +
        ggplot2::facet_wrap(ggplot2::vars(.data[[group]]),
                            scales = "free_x", nrow = 1)
      bw <- max(8, 0.5 * nrow(sub) + 3)
      save_panel_ggplot(file.path(fig_dir, paste0(m, "_bar.png")),
                      p_bar, width = bw, height = 5, dpi = 300)
    }
  }

  writeLines(stats_lines, file.path(fig_dir, "alpha_stats.txt"))
  invisible(stats_lines)

}

# (sample x species) matrix rarefied to `depth` reads `iterations` times with
# vegan::rrarefy; richness, Shannon, Simpson and Chao1 are averaged over the
# iterations. Samples with fewer than `depth` reads are left out (returned in
# `excluded`). `depth` is an integer or "min" (smallest sample depth). Seeded
# with .cp_with_seed(seed) so the result is reproducible and the caller's RNG
# is untouched. Returns list(div, depth, excluded) or NULL.
alpha_rarefied_indices <- function(mat, depth, iterations = 100L, seed = 20261005L) {
  depths <- rowSums(mat)
  if (identical(tolower(as.character(depth)), "min")) depth <- min(depths)
  depth <- suppressWarnings(as.integer(depth))
  if (is.na(depth) || depth < 1L) return(NULL)
  excluded <- rownames(mat)[depths < depth]
  mat <- mat[depths >= depth, , drop = FALSE]
  if (nrow(mat) == 0) return(NULL)
  iterations <- max(1L, as.integer(iterations))
  acc <- .cp_with_seed(seed, {
    sums <- matrix(0, nrow(mat), 4L, dimnames = list(rownames(mat),
                   c("richness", "shannon", "simpson", "chao1")))
    for (i in seq_len(iterations)) {
      r <- suppressWarnings(vegan::rrarefy(mat, sample = depth))
      ch <- suppressWarnings(vegan::estimateR(r))["S.chao1", ]
      sums <- sums + cbind(rowSums(r > 0),
                           vegan::diversity(r, index = "shannon"),
                           vegan::diversity(r, index = "simpson"),
                           as.numeric(ch))
    }
    sums / iterations
  })
  list(div = data.frame(sample = rownames(acc), as.data.frame(acc),
                        row.names = NULL, check.names = FALSE),
       depth = depth, excluded = excluded)
}

# Optional (alpha_diversity.rarefy_depth: integer or "min"; null = off):
# equal-depth indices on the same species table as the unrarefied ones, written
# to alpha_diversity_rarefied.csv, with the same tests and figures under
# <alpha_diversity figures>/rarefied/, labelled "rarefied to N reads".
run_alpha_rarefied <- function(counts_df, div, meta, cfg, ad_cfg, fig_dir, out_dir) {
  depth_cfg <- ad_cfg$rarefy_depth
  if (is.null(depth_cfg) || is.null(counts_df)) return(invisible(NULL))
  if (!requireNamespace("vegan", quietly = TRUE)) return(invisible(NULL))
  sid <- cfg$metadata$sample_id_col
  mat <- counts_to_matrix(counts_df)
  mat <- mat[intersect(rownames(mat), as.character(div$sample)), , drop = FALSE]
  if (nrow(mat) < 2) {
    pipeline_log(cfg, "Alpha diversity (rarefied): <2 samples in count matrix - skipped")
    return(invisible(NULL))
  }
  iters <- ad_cfg$rarefy_iterations %||% 100L
  rr <- alpha_rarefied_indices(mat, depth_cfg, iters, cluster_seed(cfg))
  if (is.null(rr)) {
    pipeline_log(cfg, sprintf(
      "Alpha diversity (rarefied): invalid or unreachable rarefy_depth '%s' - skipped",
      as.character(depth_cfg)))
    return(invisible(NULL))
  }
  lab_sfx <- sprintf(" (rarefied to %d reads)", rr$depth)
  pipeline_log(cfg, sprintf(
    "Alpha diversity%s: %d iteration(s), %d/%d samples kept; below depth, left out: %s",
    lab_sfx, as.integer(iters), nrow(rr$div), nrow(mat),
    if (length(rr$excluded) == 0) "none" else paste(sort(rr$excluded), collapse = ", ")))
  div_r <- dplyr::inner_join(rr$div, meta, by = c("sample" = sid))
  if (nrow(div_r) < 2) return(invisible(NULL))
  readr::write_csv(div_r, file.path(out_dir, "alpha_diversity_rarefied.csv"))
  m_r <- c("richness", "shannon", "simpson", "chao1")
  req <- ad_cfg$metrics
  if (!is.null(req) && length(intersect(req, m_r)) > 0) m_r <- intersect(m_r, req)
  alpha_stats_and_figures(div_r, m_r, setNames(m_r, m_r), cfg,
                          file.path(fig_dir, "rarefied"), lab_sfx = lab_sfx)
  invisible(div_r)
}

run_alpha_diversity <- function(cleaned, cfg) {
  pipeline_log(cfg, "Alpha diversity")
  fig_dir <- file.path(cfg$project_root, cfg$outputs$figures_dir, "alpha_diversity")
  out_dir <- file.path(cfg$project_root, cfg$outputs$datasets_dir)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ad_cfg <- cfg$alpha_diversity %||% list()
  source <- ad_cfg$source %||% "auto"
  sid    <- cfg$metadata$sample_id_col
  group  <- cfg$metadata$group_cols[[1]]

  # ---- Count table for the vegan path, Chao1 and rarefaction --------------
  # Species rank by default (community_filter: taxa_filter.rank, default "S"),
  # so a read is not counted again at its genus / family / order clade rows;
  # then the shared count floor (community_floor: alpha_diversity.min_count_per_sample,
  # else filters.min_count_per_sample, else 5; count >= N).
  # alpha_diversity.species_rank_only is deprecated: true is the default now;
  # false keeps all ranks for alpha diversity only (back-compat).
  cfg_ad <- cfg
  if (!is.null(ad_cfg$species_rank_only)) {
    pipeline_log(cfg, sprintf(paste0(
      "Alpha diversity: alpha_diversity.species_rank_only is deprecated (species rank is the default; ",
      "use taxa_filter.rank: all to keep every rank) - honoured as %s"),
      isTRUE(ad_cfg$species_rank_only)))
    if (isFALSE(ad_cfg$species_rank_only)) {
      cfg_ad$taxa_filter$rank <- "all"
    } else if (is.null(community_ranks(cfg))) {
      cfg_ad$taxa_filter$rank <- "S"
    }
  }
  counts_df <- cleaned$noncontaminants
  if (!is.null(counts_df)) {
    counts_df <- community_filter(counts_df, cfg_ad, "Alpha diversity")
    counts_df <- community_floor(counts_df, cfg_ad, "alpha_diversity", "Alpha diversity")
  }

  # ---- Pick the data source ----------------------------------------------
  div_wide <- NULL
  if (source %in% c("auto", "precomputed")) {
    div_wide <- load_precomputed_diversity(cfg)
    if (!is.null(div_wide)) {
      pipeline_log(cfg, sprintf(
        "Alpha diversity: using precomputed table (%d samples x %d metrics)",
        nrow(div_wide), ncol(div_wide) - 1
      ))
      pipeline_log(cfg, paste0(
        "Alpha diversity: WARNING - the precomputed indices are NOT species-rank filtered ",
        "or count-floored; set alpha_diversity.source: computed to apply the v1.4.0 defaults"))
    } else if (source == "precomputed") {
      pipeline_log(cfg, "Alpha diversity: precomputed forced but unavailable — skipping")
      return(invisible(NULL))
    }
  }
  if (is.null(div_wide)) {
    pipeline_log(cfg, "Alpha diversity: computing richness/shannon/simpson via vegan")
    div_wide <- compute_diversity_from_counts(counts_df)
  }

  # ---- Augment with Chao1 (PIPELINE_V2_GAPS C2) --------------------------
  # The precomputed wf-metagenomics CSV doesn't ship Chao1; compute it from
  # cleaned counts and merge in so the v1.2 fig2_alpha_diversity slot gets
  # the metric regardless of which source supplied the others.
  chao_existing <- intersect(c("chao1", "Chao1", "chao_1"), colnames(div_wide))
  if (length(chao_existing) == 0 && !is.null(counts_df)) {
    chao <- compute_chao1_from_counts(counts_df)
    if (!is.null(chao)) {
      div_wide <- dplyr::left_join(div_wide, chao, by = "sample")
      pipeline_log(cfg, sprintf(
        "Alpha diversity: appended Chao1 estimator (%d/%d samples covered)",
        sum(!is.na(div_wide$chao1)), nrow(div_wide)
      ))
    }
  }

  # ---- Slugify metric column names for safe ggplot2 referencing ----------
  raw_metric_cols <- setdiff(colnames(div_wide), "sample")
  metric_lookup   <- setNames(slugify_metric(raw_metric_cols), raw_metric_cols)
  colnames(div_wide)[match(raw_metric_cols, colnames(div_wide))] <-
    unname(metric_lookup)
  pretty_labels <- setNames(raw_metric_cols, unname(metric_lookup))

  # ---- Choose which metrics to plot --------------------------------------
  available <- setdiff(colnames(div_wide), "sample")
  requested <- ad_cfg$metrics
  if (!is.null(requested)) {
    # Match against either the slug or the pretty label.
    keep <- unique(c(
      intersect(requested, available),
      unname(metric_lookup[intersect(requested, names(metric_lookup))])
    ))
    if (length(keep) == 0) {
      pipeline_log(cfg, sprintf(
        "Alpha diversity: none of cfg$alpha_diversity$metrics matched (%s) — using all available",
        paste(requested, collapse = ", ")
      ))
      keep <- available
    }
    metrics <- keep
  } else {
    metrics <- available
  }

  # ---- Join metadata -----------------------------------------------------
  meta <- read_metadata(cfg)
  div_wide$sample <- as.character(div_wide$sample)
  meta[[sid]]     <- as.character(meta[[sid]])
  div <- dplyr::inner_join(div_wide, meta, by = c("sample" = sid))
  if (!group %in% colnames(div)) {
    stop(sprintf("Alpha diversity: group column '%s' not in metadata", group))
  }
  if (nrow(div) == 0) {
    pipeline_log(cfg, "Alpha diversity: no samples after metadata join — skipping")
    return(invisible(NULL))
  }

  readr::write_csv(div, file.path(out_dir, "alpha_diversity.csv"))

  alpha_stats_and_figures(div, metrics, pretty_labels, cfg, fig_dir)

  # ---- Optional rarefied (equal-depth) indices ----------------------------
  run_alpha_rarefied(counts_df, div, meta, cfg, ad_cfg, fig_dir, out_dir)
  pal <- alpha_palette(sort(unique(as.character(div[[group]]))), cfg)   # rarefaction curves below

  # ---- Rarefaction curves (PIPELINE_V2_GAPS C1) ---------------------------
  # vegan::rarecurve subsamples each sample down to step-spaced sizes and
  # computes expected species counts. Curves that have plateaued at actual
  # sequencing depth indicate adequate coverage; rising curves mean the
  # sample is under-sequenced. Coloured by primary grouping; endpoints
  # marked so the real per-sample depth is visible.
  if (!isFALSE(ad_cfg$rarefaction %||% TRUE) &&
      requireNamespace("vegan", quietly = TRUE) &&
      !is.null(counts_df)) {
    mat_rc <- counts_to_matrix(counts_df)
    mat_rc <- mat_rc[intersect(rownames(mat_rc), as.character(div$sample)), ,
                      drop = FALSE]
    if (nrow(mat_rc) >= 2) {
      depths <- rowSums(mat_rc)
      # Pick a step that yields ~100 points along the shallowest curve but
      # CAPS the deepest curve at ~500 points. Without the second term a
      # single near-empty sample (~50 reads) collapses step to 1 and
      # vegan::rarecurve then iterates one read at a time across the
      # deepest sample — turning the stage into O(max_depth) per sample.
      # Seen on the lung_microbiome study (46 samples, max ~5M reads ->
      # 11m 44s in this loop). The cap brings it back to seconds.
      step <- max(1L,
                  as.integer(round(min(depths) / 100)),
                  as.integer(round(max(depths) / 500)))
      pipeline_log(cfg, sprintf(
        "Rarefaction: %d samples, depth min=%d / median=%d / max=%d, step=%d",
        nrow(mat_rc), min(depths),
        as.integer(stats::median(depths)), max(depths), step
      ))
      rc_long <- tryCatch(
        suppressWarnings(vegan::rarecurve(mat_rc, step = step, tidy = TRUE)),
        error = function(e) {
          pipeline_log(cfg, sprintf(
            "Rarefaction curves: vegan::rarecurve failed (%s) — skipping",
            conditionMessage(e)
          ))
          NULL
        }
      )
      if (!is.null(rc_long)) {
        rc_long$Site <- as.character(rc_long$Site)
        meta_sub <- meta[, c(sid, group)] |> dplyr::distinct()
        meta_sub[[sid]] <- as.character(meta_sub[[sid]])
        rc_long <- dplyr::inner_join(rc_long, meta_sub,
                                      by = c("Site" = sid))
        endpoints <- rc_long |>
          dplyr::group_by(.data$Site) |>
          dplyr::slice_max(.data$Sample, n = 1) |>
          dplyr::ungroup()
        p_rc <- ggplot2::ggplot(rc_long,
                  ggplot2::aes(x = .data$Sample, y = .data$Species,
                                colour = .data[[group]],
                                group  = .data$Site)) +
          ggplot2::geom_line(linewidth = 0.6, alpha = 0.85) +
          ggplot2::geom_point(data = endpoints, size = 2) +
          ggplot2::scale_colour_manual(values = pal) +
          ggplot2::labs(x = "Reads subsampled", y = "Observed species",
                        colour = pretty_var(group)) +
          ggplot2::theme_classic() +
          ggplot2::theme(legend.position = "top",
                         legend.title    = ggplot2::element_blank(),
                         legend.text     = ggplot2::element_text(size = 11),
                         axis.title      = ggplot2::element_text(size = 11),
                         axis.text       = ggplot2::element_text(size = 9),
                         text            = ggplot2::element_text(size = 12))
        save_panel_ggplot(file.path(fig_dir, "rarefaction_curves.png"),
                        p_rc, width = 9, height = 6, dpi = 300)
        pipeline_log(cfg, sprintf(
          "Rarefaction curves: %d samples, step=%d reads",
          nrow(mat_rc), step
        ))
      }
    } else {
      pipeline_log(cfg,
        "Rarefaction curves: <2 samples in count matrix — skipped")
    }
  }

  invisible(div)
}
