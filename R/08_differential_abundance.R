# 08_differential_abundance.R — ALDEx2 differential abundance.
# Mirrors aldex_overall_and_pairwise.R (taxa, Bracken_SpeciesCounts) and
# aldexGENE_overall_and_pairwise.R (gene, geneTable_rawCounts) from the
# reference chicken_batch1 scripts, but parameterised by config — no
# hardcoded sample IDs, treatments, or palettes.
#
# Two passes, both gated by cfg$differential_abundance$levels (default
# c("taxa", "gene")):
#   - "taxa": counts come from cleaned$merged$sampleCount (Bracken) when
#     available, falling back to cleaned$noncontaminants.
#   - "gene": counts derived from cleaned$abri_kraken2 by counting unique
#     contig hits per (sample, GENE) — matches the geneTable_rawCounts.csv
#     shape used by the GT script.
#
# For each pass we:
#   1. Build a feature x sample count matrix and filter low-prevalence rows.
#   2. Run an overall Kruskal-Wallis ALDEx2 (omnibus) across all groups.
#   3. Run pairwise Welch's t ALDEx2 for every group pair, save per-pair TSV.
#   4. Merge pairwise (prefixed columns) + overall + per-group raw count
#      mean ± SE into a single merged_all table.
#   5. Per-comparison publication CSV of taxa/genes passing effect/overlap
#      thresholds (falls back to top-by-|effect| when none pass).
#   6. Optional plots (cfg$differential_abundance$make_plots): per-comparison
#      ALDEx2 built-in MA/MW/volcano, custom effect-vs-q volcano, and
#      per-feature bar (raw counts faceted by group) + violin (log10 with KW
#      annotation and pairwise Wilcoxon brackets).
#
# Outputs go under <datasets_dir>/aldex2/<level>/ and
# <figures_dir>/differential_abundance/<level>/.

`%||%` <- function(a, b) if (is.null(a)) b else a

# Build a named palette for the group levels (mirrors helpers in R/05–R/07).
da_palette <- function(levels, cfg) {
  # 1. Top-level cfg$colors[[group_var]] (centralised resolver)
  group_var <- cfg$metadata$group_cols[[1]]
  top <- resolve_top_level_colors(group_var, levels, cfg)
  if (!is.null(top)) return(top)
  # 2. Legacy per-stage / taxonomy fallback
  user_map <- cfg$differential_abundance$group_colors %||%
              cfg$taxonomy$treatment_colors
  if (!is.null(user_map)) {
    pal <- unlist(user_map[levels])
    if (length(pal) == length(levels) && all(!is.na(pal))) {
      names(pal) <- levels
      return(pal)
    }
  }
  name <- cfg$differential_abundance$palette %||% "ggsci::default_nejm"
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

# Taxa counts matrix. Differential abundance of taxa is a COMMUNITY-level
# question, so this ALWAYS references the community taxa table (Re-centrifuge
# cleaned$noncontaminants: every taxon, every sample) by default. The
# alternative — cleaned$merged (Bracken sampleCount restricted to taxa that
# carry an ARG/VF/plasmid hit) — is a narrower, resistome-linked view that
# collapses to a single group whenever a cohort group carries ~no genetic
# elements (e.g. hospital_wastewater_eg tap water), yielding no DAA output.
# Callers who specifically want the GE-linked view opt in with
# `differential_abundance.source: bracken` (or `merged`).
# Optional taxa pre-filters (both off by default), applied on full names before
# clean_taxa_names() abbreviates them:
#   differential_abundance.min_count_per_sample  per-stage override of the
#       shared count floor. A community-table taxon is kept in a sample only
#       with >= N reads (community_floor: this key, else
#       filters.min_count_per_sample, else 5), so DA tests the same taxa as the
#       other community stages. For the Bracken / merged source the floor is
#       applied only when this key is set.
#   differential_abundance.exclude_genera  drop taxa whose genus (first word)
#       is listed, e.g. likely false-positive assignments such as Plasmodium.
da_taxa_prefilter <- function(df, cfg, community = TRUE) {
  dcfg <- cfg$differential_abundance %||% list()
  if (community) {
    df <- community_floor(df, cfg, "differential_abundance", "DA[taxa]")
  } else if (!is.null(dcfg$min_count_per_sample) && dcfg$min_count_per_sample > 0) {
    n0 <- nrow(df)
    df <- dplyr::filter(df, .data$count >= dcfg$min_count_per_sample)
    pipeline_log(cfg, sprintf("DA[taxa]: read floor (>= %s) kept %d/%d rows",
                              dcfg$min_count_per_sample, nrow(df), n0))
  }
  ex <- dcfg$exclude_genera
  if (length(ex) > 0) {
    genus <- sub("^\\s*(\\S+).*$", "\\1", as.character(df$name))
    hit <- genus %in% ex
    pipeline_log(cfg, sprintf("DA[taxa]: excluded %d taxa from genera %s",
                              length(unique(df$name[hit])), paste(ex, collapse = ", ")))
    df <- df[!hit, , drop = FALSE]
  }
  df
}

da_taxa_matrix <- function(cleaned, cfg) {
  src <- cfg$differential_abundance$source %||% "noncontaminants"
  if (src %in% c("bracken", "merged") && !is.null(cleaned$merged) &&
      "sampleCount" %in% colnames(cleaned$merged)) {
    df <- cleaned$merged
    df <- dplyr::transmute(df, sample, name, count = as.numeric(sampleCount))
    src_used <- "bracken"
  } else {
    df <- community_filter(cleaned$noncontaminants, cfg, "DA[taxa]")
    src_used <- "noncontaminants"
  }
  df <- da_taxa_prefilter(df, cfg, community = identical(src_used, "noncontaminants"))
  df <- clean_taxa_names(df, cfg)
  list(df = df, source = src_used)
}

# Gene counts matrix: count unique contig hits per (sample, GENE) from
# cleaned$abri_kraken2. Each row in abri_kraken2 is already a unique
# (sequence, START, END) hit from R/02, so n() per group is the raw count.
da_gene_matrix <- function(cleaned, cfg) {
  df <- cleaned$abri_kraken2
  if (is.null(df) || !"GENE" %in% colnames(df)) return(NULL)
  df <- df |>
    dplyr::filter(!is.na(GENE), GENE != "") |>
    dplyr::group_by(sample, GENE) |>
    dplyr::summarise(count = dplyr::n(), .groups = "drop") |>
    dplyr::rename(name = GENE)
  list(df = df, source = "abri_kraken2")
}

# Long-form (sample, name, count) -> features x samples count matrix, filtered
# to rowSums(>0) >= min_prevalence.
da_pivot_matrix <- function(df, samples, min_prevalence) {
  wide <- df |>
    dplyr::filter(sample %in% samples) |>
    dplyr::group_by(sample, name) |>
    dplyr::summarise(count = sum(count, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(names_from = sample, values_from = count, values_fill = 0)
  feat <- wide$name
  mat  <- as.matrix(wide[, -1, drop = FALSE])
  mat[is.na(mat)] <- 0
  rownames(mat) <- feat
  # Add any missing sample columns as zeros so column order matches `samples`.
  missing_cols <- setdiff(samples, colnames(mat))
  if (length(missing_cols) > 0) {
    pad <- matrix(0, nrow = nrow(mat), ncol = length(missing_cols),
                  dimnames = list(rownames(mat), missing_cols))
    mat <- cbind(mat, pad)
  }
  mat <- mat[, samples, drop = FALSE]
  keep <- rowSums(mat > 0) >= min_prevalence
  mat[keep, , drop = FALSE]
}

# Build a model.matrix from a formula string + metadata. Character columns
# are coerced to factors so model.matrix doesn't drop them. Used by the
# optional aldex.glm path (cfg$differential_abundance$design).
da_build_design <- function(design_str, meta_use, sid, level) {
  form <- tryCatch(
    stats::as.formula(design_str),
    error = function(e) stop(sprintf(
      "DA[%s] design: cannot parse formula '%s' — %s",
      level, design_str, conditionMessage(e)
    ))
  )
  vars <- all.vars(form)
  missing_vars <- setdiff(vars, colnames(meta_use))
  if (length(missing_vars) > 0) {
    stop(sprintf("DA[%s] design: metadata missing columns: %s",
                 level, paste(missing_vars, collapse = ", ")))
  }
  meta_sub <- meta_use[, c(sid, vars), drop = FALSE]
  for (v in vars) {
    if (is.character(meta_sub[[v]])) meta_sub[[v]] <- factor(meta_sub[[v]])
  }
  # model.matrix() aborts ("contrasts can be applied only to factors with 2
  # or more levels") when a design factor has a single level among the
  # complete-case samples. Report it instead so the caller can skip.
  ok_rows <- stats::complete.cases(meta_sub[, vars, drop = FALSE])
  one_level <- vars[vapply(vars, function(v) {
    dplyr::n_distinct(meta_sub[[v]][ok_rows]) < 2
  }, logical(1))]
  if (length(one_level) > 0) {
    return(list(form = form, vars = vars, mm = NULL, degenerate = one_level))
  }
  list(form = form, vars = vars,
       mm = stats::model.matrix(form, data = meta_sub), degenerate = NULL)
}

# aldex.glm path — fits the supplied design across all samples in one shot.
# Writes glm_results.tsv (full coefficient table) and one
# candidates_<coef>.csv per non-intercept coefficient with BH-adjusted
# p < alpha.
da_run_glm <- function(level, mat, meta_use, sid, design_str,
                       mc, denom, alpha, ds_dir, feature_col, cfg) {
  skip_degenerate <- function(ds) {
    pipeline_log(cfg, sprintf(
      "DA[%s] glm: design variable(s) %s have < 2 levels among the samples — skipping glm",
      level, paste(ds$degenerate, collapse = ", ")
    ))
    invisible(NULL)
  }
  ds <- da_build_design(design_str, meta_use, sid, level)
  if (!is.null(ds$degenerate)) return(skip_degenerate(ds))
  vars <- ds$vars
  # Drop samples with NA in any design variable so model.matrix and the
  # counts matrix line up; warn if anything was dropped.
  ok <- stats::complete.cases(meta_use[, vars, drop = FALSE])
  if (!all(ok)) {
    dropped <- as.character(meta_use[[sid]])[!ok]
    pipeline_log(cfg, sprintf(
      "DA[%s] glm: dropping %d sample(s) with NA in design vars: %s",
      level, length(dropped), paste(dropped, collapse = ", ")
    ))
    meta_use <- meta_use[ok, , drop = FALSE]
    keep_cols <- intersect(colnames(mat), as.character(meta_use[[sid]]))
    mat <- mat[, keep_cols, drop = FALSE]
    ds <- da_build_design(design_str, meta_use, sid, level)
    if (!is.null(ds$degenerate)) return(skip_degenerate(ds))
  }
  mm <- ds$mm
  if (nrow(mm) != ncol(mat)) {
    stop(sprintf("DA[%s] design: model.matrix has %d rows but counts have %d samples",
                 level, nrow(mm), ncol(mat)))
  }
  if (ncol(mm) < 2) {
    stop(sprintf("DA[%s] design: model.matrix has no non-intercept terms (only '%s')",
                 level, paste(colnames(mm), collapse = ", ")))
  }
  if (nrow(mm) <= ncol(mm)) {
    pipeline_log(cfg, sprintf(
      "DA[%s] glm: %d samples <= %d coefficients (no residual df) — skipping glm",
      level, nrow(mm), ncol(mm)
    ))
    return(invisible(NULL))
  }
  pipeline_log(cfg, sprintf(
    "DA[%s] glm: design=%s (coefficients: %s)",
    level, design_str, paste(colnames(mm), collapse = ", ")
  ))

  clr <- ALDEx2::aldex.clr(
    reads = mat, conds = mm, mc.samples = mc,
    denom = denom, verbose = FALSE
  )
  # ALDEx2::aldex.glm passes `fdr.method` straight to stats::p.adjust, so
  # the configured family-wide knob (default BH) flows through unmodified.
  res <- ALDEx2::aldex.glm(clr, mm, fdr.method = padjust_method(cfg))
  res_df <- tibble::rownames_to_column(as.data.frame(res), feature_col)
  readr::write_tsv(res_df, file.path(ds_dir, "glm_results.tsv"))
  pipeline_log(cfg, sprintf("DA[%s] glm → glm_results.tsv (%d features)",
                            level, nrow(res_df)))

  # ALDEx2 names columns "<coef>:Est", "<coef>:pval", "<coef>:pval.padj"
  # (BH-adjusted by default when fdr.method = "BH"). The intercept is
  # written as "Intercept::Est" but "(Intercept):pval" — handle both.
  coef_names <- setdiff(colnames(mm), "(Intercept)")
  # Unique file stems (two coefficients such as "x70+" / "x70-" sanitise alike);
  # file_index.csv maps coefficient -> file.
  coef_safe <- stats::setNames(name_slugs(coef_names, reserved = character(0)), coef_names)
  coef_idx <- list()
  for (cf in coef_names) {
    safe <- coef_safe[[cf]]
    est_col <- paste0(cf, ":Est")
    p_col   <- paste0(cf, ":pval")
    q_col   <- paste0(cf, ":pval.padj")
    if (!est_col %in% colnames(res_df) || !q_col %in% colnames(res_df)) {
      pipeline_log(cfg, sprintf(
        "DA[%s] glm: no Est/pval.padj columns for coefficient '%s' — skipping CSV",
        level, cf
      ))
      next
    }
    cand <- res_df[!is.na(res_df[[q_col]]) & res_df[[q_col]] < alpha,
                   , drop = FALSE]
    cand <- cand[order(cand[[q_col]]), , drop = FALSE]
    pub_cols <- intersect(c(feature_col, est_col, p_col, q_col),
                          colnames(cand))
    readr::write_csv(cand[, pub_cols, drop = FALSE],
                     file.path(ds_dir, paste0("candidates_", safe, ".csv")))
    coef_idx[[length(coef_idx) + 1]] <- data.frame(
      kind = "glm_coef", label = cf, slug = safe,
      file = paste0("candidates_", safe, ".csv"), stringsAsFactors = FALSE)
    pipeline_log(cfg, sprintf(
      "DA[%s] glm %s: %d features with BH-adj p < %.3g",
      level, cf, nrow(cand), alpha
    ))
  }
  if (length(coef_idx) > 0) file_index_write(ds_dir, do.call(rbind, coef_idx))
  invisible(NULL)
}

# One ALDEx2 pair call with the args common to overall+pairwise.
# `paired = TRUE` (t-test only): the columns of `mat` must be ordered group 1
# (n columns), then group 2 (the same n subjects in the same order). ALDEx2's
# aldex() wrapper hard-codes paired.test = FALSE in its aldex.ttest() call
# (ALDEx2 1.42: its paired.test argument only reaches aldex.effect()), so the
# paired path runs aldex.clr / aldex.ttest / aldex.effect itself and returns
# the same columns aldex() would.
da_aldex_call <- function(mat, conds, test, mc, denom, paired = FALSE) {
  if (isTRUE(paired)) {
    stopifnot(test == "t")
    clr <- ALDEx2::aldex.clr(reads = mat, conds = conds, mc.samples = mc,
                             denom = denom, verbose = FALSE, useMC = FALSE,
                             gamma = NULL)
    tt  <- ALDEx2::aldex.ttest(clr, paired.test = TRUE, hist.plot = FALSE,
                               verbose = FALSE)
    eff <- ALDEx2::aldex.effect(clr, include.sample.summary = FALSE,
                                verbose = FALSE, paired.test = TRUE, CI = FALSE)
    return(data.frame(eff, tt, check.names = FALSE))
  }
  ALDEx2::aldex(
    reads = mat, conditions = conds,
    mc.samples = mc, test = test,
    effect = (test == "t"), CI = FALSE,
    include.sample.summary = FALSE, verbose = FALSE,
    paired.test = FALSE, denom = denom,
    iterate = FALSE, gamma = NULL
  )
}

# Paired mode: order the pooled units so position i of group 1 and of group 2
# is the same cluster (cluster_pair_order), drop clusters lacking one of the
# two groups (logged), and return the reordered matrix / pooled metadata /
# long table. Errors (naming differential_abundance.paired) otherwise.
da_pair_units <- function(level, mat, meta_use, df, sid, group, cluster_name,
                          cfg, design = "within") {
  if (!identical(design, "within")) {
    stop(sprintf(paste0(
      "DA[%s] differential_abundance.paired needs a within-cluster design ",
      "(the group must vary within metadata.random_effect '%s'); ",
      "this design is '%s'. Set differential_abundance.paired to false."),
      level, cluster_name, design))
  }
  po <- cluster_pair_order(meta_use, sid, group, cluster_name)
  if (length(po$dropped_clusters) > 0) {
    pipeline_log(cfg, sprintf(
      "DA[%s] paired: dropped %d cluster(s) lacking '%s' or '%s' (%d complete pairs kept)",
      level, length(po$dropped_clusters), po$levels[1], po$levels[2], po$n_pairs))
  }
  mat <- mat[, po$order, drop = FALSE]
  list(mat = mat, df = df[df$sample %in% po$order, , drop = FALSE],
       meta = meta_use[match(po$order, as.character(meta_use[[sid]])), , drop = FALSE],
       n_pairs = po$n_pairs)
}

# Adjusted p per (feature, pair) for the cross-comparison dot plot. Per pair
# one test: Wilcoxon (<pair>_wi.ep) when present, else Welch (<pair>_we.ep),
# the same preference as the candidate CSVs. The raw p of every pair are
# adjusted together, as one family, with cfg$stats$padjust_method (stats
# p.adjust ignores NA). A pair with no raw p keeps ALDEx2's own per-pair BH
# (eBH) and the note says so. Returns list(padj = feature x pair matrix, note).
da_dot_padj <- function(merged, pairs, cfg) {
  pick <- function(cn, sfx) intersect(paste0(cn, c("_wi", "_we"), sfx), colnames(merged))[1]
  raw  <- vapply(pairs, pick, character(1), sfx = ".ep")
  out  <- matrix(NA_real_, nrow(merged), length(pairs), dimnames = list(NULL, pairs))
  has  <- !is.na(raw)
  if (any(has)) {
    p <- as.matrix(merged[, raw[has], drop = FALSE])
    out[, has] <- matrix(padjust_p(as.vector(p), cfg), nrow = nrow(p))
  }
  baked <- character(0)
  for (cn in pairs[!has]) {
    b <- pick(cn, ".eBH")
    if (!is.na(b)) { out[, cn] <- merged[[b]]; baked <- c(baked, cn) }
  }
  tests <- ifelse(is.na(raw), "none", ifelse(grepl("_wi\\.ep$", raw), "Wilcoxon", "Welch"))
  note <- sprintf("%s-adjusted over %d pair(s) x %d feature(s); test per pair: %s%s",
                  padjust_method(cfg), sum(has), nrow(merged),
                  paste(sprintf("%s=%s", pairs, tests), collapse = ", "),
                  if (length(baked)) sprintf("; ALDEx2 per-pair BH for %s", paste(baked, collapse = ", ")) else "")
  list(padj = out, note = note)
}

# Per-comparison raw-count stats — mean ± SE per group as both a combined
# string column and numeric mean_/se_ columns (mirrors GT merged_all2).
# Over every analysed sample of the group (the rows of `meta`): a sample where
# the feature is absent counts as 0, as in the count matrix ALDEx2 tests.
da_raw_count_stats <- function(df, meta, sid, group, feature_col) {
  samples <- unique(as.character(meta[[sid]]))
  long <- df |>
    dplyr::filter(sample %in% samples) |>
    dplyr::group_by(sample, name) |>
    dplyr::summarise(count = sum(count, na.rm = TRUE), .groups = "drop") |>
    tidyr::complete(sample = samples, name, fill = list(count = 0)) |>
    dplyr::inner_join(meta[, c(sid, group)], by = c("sample" = sid))
  names(long)[names(long) == group] <- ".group"

  stats <- long |>
    dplyr::group_by(name, .group) |>
    dplyr::summarise(
      mean_count = mean(count, na.rm = TRUE),
      se_count   = ifelse(dplyr::n() > 1,
                          sd(count, na.rm = TRUE) / sqrt(dplyr::n()),
                          NA_real_),
      .groups = "drop"
    )

  combined <- stats |>
    dplyr::mutate(
      mean_r  = round(mean_count, 2),
      se_r    = ifelse(is.na(se_count), NA_real_, round(se_count, 2)),
      mean_se = ifelse(is.na(se_r), as.character(mean_r),
                       paste0(mean_r, " ± ", se_r))
    ) |>
    dplyr::select(name, .group, mean_se) |>
    tidyr::pivot_wider(names_from = .group, values_from = mean_se,
                       values_fill = "")

  numeric <- stats |>
    dplyr::select(name, .group, mean_count, se_count) |>
    tidyr::pivot_wider(names_from = .group,
                       values_from = c(mean_count, se_count),
                       names_sep   = "_", values_fill = NA_real_)

  out <- dplyr::full_join(combined, numeric, by = "name")
  names(out)[names(out) == "name"] <- feature_col
  out
}

# Run a single level pass (taxa or gene). Returns invisible(NULL).
da_run_level <- function(level, picked, cleaned, cfg, meta, sid, group,
                         mc, denom, min_prev, effect_thresh, overlap_thresh,
                         top_n_plots, make_plots, da_cfg,
                         design_str = NULL, alpha = 0.05, paired = FALSE) {
  feature_col <- if (level == "taxa") "taxon" else "GENE"
  ds_dir  <- file.path(cfg$project_root, cfg$outputs$datasets_dir, "aldex2", level)
  fig_dir <- file.path(cfg$project_root, cfg$outputs$figures_dir,
                       "differential_abundance", level)
  dir.create(ds_dir,  recursive = TRUE, showWarnings = FALSE)
  if (isTRUE(make_plots)) dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  df <- picked$df
  if (is.null(df) || nrow(df) == 0) {
    pipeline_log(cfg, sprintf("DA[%s]: no data — skipping", level))
    return(invisible(NULL))
  }

  # Align samples with metadata (only keep samples that have a group label).
  meta_use <- meta[!is.na(meta[[group]]), , drop = FALSE]
  samples  <- intersect(as.character(meta_use[[sid]]),
                        as.character(df$sample))
  if (length(samples) < 4) {
    pipeline_log(cfg, sprintf(
      "DA[%s]: only %d aligned samples — need >= 4 — skipping",
      level, length(samples)
    ))
    return(invisible(NULL))
  }
  meta_use <- meta_use[match(samples, as.character(meta_use[[sid]])), , drop = FALSE]
  conds    <- as.character(meta_use[[group]])

  mat <- da_pivot_matrix(df, samples, min_prev)
  if (nrow(mat) < 2) {
    pipeline_log(cfg, sprintf(
      "DA[%s]: only %d features after min_prevalence=%d — skipping",
      level, nrow(mat), min_prev
    ))
    return(invisible(NULL))
  }

  # ---- Patient-aware mode: pool replicates before ALDEx2 -----------------
  # ALDEx2 has no random-effect term, so repeated samples from one patient
  # would count as independent replicates. Sum counts per patient (group
  # constant within patient) or per patient x group (group varies within
  # patient) so each pooled unit is one replicate. Downstream tables, plots
  # and the heatmap then refer to pooled units (e.g. "ID-0000|Exhale").
  if (cluster_tests_enabled(cfg)) {
    re   <- cfg$metadata$random_effect
    # Variables of a glm design: carried into the pooled metadata (they must
    # be constant within a pooled unit; cluster_pool_counts stops otherwise).
    dv <- if (!is.null(design_str) && nzchar(design_str)) {
      tryCatch(all.vars(stats::as.formula(design_str)), error = function(e) character(0))
    } else character(0)
    pool <- cluster_pool_counts(mat, meta_use, sid, group, re,
                                design_vars = setdiff(dv, c(sid, group, re)))
    df$sample <- unname(pool$unit_of[as.character(df$sample)])
    df   <- df[!is.na(df$sample), , drop = FALSE]
    mat  <- pool$mat
    mat  <- mat[rowSums(mat > 0) >= min(min_prev, ncol(mat)), , drop = FALSE]
    meta_use <- pool$meta
    samples  <- colnames(mat)
    conds    <- as.character(meta_use[[group]])
    pipeline_log(cfg, sprintf(
      "DA[%s]: pooled %d samples -> %d %s units by '%s' (%s design) for ALDEx2",
      level, length(pool$unit_of), ncol(mat),
      if (pool$design == "within") "patient x group" else "patient",
      re, pool$design
    ))
    if (ncol(mat) < 4 || nrow(mat) < 2) {
      pipeline_log(cfg, sprintf(
        "DA[%s]: only %d pooled units / %d features — skipping", level, ncol(mat), nrow(mat)))
      return(invisible(NULL))
    }
    # Paired test: order the units by cluster (group 1 block, then group 2
    # block in the same cluster order) and drop clusters lacking a group.
    if (isTRUE(paired)) {
      pu   <- da_pair_units(level, mat, meta_use, df, sid, group, re, cfg,
                            design = pool$design)
      mat  <- pu$mat[rowSums(pu$mat > 0) >= min(min_prev, ncol(pu$mat)), , drop = FALSE]
      df   <- pu$df
      meta_use <- pu$meta
      samples  <- colnames(mat)
      conds    <- as.character(meta_use[[group]])
      if (nrow(mat) < 2) {
        pipeline_log(cfg, sprintf(
          "DA[%s] paired: only %d features after dropping incomplete clusters — skipping",
          level, nrow(mat)))
        return(invisible(NULL))
      }
    }
  }
  group_levels <- sort(unique(conds))
  group_sizes  <- table(conds)
  pipeline_log(cfg, sprintf(
    "DA[%s]: source=%s, %d features x %d samples, %d group(s) (%s), mc=%d, denom=%s",
    level, picked$source, nrow(mat), ncol(mat),
    length(group_levels),
    paste(sprintf("%s=%d", names(group_sizes), as.integer(group_sizes)),
          collapse = ", "),
    mc, denom
  ))

  # ---- Optional aldex.glm path -------------------------------------------
  # If cfg$differential_abundance$design is set (formula string), run
  # ALDEx2's model-based test once and skip the KW + pairwise path. Useful
  # for adjusting on covariates / random effects (e.g. "~ Treatment + Block")
  # or interaction designs ("~ Treatment * Tissue").
  if (!is.null(design_str) && nzchar(design_str)) {
    return(da_run_glm(level, mat, meta_use, sid, design_str,
                      mc, denom, alpha, ds_dir, feature_col, cfg))
  }

  if (length(group_levels) < 2) {
    pipeline_log(cfg, sprintf("DA[%s]: < 2 groups present — nothing to test", level))
    return(invisible(NULL))
  }

  # ---- 1. Overall (omnibus) ----------------------------------------------
  # With only 2 groups the omnibus is just the single pairwise t — running
  # ALDEx2's KW on top would duplicate the pairwise output (and waste
  # ~mc.samples seconds). Skip it; pairwise handles the 2-group case.
  if (length(group_levels) >= 3) {
    overall <- tryCatch(
      da_aldex_call(mat, conds, test = "kw", mc = mc, denom = denom),
      error = function(e) { pipeline_log(cfg, sprintf("DA[%s] overall failed: %s",
                                                      level, conditionMessage(e))); NULL }
    )
    if (!is.null(overall)) {
      overall_df <- tibble::rownames_to_column(as.data.frame(overall), feature_col)
      readr::write_tsv(overall_df, file.path(ds_dir, "overall_kw.tsv"))
    } else {
      overall_df <- NULL
    }
  } else {
    pipeline_log(cfg, sprintf(
      "DA[%s]: 2 groups → skipping omnibus KW (pairwise t-test is the omnibus)",
      level
    ))
    overall_df <- NULL
  }

  # ---- 2. Pairwise t-test for every group pair ---------------------------
  pairs <- utils::combn(group_levels, 2, simplify = FALSE)
  # One unique, filesystem-safe name per pair (R/utils_names.R): `70+`/`70-` or
  # `a b`/`a_b` no longer collapse onto one file. Computed over all pairs (also
  # those skipped below) so a name never depends on which pairs ran; the
  # pair -> file map is written to file_index.csv.
  pair_cn <- stats::setNames(
    name_slugs(vapply(pairs, function(p) paste(p, collapse = "_vs_"), character(1)),
               reserved = character(0)),
    vapply(pairs, function(p) paste(match(p, group_levels), collapse = "-"), character(1)))
  comp_name <- function(p) pair_cn[[paste(match(p, group_levels), collapse = "-")]]

  raw_results   <- list()
  prefixed_list <- list()
  for (pr in pairs) {
    cn   <- comp_name(pr)
    # ALDEx2's t-test needs >= 2 samples per group; otherwise it errors
    # out inside aldex.effect(). Skip the pair early instead.
    pair_sizes <- as.integer(group_sizes[pr])
    if (any(pair_sizes < 2)) {
      pipeline_log(cfg, sprintf(
        "DA[%s] %s: group sizes %s — need >= 2 per group; skipping",
        level, cn,
        paste(sprintf("%s=%d", pr, pair_sizes), collapse = ", ")
      ))
      next
    }
    keep <- conds %in% pr
    sub  <- mat[, keep, drop = FALSE]
    sub  <- sub[rowSums(sub > 0) >= min_prev, , drop = FALSE]
    if (nrow(sub) < 2) {
      pipeline_log(cfg, sprintf("DA[%s] %s: < 2 features after filter — skipping",
                                level, cn))
      next
    }
    pipeline_log(cfg, if (isTRUE(paired)) {
      sprintf("DA[%s] %s: paired Wilcoxon/t over %d patients", level, cn, pair_sizes[1])
    } else {
      sprintf("DA[%s] %s: unpaired Wilcoxon/Welch (%s)", level, cn,
              paste(sprintf("%s=%d", pr, pair_sizes), collapse = ", "))
    })
    res <- tryCatch(
      da_aldex_call(sub, conds[keep], test = "t", mc = mc, denom = denom,
                    paired = paired),
      error = function(e) { pipeline_log(cfg, sprintf("DA[%s] %s failed: %s",
                                                      level, cn, conditionMessage(e))); NULL }
    )
    if (is.null(res)) next
    # ALDEx2's Wilcoxon uses a fast rank approximation that returns p ~ 0 at
    # tiny n, although an exact two-sided rank-sum test cannot go below
    # 2 / choose(n1 + n2, n1) (0.33 for 2 vs 2, 0.056 for 2 vs 7). When a
    # group is smaller than `min_wilcox_group` or the exact minimum p cannot
    # reach alpha, drop the wi.* columns so candidates, the dot plot and the
    # TSVs fall back to Welch (we.*) for this pair.
    min_wi   <- da_cfg$min_wilcox_group %||% 3
    # Paired: the signed-rank minimum two-sided p is 2 / 2^n (n pairs).
    exact_lo <- if (isTRUE(paired)) 2 / 2^pair_sizes[1] else
                2 / choose(sum(pair_sizes), min(pair_sizes))
    if (min(pair_sizes) < min_wi || exact_lo >= alpha) {
      res <- res[, setdiff(colnames(res), c("wi.ep", "wi.eBH")), drop = FALSE]
      pipeline_log(cfg, sprintf(
        "DA[%s] %s: group sizes %s — Wilcoxon dropped (exact min p = %.3g; need group >= %d and min p < %.2g); Welch only",
        level, cn, paste(sprintf("%s=%d", pr, pair_sizes), collapse = ", "),
        exact_lo, min_wi, alpha
      ))
    } else if (all(c("wi.ep", "wi.eBH") %in% colnames(res)) &&
               any(res$wi.ep < exact_lo, na.rm = TRUE)) {
      # Kept, but no Wilcoxon p may be smaller than an exact test allows:
      # floor wi.ep at the exact minimum and re-apply BH (taking the larger
      # of ALDEx2's eBH and the re-adjusted floored p, so it never gets
      # less conservative). Matters at moderate n (e.g. 10 vs 3, min p =
      # 0.007), where ALDEx2 still returns p = 0 for many features.
      n_floor    <- sum(res$wi.ep < exact_lo, na.rm = TRUE)
      res$wi.ep  <- pmax(res$wi.ep, exact_lo)
      res$wi.eBH <- pmax(res$wi.eBH, stats::p.adjust(res$wi.ep, method = "BH"))
      pipeline_log(cfg, sprintf(
        "DA[%s] %s: %d Wilcoxon p-value(s) below the exact minimum %.3g (group sizes %s) — floored and BH re-applied",
        level, cn, n_floor, exact_lo,
        paste(sprintf("%s=%d", pr, pair_sizes), collapse = ", ")
      ))
    }
    raw_results[[cn]] <- res
    df_pr <- tibble::rownames_to_column(as.data.frame(res), feature_col)
    readr::write_tsv(df_pr, file.path(ds_dir, paste0(cn, ".tsv")))
    pipeline_log(cfg, sprintf("DA[%s] %s → %s.tsv (%d features)",
                              level, cn, cn, nrow(df_pr)))

    # Prefix non-feature columns with comparison name for merged_all.
    prefixed <- df_pr
    other    <- setdiff(colnames(prefixed), feature_col)
    names(prefixed)[match(other, names(prefixed))] <- paste0(cn, "_", other)
    prefixed_list[[cn]] <- prefixed
  }

  if (length(raw_results) > 0) {
    pair_idx <- do.call(rbind, lapply(pairs, function(p) {
      cn <- comp_name(p)
      if (!cn %in% names(raw_results)) return(NULL)
      data.frame(kind = "pair", label = paste(p, collapse = " vs "), slug = cn,
                 file = paste0(cn, ".tsv"), stringsAsFactors = FALSE)
    }))
    file_index_write(ds_dir, pair_idx)
  }

  if (length(prefixed_list) == 0) {
    pipeline_log(cfg, sprintf("DA[%s]: no successful pairwise comparisons", level))
    return(invisible(NULL))
  }

  # ---- 3. Merge pairwise + overall + raw count stats ---------------------
  merged <- Reduce(function(a, b) dplyr::full_join(a, b, by = feature_col),
                   prefixed_list)
  if (!is.null(overall_df)) {
    keep_overall <- intersect(c("kw.ep", "kw.eBH"), colnames(overall_df))
    if (length(keep_overall) == 0) {
      keep_overall <- setdiff(colnames(overall_df), feature_col)
    }
    merged <- dplyr::left_join(
      merged,
      overall_df[, c(feature_col, keep_overall), drop = FALSE],
      by = feature_col
    )
  }

  raw_stats <- da_raw_count_stats(df, meta_use, sid, group, feature_col)
  merged    <- dplyr::left_join(merged, raw_stats, by = feature_col)
  readr::write_tsv(merged, file.path(ds_dir, "merged_pairwise_with_overall.tsv"))

  # ---- 4. Per-comparison publication CSVs (candidates) -------------------
  per_comp_candidates <- list()
  for (cn in names(raw_results)) {
    res_df <- tibble::rownames_to_column(as.data.frame(raw_results[[cn]]),
                                         feature_col)
    qcol   <- intersect(c("wi.eBH", "we.eBH"), colnames(res_df))[1]
    pcol   <- intersect(c("wi.ep",  "we.ep"),  colnames(res_df))[1]
    res_df$abs_effect <- abs(res_df$effect)
    cand <- res_df |>
      dplyr::filter(!is.na(effect),
                    abs_effect >= effect_thresh,
                    overlap    <= overlap_thresh) |>
      dplyr::arrange(dplyr::desc(abs_effect))
    cand$passes_thresholds <- rep(TRUE, nrow(cand))
    if (nrow(cand) == 0) {
      # Nothing passes: the top features by |effect| are still listed (for the
      # plots), but flagged, so a reader of the CSV cannot take them for
      # candidates.
      cand <- res_df |>
        dplyr::filter(!is.na(effect)) |>
        dplyr::arrange(dplyr::desc(abs_effect)) |>
        dplyr::slice_head(n = top_n_plots)
      cand$passes_thresholds <- rep(FALSE, nrow(cand))
      pipeline_log(cfg, sprintf(
        "DA[%s] %s: no features pass |effect|>=%.2f & overlap<=%.2f — listing the top %d by |effect| with passes_thresholds = FALSE",
        level, cn, effect_thresh, overlap_thresh, nrow(cand)
      ))
    }
    rab_cols <- grep("^rab\\.win\\.", colnames(cand), value = TRUE)
    pub_cols <- unique(c(feature_col, "effect", "overlap",
                         pcol, qcol, rab_cols, "passes_thresholds"))
    pub_cols <- intersect(pub_cols, colnames(cand))
    pub <- cand[, pub_cols, drop = FALSE]
    if ("effect"  %in% pub_cols) pub$effect  <- round(pub$effect, 3)
    if ("overlap" %in% pub_cols) pub$overlap <- round(pub$overlap, 4)
    if (!is.na(qcol) && qcol %in% pub_cols) pub[[qcol]] <- round(pub[[qcol]], 4)
    readr::write_csv(pub, file.path(ds_dir, paste0("candidates_", cn, ".csv")))
    per_comp_candidates[[cn]] <- head(cand[[feature_col]], top_n_plots)
  }

  # ---- 5. Optional plots --------------------------------------------------
  if (!isTRUE(make_plots)) {
    return(invisible(NULL))
  }

  pal <- da_palette(group_levels, cfg)
  pdf_path <- file.path(fig_dir, "aldex_plots.pdf")
  grDevices::pdf(pdf_path, width = 14, height = 8)
  pdf_open <- TRUE
  on.exit(if (pdf_open) grDevices::dev.off(), add = TRUE)

  for (cn in names(raw_results)) {
    res_obj <- raw_results[[cn]]
    res_df  <- tibble::rownames_to_column(as.data.frame(res_obj), feature_col)

    # ALDEx2 builtins (MA/MW/volcano) — wrap each in tryCatch in case one fails.
    graphics::par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
    for (pt in c("MA", "MW", "volcano")) {
      tryCatch(
        ALDEx2::aldex.plot(res_obj, type = pt, test = "welch",
                           main = sprintf("%s — %s", cn, pt)),
        error = function(e) {
          graphics::plot.new()
          graphics::title(main = sprintf("%s — %s failed", cn, pt))
        }
      )
    }

    # Custom volcano: effect vs -log10(q).
    qcol <- intersect(c("wi.eBH", "we.eBH"), colnames(res_df))[1]
    if (!is.na(qcol) && any(is.finite(-log10(res_df[[qcol]])))) {
      graphics::par(mfrow = c(1, 1), mar = c(5, 4, 3, 1))
      graphics::plot(
        res_df$effect, -log10(res_df[[qcol]]), pch = 20,
        xlab = "ALDEx2 effect (CLR diff)",
        ylab = sprintf("-log10(%s)", qcol),
        main = sprintf("%s — effect vs -log10(q)", cn)
      )
      graphics::abline(v = c(-effect_thresh, effect_thresh), col = "grey", lty = 2)
      graphics::abline(h = -log10(0.05), col = "red", lty = 2)
    }

    # Per-feature bar + violin plots intentionally omitted from this PDF —
    # the cross-comparison top_candidates.pdf below shows each pooled
    # candidate plotted against all groups, which is more useful than
    # repeating the same features per pair.
  }

  grDevices::dev.off(); pdf_open <- FALSE

  # ---- 5b. Per-pair volcano PNG (effect vs -log10(q)) --------------------
  # Quarto dashboards can't inline a multi-page PDF, so emit a flat PNG per
  # pair for the report. Same data as the PDF's custom volcano above.
  alpha <- cfg$stats$alpha %||% 0.05
  for (cn in names(raw_results)) {
    res_obj <- raw_results[[cn]]
    res_df  <- tibble::rownames_to_column(as.data.frame(res_obj), feature_col)
    qcol <- intersect(c("wi.eBH", "we.eBH"), colnames(res_df))[1]
    if (is.na(qcol)) next
    res_df$neglogq <- -log10(pmax(res_df[[qcol]], 1e-300))
    res_df$sig     <- res_df[[qcol]] < alpha
    p <- ggplot2::ggplot(res_df,
          ggplot2::aes(x = .data$effect, y = .data$neglogq,
                       color = .data$sig)) +
      ggplot2::geom_point(size = 2, alpha = 0.85) +
      ggplot2::geom_vline(xintercept = c(-effect_thresh, effect_thresh),
                          linetype = "dashed", colour = "grey60") +
      ggplot2::geom_hline(yintercept = -log10(alpha),
                          linetype = "dashed", colour = "red") +
      ggplot2::scale_color_manual(values = c(`TRUE` = "#d62728",
                                              `FALSE` = "#7f7f7f"),
                                   labels = c(`FALSE` = "ns",
                                              `TRUE` = sprintf("q < %.2f", alpha))) +
      ggplot2::labs(
        title = sprintf("%s — effect vs -log10(q)", cn),
        x = "ALDEx2 effect (CLR diff)",
        y = sprintf("-log10(%s)", qcol),
        color = NULL
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 12),
                     text = ggplot2::element_text(size = 12))
    save_panel_ggplot(file.path(fig_dir, paste0("volcano_", cn, ".png")),
                    p, width = 7, height = 5, dpi = 300)
  }

  # ---- 5c. Per-pair ALDEx2 MA-plot PNG (PIPELINE_V2_GAPS C5) ------------
  # Same MA data as the multi-page aldex_plots.pdf but written one PNG per
  # pair so the dashboard / manuscript can embed individual panels. Taxa
  # level only per spec (the gene-level path skips this to avoid bloat).
  if (level == "taxa") {
    for (cn in names(raw_results)) {
      res_obj <- raw_results[[cn]]
      if (figure_skip(file.path(fig_dir, paste0("aldex2_maplot_", cn, ".png")))) next
      grDevices::png(file.path(fig_dir, paste0("aldex2_maplot_", cn, ".png")),
                     width = 1800, height = 1400, res = 300, bg = "white")
      tryCatch({
        graphics::par(mar = c(4, 4, 3, 1))
        ALDEx2::aldex.plot(res_obj, type = "MA", test = "welch",
                           main = sprintf("ALDEx2 MA — %s", cn))
      }, error = function(e) {
        pipeline_log(cfg, sprintf("DA[%s] %s MA-plot failed: %s",
                                  level, cn, conditionMessage(e)))
      })
      grDevices::dev.off()
    }
  }

  # ---- 6. Cross-comparison summary ---------------------------------------
  # Pool candidates across pairs, dedupe, rank by max |effect|, then plot
  # each surviving feature against ALL groups (not just one pair). Mirrors
  # GT's aldex_top_taxa_bar_violin.pdf + aldex_top_candidates_summary.csv.
  all_cands <- unique(unlist(per_comp_candidates))
  if (length(all_cands) > 0) {
    # Rank by the max absolute pairwise effect across comparisons.
    effect_cols <- grep("_effect$", colnames(merged), value = TRUE)
    if (length(effect_cols) > 0) {
      eff_mat <- as.matrix(merged[, effect_cols, drop = FALSE])
      rownames(eff_mat) <- merged[[feature_col]]
      eff_mat[is.na(eff_mat)] <- 0
      max_abs <- apply(abs(eff_mat[all_cands, , drop = FALSE]), 1, max)
      all_cands <- names(sort(max_abs, decreasing = TRUE))
    }
    cap <- top_n_plots * max(1L, length(raw_results))
    if (length(all_cands) > cap) all_cands <- all_cands[seq_len(cap)]
    pipeline_log(cfg, sprintf(
      "DA[%s] cross-comp summary: %d unique candidates",
      level, length(all_cands)
    ))

    sum_pdf <- file.path(fig_dir, "top_candidates.pdf")
    grDevices::pdf(sum_pdf, width = 12, height = 8)
    pdf_open <- TRUE
    on.exit(if (pdf_open) grDevices::dev.off(), add = TRUE)
    for (ft in all_cands) {
      panel <- da_feature_panel(ft, mat, meta_use, sid, group,
                                feature_col, restrict_groups = NULL,
                                pal = pal,
                                title_suffix = "across all groups",
                                cfg = cfg)
      if (!is.null(panel)) { print(panel$bar); print(panel$viol) }
    }
    grDevices::dev.off(); pdf_open <- FALSE

    # Top-30 sample-level heatmap (Frontiers Fig S3, taxa level only).
    # Picks the 30 features ranked by max |effect| across pairs (same
    # ranking as all_cands but without the top_n_plots cap), log10(count+1)
    # transformed and per-row z-scored so a single colour ramp covers all
    # rows. Columns are samples ordered by treatment, with gaps + a
    # treatment annotation strip on top.
    if (level == "taxa" &&
        requireNamespace("pheatmap", quietly = TRUE) &&
        length(effect_cols) > 0) {
      max_abs_all <- apply(abs(eff_mat), 1, max)
      top30 <- names(sort(max_abs_all, decreasing = TRUE))
      top30 <- intersect(top30, rownames(mat))
      top30 <- top30[seq_len(min(30L, length(top30)))]
      if (length(top30) >= 2) {
        samp_order <- order(conds)
        sub_mat    <- mat[top30, samp_order, drop = FALSE]
        grp_run    <- conds[samp_order]
        grp_lvls   <- unique(grp_run)
        grp_sizes  <- as.integer(table(grp_run)[grp_lvls])
        gaps_col   <- if (length(grp_sizes) > 1) {
          utils::head(cumsum(grp_sizes), -1L)
        } else NULL
        z <- t(scale(t(log10(sub_mat + 1))))
        z[is.na(z)] <- 0
        ann_col    <- data.frame(Treatment = grp_run,
                                  row.names = colnames(sub_mat))
        ann_colors <- list(Treatment = pal[grp_lvls])
        if (length(unique(as.vector(z))) < 2) {
          pipeline_log(cfg, sprintf(
            "DA[%s] top30 heatmap: z-scored matrix is constant — heatmap skipped", level))
        } else {
          if (!figure_skip(file.path(fig_dir, "top30_daa_heatmap.png"))) pheatmap::pheatmap(
            z,
            cluster_rows = FALSE,
            cluster_cols = FALSE,
            color = grDevices::colorRampPalette(
              c("#0612bd", "#bbbbbd", "#bd0606")
            )(100),
            border_color      = NA,
            annotation_col    = ann_col,
            annotation_colors = ann_colors,
            gaps_col          = gaps_col,
            fontsize_row = 8, fontsize_col = 8, fontsize = 8,
            filename = file.path(fig_dir, "top30_daa_heatmap.png"),
            width  = max(8, 0.4  * ncol(sub_mat) + 4),
            height = max(6, 0.22 * nrow(sub_mat) + 2.5)
          )
          pipeline_log(cfg, sprintf(
            "DA[%s] top30_daa_heatmap.png (%d features x %d samples)",
            level, nrow(sub_mat), ncol(sub_mat)
          ))
        }
      }
    }

    # Summary CSV: union of top candidates with overall + per-pair stats.
    keep_cols <- c(feature_col,
                   intersect(c("kw.ep", "kw.eBH"), colnames(merged)),
                   grep("_(effect|overlap|wi\\.eBH|we\\.eBH)$",
                        colnames(merged), value = TRUE))
    keep_cols <- intersect(unique(keep_cols), colnames(merged))
    sum_df <- merged[merged[[feature_col]] %in% all_cands, keep_cols,
                     drop = FALSE]
    sum_df <- sum_df[match(all_cands, sum_df[[feature_col]]), , drop = FALSE]
    num <- vapply(sum_df, is.numeric, logical(1))
    sum_df[num] <- lapply(sum_df[num], function(x) round(x, 4))
    readr::write_csv(sum_df, file.path(ds_dir, "top_candidates_summary.csv"))

    # ---- 6b. Cross-comparison dot plot (PIPELINE_V2_GAPS C6) -----------
    # Forest-style summary: rows = features significant in >=1 pair (capped
    # at top-30 by max |effect|), columns = pairwise comparisons (facets),
    # x = ALDEx2 effect, point shape = significance, colour = direction,
    # BH-adjusted padj as star annotation. Single PNG so the dashboard can
    # embed it as fig5 panel D.
    if (level == "taxa" && length(effect_cols) > 0) {
      alpha_dt  <- cfg$stats$alpha %||% 0.05
      pad_method <- padjust_method(cfg)

      # One test per pair (Wilcoxon if present, else Welch: the same choice
      # as the candidate CSVs) and one adjustment over every pair shown
      # (da_dot_padj), so significance in the plot means the same thing in
      # every column and is corrected for all the comparisons it displays.
      dot <- da_dot_padj(merged, sub("_effect$", "", effect_cols), cfg)
      pipeline_log(cfg, sprintf("DA[%s] dot plot: %s", level, dot$note))
      padj_mat <- dot$padj
      sig_mat <- padj_mat < alpha_dt
      sig_mat[is.na(sig_mat)] <- FALSE
      feature_sig <- rowSums(sig_mat) > 0
      if (any(feature_sig)) {
        max_abs <- apply(abs(eff_mat), 1, max)
        keep_idx <- which(feature_sig)
        keep_idx <- keep_idx[order(-max_abs[keep_idx])]
        keep_idx <- utils::head(keep_idx, 30L)
        sub_m    <- merged[keep_idx, , drop = FALSE]

        long_parts <- lapply(effect_cols, function(ec) {
          cn <- sub("_effect$", "", ec)
          data.frame(
            feature = sub_m[[feature_col]],
            pair    = cn,
            effect  = sub_m[[ec]],
            padj    = padj_mat[keep_idx, cn],
            stringsAsFactors = FALSE
          )
        })
        long_dt <- do.call(rbind, long_parts)
        long_dt$sig   <- !is.na(long_dt$padj) & long_dt$padj < alpha_dt
        long_dt$stars <- dplyr::case_when(
          is.na(long_dt$padj)      ~ "",
          long_dt$padj < 0.001     ~ "***",
          long_dt$padj < 0.01      ~ "**",
          long_dt$padj < alpha_dt  ~ "*",
          TRUE                      ~ ""
        )
        # Preserve max-|effect| ordering (most extreme at top of y-axis).
        long_dt$feature <- factor(long_dt$feature,
                                  levels = rev(sub_m[[feature_col]]))
        long_dt$direction <- ifelse(long_dt$effect > 0, "Up", "Down")

        p_dot <- ggplot2::ggplot(long_dt,
                  ggplot2::aes(x = .data$effect, y = .data$feature,
                                colour = .data$direction,
                                shape  = .data$sig)) +
          ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                              colour = "grey60") +
          ggplot2::geom_point(size = 3, alpha = 0.85) +
          ggplot2::geom_text(ggplot2::aes(label = .data$stars),
                             hjust = -0.6, vjust = 0.5,
                             size = 3, colour = "black",
                             show.legend = FALSE) +
          ggplot2::scale_colour_manual(values = c(Up   = "#d62728",
                                                   Down = "#1f77b4"),
                                        na.value = "grey60") +
          ggplot2::scale_shape_manual(values = c(`TRUE`  = 16,
                                                  `FALSE` = 1),
                                       labels = c(`FALSE` = "ns",
                                                  `TRUE` = sprintf("q < %.2g",
                                                                   alpha_dt))) +
          ggplot2::facet_wrap(~ pair, nrow = 1) +
          ggplot2::labs(x = "ALDEx2 effect (CLR diff)", y = NULL,
                        colour = "Direction", shape = "Significance") +
          ggplot2::theme_classic() +
          ggplot2::theme(
            legend.position = "top",
            strip.text      = ggplot2::element_text(face = "bold"),
            text            = ggplot2::element_text(size = 11)
          )
        nf <- nrow(sub_m)
        dh <- max(6, 0.28 * nf + 2.5)
        dw <- max(9, 3.5 * length(effect_cols) + 2)
        save_panel_ggplot(file.path(fig_dir, "aldex2_dotplot_summary.png"),
                        p_dot, width = dw, height = dh, dpi = 300)
        pipeline_log(cfg, sprintf(
          "DA[%s] aldex2_dotplot_summary.png (%d features x %d pairs)",
          level, nf, length(effect_cols)
        ))
      } else {
        # Remove a dot plot left by an earlier run so the manifest (which
        # lists it whenever the PNG exists) can't advertise stale results.
        stale <- file.path(fig_dir, c("aldex2_dotplot_summary.png",
                                      "aldex2_dotplot_summary.rds"))
        removed <- any(file.exists(stale))
        unlink(stale)
        pipeline_log(cfg, sprintf(
          "DA[%s] aldex2_dotplot: no features significant in >=1 pair — skipping%s",
          level, if (removed) " (stale plot from a previous run removed)" else ""
        ))
      }
    }
  }

  invisible(NULL)
}

# Build a bar + violin panel for one feature. `restrict_groups` (or NULL
# for all groups) controls which samples are included. Uses the long-form
# `mat` already filtered to aligned samples.
da_feature_panel <- function(feat, mat, meta_use, sid, group, feature_col,
                             restrict_groups = NULL, pal,
                             title_suffix = NULL, cfg = NULL) {
  if (!feat %in% rownames(mat)) return(NULL)

  # Patient-aware mode: `mat` columns are pooled units (see da_run_level);
  # their cluster column drives the KW / pairwise permutation tests.
  use_cl <- !is.null(cfg) && cluster_tests_enabled(cfg) &&
            cfg$metadata$random_effect %in% colnames(meta_use)
  meta_cols <- c(sid, group, if (use_cl) cfg$metadata$random_effect)
  meta_df <- as.data.frame(meta_use[, meta_cols, drop = FALSE])
  names(meta_df) <- c("sample", ".group", if (use_cl) ".cluster")
  meta_df$sample <- as.character(meta_df$sample)

  use_samples <- meta_df$sample
  if (!is.null(restrict_groups)) {
    use_samples <- meta_df$sample[meta_df$.group %in% restrict_groups]
  }
  use_samples <- intersect(use_samples, colnames(mat))
  if (length(use_samples) < 2) return(NULL)

  cls <- data.frame(
    sample = use_samples,
    count  = as.numeric(mat[feat, use_samples])
  )
  cls <- merge(cls, meta_df, by = "sample", all.x = TRUE)
  cls$log_count <- log10(cls$count + 1)

  kw_res <- tryCatch(
    if (use_cl) {
      cluster_kw(cls$count, cls$.group, cls$.cluster,
                 nperm = cluster_nperm(cfg), seed = cluster_seed(cfg))
    } else {
      kruskal.test(count ~ .group, data = cls)
    },
    error = function(e) NULL
  )
  kw_p <- if (is.null(kw_res)) NA_real_ else kw_res$p.value
  kw_lab <- sprintf("%s = %s",
                    if (use_cl) "Kruskal-Wallis p (patient perm)" else "Kruskal-Wallis p",
                    if (is.na(kw_p)) "NA" else format(kw_p, digits = 3))

  sample_stats <- cls |>
    dplyr::group_by(sample, .group) |>
    dplyr::summarise(
      mean_count = mean(count, na.rm = TRUE),
      se_count   = ifelse(dplyr::n() > 1,
                          sd(count, na.rm = TRUE) / sqrt(dplyr::n()),
                          NA_real_),
      .groups = "drop"
    )

  bar_title <- if (is.null(title_suffix)) {
    sprintf("%s — counts per sample (%s)", feat, kw_lab)
  } else {
    sprintf("%s — counts per sample (%s, %s)", feat, kw_lab, title_suffix)
  }

  barp <- ggplot2::ggplot(cls,
        ggplot2::aes(x = sample, y = count, fill = .group)) +
    ggplot2::geom_col() +
    ggplot2::geom_hline(yintercept = mean(cls$count, na.rm = TRUE),
                        linetype = "dashed", colour = "red") +
    ggplot2::geom_errorbar(
      data = sample_stats,
      ggplot2::aes(x = sample,
                   ymin = pmax(0, mean_count - se_count),
                   ymax = mean_count + se_count),
      width = 0.2, colour = "black", inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      data = sample_stats,
      ggplot2::aes(x = sample, y = mean_count),
      colour = "red", size = 2, inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::facet_wrap(~ .group, scales = "free_x", nrow = 1) +
    ggplot2::labs(title = bar_title,
                  x = "Sample", y = "Raw count", fill = group) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title  = ggplot2::element_text(hjust = 0.5)
    )

  present_groups <- unique(cls$.group)
  pair_combos <- if (length(present_groups) >= 2) {
    utils::combn(sort(present_groups), 2, simplify = FALSE)
  } else list()

  viol_title <- if (is.null(title_suffix)) feat else sprintf("%s — %s", feat, title_suffix)
  # fill is mapped per layer, not plot-wide: the cluster-permutation bracket
  # layer (stat_pvalue_manual) uses its own data without .group and would
  # otherwise inherit `fill` and fail.
  violp <- ggplot2::ggplot(cls,
        ggplot2::aes(x = .group, y = log_count)) +
    ggplot2::geom_violin(ggplot2::aes(fill = .group), trim = FALSE, scale = "width") +
    ggplot2::geom_boxplot(ggplot2::aes(fill = .group), width = 0.12, outlier.shape = NA,
                          position = ggplot2::position_dodge(0.9)) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::labs(x = pretty_var(group), y = "log10(count + 1)", title = viol_title) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "none",
                   plot.title = ggplot2::element_text(hjust = 0.5))
  if (length(pair_combos) > 0 && requireNamespace("ggpubr", quietly = TRUE)) {
    if (use_cl) {
      # Same all-pairs, unadjusted p.signif brackets as stat_compare_means,
      # but with cluster-permutation Wilcoxon p-values.
      cm <- tryCatch(
        cluster_wilcox_pairs(cls$log_count, cls$.group, cls$.cluster,
                             nperm = cluster_nperm(cfg), seed = cluster_seed(cfg),
                             p.adjust.method = "none"),
        error = function(e) NULL
      )
      if (!is.null(cm) && nrow(cm) > 0) {
        cm$y.position <- max(cls$log_count, na.rm = TRUE) + 0.3 + 0.6 * (seq_len(nrow(cm)) - 1)
        violp <- violp + ggpubr::stat_pvalue_manual(cm, label = "p.signif",
                                                    tip.length = 0.01)
      }
    } else {
      violp <- violp + ggpubr::stat_compare_means(
        comparisons = pair_combos, method = "wilcox.test", label = "p.signif"
      )
    }
  }
  violp <- violp + ggplot2::annotate(
    "text",
    x = (length(present_groups) + 1) / 2,
    y = max(cls$log_count, na.rm = TRUE) +
        if (length(pair_combos) > 0) 0.6 * length(pair_combos) + 0.5 else 0.5,
    label = kw_lab, size = 4
  )

  list(bar = barp, viol = violp)
}

run_aldex <- function(cleaned, cfg) {
  if (!requireNamespace("ALDEx2", quietly = TRUE)) {
    pipeline_log(cfg, "ALDEx2 not installed — skipping differential abundance")
    return(invisible(NULL))
  }
  pipeline_log(cfg, "Differential abundance (ALDEx2)")

  da_cfg         <- cfg$differential_abundance %||% list()
  levels         <- da_cfg$levels         %||% c("taxa", "gene")
  mc             <- da_cfg$mc_samples     %||% cfg$stats$aldex_mc_samples   %||% 128
  denom          <- da_cfg$denom          %||% "all"
  min_prev       <- da_cfg$min_prevalence %||% cfg$filters$min_prevalence_aldex %||% 2
  effect_thresh  <- da_cfg$effect_threshold  %||% 0.8
  overlap_thresh <- da_cfg$overlap_threshold %||% 0.20
  top_n_plots    <- da_cfg$top_n_plots       %||% 5
  make_plots     <- da_cfg$make_plots        %||% TRUE
  seed           <- da_cfg$seed              %||% 12345
  design_str     <- da_cfg$design                                # NULL = KW+pairwise mode
  alpha          <- da_cfg$alpha %||% cfg$stats$alpha %||% 0.05
  paired         <- isTRUE(da_cfg$paired)                        # default: unpaired
  if (paired && !cluster_tests_enabled(cfg)) {
    stop("differential_abundance.paired: true needs patient-aware mode ",
         "(stats.random_effect_tests: true and metadata.random_effect set)")
  }
  if (paired && !is.null(design_str) && nzchar(design_str)) {
    stop("differential_abundance.paired: true cannot be combined with a glm ",
         "'design:' (paired tests are for the two-group comparison)")
  }
  set.seed(seed)

  meta <- read_metadata(cfg)
  sid   <- cfg$metadata$sample_id_col
  group <- cfg$metadata$group_cols[[1]]
  if (is.null(group) || !group %in% colnames(meta)) {
    stop(sprintf("DA: group column '%s' missing from metadata", group))
  }
  meta[[sid]] <- as.character(meta[[sid]])

  # Reseed per level: ALDEx2's Monte-Carlo draws otherwise depend on how many
  # random numbers the earlier level consumed, so a change to the taxa input
  # would shift the gene-level results too.
  if ("taxa" %in% levels) {
    set.seed(seed)
    picked <- da_taxa_matrix(cleaned, cfg)
    da_run_level("taxa", picked, cleaned, cfg, meta, sid, group,
                 mc, denom, min_prev, effect_thresh, overlap_thresh,
                 top_n_plots, make_plots, da_cfg,
                 design_str = design_str, alpha = alpha,
                 paired = paired)
  }
  if ("gene" %in% levels) {
    picked <- da_gene_matrix(cleaned, cfg)
    if (is.null(picked)) {
      pipeline_log(cfg, "DA[gene]: cleaned$abri_kraken2 unavailable — skipping")
    } else {
      set.seed(seed)
      da_run_level("gene", picked, cleaned, cfg, meta, sid, group,
                   mc, denom, min_prev, effect_thresh, overlap_thresh,
                   top_n_plots, make_plots, da_cfg,
                   design_str = design_str, alpha = alpha,
                 paired = paired)
    }
  }
  invisible(NULL)
}
