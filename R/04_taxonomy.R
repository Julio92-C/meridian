# 04_taxonomy.R — Venn diagram + annotated heatmap of taxa across treatment
# groups. Mirrors the methodology used in kraken2_VennDiagram.R and
# taxaNorm_pheatmap.R from the reference chicken_batch1 scripts, but driven
# entirely by config (no hardcoded sample IDs, treatments, or colour maps).
#
# Steps
#   1. Apply shared taxa-name cleanup (clean_taxa_names from utils_taxa.R):
#      drop clade-group noise, keep species-level only, strip NCBI brackets,
#      abbreviate genus, truncate long names.
#   2. Join with metadata so we know which treatment each sample belongs to.
#   3. Build a (taxon x group) presence matrix by summing counts within
#      each group.
#   4. Venn diagram of the presence matrix (skipped for <2 or >5 groups,
#      since VennDiagram only supports 2-5 sets).
#   5. Heatmap of relative abundance for the top-N taxa (by mean % across
#      samples), with Treatment column annotation and Core / Accessory /
#      Unique row annotation derived from across-group occupancy.

# Build a named colour vector for a categorical variable.
# Falls back to a paletteer palette if the user has not supplied an explicit
# mapping under cfg$taxonomy[[key]].
group_palette <- function(levels, cfg, key = "treatment_colors") {
  # 1. Top-level cfg$colors[[group_var]] (centralised resolver)
  group_var <- cfg$metadata$group_cols[[1]]
  top <- resolve_top_level_colors(group_var, levels, cfg)
  if (!is.null(top)) return(top)
  # 2. Legacy per-stage map under cfg$taxonomy[[key]]
  user_map <- cfg$taxonomy[[key]]
  if (!is.null(user_map)) {
    pal <- unlist(user_map[levels])
    if (length(pal) == length(levels) && all(!is.na(pal))) {
      names(pal) <- levels
      return(pal)
    }
  }
  pal <- tryCatch(
    as.character(paletteer::paletteer_d("ggsci::default_nejm")),
    error = function(e) NULL
  )
  if (is.null(pal) || length(pal) == 0) {
    pal <- grDevices::hcl.colors(length(levels), palette = "Dark 3")
  }
  pal <- rep_len(pal, length(levels))
  names(pal) <- levels
  pal
}

# Top-N taxa by mean % over ALL analysed samples (absence = 0, as R/05
# ra_prepare_composition), so a taxon at 60% in one of 40 samples does not
# outrank one at 5% in all 40. `sample_pct` is long (sample, name, pct).
tx_top_taxa <- function(sample_pct, top_n) {
  n_samples <- dplyr::n_distinct(sample_pct$sample)
  sample_pct |>
    dplyr::group_by(name) |>
    dplyr::summarise(mean_pct = sum(pct, na.rm = TRUE) / n_samples, .groups = "drop") |>
    dplyr::slice_max(mean_pct, n = top_n) |>
    dplyr::pull(name)
}

run_taxonomy <- function(cleaned, cfg) {
  pipeline_log(cfg, "Taxonomy (Venn + heatmap)")
  fig_dir <- file.path(cfg$project_root, cfg$outputs$figures_dir, "taxonomy")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  # Per-project pheatmap font knobs. Source PNG is scaled down by R/13 into
  # the supplementary cell, so cohorts with denser data need larger source
  # fonts to remain legible after the scale-down. Defaults preserve the
  # original 8 / 8 / 10 sizing chicken_batch1 was tuned for.
  tx_cfg <- cfg$taxonomy %||% list()

  df <- clean_taxa_names(community_filter(cleaned$noncontaminants, cfg, "Taxonomy"), cfg)
  if (nrow(df) == 0) {
    pipeline_log(cfg, "Taxonomy: no rows left after clean_taxa_names — skipping")
    return(invisible(NULL))
  }

  group <- cfg$metadata$group_cols[[1]]
  sid   <- cfg$metadata$sample_id_col
  meta  <- readr::read_csv(
    file.path(cfg$project_root, cfg$metadata$file), show_col_types = FALSE
  )
  joined <- dplyr::inner_join(df, meta, by = c("sample" = sid))
  if (!group %in% colnames(joined)) {
    stop(sprintf("Taxonomy: group column '%s' not found in metadata", group))
  }
  # Samples with an NA group (blank metadata cell) would put an NA level into
  # the Venn columns and the heatmap gaps (gaps_col = NA aborts pheatmap).
  n_na_grp <- sum(is.na(joined[[group]]))
  if (n_na_grp > 0) {
    pipeline_log(cfg, sprintf(
      "Taxonomy: dropping %d row(s) from sample(s) with NA %s",
      n_na_grp, group
    ))
    joined <- joined[!is.na(joined[[group]]), , drop = FALSE]
    if (nrow(joined) == 0) {
      pipeline_log(cfg, "Taxonomy: no rows left after NA-group drop — skipping")
      return(invisible(NULL))
    }
  }

  # Per-(taxon, sample) count threshold. Evaluated row-by-row in long form,
  # so a taxon can be kept in samples where it crosses the threshold and
  # dropped in samples where it does not. Same rule as every community stage
  # (community_floor): count >= N, N from taxonomy.min_count_per_sample, else
  # filters.min_count_per_sample, else 5.
  joined <- community_floor(joined, cfg, "taxonomy", "Taxonomy")
  if (nrow(joined) == 0) {
    pipeline_log(cfg, "Taxonomy: nothing left after count filter — skipping")
    return(invisible(NULL))
  }

  # ---- Group-level (taxon x group) presence matrix -----------------------
  group_mat <- joined |>
    dplyr::group_by(name, .data[[group]]) |>
    dplyr::summarise(count = sum(count, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(
      names_from  = dplyr::all_of(group),
      values_from = count,
      values_fill = 0
    ) |>
    tibble::column_to_rownames("name") |>
    as.matrix()
  presence_mat <- (group_mat > 0) + 0L

  # ---- Venn diagram (group-level) ---------------------------------------
  n_grp <- ncol(presence_mat)
  if (n_grp < 2) {
    pipeline_log(cfg, "Taxonomy: <2 groups — Venn skipped")
  } else if (n_grp > 5) {
    pipeline_log(cfg, sprintf(
      "Taxonomy: %d groups — Venn supports 2-5 only, skipped", n_grp
    ))
  } else if (requireNamespace("VennDiagram", quietly = TRUE)) {
    sets <- lapply(seq_len(n_grp), function(j) {
      rownames(presence_mat)[presence_mat[, j] == 1]
    })
    names(sets) <- colnames(presence_mat)

    # Optional inspection aid: dump the per-group species list to the log.
    # Off by default — set cfg$taxonomy$log_venn_sets: true to re-enable.
    if (isTRUE(cfg$taxonomy$log_venn_sets)) {
      species_lines <- unlist(lapply(names(sets), function(g) {
        c(sprintf("  %s (%d species):", g, length(sets[[g]])),
          paste0("    - ", sets[[g]]))
      }))
      pipeline_log(cfg, sprintf(
        "Taxonomy Venn sets:\n%s",
        paste(species_lines, collapse = "\n")
      ))
    }

    fill_pal <- group_palette(names(sets), cfg)
    venn_path <- file.path(fig_dir, "taxa_venn.png")
    # Display-only: strip underscores from group labels (Control_W4 ->
    # Control W4). Matches the convention used by ge_plot_category_venn
    # so every Venn the pipeline emits reads consistently. The font /
    # margin / heading values are the same as the GE-side polish too.
    display_names <- gsub("_", " ", names(sets), fixed = TRUE)
    VennDiagram::venn.diagram(
      x = sets,
      category.names = display_names,
      filename = venn_path,
      imagetype = "png",
      height = 2400,
      width = 2400,
      resolution = 300,
      fill = unname(fill_pal),
      alpha = 0.5,
      cat.cex = 1.5,
      cat.fontface = "bold",
      cex = 1.4,
      main = sprintf("Shared species by %s", tolower(pretty_var(group))),
      main.cex = 1.6,
      main.pos = c(0.5, 0.98),
      margin = 0.08,
      disable.logging = TRUE
    )
  }

  # ---- Heatmap (relative abundance, top-N by mean %) --------------------
  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    pipeline_log(cfg, "Taxonomy: pheatmap not available — heatmap skipped")
    return(invisible(NULL))
  }

  top_n <- cfg$taxonomy$top_n %||% 50

  sample_pct <- joined |>
    dplyr::group_by(sample) |>
    dplyr::mutate(pct = count / sum(count, na.rm = TRUE) * 100) |>
    dplyr::ungroup()

  top_taxa <- tx_top_taxa(sample_pct, top_n)

  heat_mat <- sample_pct |>
    dplyr::filter(name %in% top_taxa) |>
    dplyr::group_by(sample, name) |>
    dplyr::summarise(pct = sum(pct, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(names_from = sample, values_from = pct, values_fill = 0) |>
    tibble::column_to_rownames("name") |>
    as.matrix()
  heat_mat <- heat_mat[order(rowMeans(heat_mat), decreasing = TRUE), , drop = FALSE]
  # pheatmap builds its colour breaks from the data range; a constant matrix
  # (e.g. one retained taxon in one sample = a single 100%) -> "breaks are
  # not unique". Percentages are not 0-1 scaled, so skip the heatmap only.
  if (length(unique(as.vector(heat_mat))) < 2) {
    pipeline_log(cfg, "Taxonomy: heatmap matrix is constant — skipping taxa_heatmap")
    return(invisible(NULL))
  }

  ann_col <- joined |>
    dplyr::select(sample, dplyr::all_of(group)) |>
    dplyr::distinct() |>
    tibble::column_to_rownames("sample")
  ann_col <- ann_col[colnames(heat_mat), , drop = FALSE]

  # Order samples by treatment so all replicates of a group sit together,
  # then compute the between-group gap positions for pheatmap.
  ann_col  <- ann_col[order(ann_col[[group]]), , drop = FALSE]
  heat_mat <- heat_mat[, rownames(ann_col), drop = FALSE]
  grp_run  <- as.character(ann_col[[group]])
  grp_lvls <- unique(grp_run)
  grp_sizes <- as.integer(table(grp_run)[grp_lvls])
  gaps_col <- if (length(grp_sizes) > 1) head(cumsum(grp_sizes), -1L) else NULL

  ann_colors <- list()
  ann_colors[[group]] <- group_palette(grp_lvls, cfg)

  # Size the canvas to the matrix so labels stay readable as top_n / sample
  # count change. Inches; pheatmap renders at 72 dpi by default so these
  # produce roughly 900x900 to 1200x1200 PNGs at typical settings.
  # Size through utils_figsize.R so the canvas cannot outgrow the page: sizing from the data alone
  # gave 0.45 * 137 + 4 = 66 inches for the lung cohort, which a document scales to about 10%, making
  # the labels unreadable. fig_heatmap_size() caps the canvas and shrinks the font with the cells.
  hm <- fig_heatmap_size(nrow(heat_mat), ncol(heat_mat), cfg,
                         per_cell_w = 0.45, per_cell_h = 0.22,
                         pad_w = 4, pad_h = 2, min_w = 10, min_h = 8)
  if (!hm$fits) {
    pipeline_log(cfg, sprintf(
      "Taxonomy: taxa_heatmap has %d taxa x %d samples; canvas capped at %.1f x %.1f in (font %.1f pt).",
      nrow(heat_mat), ncol(heat_mat), hm$width, hm$height, hm$fontsize))
  }

  pheatmap::pheatmap(
    heat_mat,
    filename = file.path(fig_dir, "taxa_heatmap.png"),
    width  = hm$width,
    height = hm$height,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    gaps_col = gaps_col,
    color = grDevices::colorRampPalette(c("#15b379", "yellow", "#f2615a"))(100),
    border_color = NA,
    # A project may still pin these; otherwise they follow the cell size, so text stays legible
    # whatever the cohort's dimensions.
    fontsize_row = tx_cfg$heatmap_fontsize_row  %||% hm$fontsize,
    fontsize_col = tx_cfg$heatmap_fontsize_col  %||% hm$fontsize,
    # Legend + annotation_legend font; kept a little larger so the gradient's top
    # tick doesn't sit flush against the annotation header.
    fontsize     = tx_cfg$heatmap_fontsize_base %||% max(hm$fontsize, 10)
  )

  invisible(NULL)
}
