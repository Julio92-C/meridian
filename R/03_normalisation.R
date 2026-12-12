# 03_normalisation.R — TPM normalisation per (sample, GENE).
# Mirrors normData.R from the chicken_batch1 reference scripts:
#   meanLength = mean(|END - START| + 1) within (sample, GENE)
#   meanCount  = number of hits of that gene in that sample
#   RPK        = meanCount / (meanLength / 1000)
#   TPM        = RPK / (sum(RPK) / 1e6) within (sample, DATABASE), so each
#                database sums to 1e6 per sample and one database's load
#                (e.g. VFDB) never dilutes another's (e.g. CARD)
# Output columns: sample, GENE, meanLength, meanCount, RPK, TPM,
# plus PRODUCT/RESISTANCE/DATABASE and any cfg$metadata$fixed_effects /
# random_effect columns that were attached upstream.

normalise_data <- function(cleaned, cfg) {
  pipeline_log(cfg, "TPM-normalising gene elements")

  if (is.null(cleaned$merged)) {
    stop("R/03 requires cleaned$merged (abricate + bracken + metadata). ",
         "Check that cfg$inputs$bracken_report points at a valid file and ",
         "that R/02 produced abri_kraken2Bracken_merged.csv.")
  }
  df <- cleaned$merged

  required <- c("sample", "GENE", "START", "END")
  missing  <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    stop("Required columns missing from cleaned$merged: ",
         paste(missing, collapse = ", "))
  }

  # A GENE name can occur in more than one database (same symbol in CARD and
  # VFDB, say); keep DATABASE in every key so those rows stay separate.
  key_cols <- intersect(c("sample", "GENE", "DATABASE"), colnames(df))

  df_genetable <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(key_cols))) |>
    dplyr::mutate(
      GeneLength = abs(END - START) + 1,
      geneCount  = dplyr::n()
    ) |>
    dplyr::summarise(
      meanLength = round(mean(GeneLength), 1),
      meanCount  = round(mean(geneCount), 1),
      .groups = "drop"
    ) |>
    dplyr::mutate(RPK = meanCount / (meanLength / 1000)) |>
    dplyr::select(dplyr::all_of(key_cols), meanLength, meanCount, RPK) |>
    dplyr::distinct()

  df_scaled <- df_genetable |>
    dplyr::group_by(dplyr::across(dplyr::all_of(setdiff(key_cols, "GENE")))) |>
    dplyr::mutate(TPM = RPK / (sum(RPK) / 1e6)) |>
    dplyr::ungroup()

  meta_cols <- intersect(
    c("PRODUCT", "RESISTANCE",
      cfg$metadata$fixed_effects, cfg$metadata$random_effect),
    colnames(df)
  )
  meta_per_gene <- df |>
    dplyr::select(dplyr::all_of(key_cols), dplyr::all_of(meta_cols)) |>
    dplyr::distinct(dplyr::across(dplyr::all_of(key_cols)), .keep_all = TRUE)

  out_df <- merge(df_scaled, meta_per_gene, by = key_cols)

  out_path <- file.path(cfg$project_root, cfg$outputs$datasets_dir,
                        "genetable_normdata.csv")
  readr::write_csv(out_df, out_path)
  out_df
}
