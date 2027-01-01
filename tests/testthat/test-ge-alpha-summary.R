# #18: stats/ge_alpha_kw_padj_summary.csv must exist before the panels stage
# builds supplementary_tables.xlsx, and a rerun must not pick up the previous
# run's summary. Sourced into this file's environment, as test-manifest.R does.
source(file.path("..", "..", "R", "00_setup.R"), local = TRUE)
source(file.path("..", "..", "R", "14_manifest.R"), local = TRUE)
source(file.path("..", "..", "R", "utils_stage_outputs.R"), local = TRUE)
source(file.path("..", "..", "R", "13_panels.R"), local = TRUE)

ge_alpha_fixture <- function() {
  proj <- tempfile("meridian_proj_")
  dir.create(file.path(proj, "Datasets", "stats"), recursive = TRUE)
  # beta_diversity's primary output marks that stage complete; its tables list
  # carries the ge_alpha_kw summary entry.
  writeLines(c("sample,PC1,PC2", "S1,0.1,0.2"),
             file.path(proj, "Datasets", "beta_diversity_pcoa.csv"))
  cfg <- list(
    project_root = proj,
    stages   = list(beta_diversity = TRUE),
    metadata = list(file = "metadata.csv", sample_id_col = "sample", group_cols = list("group")),
    stats    = list(padjust_method = "BH"),
    outputs  = list(datasets_dir = "Datasets", figures_dir = "Figures",
                    log_file = "Logs/pipeline.log")
  )
  cfg
}

summary_path <- function(cfg) {
  file.path(cfg$project_root, "Datasets", "stats", "ge_alpha_kw_padj_summary.csv")
}

test_that("panels index lists the ge_alpha_kw summary in a fresh output folder", {
  cfg <- ge_alpha_fixture()
  # What resistome / virulome / mobilome leave behind: the raw accumulator only.
  for (d in c("resistome", "virulome", "mobilome")) {
    padj_summary_record(cfg, "ge_alpha_kw", family = "richness", key = d, raw_p = 0.01)
  }
  expect_false(file.exists(summary_path(cfg)))

  idx <- .panels_stages_index(cfg)

  kinds <- vapply(idx$beta_diversity$tables, function(t) t$kind, character(1))
  expect_true("ge_alpha_kw_padj_summary" %in% kinds)
  expect_true(file.exists(summary_path(cfg)))
  expect_identical(nrow(utils::read.csv(summary_path(cfg))), 3L)
})

test_that("the run-start reset also removes the previous run's summary", {
  cfg <- ge_alpha_fixture()
  writeLines(c("family,key,raw_p,p_adj,method", "richness,resistome,0.5,0.5,BH"),
             summary_path(cfg))
  padj_summary_reset(cfg, "ge_alpha_kw")
  expect_false(file.exists(summary_path(cfg)))
})
