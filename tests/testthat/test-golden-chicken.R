# Golden-value regression tests on the committed fixture (tests/fixtures/chicken_batch1).
#
# These guard the v1.4.0 numerical behaviour end to end on real data: species-rank
# alpha diversity with the read floor (#1), PERMANOVA on the floored species table,
# TPM per (sample, DATABASE) (#4) and one-row-per-sample abundance tests (#4).
#
# HOW THE GOLDEN VALUES WERE PRODUCED: the stage functions below were run once on
# the v1.4.0 code (R 4.5, the fixture's own config, alpha_diversity.source =
# "computed", PERMANOVA permutations lowered to 99 because R2 does not depend on
# them) and the printed numbers were pasted here. If a deliberate change moves a
# value, re-run the same steps (see setup below), check the change is intended and
# update the constants together with a note in NEWS.md.
#
# Runtime is ~20 s: load_inputs, clean_data, normalise_data, alpha and beta
# diversity on a copy of the fixture in tempdir().
suppressPackageStartupMessages({ library(dplyr) })
skip_if_not_installed("vegan")
skip_if_not_installed("readr")
skip_if_not_installed("yaml")

repo_root <- normalizePath(file.path("..", ".."))
fixture   <- file.path(repo_root, "tests", "fixtures", "chicken_batch1")
skip_if_not(dir.exists(fixture), "fixture not available")

# Source every module into one environment, as run_pipeline.R does, without
# touching the global environment.
env <- new.env(parent = globalenv())
for (f in c(sort(list.files(file.path(repo_root, "R"), "^\\d+_.*\\.R$", full.names = TRUE)),
            sort(list.files(file.path(repo_root, "R"), "^utils_.*\\.R$", full.names = TRUE)))) {
  sys.source(f, envir = env)
}
env$pipeline_log <- function(cfg, msg) invisible(NULL)   # keep the test output quiet

# Run on a writable copy so the committed fixture stays clean.
root <- tempfile("golden_fixture_")
dir.create(root)
file.copy(list.files(fixture, full.names = TRUE), root, recursive = TRUE)
old_root <- Sys.getenv("MERIDIAN_PROJECT_ROOT", unset = NA)
Sys.setenv(MERIDIAN_PROJECT_ROOT = root)
cfg <- env$load_config(file.path(root, "config.yaml"))
if (is.na(old_root)) Sys.unsetenv("MERIDIAN_PROJECT_ROOT") else Sys.setenv(MERIDIAN_PROJECT_ROOT = old_root)
cfg$stats$permanova_permutations <- 99
# The fixture ships a precomputed wf-metagenomics diversity table that is neither
# species-rank filtered nor count-floored; "computed" exercises the v1.4.0 default.
cfg$alpha_diversity <- list(source = "computed")

cleaned <- env$clean_data(env$load_inputs(cfg), cfg)
norm    <- env$normalise_data(cleaned, cfg)
env$run_alpha_diversity(cleaned, cfg)
env$run_beta_diversity(cleaned, cfg)
datasets <- file.path(root, cfg$outputs$datasets_dir)

test_that("species-rank alpha richness and Shannon match the golden values", {
  a <- read.csv(file.path(datasets, "alpha_diversity.csv"))
  expect_equal(nrow(a), 18L)
  pick <- function(s, col) a[[col]][a$sample == s]
  # richness is an integer count of species with >= 17 reads (the fixture's floor)
  expect_equal(pick("D19", "richness"), 62)
  expect_equal(pick("D25", "richness"), 98)
  expect_equal(pick("D26", "richness"), 33)
  expect_equal(pick("D19", "shannon"), 3.727548, tolerance = 1e-4)
  expect_equal(pick("D25", "shannon"), 4.050204, tolerance = 1e-4)
  expect_equal(pick("D26", "shannon"), 3.154106, tolerance = 1e-4)
})

test_that("PERMANOVA R2 (Bray-Curtis) for Treatment matches the golden value", {
  s <- read.csv(file.path(datasets, "beta_diversity_padj_summary.csv"))
  r2 <- s$r2[s$distance == "bray-curtis" & s$test == "PERMANOVA"]
  expect_length(r2, 1L)
  expect_equal(r2, 0.2071061, tolerance = 1e-4)
})

test_that("the species count after the read floor is stable", {
  floored <- env$community_floor(
    env$community_filter(cleaned$noncontaminants, cfg, "golden"),
    cfg, "alpha_diversity", "golden")
  expect_equal(n_distinct(floored$name), 118L)
  expect_equal(nrow(floored), 1452L)
  expect_true(all(floored$count >= cfg$filters$min_count_per_sample))
})

test_that("TPM sums to 1e6 per (sample, DATABASE) on the fixture", {
  per <- aggregate(TPM ~ sample + DATABASE, norm, sum)
  expect_equal(n_distinct(norm$sample), 18L)
  expect_setequal(unique(norm$DATABASE), c("card", "plasmidfinder", "vfdb"))
  expect_true(all(abs(per$TPM - 1e6) < 1e-3))
})

test_that("the gene-stage abundance test sees one row per sample", {
  v <- env$ge_abundance_per_sample(norm, "Treatment", "TPM")
  expect_equal(nrow(v), 18L)                       # not one row per gene hit (~737)
  expect_equal(anyDuplicated(v$sample), 0L)
  expect_gt(nrow(norm), nrow(v))
  kw <- kruskal.test(log_val ~ grp_val, data = v)
  expect_equal(unname(kw$parameter), 2)            # three diets
  expect_equal(kw$p.value, 0.03192, tolerance = 1e-2)
})
