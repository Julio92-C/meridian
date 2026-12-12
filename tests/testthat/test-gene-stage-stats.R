# Issue #4: per-(sample, DATABASE) TPM, zero-hit samples in alpha diversity,
# and abundance tests with one value per sample.
suppressPackageStartupMessages({ library(dplyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
pipeline_log <- function(cfg, msg) invisible(NULL)
source(file.path("..", "..", "R", "03_normalisation.R"), local = TRUE)
source(file.path("..", "..", "R", "utils_ge_profile.R"), local = TRUE)

test_that("TPM sums to 1e6 per (sample, DATABASE) and keeps same-named genes apart", {
  root <- tempfile("proj"); dir.create(file.path(root, "datasets"), recursive = TRUE)
  cfg <- list(project_root = root, outputs = list(datasets_dir = "datasets"),
              metadata = list(fixed_effects = NULL, random_effect = NULL))
  merged <- tibble::tibble(
    sample   = c("s1", "s1", "s1", "s1", "s2"),
    GENE     = c("shared", "shared", "argA", "shared", "argA"),
    DATABASE = c("card", "card", "card", "vfdb", "card"),
    START    = c(1, 1, 1, 1, 1),
    END      = c(1000, 1000, 500, 2000, 500),
    PRODUCT  = "p", RESISTANCE = "r"
  )
  out <- normalise_data(list(merged = merged), cfg)
  per <- aggregate(TPM ~ sample + DATABASE, out, sum)
  expect_true(all(abs(per$TPM - 1e6) < 1e-6))
  # the GENE name present in two databases stays as two rows in s1
  expect_equal(sum(out$sample == "s1" & out$GENE == "shared"), 2L)
  expect_setequal(out$DATABASE[out$sample == "s1" & out$GENE == "shared"],
                  c("card", "vfdb"))
})

test_that("ge_compute_alpha adds analysed samples with no hits as 0", {
  skip_if_not_installed("vegan")
  df <- tibble::tibble(sample = c("s1", "s1", "s2"),
                       GENE = c("g1", "g2", "g1"),
                       TPM = c(10, 20, 30),
                       grp = c("a", "a", "b"))
  samples <- data.frame(sample = c("s1", "s2", "s3", "s4"),
                        grp = c("a", "b", "b", "a"))
  a <- ge_compute_alpha(df, "grp", samples = samples)
  expect_setequal(a$sample, c("s1", "s2", "s3", "s4"))
  z <- a[a$sample %in% c("s3", "s4"), ]
  expect_true(all(z$richness == 0)); expect_true(all(z$shannon == 0))
  expect_equal(z$grp[z$sample == "s3"], "b")
  expect_equal(a$richness[a$sample == "s1"], 2)
  # without the analysed set the old (detected-only) behaviour is unchanged
  expect_equal(nrow(ge_compute_alpha(df, "grp")), 2L)
})

test_that("abundance tests use one row per sample, not per gene hit", {
  df <- tibble::tibble(
    sample = rep(c("s1", "s2", "s3", "s4"), times = c(10, 10, 2, 2)),
    grp    = rep(c("a", "a", "b", "b"), times = c(10, 10, 2, 2)),
    GENE   = paste0("g", seq_len(24)),
    TPM    = c(rep(5, 10), rep(7, 10), 50, 60, 70, 80)
  )
  v <- ge_abundance_per_sample(df, "grp", "TPM")
  expect_equal(nrow(v), 4L)
  expect_equal(anyDuplicated(v$sample), 0L)
  expect_equal(v$log_val[v$sample == "s1"], log(6))
})

test_that("ge_plot_abundance_violin logs a KW p-value from per-sample values", {
  skip_if_not_installed("ggplot2")
  # Stub the helpers on the file environment that holds the sourced functions.
  env  <- environment(ge_plot_abundance_violin)
  logs <- character()
  stubs <- list(
    pipeline_log = function(cfg, msg) { logs <<- c(logs, msg); invisible(NULL) },
    cluster_tests_enabled = function(cfg) FALSE,
    kw_name = function(kw, long = FALSE) "KW",
    pretty_var = function(x) x,
    stats_headroom = function(n) ggplot2::expansion(),
    padjust_method = function(cfg) "BH",
    save_panel_ggplot = function(...) invisible(NULL)
  )
  old_log <- get("pipeline_log", envir = env)
  for (n in names(stubs)) assign(n, stubs[[n]], envir = env)
  on.exit(assign("pipeline_log", old_log, envir = env), add = TRUE)
  df <- tibble::tibble(
    sample = rep(c("s1", "s2", "s3", "s4"), times = c(30, 30, 3, 3)),
    grp    = rep(c("a", "a", "b", "b"), times = c(30, 30, 3, 3)),
    GENE   = paste0("g", seq_len(66)),
    TPM    = c(rep(c(1, 2), each = 30), 3, 3, 3, 4, 4, 4)
  )
  ge_plot_abundance_violin(df, "grp", c(a = "red", b = "blue"),
                           tempfile(fileext = ".png"), "t", "Test", list())
  v <- ge_abundance_per_sample(df, "grp", "TPM")
  p_sample <- kruskal.test(log_val ~ grp_val, data = v)$p.value
  p_hits   <- kruskal.test(log(TPM + 1) ~ grp, data = df)$p.value
  expect_lt(p_hits, 1e-3)          # a hit-level p would be tiny
  expect_gt(p_sample, 0.1)         # the per-sample p is the honest one
  line <- grep("KW = ", logs, value = TRUE)
  expect_length(line, 1L)
  logged <- as.numeric(sub(".*= ", "", line))
  expect_equal(logged, p_sample, tolerance = 1e-3)
})
