# Optional paired ALDEx2 test for within-patient designs
# (differential_abundance.paired) and design variables carried into the pooled
# metadata (glm `design:` in patient-aware mode). Synthetic data only.
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
R_DIR <- file.path("..", "..", "R")
source(file.path(R_DIR, "00_setup.R"))          # padjust_*, pipeline_log
source(file.path(R_DIR, "utils_names.R"))       # name_slugs(), file_index_write()
source(file.path(R_DIR, "utils_cluster_perm.R"))
source(file.path(R_DIR, "08_differential_abundance.R"))

logged <- character(0)
pipeline_log <<- function(cfg, msg) logged <<- c(logged, msg)
reset_log <- function() logged <<- character(0)

# ---- synthetic data -------------------------------------------------------
# 7 patients x {EB, SP}; patient q7 has EB only. Large patient-specific
# baselines, plus a consistent within-patient shift for taxa t1 (up in SP) and
# t2 (down in SP).
make_data <- function(n_pat = 7, incomplete = "q7") {
  set.seed(11)
  pats <- paste0("q", seq_len(n_pat))
  base <- exp(matrix(rnorm(n_pat * 6, 0, 1.2), n_pat, 6))   # patient x taxon profile
  rows <- list()
  for (i in seq_along(pats)) for (st in c("EB", "SP")) {
    if (pats[i] %in% incomplete && st == "SP") next
    mu <- 40 * base[i, ] * c(t1 = if (st == "SP") 2.5 else 1, t2 = if (st == "SP") 0.4 else 1,
                             t3 = 1, t4 = 1, t5 = 1, t6 = 1)
    rows[[length(rows) + 1]] <- data.frame(
      sample = paste0(pats[i], "_", st), patient = pats[i], stype = st,
      age = 20 + 3 * i, name = names(mu), count = rpois(length(mu), mu * 5),
      stringsAsFactors = FALSE)
  }
  long <- do.call(rbind, rows)
  meta <- long |> distinct(sample, patient, stype, age)
  list(long = long, meta = meta)
}

make_cfg <- function(meta, paired = FALSE, design = NULL) {
  root <- tempfile("da_paired_"); dir.create(root)
  readr::write_csv(meta, file.path(root, "meta.csv"))
  list(project_root = root,
       metadata = list(file = "meta.csv", sample_id_col = "sample",
                       group_cols = list("stype"), random_effect = "patient"),
       outputs = list(figures_dir = "figs", datasets_dir = "ds", log_file = "log.txt"),
       stats = list(random_effect_tests = TRUE),
       differential_abundance = list(paired = paired, design = design))
}

run_level <- function(d, cfg, paired = FALSE, design_str = NULL) {
  da_run_level("taxa", list(df = d$long[, c("sample", "name", "count")], source = "test"),
               list(), cfg, d$meta, "sample", "stype",
               mc = 16, denom = "all", min_prev = 2, effect_thresh = 0.8,
               overlap_thresh = 0.2, top_n_plots = 3, make_plots = FALSE,
               da_cfg = cfg$differential_abundance,
               design_str = design_str, alpha = 0.05, paired = paired)
}

read_pair_tsv <- function(cfg) {
  f <- list.files(file.path(cfg$project_root, "ds", "aldex2", "taxa"),
                  pattern = "_vs_.*\\.tsv$", full.names = TRUE)
  f <- f[!grepl("merged", f)]
  expect_length(f, 1)
  readr::read_tsv(f, show_col_types = FALSE)
}

# ---- ordering helper ------------------------------------------------------
test_that("cluster_pair_order puts the same cluster at position i of both groups", {
  d <- make_data(incomplete = character(0))
  m <- d$meta[sample(nrow(d$meta)), ]                 # scrambled input order
  mat <- matrix(1, 2, nrow(m), dimnames = list(c("a", "b"), m$sample))
  pool <- cluster_pool_counts(mat, m, "sample", "stype", "patient")
  po <- cluster_pair_order(pool$meta, "sample", "stype", "patient")
  expect_equal(po$n_pairs, 7)
  n <- po$n_pairs
  pm <- pool$meta[match(po$order, pool$meta$sample), ]
  expect_equal(pm$stype, rep(c("EB", "SP"), each = n))
  expect_equal(pm$patient[1:n], pm$patient[(n + 1):(2 * n)])
  expect_length(po$dropped_clusters, 0)
})

test_that("cluster_pair_order drops clusters lacking a group and errors with < 3 pairs", {
  d <- make_data()                                    # q7 has EB only
  mat <- matrix(1, 2, nrow(d$meta), dimnames = list(c("a", "b"), d$meta$sample))
  pool <- cluster_pool_counts(mat, d$meta, "sample", "stype", "patient")
  po <- cluster_pair_order(pool$meta, "sample", "stype", "patient")
  expect_equal(po$n_pairs, 6)
  expect_equal(po$dropped_clusters, "q7")
  expect_equal(po$dropped_units, "q7|EB")
  few <- pool$meta[pool$meta$patient %in% c("q1", "q2", "q7"), ]
  expect_error(cluster_pair_order(few, "sample", "stype", "patient"),
               "differential_abundance.paired.*only 2 cluster")
})

test_that("a paired test needs exactly two groups", {
  d <- make_data(incomplete = character(0))
  d$meta$stype[d$meta$patient %in% c("q1", "q2") & d$meta$stype == "SP"] <- "XX"
  mat <- matrix(1, 2, nrow(d$meta), dimnames = list(c("a", "b"), d$meta$sample))
  pool <- cluster_pool_counts(mat, d$meta, "sample", "stype", "patient")
  expect_error(cluster_pair_order(pool$meta, "sample", "stype", "patient"),
               "differential_abundance.paired.*exactly 2 groups")
})

test_that("da_pair_units logs dropped clusters and rejects a between design", {
  d <- make_data()
  cfg <- make_cfg(d$meta)
  mat <- da_pivot_matrix(d$long, d$meta$sample, 2)
  pool <- cluster_pool_counts(mat, d$meta, "sample", "stype", "patient")
  df <- d$long; df$sample <- unname(pool$unit_of[df$sample])
  reset_log()
  pu <- da_pair_units("taxa", pool$mat, pool$meta, df, "sample", "stype", "patient",
                      cfg, design = pool$design)
  expect_true(any(grepl("paired: dropped 1 cluster", logged)))
  expect_false("q7|EB" %in% colnames(pu$mat))
  expect_equal(ncol(pu$mat), 12)
  expect_false("q7|EB" %in% pu$df$sample)
  expect_error(da_pair_units("taxa", pool$mat, pool$meta, df, "sample", "stype",
                             "patient", cfg, design = "between"),
               "differential_abundance.paired.*within-cluster")
})

# ---- ALDEx2 call ----------------------------------------------------------
test_that("paired = FALSE is the plain aldex() call; paired = TRUE uses paired tests", {
  d <- make_data(incomplete = character(0))
  mat <- da_pivot_matrix(d$long, d$meta$sample, 2)
  pool <- cluster_pool_counts(mat, d$meta, "sample", "stype", "patient")
  po <- cluster_pair_order(pool$meta, "sample", "stype", "patient")
  pm <- pool$mat[, po$order]
  conds <- pool$meta$stype[match(po$order, pool$meta$sample)]
  set.seed(5); un <- da_aldex_call(pm, conds, "t", 16, "all")
  set.seed(5); un2 <- suppressMessages(ALDEx2::aldex(
    pm, conds, mc.samples = 16, test = "t", effect = TRUE, CI = FALSE,
    include.sample.summary = FALSE, verbose = FALSE, paired.test = FALSE,
    denom = "all", iterate = FALSE, gamma = NULL))
  expect_equal(un, un2)
  set.seed(5); pa <- da_aldex_call(pm, conds, "t", 16, "all", paired = TRUE)
  expect_equal(colnames(pa), colnames(un))
  expect_equal(rownames(pa), rownames(un))
  expect_false(isTRUE(all.equal(pa$we.ep, un$we.ep)))
  # the consistent within-patient shift is much more significant when paired
  expect_lt(pa["t1", "we.ep"], un["t1", "we.ep"])
})

# ---- end to end through da_run_level ---------------------------------------
test_that("da_run_level: unpaired by default; paired logs the test and drops incomplete clusters", {
  d <- make_data()
  cfg0 <- make_cfg(d$meta)
  reset_log(); set.seed(3); run_level(d, cfg0)
  expect_true(any(grepl("unpaired Wilcoxon/Welch", logged)))
  expect_false(any(grepl("paired Wilcoxon/t over", logged)))
  r0 <- read_pair_tsv(cfg0)

  cfg1 <- make_cfg(d$meta, paired = TRUE)
  reset_log(); set.seed(3); run_level(d, cfg1, paired = TRUE)
  expect_true(any(grepl("paired: dropped 1 cluster", logged)))
  expect_true(any(grepl("EB_vs_SP: paired Wilcoxon/t over 6 patients", logged)))
  r1 <- read_pair_tsv(cfg1)
  expect_equal(nrow(r1), nrow(r0))
  expect_lt(r1$we.ep[r1$taxon == "t1"], r0$we.ep[r0$taxon == "t1"])
})

test_that("da_run_level paired errors with < 3 pairs", {
  d <- make_data(n_pat = 4, incomplete = c("q3", "q4"))
  cfg <- make_cfg(d$meta, paired = TRUE)
  expect_error(suppressMessages(run_level(d, cfg, paired = TRUE)),
               "differential_abundance.paired")
})

# ---- design variables in the pooled metadata -------------------------------
test_that("cluster_pool_counts carries per-patient design variables, errors when they vary", {
  d <- make_data(incomplete = character(0))
  mat <- da_pivot_matrix(d$long, d$meta$sample, 2)
  pool <- cluster_pool_counts(mat, d$meta, "sample", "stype", "patient",
                              design_vars = "age")
  expect_true("age" %in% names(pool$meta))
  expect_equal(pool$meta$age, 20 + 3 * as.integer(sub("q", "", pool$meta$patient)))
  m2 <- d$meta; m2$age[m2$sample == "q2_EB"] <- 99    # varies within patient q2, not within unit
  ok <- cluster_pool_counts(mat, m2, "sample", "stype", "patient", design_vars = "age")
  expect_equal(ok$meta$age[ok$meta$sample == "q2|EB"], 99)
  # two samples of one patient x group unit with different values
  m3 <- rbind(d$meta, transform(d$meta[d$meta$sample == "q1_EB", ],
                                sample = "q1_EB2", age = 1))
  mat3 <- cbind(mat, q1_EB2 = mat[, "q1_EB"])
  expect_error(cluster_pool_counts(mat3, m3, "sample", "stype", "patient",
                                   design_vars = "age"),
               "design variable 'age' varies within")
})

test_that("a glm design with a per-patient variable works in patient-aware mode", {
  d <- make_data(incomplete = character(0))
  cfg <- make_cfg(d$meta)
  reset_log(); set.seed(2)
  run_level(d, cfg, design_str = "~ stype + age")
  expect_true(any(grepl("glm: design=~ stype \\+ age", logged)))
  expect_true(file.exists(file.path(cfg$project_root, "ds", "aldex2", "taxa",
                                    "glm_results.tsv")))
  # a variable that varies within a patient x group unit stops with its name
  d2 <- d; d2$meta <- rbind(d$meta, transform(d$meta[d$meta$sample == "q1_EB", ],
                                              sample = "q1_EB2", age = 1))
  d2$long <- rbind(d$long, transform(d$long[d$long$sample == "q1_EB", ], sample = "q1_EB2"))
  cfg2 <- make_cfg(d2$meta)
  expect_error(suppressMessages(run_level(d2, cfg2, design_str = "~ stype + age")),
               "design variable 'age'")
})
