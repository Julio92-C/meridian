# v1.4.1 correctness fixes from the v1.3.1 code review (#13). Synthetic data only.
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
R_DIR <- file.path("..", "..", "R")
source(file.path(R_DIR, "00_setup.R"))
source(file.path(R_DIR, "utils_names.R"))
source(file.path(R_DIR, "utils_palette.R"))
source(file.path(R_DIR, "utils_panel_io.R"))
source(file.path(R_DIR, "utils_figsize.R"))
source(file.path(R_DIR, "utils_cluster_perm.R"))
source(file.path(R_DIR, "utils_taxa.R"))
source(file.path(R_DIR, "utils_shared_fraction.R"))
source(file.path(R_DIR, "04_shared_fraction.R"))
source(file.path(R_DIR, "05_relative_abundance.R"))
source(file.path(R_DIR, "06_alpha_diversity.R"))
source(file.path(R_DIR, "08_differential_abundance.R"))

logged <- character(0)
pipeline_log <<- function(cfg, msg) logged <<- c(logged, msg)

test_that("DA raw mean and SE count samples without the feature as zero", {
  meta <- data.frame(sample = c("a1", "a2", "a3", "b1", "b2"),
                     grp = c("A", "A", "A", "B", "B"))
  # taxon X: 30 reads in a1 only; absent (no row) in a2, a3 and both B samples
  df <- data.frame(sample = c("a1", "b1", "b2"), name = c("X", "Y", "Y"),
                   count = c(30, 10, 20))
  st <- da_raw_count_stats(df, meta, "sample", "grp", "feature")
  x <- st[st$feature == "X", ]
  expect_equal(x$mean_count_A, 10)                       # (30 + 0 + 0) / 3
  expect_equal(x$se_count_A, sd(c(30, 0, 0)) / sqrt(3))
  expect_equal(x$mean_count_B, 0)
  y <- st[st$feature == "Y", ]
  expect_equal(y$mean_count_A, 0)
  expect_equal(y$mean_count_B, 15)
})

test_that("group_formula works for non-syntactic metadata column names", {
  d <- data.frame(x = c(1, 2, 3, 10, 11, 12), `Age band` = rep(c("18-49", "70+"), each = 3),
                  check.names = FALSE)
  kw <- kruskal.test(group_formula("Age band", "x"), data = d)
  expect_equal(kw$p.value, kruskal.test(d$x, factor(d$`Age band`))$p.value)
  # adonis2: the response is a local object found through the caller's frame
  skip_if_not_installed("vegan")
  f <- function() {
    dd <- stats::dist(d$x)
    .cp_with_seed(1, vegan::adonis2(group_formula("Age band", "dd"), data = d, permutations = 99))
  }
  expect_gt(f()$R2[1], 0.5)
})

test_that("alpha tests leave out samples without a group level and use any column name", {
  logged <<- character(0)
  fig <- tempfile("alpha_fig_")
  div <- data.frame(sample = paste0("s", 1:9), richness = c(5, 6, 7, 20, 21, 22, 100, 100, 100),
                    `Age band` = c(rep("18-49", 3), rep("70+", 3), NA, "", " "), check.names = FALSE)
  cfg <- list(metadata = list(group_cols = list("Age band")), stats = list(), alpha_diversity = list(bar_plot = TRUE))
  alpha_stats_and_figures(div, "richness", c(richness = "Richness"), cfg, fig)
  expect_true(any(grepl("3 sample(s) without a Age band level", logged, fixed = TRUE)))
  p_two <- kruskal.test(c(5, 6, 7, 20, 21, 22), factor(rep(c("a", "b"), each = 3)))$p.value
  line <- grep("^Richness ~ Age band", readLines(file.path(fig, "alpha_stats.txt")), value = TRUE)
  expect_match(line, format(p_two, digits = 4), fixed = TRUE)
  expect_true(file.exists(file.path(fig, "richness_violin.png")))
  expect_true(file.exists(file.path(fig, "richness_bar.png")))
})

test_that("relative abundance drops samples without a group level and keeps emptied groups", {
  logged <<- character(0)
  meta <- data.frame(sample = c("a1", "a2", "b1", "c1", "x1", "x2"),
                     grp = c("A", "A", "B", "C", NA, ""))
  df <- data.frame(sample = c("a1", "a2", "b1", "x1", "x2"), name = "sp", count = 10)
  j <- ra_join_group(df, meta, "sample", "grp", list())
  expect_setequal(j$sample, c("a1", "a2", "b1"))
  expect_true(any(grepl("2 sample(s) without a grp level", logged, fixed = TRUE)))
  # C's only sample (c1) had reads before the floor but none after it: C still counts
  expect_equal(ra_analysed_groups(meta, "sample", "grp", c("a1", "a2", "b1", "c1", "x1")),
               c("A", "B", "C"))
})

test_that("short labels stay unique when two names shorten alike", {
  x <- c("Bacillus cereus", "Brevibacillus cereus", "Escherichia coli", "Bacillus cereus")
  expect_equal(sf_short_unique(x), c("Bacillus cereus", "Brevibacillus cereus", "E. coli", "Bacillus cereus"))
  expect_silent(factor(sf_short_unique(unique(x)), sf_short_unique(unique(x))))
})

test_that("shared-fraction inputs skip cleanly when exclude_genera removes every species", {
  logged <<- character(0)
  root <- tempfile("sf_empty_"); dir.create(root)
  readr::write_csv(data.frame(sample = c("s1", "s2", "s3"), grp = c("A", "B", " ")),
                   file.path(root, "meta.csv"))
  nc <- data.frame(sample = rep(c("s1", "s2", "s3"), each = 2), name = rep(c("Ralstonia pickettii", "Ralstonia mannitolilytica"), 3),
                   tax_rank = "S", count = 50, genus = "Ralstonia", phylum = "Pseudomonadota")
  cfg <- list(project_root = root, metadata = list(file = "meta.csv", sample_id_col = "sample", group_cols = list("grp")),
              shared_fraction = list(exclude_genera = list("Ralstonia")))
  expect_null(sf_prepare_inputs(list(noncontaminants = nc), cfg))
  expect_true(any(grepl("no species left after the count floor", logged, fixed = TRUE)))
})

test_that("shortening long names never merges two taxa", {
  df <- data.frame(name = c("Candidatus Saccharibacteria oral taxon TM7x",
                            "Candidatus Saccharibacteria oral taxon TM7y",
                            "Streptococcus pneumoniae",
                            "Streptococcus pneumoniae serotype 19F isolate ABC123",
                            "Haemophilus influenzae biotype aegyptius strain X"),
                   count = 1)
  cfg <- list(taxa_display = list(abbreviate_genus = FALSE, max_name_len = 30, truncate_to_words = 2,
                                  drop_patterns = character(0)))
  out <- clean_taxa_names(df, cfg)$name
  expect_equal(length(unique(out)), 5L)
  expect_equal(out[5], "Haemophilus influenzae")            # no clash: shortened as before
  expect_equal(out[4], df$name[4])                          # would merge with row 3: kept
})

source(file.path(R_DIR, "01_load_inputs.R"))

test_that("metadata IDs, groups and clusters are read as text", {
  root <- tempfile("meta_txt_"); dir.create(root)
  writeLines(c("sample,grp,patient,age", "001,01,7,55", "002,02,7,61"), file.path(root, "m.csv"))
  cfg <- list(project_root = root, metadata = list(file = "m.csv", sample_id_col = "sample",
                                                   group_cols = list("grp"), random_effect = "patient"))
  m <- read_metadata(cfg)
  expect_identical(m$sample, c("001", "002"))
  expect_identical(m$grp, c("01", "02"))
  expect_identical(m$patient, c("7", "7"))
  expect_type(m$age, "double")                                  # covariates still guessed
})

test_that("load_inputs: several Re-centrifuge matches and an unreadable Bracken report are errors", {
  root <- tempfile("inputs_"); dir.create(root)
  writeLines("a,b", file.path(root, "abri.csv"))
  writeLines("taxid\tlvl_type\tname", file.path(root, "k2.txt"))
  writeLines("x", file.path(root, "one.rcf.csv")); writeLines("x", file.path(root, "two.rcf.csv"))
  writeLines(c("sample,grp", "s1,A"), file.path(root, "m.csv"))
  cfg <- list(project_root = root,
              inputs = list(abricate_summary = "abri.csv", kraken2_report = "k2.txt",
                            recentrifuge_csv = "*.rcf.csv", bracken_report = NULL),
              metadata = list(file = "m.csv", sample_id_col = "sample", group_cols = list("grp")))
  expect_error(load_inputs(cfg), "matched 2 files")
  cfg$inputs$recentrifuge_csv <- "one.rcf.csv"
  cfg$inputs$bracken_report <- "missing_bracken.csv"
  expect_error(load_inputs(cfg), "bracken_report could not be read")
})

source(file.path(R_DIR, "14_manifest.R"))

test_that("rel_to_project_root treats the project root literally", {
  base <- tempfile("relroot_"); root <- file.path(base, "Study (2026)+x"); dir.create(root, recursive = TRUE)
  f <- file.path(root, "Datasets", "a.csv"); dir.create(dirname(f)); writeLines("x", f)
  expect_identical(rel_to_project_root(list(project_root = root), f), "Datasets/a.csv")
  # a sibling that only shares a prefix is not inside the root
  sib <- file.path(base, "Study (2026)+x2", "b.csv"); dir.create(dirname(sib)); writeLines("x", sib)
  expect_identical(rel_to_project_root(list(project_root = root), sib),
                   normalizePath(sib, winslash = "/"))
})

test_that("DA dot plot: one test per pair, adjusted over all pairs together", {
  merged <- data.frame(feature = paste0("f", 1:4),
                       A_vs_B_wi.ep = c(0.001, 0.02, 0.5, NA), A_vs_B_we.ep = c(0.9, 0.9, 0.9, 0.9),
                       A_vs_C_we.ep = c(0.01, 0.04, 0.3, 0.6))
  cfg <- list(stats = list(padjust_method = "BH"))
  d <- da_dot_padj(merged, c("A_vs_B", "A_vs_C"), cfg)
  # A_vs_B uses Wilcoxon (not Welch); both pairs form one BH family of 7 p-values
  fam <- stats::p.adjust(c(0.001, 0.02, 0.5, NA, 0.01, 0.04, 0.3, 0.6), "BH")
  expect_equal(unname(d$padj[, "A_vs_B"]), fam[1:4])
  expect_equal(unname(d$padj[, "A_vs_C"]), fam[5:8])
  expect_match(d$note, "A_vs_B=Wilcoxon, A_vs_C=Welch", fixed = TRUE)
})
