# v1.4.0 community-stage defaults (issues #2, #8, #9): species rank by default,
# one count-floor rule, opt-in rarefied alpha diversity, seeded PERMANOVA,
# taxonomy top-N over all analysed samples.
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
R_DIR <- file.path("..", "..", "R")
source(file.path(R_DIR, "00_setup.R"))          # padjust_*, pipeline_log
source(file.path(R_DIR, "utils_palette.R"))
source(file.path(R_DIR, "utils_panel_io.R"))
source(file.path(R_DIR, "utils_taxa.R"))
source(file.path(R_DIR, "utils_figsize.R"))
source(file.path(R_DIR, "utils_cluster_perm.R"))
source(file.path(R_DIR, "04_taxonomy.R"))
source(file.path(R_DIR, "05_relative_abundance.R"))
source(file.path(R_DIR, "06_alpha_diversity.R"))
source(file.path(R_DIR, "07_beta_diversity.R"))
source(file.path(R_DIR, "08_differential_abundance.R"))

logged <- character(0)
pipeline_log <<- function(cfg, msg) logged <<- c(logged, msg)
reset_log <- function() logged <<- character(0)

# Cumulative clade table for one sample: a species and its genus / family / root
# rows carry the same reads (Re-centrifuge `cnt`).
cumulative <- function(sample, n_sp = 100) {
  tibble::tibble(
    sample   = sample,
    name     = c("Escherichia coli", "Escherichia", "Enterobacteriaceae", "root"),
    tax_rank = c("S", "G", "F", "R"),
    count    = n_sp
  )
}

make_proj <- function(meta, ...) {
  root <- tempfile("comm_proj_"); dir.create(root)
  readr::write_csv(meta, file.path(root, "meta.csv"))
  c(list(
    project_root = root,
    metadata = list(file = "meta.csv", sample_id_col = "sample",
                    group_cols = list("grp")),
    outputs  = list(figures_dir = "figs", datasets_dir = "ds", log_file = "log.txt"),
    stats    = list(permanova_permutations = 99)
  ), list(...))
}

# ---- community_filter ---------------------------------------------------------
test_that("community_filter keeps species rank by default", {
  d <- tibble::tibble(sample = "S1", name = c("a b", "a", "a b c"),
                      tax_rank = c("S", "G", "S1"), count = 10)
  out <- community_filter(d, list())
  expect_equal(out$name, "a b")
  out2 <- community_filter(d, list(taxa_filter = list(min_sample_reads = 0)))
  expect_equal(out2$name, "a b")
})

test_that("taxa_filter.rank: all keeps every rank; a custom list keeps those codes", {
  d <- tibble::tibble(sample = "S1", name = c("a b", "a", "a b c"),
                      tax_rank = c("S", "G", "S1"), count = 10)
  expect_equal(nrow(community_filter(d, list(taxa_filter = list(rank = "all")))), 3)
  expect_equal(nrow(community_filter(d, list(taxa_filter = list(rank = list("All"))))), 3)
  expect_equal(community_filter(d, list(taxa_filter = list(rank = c("S", "G"))))$name,
               c("a b", "a"))
})

test_that("community_filter leaves a table without tax_rank unchanged and logs it", {
  reset_log()
  d <- tibble::tibble(sample = "S1", name = c("a b", "a"), count = 10)
  expect_equal(community_filter(d, list(), "Alpha"), d)
  expect_true(any(grepl("no tax_rank column", logged)))
})

test_that("a large unknown-rank row is dropped by default (and logged) and kept under all", {
  reset_log()
  d <- tibble::tibble(sample = "S1", name = c("a b", "NA"), tax_rank = c("S", NA),
                      count = c(10, 1e6))
  out <- community_filter(d, list(), "Alpha")
  expect_equal(out$name, "a b")
  expect_true(any(grepl("Alpha: rank filter S kept 1/2 rows; dropped 1 rows (1e+06 reads) with unknown rank", logged, fixed = TRUE)))
  expect_equal(nrow(community_filter(d, list(taxa_filter = list(rank = "all")))), 2)
  expect_equal(nrow(community_filter(d, list(taxa_filter = list(rank = c("S", "G"))))), 1)
})

test_that("ra_filter_species_rank is a no-op under taxa_filter.rank: all", {
  d <- tibble::tibble(sample = "S1", name = c("a b", "a"), tax_rank = c("S", "G"), count = 10)
  expect_equal(nrow(ra_filter_species_rank(d, list())), 1)
  expect_equal(ra_filter_species_rank(d, list(taxa_filter = list(rank = "all"))), d)
})

# ---- community_floor ----------------------------------------------------------
test_that("community_floor: default 5, global key, per-stage override, >= boundary", {
  reset_log()
  d <- tibble::tibble(sample = "S1", name = letters[1:4], count = c(4, 5, 17, 20))
  expect_equal(community_floor(d, list(), "alpha_diversity", "Alpha")$count, c(5, 17, 20))
  g <- list(filters = list(min_count_per_sample = 17))
  expect_equal(community_floor(d, g, "alpha_diversity", "Alpha")$count, c(17, 20))  # == N kept
  s <- list(filters = list(min_count_per_sample = 17),
            alpha_diversity = list(min_count_per_sample = 20))
  expect_equal(community_floor(d, s, "alpha_diversity", "Alpha")$count, 20)
  expect_equal(community_floor(d, s, "taxonomy", "Taxonomy")$count, c(17, 20))      # other stage -> global
  # a stage key list tries the keys in order (shared fraction honours taxonomy.*)
  t <- list(taxonomy = list(min_count_per_sample = 4))
  expect_equal(nrow(community_floor(d, t, c("shared_fraction", "taxonomy"), "SF")), 4)
  expect_true(any(grepl("^Alpha: rank S, floor >= 17 reads \\(from filters.min_count_per_sample\\); kept 2/4", logged)))
})

# ---- alpha diversity: species rank, floor, rarefaction -----------------------------
alpha_cfg <- function(samples = c("S1", "S2", "S3", "S4"), ...) {
  make_proj(data.frame(sample = samples, grp = rep(c("A", "B"), length.out = length(samples))),
            alpha_diversity = list(source = "computed", rarefaction = FALSE, ...))
}

test_that("alpha richness counts a species once on a cumulative table", {
  skip_if_not_installed("vegan")
  reset_log()
  cfg <- alpha_cfg()
  cleaned <- list(noncontaminants = dplyr::bind_rows(lapply(c("S1", "S2", "S3", "S4"), cumulative)))
  div <- run_alpha_diversity(cleaned, cfg)
  expect_equal(div$richness, rep(1, 4))
  # v1.3 behaviour on request: all ranks
  cfg$taxa_filter <- list(rank = "all")
  expect_equal(run_alpha_diversity(cleaned, cfg)$richness, rep(4, 4))
})

test_that("alpha_diversity.species_rank_only is deprecated: logged; false keeps all ranks", {
  skip_if_not_installed("vegan")
  reset_log()
  cfg <- alpha_cfg(species_rank_only = FALSE)
  cleaned <- list(noncontaminants = dplyr::bind_rows(lapply(c("S1", "S2", "S3", "S4"), cumulative)))
  expect_equal(run_alpha_diversity(cleaned, cfg)$richness, rep(4, 4))
  expect_true(any(grepl("species_rank_only is deprecated", logged)))
})

test_that("changing filters.min_count_per_sample changes alpha and DA inputs", {
  skip_if_not_installed("vegan")
  nc <- tibble::tibble(sample = rep(c("S1", "S2", "S3", "S4"), each = 2),
                       name = rep(c("Escherichia coli", "Klebsiella pneumoniae"), 4),
                       tax_rank = "S", count = rep(c(100, 10), 4))
  cfg <- alpha_cfg()
  expect_equal(run_alpha_diversity(list(noncontaminants = nc), cfg)$richness, rep(2, 4))
  cfg$filters <- list(min_count_per_sample = 50)
  expect_equal(run_alpha_diversity(list(noncontaminants = nc), cfg)$richness, rep(1, 4))
  # taxa DA: default floor 5 keeps both taxa; a global floor of 50 drops one
  expect_equal(dplyr::n_distinct(da_taxa_matrix(list(noncontaminants = nc), list())$df$name), 2)
  expect_equal(dplyr::n_distinct(da_taxa_matrix(list(noncontaminants = nc),
                 list(filters = list(min_count_per_sample = 50)))$df$name), 1)
  # per-stage DA key overrides the global one
  expect_equal(dplyr::n_distinct(da_taxa_matrix(list(noncontaminants = nc),
                 list(filters = list(min_count_per_sample = 50),
                      differential_abundance = list(min_count_per_sample = 5)))$df$name), 2)
})

rare_mat <- function() {
  m <- rbind(S1 = c(40, 30, 20, 10), S2 = c(50, 50, 50, 50), S3 = c(5, 3, 0, 0))
  colnames(m) <- paste0("sp", 1:4)
  storage.mode(m) <- "integer"
  m
}

test_that("rarefied alpha is deterministic with the seed and excludes shallow samples", {
  skip_if_not_installed("vegan")
  m <- rare_mat()
  a <- alpha_rarefied_indices(m, 50, iterations = 10, seed = 1)
  b <- alpha_rarefied_indices(m, 50, iterations = 10, seed = 1)
  expect_equal(a$div, b$div)
  expect_equal(a$div$sample, c("S1", "S2"))     # S3 has 8 reads < 50
  expect_equal(a$excluded, "S3")
  expect_false(isTRUE(all.equal(a$div, alpha_rarefied_indices(m, 50, 10, seed = 2)$div)))
  # the caller's RNG state is untouched
  set.seed(7); x1 <- runif(1); set.seed(7); alpha_rarefied_indices(m, 50, 5, 1); x2 <- runif(1)
  expect_equal(x1, x2)
})

test_that("rarefy_depth 'min' uses the smallest sample depth", {
  skip_if_not_installed("vegan")
  m <- rare_mat()
  r <- alpha_rarefied_indices(m, "min", iterations = 5, seed = 1)
  expect_equal(r$depth, 8L)
  expect_equal(nrow(r$div), 3)
  expect_equal(r$excluded, character(0))
  expect_equal(r$div$richness[r$div$sample == "S3"], 2)    # S3 is not subsampled below its own depth
})

test_that("run_alpha_diversity writes alpha_diversity_rarefied.csv only when asked", {
  skip_if_not_installed("vegan")
  samples <- paste0("S", 1:6)
  nc <- dplyr::bind_rows(lapply(seq_along(samples), function(i)
    tibble::tibble(sample = samples[i], name = c("sp one", "sp two", "sp three"),
                   tax_rank = "S", count = c(60, 30, 10) * i)))
  cfg <- alpha_cfg(samples)
  run_alpha_diversity(list(noncontaminants = nc), cfg)
  ds <- file.path(cfg$project_root, "ds")
  expect_true(file.exists(file.path(ds, "alpha_diversity.csv")))
  expect_false(file.exists(file.path(ds, "alpha_diversity_rarefied.csv")))
  cfg$alpha_diversity$rarefy_depth <- "min"
  cfg$alpha_diversity$rarefy_iterations <- 5
  reset_log()
  run_alpha_diversity(list(noncontaminants = nc), cfg)
  rf <- file.path(ds, "alpha_diversity_rarefied.csv")
  expect_true(file.exists(rf))
  expect_equal(nrow(readr::read_csv(rf, show_col_types = FALSE)), 6)
  expect_true(any(grepl("rarefied to 100 reads", logged)))
  expect_true(file.exists(file.path(cfg$project_root, "figs", "alpha_diversity", "rarefied",
                                    "alpha_stats.txt")))
})

# ---- beta diversity: seeded PERMANOVA ---------------------------------------------
test_that("PERMANOVA / PERMDISP p-values are reproducible across runs", {
  skip_if_not_installed("vegan")
  samples <- paste0("S", 1:8)
  set.seed(42)
  nc <- dplyr::bind_rows(lapply(samples, function(s)
    tibble::tibble(sample = s, name = paste("Genus", c("alpha", "beta", "gamma", "delta")),
                   tax_rank = "S", count = rpois(4, 40) + 5)))
  cfg <- make_proj(data.frame(sample = samples, grp = rep(c("A", "B"), 4)))
  cfg$stats$permanova_permutations <- 199
  run_once <- function(seed) {
    reset_log()
    set.seed(seed)       # different ambient RNG state each run
    suppressWarnings(run_beta_diversity(list(noncontaminants = nc), cfg))
    grep("^PERMANOVA|^PERMDISP", logged, value = TRUE)
  }
  a <- run_once(1); b <- run_once(2)
  expect_true(length(a) >= 2)
  expect_equal(a, b)
})

# ---- taxonomy heatmap top-N (issue #8) --------------------------------------------
test_that("taxonomy top-N ranks by mean over all analysed samples", {
  samples <- paste0("S", 1:6)
  # "Rare spiker" is ~54% of one sample and absent elsewhere; "Common one" is
  # present in every sample at a modest share. Averaged over the samples where a
  # taxon exists the spiker wins; over all samples the common taxon does.
  pct <- dplyr::bind_rows(
    tibble::tibble(sample = samples, name = "Common one", pct = 10),
    tibble::tibble(sample = samples, name = "Other taxon", pct = 20),
    tibble::tibble(sample = "S1",    name = "Rare spiker", pct = 54))
  expect_equal(tx_top_taxa(pct, 2), c("Other taxon", "Common one"))
  expect_equal(tx_top_taxa(pct, 1), "Other taxon")
  present <- pct |> dplyr::group_by(name) |> dplyr::summarise(m = mean(pct))
  expect_equal(present$name[which.max(present$m)], "Rare spiker")   # the old ranking
})

test_that("run_taxonomy applies the shared floor and writes the heatmap", {
  skip_if_not_installed("pheatmap")
  samples <- paste0("S", 1:6)
  nc <- dplyr::bind_rows(
    tibble::tibble(sample = samples, name = "Common one", tax_rank = "S", count = 30),
    tibble::tibble(sample = samples, name = "Other taxon", tax_rank = "S", count = 70),
    tibble::tibble(sample = "S1", name = "Rare spiker", tax_rank = "S", count = 3))
  cfg <- make_proj(data.frame(sample = samples, grp = rep(c("A", "B"), 3)))
  reset_log()
  run_taxonomy(list(noncontaminants = nc), cfg)
  expect_true(any(grepl("^Taxonomy: rank S, floor >= 5 reads .*kept 12/13", logged)))
  expect_true(file.exists(file.path(cfg$project_root, "figs", "taxonomy", "taxa_heatmap.png")))
})
