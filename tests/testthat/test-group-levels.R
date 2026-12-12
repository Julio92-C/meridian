# Group levels may be any text (issues #1, #7): membership is keyed by index,
# file names come from unique slugs, summary columns cannot collide with
# per-group columns, cluster units are keyed by integer codes.
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
pipeline_log <- function(cfg, msg) invisible(NULL)
for (f in c("utils_names.R", "utils_cluster_perm.R", "utils_panel_io.R", "utils_shared_fraction.R",
            "04_shared_fraction.R"))
  source(file.path("..", "..", "R", f), local = TRUE)

# Groups of n samples; "common" in every sample, "pair12" in groups 1 and 2,
# "only3" in group 3, "sporadic" in all three at different depths.
make_long <- function(lv, n = 6L) {
  smp <- unlist(lapply(seq_along(lv), function(i) paste0("g", i, "_s", seq_len(n))))
  grp <- rep(lv, each = n); names(grp) <- smp
  mk <- function(name, s) tibble::tibble(sample = s, name = name, count = 50L)
  idx <- function(i, k) smp[(i - 1) * n + seq_len(k)]
  long <- dplyr::bind_rows(
    mk("common", smp), mk("pair12", c(idx(1, 4), idx(2, 4))),
    mk("only3", idx(3, 3)), mk("sporadic", c(idx(1, 1), idx(2, 5), idx(3, 2))))
  long$group <- grp[long$sample]; long$phylum <- "Pseudomonadota"
  list(long = long, group_n = stats::setNames(rep(n, length(lv)), lv), grp = grp)
}

run_sf <- function(lv) {
  d <- make_long(lv)
  tab <- sf_species_table(d$long, d$group_n, 3, 0.10)
  pw  <- sf_pairwise(tab, lv, 3, 0.10)
  pal <- stats::setNames(grDevices::hcl.colors(length(lv), "Dark 3"), lv)
  ws  <- tab$name[!is.na(tab$tier) & tab$tier == "widespread"]
  out <- tempfile("sf"); dir.create(out)
  sf_plot_prevalence_abundance(tab, lv, pal, ws, file.path(out, "pa.png"))
  sf_plot_pairwise(pw, lv, file.path(out, "pw.png"))
  sf_plot_upset(tab, lv, pal, file.path(out, "up.png"))
  sf_plot_tiers(tab, file.path(out, "ti.png"))
  sf_plot_widespread(tab[tab$name %in% ws, ], lv, pal, NULL, file.path(out, "ws.png"))
  lvl <- stats::setNames(rep(c("x", "y"), length.out = length(d$grp)), names(d$grp))
  link <- sf_linkage(d$long, lvl, ws, d$grp)
  sf_plot_linkage(link, "var", lv, pal, ws, file.path(out, "lk.png"))
  list(tab = tab, files = list.files(out), link = link, pal = pal)
}

test_that("shared_fraction runs end to end on age bands containing '+'", {
  r <- run_sf(c("18-49", "50-69", "70+"))
  expect_setequal(grep("[.]png$", r$files, value = TRUE), c("pa.png", "pw.png", "up.png", "ti.png", "ws.png", "lk.png"))
  expect_equal(r$tab$pattern[r$tab$name == "pair12"], "18-49 + 50-69")
  expect_equal(r$tab$category[r$tab$name == "only3"], "unique:70+")
  expect_equal(r$tab$pattern_key[r$tab$name == "pair12"], "110")
  cc <- sf_category_colours(r$tab$category, r$pal, r$tab$pattern_key)
  expect_equal(unname(cc[["unique:70+"]]), unname(r$pal[["70+"]]))
})

test_that("shared_fraction runs on levels with separators, symbols and spaces", {
  r <- run_sf(c("A+B", "A/B", "≥70"))
  expect_equal(r$tab$category[r$tab$name == "pair12"], "shared:A+B + A/B")
  expect_equal(sf_key_members(r$tab$pattern_key[r$tab$name == "pair12"]), c(TRUE, TRUE, FALSE))
  expect_equal(nrow(r$link$nodes), 6L)
  r2 <- run_sf(c(" x ", "a · b", "|"))
  expect_equal(nrow(r2$tab), 4L)
})

test_that("linkage nodes stay distinct when their labels would collide", {
  # group "a" + level "b . c" and group "a . b" + level "c" print alike
  lv <- c("a", "a · b")
  d <- make_long(lv, 2L)
  lvl <- stats::setNames(c("b · c", "b · c", "c", "c"), names(d$grp))
  k <- sf_linkage(d$long, lvl, "common", d$grp)
  expect_equal(nrow(k$nodes), 2L)
  lvl2 <- stats::setNames(c("b · c", "x", "c", "x"), names(d$grp))
  k2 <- sf_linkage(d$long, lvl2, "common", d$grp)
  expect_equal(nrow(k2$nodes), 4L)
  expect_equal(anyDuplicated(k2$nodes$node), 0L)
  expect_equal(sum(duplicated(k2$nodes$label)), 1L)   # same text, different nodes
})

test_that("name_slugs are unique, safe, reserved-aware and stable", {
  lv <- c("70+", "70-", "a b", "a_b", "overall", "≥65", "<65")
  s <- name_slugs(lv)
  expect_equal(anyDuplicated(tolower(s)), 0L)
  expect_true(all(grepl("^[A-Za-z0-9_]+$", s)))
  expect_true(all(nzchar(s)))
  expect_false("overall" %in% s)
  expect_equal(s, name_slugs(lv))
  expect_equal(s[1], "70_")             # first claimant keeps the plain slug
  expect_equal(s[2], "70__2")           # the "70-" collision is numbered
  expect_equal(name_slugs(c("A", "a")), c("A", "a_2"))   # case-insensitive file systems
  expect_equal(name_slugs(c("", "!!", "x")), c("x", "_", "x_2"))
  expect_equal(name_slugs(c("a", "a")), c("a", "a"))
  expect_equal(unname(level_slugs(c("18-49", "18_49"))), c("18-49", "18_49"))
  expect_equal(unname(level_slugs(c("overall", "x"))), c("overall_2", "x"))
})

test_that("pairwise DA files for colliding levels are all distinct and indexed", {
  lv <- c("70+", "70-", "a b", "a_b")
  pairs <- utils::combn(lv, 2, simplify = FALSE)
  cn <- name_slugs(vapply(pairs, function(p) paste(p, collapse = "_vs_"), character(1)),
                   reserved = character(0))
  expect_equal(anyDuplicated(cn), 0L)
  dir <- tempfile("da"); dir.create(dir)
  for (s in cn) writeLines(s, file.path(dir, paste0(s, ".tsv")))
  expect_equal(length(list.files(dir, pattern = "[.]tsv$")), length(pairs))
  file_index_write(dir, data.frame(kind = "pair", label = vapply(pairs, paste, "", collapse = " vs "),
                                   slug = cn, file = paste0(cn, ".tsv")))
  idx <- file_index_read(dir)
  expect_equal(nrow(idx), length(pairs))
  expect_equal(file_index_label(idx, "pair", file.path(dir, paste0(cn[3], ".tsv"))), "70+ vs a_b")
  # a re-run replaces the rows of its kind; other kinds stay
  file_index_write(dir, data.frame(kind = "glm_coef", label = "g70+", slug = "g70_", file = "candidates_g70_.csv"))
  file_index_write(dir, data.frame(kind = "pair", label = "p vs q", slug = "p_vs_q", file = "p_vs_q.tsv"))
  expect_equal(sort(unique(file_index_read(dir)$kind)), c("glm_coef", "pair"))
  expect_equal(sum(file_index_read(dir)$kind == "pair"), 1L)
  expect_equal(file_index_slug(NULL, "chord", "70+", c("70+", "70-")), "70_")
})

test_that("a group named 'all' or 'groups' does not clobber summary columns", {
  lv <- c("all", "groups", "n_x")
  d <- make_long(lv)
  tab <- sf_species_table(d$long, d$group_n, 3, 0.10)
  expect_true(all(c("n_all", "prev_all", "abund_all", "n_groups", "prev_groups", "abund_groups") %in% colnames(tab)))
  expect_true(all(c("groups_present", "all_prev", "all_abund") %in% colnames(tab)))
  expect_equal(anyDuplicated(colnames(tab)), 0L)
  r <- tab[tab$name == "only3", ]
  expect_equal(r$prev_all, 0)                 # group "all": no sample of it carries the species
  expect_equal(r$prev_n_x, 0.5)
  expect_equal(r$all_prev, 3 / 18)
  expect_equal(r$groups_present, 1)
})

test_that("cluster units stay unique when cluster and group contain '|'", {
  mat <- matrix(1:16, nrow = 2, dimnames = list(c("t1", "t2"), paste0("s", 1:8)))
  # (cluster "a|b", group "c") and (cluster "a", group "b|c") both print "a|b|c";
  # both clusters have two groups, so the design is "within".
  meta <- data.frame(sid = paste0("s", 1:8),
                     grp = c("c", "b|c", "c", "b|c", "c", "b|c", "b|c", "c"),
                     pat = rep(c("a|b", "a"), 4),
                     stringsAsFactors = FALSE)
  pool <- cluster_pool_counts(mat, meta, "sid", "grp", "pat")
  expect_equal(pool$design, "within")
  expect_equal(anyDuplicated(colnames(pool$mat)), 0L)
  expect_equal(anyDuplicated(pool$meta[c("grp", "pat")]), 0L)
  expect_equal(ncol(pool$mat), nrow(unique(meta[c("grp", "pat")])))
  expect_equal(sum(pool$mat), sum(mat))
})

test_that("group levels: blank values are rejected, everything else passes", {
  cfg <- list(metadata = list(group_cols = list("g")))
  ok <- data.frame(g = c("70+", "A/B", " x ", "≥70", "|", NA))
  expect_true(validate_group_levels(ok, cfg))
  expect_error(validate_group_levels(data.frame(g = c("a", "")), cfg), "empty or blank")
  expect_error(validate_group_levels(data.frame(g = c("a", "  ")), cfg), "'g'")
})
