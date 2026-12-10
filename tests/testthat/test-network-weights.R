# Issue #3: cleaned$merged repeats a taxon's Bracken sampleCount once per gene
# hit. The sample -> taxon edge weight and the sample-cluster matrix must use
# that count once per (sample, taxon), not count x number of gene rows.
suppressPackageStartupMessages({ library(dplyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
pipeline_log <- function(cfg, msg) invisible(NULL)
source(file.path("..", "..", "R", "12_network.R"), local = TRUE)

# taxon A carries 3 genes in s1 (count 100); taxon B carries 1 gene (count 40)
merged_toy <- function() {
  tibble::tibble(
    sample      = c("s1", "s1", "s1", "s1", "s2", "s2", "s2"),
    name        = c("A", "A", "A", "B", "A", "B", "B"),
    GENE        = c("g1", "g2", "g3", "g1", "g1", "g1", "g2"),
    sampleCount = c(100, 100, 100, 40, 10, 60, 60)
  )
}

test_that(".network_sample_clusters counts each taxon once per sample", {
  skip_if_not_installed("vegan")
  # s3 mirrors s1 and s4 mirrors s2 but each carries one gene per taxon.
  # With per-gene-row sums s1 would read A = 300, B = 40 and no longer match
  # s3 (A = 100, B = 40); counted once they are identical profiles.
  df <- bind_rows(
    merged_toy(),
    tibble::tibble(sample = "s3", name = c("A", "B"), GENE = c("g1", "g1"),
                   sampleCount = c(100, 40)),
    tibble::tibble(sample = "s4", name = c("A", "B"), GENE = c("g1", "g1"),
                   sampleCount = c(10, 60))
  )
  cl <- .network_sample_clusters(df, k = 2, method = "average")
  expect_equal(unname(cl[["s1"]]), unname(cl[["s3"]]))
  expect_equal(unname(cl[["s2"]]), unname(cl[["s4"]]))
  expect_false(cl[["s1"]] == cl[["s2"]])
})

test_that("sample-taxon edge weight is the Bracken count once, not per gene", {
  e_st <- .network_sample_taxon_edges(merged_toy())
  expect_equal(e_st$weight[e_st$from == "s1" & e_st$to == "A"], 100)
  expect_equal(e_st$weight[e_st$from == "s1" & e_st$to == "B"], 40)
  expect_equal(e_st$weight[e_st$from == "s2" & e_st$to == "B"], 60)
})
