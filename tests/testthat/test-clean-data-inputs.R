# Tests for the R/02 input-cleaning fixes: dotted Re-centrifuge sample names,
# absent-control handling, Abricate de-duplication, taxid fixes vs the Bracken
# merge, and the anchored taxon-name filter. All inputs are synthetic.
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
`%||%` <- function(a, b) if (is.null(a)) b else a
R_DIR <- file.path("..", "..", "R")
source(file.path(R_DIR, "02_clean_data.R"))

logged <- character(0)
pipeline_log <<- function(cfg, msg) logged <<- c(logged, msg)

# Taxa: a species whose name merely contains the filtered words, plus the rows
# that must go. taxid 4 is renamed by taxid_fixes.
kraken2 <- data.frame(
  taxid    = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11),
  name     = c("root", "Bacteria", "unclassified Bacteria", "Old name",
               "Rootia bacteria", "Bacteria bacterium X", "Candidatus unclassified_sp",
               "Homo sapiens", "cellular organisms", "Foo environmental samples",
               "unclassified"),
  lvl_type = c("R", "D", "S", "S", "S", "S", "S", "S", "R1", "S", "U"),
  stringsAsFactors = FALSE
)

# Re-centrifuge layout: header row with each sample repeated 3x (cnt/una/sco),
# two preamble rows, then one row per taxid.
make_rcf <- function(samples, counts) {
  hdr <- c("Samples", rep(paste0("Kraken_outputs/", samples), each = 3), "Details", "Details")
  body <- lapply(seq_len(nrow(counts)), function(i) {
    c(counts$taxid[i], as.vector(rbind(unlist(counts[i, samples]), 0, 0)), "", "")
  })
  m <- rbind(c("Stats", rep(c("cnt", "una", "sco"), length(samples)), "", ""),
             c("ID", rep("x", 3 * length(samples)), "", ""),
             do.call(rbind, body))
  out <- as.data.frame(m, stringsAsFactors = FALSE)
  names(out) <- hdr
  out
}

make_inputs <- function(samples, abricate, taxid_fixes = NULL, bracken = TRUE,
                        counts = NULL) {
  if (is.null(counts)) {
    counts <- data.frame(taxid = kraken2$taxid)
    for (s in samples) counts[[s]] <- 100
  }
  meta <- data.frame(sample = samples)
  inputs <- list(abricate = abricate, kraken2 = kraken2,
                 recentrifuge = make_rcf(samples, counts), metadata = meta,
                 taxid_fixes = taxid_fixes)
  if (bracken) {
    b <- data.frame(taxid = kraken2$taxid, name = kraken2$name)
    for (s in samples) b[[s]] <- 50
    inputs$bracken <- b
  }
  inputs
}

make_cfg <- function(controls = NULL, upstream = NULL) {
  root <- tempfile("clean_proj_"); dir.create(root)
  list(project_root = root, outputs = list(datasets_dir = "ds"),
       metadata = list(sample_id_col = "sample", controls = controls,
                       controls_upstream_subtracted = upstream))
}

abri <- function(file, taxid, seq = "contig_1", start = 1, end = 100,
                 db = "card", gene = "g1") {
  data.frame(`#FILE` = paste0(file, "_kraken2ID_PFP.fasta"),
             SEQUENCE = sprintf("%s_kraken:taxid|%d", seq, taxid),
             START = start, END = end, DATABASE = db, GENE = gene,
             check.names = FALSE, stringsAsFactors = FALSE)
}

test_that("dotted sample names survive and match the Abricate sample names", {
  smp <- c("S1.2", "S1.3")
  ab  <- rbind(abri("S1.2", 5), abri("S1.3", 5))
  res <- clean_data(make_inputs(smp, ab), make_cfg())
  expect_setequal(unique(res$noncontaminants$sample), smp)
  expect_setequal(res$abri_kraken2$sample, smp)
  expect_setequal(res$merged$sample, smp)
})

test_that("two Re-centrifuge columns mapping to one sample name is an error", {
  inp <- make_inputs(c("A", "B"), abri("A", 5))
  names(inp$recentrifuge)[names(inp$recentrifuge) == "Kraken_outputs/B"] <- "other_dir/A"
  expect_error(clean_data(inp, make_cfg()), "same sample name.*A")
})

test_that("controls all absent from Re-centrifuge is an error unless declared upstream", {
  inp <- make_inputs(c("S1", "S2"), abri("S1", 5))
  expect_error(clean_data(inp, make_cfg(controls = c("NC.1"))),
               "controls_upstream_subtracted")
  logged <<- character(0)
  res <- clean_data(inp, make_cfg(controls = c("NC.1"), upstream = TRUE))
  expect_true(any(grepl("controls_upstream_subtracted is true", logged)))
  expect_true(nrow(res$noncontaminants) > 0)
})

test_that("a partial control mismatch is still an error, even with the upstream flag", {
  smp <- c("S1", "NC1")
  inp <- make_inputs(smp, abri("S1", 5))
  expect_error(clean_data(inp, make_cfg(controls = c("NC1", "NC9"), upstream = TRUE)),
               "NC9")
})

test_that("a dotted control name matches and is subtracted", {
  smp <- c("S1", "NC.1")
  counts <- data.frame(taxid = kraken2$taxid, S1 = 100, NC.1 = 10)
  counts$NC.1[counts$taxid == 5] <- 500          # control exceeds the sample
  res <- clean_data(make_inputs(smp, abri("S1", 5), counts = counts),
                    make_cfg(controls = "NC.1"))
  expect_false("5" %in% res$noncontaminants$taxid[res$noncontaminants$sample == "S1"])
  expect_true("6" %in% res$noncontaminants$taxid[res$noncontaminants$sample == "S1"])
})

test_that("identical contig coordinates in two samples are both kept; databases too", {
  smp <- c("S1", "S2")
  ab <- rbind(abri("S1", 5), abri("S2", 5),              # same contig/coords, 2 samples
              abri("S1", 5, db = "ncbi"),                # same coords, other database
              abri("S1", 5, gene = "g2"))                # same locus, tied gene name
  res <- clean_data(make_inputs(smp, ab), make_cfg())
  expect_equal(nrow(res$abri_kraken2), 3)
  expect_equal(sum(res$abri_kraken2$sample == "S1"), 2)
  expect_setequal(res$abri_kraken2$DATABASE[res$abri_kraken2$sample == "S1"],
                  c("card", "ncbi"))
})

test_that("a taxid-fixed taxon stays in merged under its fixed name", {
  fixes <- data.frame(taxid = 4, name = "Fixed name")
  res <- clean_data(make_inputs(c("S1", "S2"), abri("S1", 4), taxid_fixes = fixes), make_cfg())
  expect_equal(res$abri_kraken2$name, "Fixed name")
  expect_equal(nrow(res$merged), 1)
  expect_equal(res$merged$name, "Fixed name")
})

test_that("names containing filtered words are kept; the intended rows are removed", {
  expect_equal(
    is_non_taxon(c("root", "Homo sapiens", "cellular organisms", "Bacteria", "unclassified",
                   "environmental samples", "unclassified Bacteria",
                   "Foo environmental samples",
                   "Rootia bacteria", "Bacteria bacterium X", "Candidatus unclassified_sp",
                   "Escherichia coli")),
    c(rep(TRUE, 8), rep(FALSE, 4)))
  smp <- c("S1", "S2")
  logged <<- character(0)
  res <- clean_data(make_inputs(smp, abri("S1", 5)), make_cfg())
  expect_setequal(res$noncontaminants$name,
                  c("Old name", "Rootia bacteria", "Bacteria bacterium X",
                    "Candidatus unclassified_sp"))
  expect_true(any(grepl("Name filter [(]Re-centrifuge[)].*root x2", logged)))
})

test_that("file extensions are stripped once; names without one are unchanged", {
  smp <- c("S1.2", "S3", "S4.1")
  inp <- make_inputs(smp, rbind(abri("S1.2", 5), abri("S3", 5), abri("S4.1", 5)))
  nm <- names(inp$recentrifuge)
  nm[nm == "Kraken_outputs/S1.2"] <- "kraken/S1.2.rcf"
  nm[nm == "Kraken_outputs/S3"]   <- "kraken/S3.rcf"
  nm[nm == "Kraken_outputs/S4.1"] <- "kraken/S4.1"
  names(inp$recentrifuge) <- nm
  res <- clean_data(inp, make_cfg())
  expect_setequal(unique(res$noncontaminants$sample), smp)
  expect_setequal(res$merged$sample, smp)
})
