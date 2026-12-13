# utils_taxa.R — Generic taxonomic-name helpers shared across plotting stages.
#
# clean_taxa_names(df, cfg) takes a long-form taxa table (must contain a
# character `name` column) and returns the same data frame with:
#   1. higher-level clade-group rows dropped (regex blacklist),
#   2. non-species rows dropped (binomial-only filter),
#   3. NCBI provisional-placement brackets stripped from `name`,
#   4. genus abbreviated to its first letter (`Genus species ...` -> `G. species ...`),
#   5. names exceeding a length cap truncated to their first N words.
#
# All behaviour is driven by `cfg$taxa_display` with built-in defaults so the
# helper is usable on any project without explicit config. Per-project
# overrides go in the YAML, e.g.:
#
#   taxa_display:
#     species_only: true
#     drop_patterns:
#       - "Terrabacteria group"
#       - "FCB group"
#     abbreviate_genus: true
#     max_name_len: 30
#     truncate_to_words: 2

clean_taxa_names <- function(df, cfg = NULL) {
  if (!is.data.frame(df)) {
    stop("clean_taxa_names: `df` must be a data frame")
  }
  if (!"name" %in% colnames(df)) {
    stop("clean_taxa_names: `df` must have a `name` column")
  }

  td <- cfg$taxa_display %||% list()
  species_only      <- td$species_only      %||% TRUE
  abbreviate_genus  <- td$abbreviate_genus  %||% TRUE
  max_name_len      <- td$max_name_len      %||% 30
  truncate_to_words <- td$truncate_to_words %||% 2
  drop_patterns     <- td$drop_patterns     %||% c(
    # NCBI rollup suffixes — informal labels above species rank.
    # Catches "X group", "X clade", "X complex", "X section", "X subgroup",
    # "X serogroup", "X cluster" at end of name (e.g. "Terrabacteria group",
    # "Treponema group", "Mycobacterium tuberculosis complex"). End-anchored
    # so valid species containing these words mid-name are not affected.
    " (group|clade|complex|section|subgroup|serogroup|cluster)$",
    # Non-species placeholder labels that pass the binomial word count
    # filter but are not real species (uncultured isolates, environmental
    # samples, "X bacterium" / "X archaeon" generic names).
    "\\buncultured\\b",
    "\\bunidentified\\b",
    "\\bmetagenome\\b",
    "\\benvironmental\\b",
    "\\bbacterium\\b",
    "\\barchaeon\\b",
    "\\beukaryote\\b",
    "\\bfungus\\b"
  )

  out <- df
  out$name <- as.character(out$name)

  if (length(drop_patterns) > 0) {
    pattern <- paste(drop_patterns, collapse = "|")
    # perl = TRUE so \b word boundaries in default placeholder patterns work.
    out <- out[!grepl(pattern, out$name, perl = TRUE), , drop = FALSE]
  }

  if (isTRUE(species_only)) {
    word_count <- vapply(strsplit(out$name, "\\s+"), length, integer(1))
    out <- out[word_count > 1, , drop = FALSE]
  }

  # Strip NCBI provisional-placement brackets so "[Clostridium] x" abbreviates
  # to "C. x" via the generic rule below, rather than needing per-name cases.
  out$name <- gsub("\\[|\\]", "", out$name)

  if (isTRUE(abbreviate_genus)) {
    full <- out$name
    abbr <- sub("^(\\w)\\w+\\s+(\\w+)", "\\1. \\2", full)
    # Different taxa that share an abbreviation (Acinetobacter soli and
    # Agromyces soli -> "A. soli") would be merged downstream; keep their full
    # genus so every stage still counts them as separate taxa.
    n_full <- vapply(split(full, abbr), function(x) length(unique(x)), integer(1))
    clash <- names(n_full)[n_full > 1]
    out$name <- ifelse(abbr %in% clash, full, abbr)
    substr(out$name, 1, 1) <- toupper(substr(out$name, 1, 1))
  }

  long_idx <- nchar(out$name) > max_name_len
  if (any(long_idx)) {
    trunc_pat <- sprintf("^((?:\\S+\\s+){%d}).*$", truncate_to_words)
    pre  <- out$name
    cand <- pre
    cand[long_idx] <- trimws(sub(trunc_pat, "\\1", pre[long_idx]))
    # As for abbreviations: a shortened name that two different taxa would
    # share ("Candidatus Saccharibacteria oral taxon TM7x" / "... TM7y", or a
    # long name shortening onto an existing one) is not shortened, so the
    # taxa are not merged downstream.
    n_src <- vapply(split(pre, cand), function(x) length(unique(x)), integer(1))
    clash <- names(n_src)[n_src > 1]
    out$name <- ifelse(long_idx & cand %in% clash, pre, cand)
  }

  out
}

# community_ranks(cfg) — the Kraken2 rank codes the community stages keep.
# `taxa_filter.rank` unset -> "S" (species; v1.4.0 default). `all` (or a list
# containing "all") -> NULL = no rank filter (the v1.3 behaviour). Any other
# list is returned as the set of rank codes to keep.
community_ranks <- function(cfg) {
  rk <- cfg$taxa_filter$rank
  if (is.null(rk)) return("S")
  rk <- trimws(as.character(unlist(rk)))
  if (length(rk) == 0 || any(tolower(rk) == "all")) return(NULL)
  rk
}

# community_rank_filter(df, cfg, stage) — the rank step of community_filter().
# Strict: keeps only rows whose Kraken2 rank is in community_ranks(cfg); rows of
# unknown rank (NA / blank: taxids missing from the Kraken2 lookup, e.g. new NCBI
# kingdom-level nodes) are dropped, because their cumulative clade counts would
# otherwise form one large fake "NA" taxon. Logs rows and reads dropped for
# unknown rank. No-op under `all`; no tax_rank column -> unfiltered (logged).
community_rank_filter <- function(df, cfg, stage = "Taxa") {
  ranks <- community_ranks(cfg)
  if (is.null(ranks) || is.null(df) || nrow(df) == 0) return(df)
  if (!"tax_rank" %in% colnames(df)) {
    pipeline_log(cfg, sprintf("%s: no tax_rank column — rank filter not applied", stage))
    return(df)
  }
  n0 <- nrow(df)
  rk <- trimws(as.character(df$tax_rank))
  unknown <- is.na(rk) | !nzchar(rk)
  cnt <- if ("count" %in% colnames(df)) df$count else rep(0, n0)
  u_reads <- sum(cnt[unknown], na.rm = TRUE)
  df <- df[!unknown & rk %in% ranks, , drop = FALSE]
  pipeline_log(cfg, sprintf(
    "%s: rank filter %s kept %d/%d rows; dropped %d rows (%s reads) with unknown rank",
    stage, paste(ranks, collapse = ","), nrow(df), n0, sum(unknown), format(u_reads)))
  df
}

# community_filter(df, cfg, stage) — rank (and optional sample-depth) filters
# for the taxa stages (R/04 taxonomy, shared fraction, R/05 relative abundance,
# R/06 alpha, R/07 beta, R/08 taxa DA). Gene-based stages do not call it.
# Applied to a long-form (sample, name, count[, tax_rank]) table. The count
# column is the Re-centrifuge cumulative clade count, so without a rank filter
# a read counted at a species is counted again at its genus, family ... rows.
#   taxa_filter.rank             Kraken2 rank codes to keep. Default ["S"]
#                                (species). `all` keeps every rank. Uses the
#                                real `tax_rank` column from R/02, so strain /
#                                subspecies rows (S1, S2) are not double-counted
#                                against their species and two-word higher ranks
#                                ("Candidatus Saccharibacteria") do not leak in.
#                                Strict: rows of UNKNOWN rank (NA / blank) are
#                                dropped and counted in the log. No tax_rank
#                                column: nothing is filtered (logged).
#   taxa_filter.min_sample_reads drop samples whose summed reads at that rank,
#                                over taxa at or above the count floor
#                                (filters.min_count_per_sample), fall below N.
#                                Near-empty samples otherwise appear as
#                                100%-one-taxon profiles.
community_filter <- function(df, cfg, stage = "Taxa") {
  if (is.null(df) || nrow(df) == 0) return(df)
  tf <- cfg$taxa_filter

  df <- community_rank_filter(df, cfg, stage)

  min_reads <- tf$min_sample_reads
  if (!is.null(min_reads) && min_reads > 0) {
    floor_n <- cfg$filters$min_count_per_sample %||% 5
    depth <- df |>
      dplyr::filter(.data$count >= floor_n) |>
      dplyr::group_by(.data$sample) |>
      dplyr::summarise(n = sum(.data$count), .groups = "drop")
    keep <- depth$sample[depth$n >= min_reads]
    drop <- setdiff(unique(df$sample), keep)
    if (length(drop) > 0) {
      pipeline_log(cfg, sprintf(
        "%s: dropped %d sample(s) with < %s reads (taxa_filter.min_sample_reads): %s",
        stage, length(drop), min_reads, paste(sort(drop), collapse = ", ")))
    }
    df <- df[df$sample %in% keep, , drop = FALSE]
  }
  df
}

# community_floor_n(cfg, stage_key) — the floor N and where it came from.
community_floor_n <- function(cfg, stage_key) {
  for (k in stage_key) {
    v <- cfg[[k]]$min_count_per_sample
    if (!is.null(v)) return(list(n = v, src = paste0(k, ".min_count_per_sample")))
  }
  v <- cfg$filters$min_count_per_sample
  if (!is.null(v)) return(list(n = v, src = "filters.min_count_per_sample"))
  list(n = 5, src = "default")
}

# community_floor(df, cfg, stage_key, stage_label) — the one per-(taxon, sample)
# count floor shared by every community stage: keep rows with count >= N, i.e.
# "at least N reads in that sample". N is `<stage_key>.min_count_per_sample`
# when set, else `filters.min_count_per_sample`, else 5. `stage_key` may be a
# vector of keys tried in order (shared fraction / taxa tree also honour the
# older `taxonomy.min_count_per_sample`). Logs one line per stage. Rows with an
# NA count are dropped.
community_floor <- function(df, cfg, stage_key, stage_label = stage_key) {
  fl <- community_floor_n(cfg, stage_key)
  n <- fl$n
  src <- fl$src
  n0 <- nrow(df)
  df <- df[!is.na(df$count) & df$count >= n, , drop = FALSE]
  ranks <- community_ranks(cfg)
  pipeline_log(cfg, sprintf("%s: rank %s, floor >= %s reads (from %s); kept %d/%d rows",
                            stage_label, if (is.null(ranks)) "all" else paste(ranks, collapse = ","),
                            format(n), src, nrow(df), n0))
  df
}
