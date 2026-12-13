# MERIDIAN 1.4.1

Correctness fixes from the v1.3.1 code review (#13) and run provenance (#15).
**Some reported numbers change:** DA mean ± SE, the shared-fraction linkage
p-values, the DA dot-plot significance, and any taxa that long-name shortening
used to merge. The tests themselves (ALDEx2, Kruskal–Wallis, PERMANOVA) are
unchanged on data without the edge cases below.

## Statistics

- DA: the raw mean ± SE per group (`merged_pairwise_with_overall.tsv`) counts
  analysed samples where the feature is absent as 0, as in the matrix ALDEx2
  tests. Before, it averaged over the samples that had the feature.
- DA dot plot: one test per pair (Wilcoxon, else Welch: the same choice as the
  candidate CSVs) and one `stats.padjust_method` adjustment over every pair it
  shows. Before, a feature counted as significant if either test passed, and p
  was adjusted within each pair only.
- DA candidate CSVs: when no feature passes the effect and overlap thresholds,
  the top features by |effect| are still listed, now with
  `passes_thresholds = FALSE` (new column; `TRUE` for real candidates).
- Shared-fraction linkage: samples without a level of the linkage variable stay
  out of the permutation (they are out of the observed linkage), so the null is
  built on the same samples. Per-edge p is BH-adjusted over the variable's edges
  (new column `p_adj` in `shared_fraction_linkage_edges.csv`). The seed no
  longer resets the session's random stream.
- Alpha diversity and relative abundance: samples whose metadata has no level
  (NA or blank) for the group column are left out and counted in the log,
  instead of forming an "NA" group. A Kruskal–Wallis failure is logged.
- Relative abundance: "shared by all groups" counts every group with analysed
  samples, also one the count floor emptied (then no species is shared by all).

## Robustness

- Metadata is read in one place (`read_metadata()`): the sample ID, group and
  random-effect columns are text, never type-guessed (an ID such as `001` stays
  `001`).
- Group column names that are not syntactic R names (`Age band`,
  `Immunodeficiency-diagnosis`) work in every test, PERMANOVA and facet
  (`group_formula()`).
- Long taxon names are not shortened when the short form would merge two taxa
  (as abbreviation already did).
- Shared-fraction axis labels stay unique when two species shorten alike.
- Shared fraction and taxa tree skip with a log line, instead of failing, when
  the count floor or `exclude_genera` leaves no species or too few tree tips.
- `inputs.recentrifuge_csv` must match exactly one file (a glob matching several
  is an error listing them); a configured `inputs.bracken_report` that cannot be
  read is an error (no report configured: skipped, as before).
- Manifest paths: the project root is matched literally, not as a regex.

## Provenance (#15)

- `manifest.json` (`manifest_version` 1.4): `pipeline.version` is the MERIDIAN
  release (`MERIDIAN_VERSION`, now set in `R/00_setup.R`), also in the
  container, which has no `.git`; `pipeline.commit` is the git short SHA of a
  checkout; `pipeline.image` is the image reference (set by CI through
  `MERIDIAN_IMAGE`). `name` and `repo` name MERIDIAN and
  github.com/Julio92-C/meridian.
- A test keeps `MERIDIAN_VERSION`, NEWS.md and the README badge in step.

Infrastructure items from the review (image provenance and signing, repository
rules, `meridian.sh` portability, config schema validation) moved to #16
(v1.5.0).


# MERIDIAN 1.4.0

**Results change for existing configs.** The community stages now run at
species rank with one count floor by default, several gene-stage statistics are
corrected, and some output file and column names change. To reproduce v1.3
community results set `taxa_filter.rank: all` and the old per-stage floors.
Design: docs/superpowers/specs/2026-12-10-v1.4.0-community-defaults-design.md.

## Community stages (#2, #8, #9)

- Species rank by default. `cleaned$noncontaminants` holds Re-centrifuge
  cumulative clade counts (a read assigned to a species is also counted at its
  genus, family ... root). Taxonomy, shared fraction, taxa tree, relative
  abundance, alpha diversity, beta diversity, taxa DA and the genus heatmap now
  keep rank `S` only (`taxa_filter.rank`, default `["S"]`; `all` opts out).
  Before, alpha richness counted clade rows and Shannon/Simpson counted reads
  several times. Rows of unknown rank (taxids missing from the Kraken2
  taxonomy, e.g. new NCBI kingdom-level nodes, which carry near-total clade
  counts) are dropped and logged with their read count.
- One floor rule: `<stage>.min_count_per_sample` overrides
  `filters.min_count_per_sample`, default 5, and every community stage keeps
  `count >= N` (relative abundance, beta, alpha and DA used `>`; alpha had no
  floor and DA 0). A floor sensitivity run now changes alpha diversity and DA.
- Opt-in rarefied alpha diversity: `alpha_diversity.rarefy_depth` (an integer or
  `"min"`) and `rarefy_iterations` (default 100), seeded; writes
  `alpha_diversity_rarefied.csv` and figures under `alpha_diversity/rarefied/`.
- Alpha diversity from a precomputed CSV logs a warning: those indices are not
  rank-filtered or floored (`alpha_diversity.source: computed` applies the
  defaults). `alpha_diversity.species_rank_only` is deprecated.
- Default (non-cluster) PERMANOVA and PERMDISP are seeded, so p-values are
  reproducible.
- Taxonomy and genus heatmaps rank the top-N by mean over all analysed samples
  (absences count as zero).

## Gene stages and network (#3, #4)

- TPM is normalised per (sample, database); ARG, VF and replicon TPM no longer
  dilute each other. A GENE name present in two databases stays separate.
- Gene-stage alpha diversity includes analysed samples with no hits
  (richness 0); the resistome organism deep-dive fills zeros too.
- Abundance-violin tests use one value per sample (mean log(TPM + 1) over its
  gene hits) instead of treating gene hits as independent.
- Network: each taxon's Bracken count enters sample→taxon edges, sample
  clusters and the Sankey rankings once per sample (it was multiplied by the
  number of gene hits). Manifest and report text describe a co-occurrence
  network (there is no correlation); the report's 0.3 edge-weight filter is
  removed.
- Fix: violin plots with a significant pair no longer fail with
  "Column <group> not found" (bracket layer inherited `fill`).

## Inputs (#5)

- Sample names keep their dots (`S1.2` was cut to `S1`); only the path prefix
  and a known file extension (`.rcf`, `.kreport`, ...) are stripped, and
  colliding names stop the run.
- Declared controls that are all absent from the Re-centrifuge table are an
  error unless `metadata.controls_upstream_subtracted: true`.
- ABRicate hits are de-duplicated per sample and database; `taxid_fixes` no
  longer drop taxa from the Bracken join (now on sample and taxid); the
  non-taxon name filter is exact/anchored instead of a substring match, and
  every removal is logged.

## Group levels and file names (#1, #7)

- Any group level works in every stage, including `+`, `/`, `|`, spaces and
  non-ASCII (e.g. `70+`, `≥70`). Code never parses display labels.
- Output file names from group levels are unique (`_2`, `_3` on collision;
  `overall` reserved for network files) and listed in
  `Datasets/<stage>/file_index.csv`, which the report and panels read.
- `shared_fraction_species.csv`: `n_groups` → `groups_present`, `prev_all` →
  `all_prev`, `abund_all` → `all_abund`; new `pattern_key`; pattern text uses
  " + ". Linkage edges gain `from_id` / `to_id`.
- Group values that are empty or blank stop the run at load.

## Differential abundance (#11)

- New `differential_abundance.paired` (default `false`, unchanged results). With
  `true`, a within-patient design with exactly two groups is tested paired:
  pooled patient × group units are ordered by patient, patients missing a group
  are dropped (logged), and at least 3 pairs are required. Each comparison logs
  whether it was paired. ALDEx2's `aldex()` does not pass `paired.test` to its
  t-test step (it is hard-coded `FALSE` in ALDEx2 1.42.0), so the paired path
  calls `aldex.clr` / `aldex.ttest` / `aldex.effect` directly.
- A glm `design:` with extra variables now works in patient-aware mode: each
  design variable is carried into the pooled metadata when constant within a
  unit, otherwise the run stops naming the variable.

## Report, outputs, container (#6, #12)

- The report renders from a temporary copy of `templates/` (works on a
  read-only image); a failed Quarto render is now a stage error (it used to
  pass silently and could ship a stale report).
- Each stage clears its own output folders at start, and the report, manifest,
  DAA tree, virulome and network read only outputs of stages that ran in this
  run.
- Repo: study projects under `projects/` are ignored unless allow-listed; the
  image contains only the demo project. Public project configs use
  `project_root: "<local>/..."`: run them with `MERIDIAN_PROJECT_ROOT` or a
  local copy (README).
- Container: GitHub Actions pinned by commit SHA, push job alone holds
  `packages: write`; base image pinned by digest; Quarto `.deb` checked by
  sha256.

## Tests and CI (#10)

- CI runs the testthat suite and an end-to-end run of the
  `tests/fixtures/chicken_batch1` fixture (read-only image, report render
  included; no stage errors, report > 1 MB, manifest written) inside the built
  image on every push and pull request; a `v*` tag pushes an image only after
  both pass. testthat 3.3.2 is installed in a test-only image layer.
- Golden-value tests on the fixture guard species-rank richness and Shannon,
  PERMANOVA R², the species count after the floor, TPM per database and the
  per-sample violin test. `scripts/run_tests.R` runs the suite locally.


# MERIDIAN 1.3.1

- Fix (`shared_fraction`): the stage keeps species-rank rows only (as R/05), so
  strain / subspecies rows (kraken2 S1, S2, ...) are no longer counted as extra
  species next to their own species. Their display labels collapsed onto the
  species name and the widespread figure failed with "factor level is
  duplicated" (seen on a 137-sample lung cohort). Test:
  tests/testthat/test-shared-fraction-rank.R.
- Fix (`network`): the chord diagram's gap between sectors shrinks with the
  number of sectors (2 degrees up to 60 sectors, at most a third of the circle
  in total). A fixed 2 degrees failed in circlize ("gap.degree is too large")
  above ~180 sectors, e.g. 55 samples + 89 taxa + 97 genes + 16 classes. Test:
  tests/testthat/test-network-chord-gap.R.

# MERIDIAN 1.3.0

- New stage `shared_fraction` (R/04_shared_fraction.R, helpers in
  R/utils_shared_fraction.R) for any number of groups: per-species prevalence and
  mean abundance per group, membership pattern (unique / shared by some / shared
  by all), and prevalence tiers for shared species (widespread: at least
  `widespread_min_samples` samples and `widespread_min_prev` prevalence in every
  group of its pattern, default 3 and 10%; recurrent; sporadic). Outputs a
  pairwise view of every pair of groups, the genes (ARG/VF/MGE) on reads of the
  widespread species with a low-support flag, an UpSet-style membership plot (no
  5-group limit), a top-N heatmap, and linkage maps between the levels of any
  metadata variable (`linkage_vars`, numeric variables binned into quantiles,
  optional permutation test).
- New stage `taxa_tree` (R/04_taxa_tree.R): circular taxonomic tree (NCBI lineage,
  not evolutionary distance) of the most abundant and widespread shared species,
  with group membership, abundance, prevalence rings per group and element
  carriage. Tips need at least `taxa_tree.min_samples` detections (default 2).
  Uses igraph + ggraph (no new dependencies).
- New stage `daa_tree` (R/08_daa_tree.R, runs after `differential_abundance`):
  the same lineage tree for the top `daa_tree.top_n` ALDEx2 taxa per group pair
  (default 30, ranked by |effect|): tips coloured by the group in which the
  taxon is more abundant, sized by |effect|, significant taxa (wi.eBH, or
  we.eBH where Wilcoxon was dropped, < alpha) ringed in red; outer ring shows
  direction. `daa_tree.balance` (default true) takes top_n/2 per direction so
  both groups appear; widespread shared species (from `shared_fraction`) are
  marked with a black triangle. `daa_tree.min_effect` replaces the top-N rule
  with an effect-size cutoff (all taxa with |effect| >= min_effect, capped at
  `daa_tree.max_tips`, default 80); short names that cannot be matched to a
  single full name are logged. Tree layout shared with `taxa_tree` (`sf_tree_layout()`); tip
  labels drop strain / serotype / subspecies qualifiers.
- Both stages honour `exclude_genera` (`shared_fraction.exclude_genera`,
  `taxa_tree.exclude_genera`), falling back to
  `differential_abundance.exclude_genera`, so one list of likely false-positive
  genera (e.g. Plasmodium) applies to every taxa stage; `[]` disables it.
- Figure output follows the pipeline conventions: PNG plus a sibling `.rds`
  (`save_panel_ggplot`), so any of the new figures can later be placed in a
  composite panel by R/13; extra siblings from `figures.formats` (tiff, pdf,
  svg), which by default follow `panels.tiff` / `panels.pdf`. TIFF is LZW at
  300 dpi as in R/13; PDF uses cairo_pdf (fonts embedded, text editable in
  Illustrator). A PNG locked by an image viewer is skipped with a message.
- Both stages are on by default (`stages.shared_fraction`, `stages.taxa_tree`),
  register new manifest kinds (`shared_fraction_*`, `taxa_tree*`) and leave the
  composite panels unchanged. Harness: `scripts/shared_fraction_only.R`.
- New opt-in community filters (all off by default; outputs unchanged
  unless set):
  - `taxa_filter.rank` (e.g. `[S]`) keeps rows by the Kraken2 rank code in
    taxonomy, relative abundance, alpha, beta and taxa DA, so strain rows
    are not double-counted against their species;
    `taxa_filter.min_sample_reads` drops near-empty samples.
  - `filters.microbial_only: true` drops plant, animal and unplaced taxa
    by Kraken2 lineage (a `lineage_class` column is added to the cleaned
    tables, and excluded taxa are written to
    `excluded_non_microbial_taxa.csv`).
  - `alpha_diversity.species_rank_only` and
    `alpha_diversity.min_count_per_sample` for richness, Shannon, Chao1 and
    rarefaction.
- ALDEx2 is reseeded before each level, so gene-level results no longer
  depend on the taxa input (gene-level values shift within Monte-Carlo
  noise).
- hospital_microbiome project: batch-specific NX decontamination and
  manuscript polish scripts.
- Application note updated to the v1.2.0 results.

# MERIDIAN 1.2.0

- Patient-aware statistics for repeated samples (`metadata.random_effect` +
  `random_effect_tests`): Kruskal-Wallis, pairwise Wilcoxon, PERMANOVA and
  PERMDISP use cluster-respecting permutations. Pairwise tests use the
  two-group KW H, so with two groups they agree with the overall KW.
- Negative controls matched per sample (`metadata.control_match_cols`, e.g.
  `[seq_run, batch]`): each sample is compared with its own run's controls,
  else its batch's. Without the key every control is used, as before.
- Beta diversity ordinates the community taxa table (not the gene-hit
  subset) and accepts `beta_diversity.min_sample_reads`.
- Figure set (`figures.set: core | full`, plus `include` / `exclude`): `core`
  (default) writes 48 figures per comparison instead of 99, dropping
  duplicates and rarely used plots; `full` restores all. Report and
  composites follow the set.
- Figure polish: top 10 taxa by default; relative-abundance legend in two
  rows; stats labels clear of the data; metadata columns shown as words
  ("Sample type"); no chicken-study "treatment" wording; readable
  prevalence labels; Others in stream legends; gene heatmaps sized to their
  slot; sankey labels only on strata large enough to read.
- New projects: lung_microbiome_2026, lung_microbiome_final,
  hospital_wastewater_eg, wetlands_flyway. Fixes: Abricate `_kraken2ID`
  stripping, single-group contrast guards.

# MERIDIAN 1.1.0

- Relative abundance (R/05) is now configurable under `relative_abundance:`
  (all keys optional): `main_panel` (group | stream | sample, default group)
  chooses the figure behind the fig05 panel (R/13 resolves it through the new
  `composition_main` slot kind, using the figure's `.rds` for a native panel
  and falling back group -> stream -> sample, with a log line, if it is
  missing); `group_order` fixes the x order of the group bars and the stream;
  `per_sample.{enabled,max_samples,layout,split_by}` control
  `relative_abundance.png`: automatic 1x2 / 2x2 / 3x2 facet grid by number of
  groups (skipped, with a log line naming `split_by`, above 6 groups or
  `max_samples` samples), facet strips "<level> (n=K)", samples ordered by
  dominant taxon, facet width proportional to sample count in single-row
  layouts, and `split_by` for one figure per metadata level
  (`relative_abundance_<level>.png`, shared taxa and colours, listed in the
  manifest). Group bars switch to horizontal with a shrinking axis font above
  12 groups; "Others" is the last entry of a single-column legend in every R/05
  figure.
- Heatmaps (resistome / virulome / mobilome): a matrix with a single gene or
  category row is min-max scaled across samples instead of per column (which
  gave a solid colour), with the legend titled "Scaled TPM (0-1, across
  samples)".
- Fix (R/05): the species-rank filter no longer drops rows whose kraken2 rank is
  unknown (blank `lvl_type`, e.g. hospital_microbiome's synthetic lookup, or a
  taxid missing from kraken2). Only known non-"S" ranks (S1, S2, G, ...) are
  removed; if no row has a known rank the filter is skipped and logged.
- Stage safety net: stages that read the normalised table (resistome, virulome,
  mobilome, network) are skipped, logged ("upstream stage normalisation failed")
  and recorded in `stage_errors.csv` ("skipped: upstream normalisation failed")
  when normalisation fails, instead of reusing a previous run's
  `genetable_normdata.csv`. Publication panels (R/13) ignore the figures/tables
  of any failed stage so stale PNGs are not assembled into composites. No files
  are deleted from the output directories.

- Stage safety net (run_pipeline.R): an error in an analysis stage (normalisation
  through network), the report, panels or manifest no longer aborts the run. The
  error is logged as `STAGE FAILED: <stage> — <message>`, appended to
  `<reports>/stage_errors.csv`, shown in a red box at the top of the report
  sidebar, and the stage is marked `failed` in manifest.json. `load_inputs` and
  `clean_data` stay fatal. Set `stages: strict: true` to exit non-zero at the end
  of the run when any stage failed.

- Relative abundance (R/05): top-N taxa are now ranked by MEAN per-sample
  relative abundance (%) instead of total raw counts (which favoured the deepest
  samples), and the default `relative_abundance.top_n` is 15 (was 50). One shared
  helper (`ra_prepare_composition`) serves the per-sample, per-rank and group plots.
- Relative abundance is species rank only: R/02 now carries the kraken2 rank code
  as `tax_rank`, and R/05 keeps rank "S" so strain / subspecies rows no longer
  double-count their parent species.
- New main figure `relative_abundance_group.png` (+ `relative_abundance/relative_abundance_group.csv`):
  one stacked bar per `facet_by` level, mean of the per-sample %, n per group in
  the axis labels. The per-sample `relative_abundance.png` is kept as the
  supplementary figure; streamgraphs are unchanged in kind.
- "Others" is always light grey `#BDBDBD` in all R/05 figures; taxon colours never use it.
- Streamgraphs: title is "Species composition by <group>" (was hard-coded
  "treatment"), and the unlabelled grey band is fixed. It was a taxon in the stream's
  own top-12 (ranked by a different measure) that had no entry in the count-ranked
  palette, so it fell back to `na.value` grey and had no legend key. The stream now
  receives the same top-N and palette as the bars (`build_stream_composition(categories=)`).
- Dashboard (templates/report.qmd) shows the group figure first and the
  per-sample figure second; manifest entries added.
- Add testthat test (tests/testthat/test-relab-topn.R).
- Sparse / low-biomass hardening: degenerate inputs now skip the one affected
  artifact with a `pipeline_log` line instead of aborting the run.
  - PCoA with < 2 informative axes (identical or collinear profiles, e.g. a single
    taxon / gene / replicon) is skipped in R/07 (Bray; Jaccard is skipped on its own)
    and in `ge_plot_beta` (resistome / virulome / mobilome).
  - Samples with an NA group are dropped (logged) before PERMANOVA, heatmap gaps and
    Venn in R/04, R/07 and the GE stages (`ge_ensure_group_column`).
  - pheatmap "breaks are not unique" on constant matrices: the min-max scaled GE gene /
    category heatmaps pass fixed 0-1 breaks (they render); R/04, R/05 genus and R/08
    top-30 heatmaps skip with a log line. R/05 genus heatmap also needs >= 2 samples.
  - R/08 `design:` (aldex.glm) skips with a log line when a design factor has a single
    level or there is no residual df; volcano / dot-plot legends use named labels.
  - R/10 VF x ARG correlation drops constant (all-NA correlation) rows / columns before
    clustering.
  - `ge_compute_alpha`: Shannon is computed per sample (an n x 1 matrix used to recycle
    one wrong value across all samples).
  - R/12 re-joins the group column from metadata when it is not in `fixed_effects`
    (skips the network stage with a message if impossible); R/13 composite `ggsave`
    uses `limitsize = FALSE`; `save_widget_safe()` retries `saveWidget` with
    `selfcontained = FALSE` when pandoc is missing (R/05, R/07, R/12).
  - Add testthat tests (tests/testthat/test-sparse-guards.R).

# MERIDIAN 1.0.2

- Fix: beta diversity (`ge_plot_beta()` for resistome / virulome / mobilome,
  and R/07 `run_beta_diversity()`) now skips PERMANOVA/PCoA with a log line when
  the samples span fewer than two groups. Previously `adonis2` crashed with
  `contrasts can be applied only to factors with 2 or more levels`, e.g. when
  every ARG-positive sample in a sparse low-biomass cohort shared one group.
- Add testthat regression test (tests/testthat/test-ge-beta-groups.R).
- Default container image / SIF in `meridian.sh` bumped to v1.0.2.

# MERIDIAN 1.0.1

- Fix: `ge_minmax_per_col()` (R/utils_ge_profile.R) now keeps matrix dimensions
  for single-gene / single-sample inputs. Previously `apply()` collapsed them to a
  vector, crashing the virulome (and potentially resistome/mobilome) heatmaps with
  `incorrect number of dimensions` when only one gene survived filtering.
- Add testthat regression test (tests/testthat/test-ge-minmax.R).
- Default container image / SIF in `meridian.sh` bumped to v1.0.1.

# MERIDIAN 1.0.0

- First public release (container ghcr.io/julio92-c/meridian:v1.0.0).
