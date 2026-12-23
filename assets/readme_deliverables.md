# deliverables/ — what to open and how to read it

Tables and figures for the wet lab. Everything here is derived from an
nf-core/smrnaseq 2.4.x run; see `../run_info/` for provenance.

## Start here

1. `reports/global_smrna_report.html` — the whole run in one page (opens with the
   run summary; the cross-contrast comparison is a section near the end).
2. `qc/qc_table.tsv` and `qc/qc_flags.tsv` — per-sample QC. **QC flags**
   mark samples for the sensitivity analyses; **annotation flags** are
   informational. `main` keeps every sample.
3. `de/de_summary.tsv` — how many miRNAs changed per contrast.
4. `de/<contrast_id>/de_significant.tsv` — the hits.

## Folders

- `counts/counts_mirtop.tsv` — miRNA x sample matrix. Multi-assigned reads are
  split 1/k across their miRNAs and rounded; first column `mirna`, then one
  column per sample in `samplesheet.csv` order.
- `qc/` — `qc_table.tsv` (all metrics), `qc_flags.tsv` / `qc_flagged_samples.txt`
  (QC flags; `qc_flags.tsv` also lists annotation flags), `read_funnel.tsv` (per-sample read funnel
  with coherence asserts), `smallrna_totals.tsv` (endogenous small RNA total per
  sample: mirTrace-passed reads minus construct; the denominator of the
  `sens_total_norm` sensitivity), `top_unknown_sequences.tsv` (5 most abundant
  `unknown` sequences per sample), `flag_condition_confounds.tsv` (where a QC flag
  is confounded with a condition level), `construct_by_probe.tsv` (construct reads
  per sample, probe and orientation), `construct_probe_hint.tsv` (dominant
  `unknown` sequences that match no declared probe), `construct_fp_audit.tsv`
  (biotype module: biotype class each construct read would carry without the label),
  `composition_by_sample.tsv` and
  `composition_delta.tsv` (mirTrace RNA-type composition), `plots/`, and one
  subfolder per `norm_group` with that group's `pca_condition.{pdf,png}` and,
  when every sample has a batch, `pca_batch.{pdf,png}`, plus `pca_coords.tsv`
  and `sample_distance_heatmap.{pdf,png}`.
- `de/<contrast_id>/` — `de_master.tsv` (every tested miRNA),
  `de_significant.tsv` (`padj < alpha`), `de_significant_lfc1.tsv`
  (`padj < alpha` and `|log2FC_shrunk| >= lfc_flag`), `norm_counts_top.tsv`
  (per-sample normalised counts of the top DE miRNAs) and
  `plots/{pca,volcano,norm_counts_top}.{pdf,png}`. `volcano` uses red for up,
  blue for down and grey for ns.
- `de/de_summary.tsv` and `de/concordance.tsv` — `de_summary.tsv` counts the
  significant set per contrast and run (main + sensitivities). In
  `concordance.tsv`, `spearman_log2fc` is a rank correlation and is blind to a
  constant shift; `median_delta_log2fc` (sensitivity - main) and `slope_log2fc`
  expose that shift, and `n_sig_main_only` / `n_sig_sens_only` / `n_sig_discordant`
  show how the significant set moves. A `|median_delta_log2fc|` above
  `concordance_delta_warn` is flagged in the report.
- `de/contrast_comparison/` — cross-contrast Venn/UpSet (`plots/`) and
  membership tables (`tables/contrast_count_<padj|padj_lfc1>_<combined|up|down>.tsv`)
  for the 2 x 3 matrix of threshold (`padj < alpha` vs
  `padj < alpha & |log2FC_shrunk| >= lfc_flag`) and direction
  (`combined`, `up`, `down`).
- `reports/` — `global_smrna_report.html` (run). Self-contained.
- `biotype/` — optional (`run_biotype`): `biotype_composition_endogenous.tsv`
  (per-sample percent per RNA class in the endogenous view, including
  `mapped_unannotated`, `multimap_gt_max` and `unmapped`; the complete class set,
  including `construct`, is in `composition_by_sample_3views.tsv`),
  `composition_delta.tsv` (per-contrast percentage-point change),
  `composition_proportion_test.tsv` (exploratory: per class, contrast and
  denominator (`view`), whether the class share changes; logit, batch-blocked
  `lm(logit ~ batch + condition)` when the contrast carries a block, otherwise a
  Welch t-test; `p_adj` BH-adjusted across classes within a contrast and view,
  with the absolute class reads and the view total alongside; `annotated` is the
  primary view, the other two are sensitivity),
  `composition_excluded_share.tsv` / `composition_excluded_share_by_group.tsv`
  (per sample / group mean: share of the library each class left out of the
  annotated view takes, so the annotated-view delta can be read against what is
  dropped),
  `biotype_comparison.tsv` (biotype vs mirtop/mirTrace estimates: miRNA vs mirtop, tRNA/rRNA
  vs mirTrace), `biotype_mirna_counts.tsv` / `biotype_putative_mirna_counts.tsv` (counts per
  RNAcentral miRNA locus from the genome pass, no DE; the name follows the class) and the
  matching `*_multimap.tsv` (that class split into single- vs multi-alignment reads),
  `biotype_counts.tsv` (class x sample read counts),
  `top_unknown_annotated.tsv` (the top `unknown` sequences labelled with
  their biotype class), `composition_stacked_bar_by_{sample,group}_{pct,counts}_{endogenous,all,annotated}.{pdf,png}`,
  `composition_delta_waterfall_{annotated,endogenous,all}.{pdf,png}` and, when
  `biotype_run_de` is on, `de/<class>/<contrast_id>/{de_master,de_significant}.tsv`
  (feature-level DE, with merged-locus `chr/start/end/strand` columns) and
  `contrast_comparison/<class>/` (same 2 x 3 Venn/UpSet and membership tables as
  the miRNA comparison, restricted to `de_classes`, keyed by `feature` after
  collapsing duplicated multicopy loci). With
  `mirna_prepass`, the `miRNA` class is the mirtop read universe (coherent with
  the DE) and the RNAcentral miRNA loci mirtop does not claim appear as
  `putative_miRNA`.
- `probes/` — optional (read probes): `probe_summary.tsv` (reads derived from given
  probe sequences), `probe_hits.tsv` and `top_unknown_by_sample.tsv`.
- `isomir/` — optional (`run_isomir`): `isomir_profile_by_sample.tsv` (fraction
  canonical / 5' shifted / 3' shifted / 3' added and the dominant isoform per
  miRNA and sample), `isomir_counts.tsv` (isomiR x sample matrix),
  `isomir_summary.tsv` (DE per contrast), `delta_5p_shift_<contrast_id>.tsv`
  (Welch t on the 5'-shift logit), `de_isomir/<contrast_id>/` and
  `isomir_fraction_stacked_bar.{pdf,png}`.
- `functional/` — optional (`run_functional`): `targets.tsv` (validated
  miRTarBase targets of the significant miRNAs, one row per contrast, miRNA,
  miRNA direction, target gene symbol and Entrez id; per-contrast copy under
  `<contrast_id>/targets.tsv`; export table for cross-checking target genes in
  bulkAnnex), `targets_per_mirna.tsv` (targets contributed by each significant
  miRNA, collapsed as a comma-separated list), `functional_summary.tsv`,
  `unmatched_mirnas.tsv` (significant miRNAs with no target, split into
  `not_in_mirtarbase` vs `no_target_at_evidence`),
  `ora_top_terms_<contrast_id>.{pdf,png}` and
  `<contrast_id>/{targets.tsv, ora_up.tsv, ora_down.tsv}` (GO BP
  over-representation, clusterProfiler). With `bulk_dge` set, also the
  bulk RNA-seq cross-check: `mirtarbase_targets.tsv` (validated map for every
  tested miRNA), `bulk_target_summary.tsv`, `bulk_target_mirna.tsv`,
  `bulk_target_pairs.tsv`, `bulk_target_control.tsv`, `bulk_sample_overlap.tsv`,
  `bulk_target_ecdf_<contrast_id>.{pdf,png}`, `bulk_target_volcano_<contrast_id>.{pdf,png}`
  and `bulk_target_shift_summary.{pdf,png}`.

## Column dictionary — `de_*.tsv`

| column | meaning |
| --- | --- |
| `mirna` | mature miRNA name |
| `baseMean` | mean of normalised counts across the contrast samples |
| `log2FC_mle` | DESeq2 MLE log2 fold change |
| `log2FC_shrunk` | shrunken log2FC (used for ranking and `sig_lfc1`) |
| `lfcSE`, `stat`, `pvalue`, `padj` | Wald test on the MLE |
| `direction` | `up`/`down`/`ns` (`padj < alpha` and sign of `log2FC_shrunk`) |
| `sig_lfc1` | `padj < alpha` **and** `|log2FC_shrunk| >= lfc_flag` (significance + effect) |
| `n_reference`, `n_comparison` | samples per level |
| `mean_norm_count_reference`, `mean_norm_count_comparison` | normalised means per level |

**Sign convention:** `log2FC = comparison / reference`. Positive = more abundant
in the comparison level (the `treatment` column of `contrasts.csv`).

## Column dictionary — `qc_table.tsv`

| column | meaning |
| --- | --- |
| `reads_raw`, `reads_passed_fastp`, `pct_passed` | fastp input/output |
| `mirtrace_pct_<type>` | mirTrace RNA-type composition (percent, sums to 100) |
| `mirtop_raw_total` | mirtop reads before the isomiR filter |
| `mirna_reads_mirtop` | mirtop reads after the isomiR filter (used by `LOW_DEPTH`) |
| `mature_total` | reads in the mature-miRNA (edgeR) counts |
| `canonical_frac`, `multi_assigned_frac` | fraction canonical / split across >1 miRNA |

## Column dictionary — `contrast_count_*.tsv`

One row per feature, one column per contrast. First column is `mirna` (miRNA
comparison) or `feature` (per-class comparison). A cell is `+` (up in that
contrast), `-` (down), empty (tested but not significant there) or `NA` (not
tested in that contrast: absent from its `de_master`). Plus:

| column | meaning |
| --- | --- |
| `n_contrasts` | number of contrasts where the feature is significant |
| `n_contrasts_pos`, `n_contrasts_neg` | significant and up / down |
| `contrasts` | comma-separated list of those contrasts |

File names are `contrast_count_<threshold>_<direction>.tsv`: threshold `padj`
(`padj < alpha`) or `padj_lfc1` (`padj < alpha` and
`|log2FC_shrunk| >= lfc_flag`); direction `combined` (either sign), `up` or
`down`. Per-contrast `<contrast_id>_log2FC` and `<contrast_id>_padj` columns
are included. Tables under `biotype/contrast_comparison/<class>/tables/` use
the same columns with `feature` as key.

## Column dictionary — `qc/read_funnel.tsv`

Per-sample read funnel, generated by code with `assert` coherence checks.

| column | meaning |
| --- | --- |
| `reads_raw`, `reads_passed_fastp`, `pct_passed` | fastp input/output |
| `reads_mirtrace_passed`, `pct_mirtrace_of_passed` | reads classified by mirTrace |
| `reads_mirtop_assigned`, `pct_mirtop_of_passed` | mirtop reads before the isomiR filter |
| `reads_after_isomir`, `pct_isomir_kept` | rounded counts kept after the isomiR filter |
| `multi_assigned_frac` | fraction of reads split across >1 miRNA |
| `reads_in_de_matrix`, `pct_de_of_passed` | reads left after the DE expression filter |
| `last_base`, `pct_last_base` | most common 3' base and its read share |
| `pct_ends_ggg` | share of unique sequences ending in >= 3 G |
| `top1_unknown_seq`, `top1_unknown_pct` | most abundant `unknown` sequence and its share of passed reads |
| `top5_unknown_pct` | share of passed reads in the 5 most abundant `unknown` sequences |
| `flags` | comma-separated flags (`none` when clean); `flag_type` in `qc_flags.tsv` separates `QC` from `annotation` |

## Column dictionary — `qc/top_unknown_sequences.tsv`

`sample_id, rank, sequence, length, reads, pct_of_passed`: the 5 most abundant
`unknown` sequences per sample (from mirTrace's collapsed unknown FASTA).

## Column dictionary — `qc/construct_*`

`qc/construct_by_probe.tsv`: `sample_id, probe_id, orientation, n_reads,
pct_passed` — construct reads per sample and probe, split by orientation
(`sense`/`antisense`); `probe_id = ambiguous` holds reads that tie between two
probes. `pct_passed` is over `reads_mirtrace_passed`, and the rows sum to
`construct_reads` / `construct_frac` in `qc_table.tsv`.

`qc/construct_probe_hint.tsv`: `sample_id, dominant_seq, matches_probe` — the most
abundant `unknown` sequence per sample and whether it matches a declared probe.

`qc/construct_fp_audit.tsv`: `sample_id, class, n_construct, pct_of_construct` —
the biotype class each construct read would carry without the construct label
(`unmapped` is always present and `pct_of_construct` sums to 100 per sample).

## Column dictionary — `biotype/*`

`biotype/biotype_composition_endogenous.tsv` — one row per sample: `sample_id`,
`condition`, `norm_group` and one column per RNA class (percent of that sample's
reads, endogenous view: every read except the construct). Classes follow the
priority order in `biotype_priority`; a read goes to the highest-priority class it
overlaps. `mapped_unannotated` (aligned but outside the annotated classes) and
`unmapped` are reported explicitly. The `all` and `annotated` views, and the
`construct` class, are in `composition_by_sample_3views.tsv`.

`biotype/composition_delta.tsv`: `contrast_id, category, mean_reference,
mean_comparison, delta_pp` — mean class percentage per level and their difference
(percentage points, comparison minus reference). `composition_delta_3views.tsv`
repeats the same columns for the endogenous, all and annotated views.

`biotype/composition_proportion_test.tsv` (exploratory): `contrast_id, view,
category, n_reference, n_comparison, mean_reference, mean_comparison, delta_pp,
mean_reads_reference, mean_reads_comparison, mean_total_reference,
mean_total_comparison, logit_reference, logit_comparison, test, t_stat, p_value,
p_adj` — per class, contrast and denominator (`view`), whether the class share
differs between conditions. The share is tested on the logit scale (class vs the
rest of that view's pool): `test = lm_batch` when the contrast carries a usable
batch (`lm(logit ~ batch + condition)`, condition coefficient) and `test = welch`
otherwise; `p_adj` is Benjamini-Hochberg across classes within a contrast and
view. `mean_reads_*`/`mean_total_*` are the absolute class reads and that view's
total. The three views are alternative descriptions of the same reads, not
independent tests: `annotated` is the pre-specified primary view, `endogenous`
and `all` are sensitivity — do not pick the view by its p-value. The composition
is relative and the replicate number is small, so read it as indicative and
together with the delta figures.

`biotype/composition_excluded_share.tsv` (and `..._by_group.tsv`): per sample (and
group mean), the share of all reads taken by each class that the annotated view
leaves out (`construct`, `unmapped`, `mapped_unannotated`, `multimap_gt_max`),
plus `pct_excluded_from_annotated` and `pct_annotated`. Read it next to the
annotated-view delta: if the excluded share differs between groups, part of the
delta in the annotated classes is a change in what is left out, not in the RNA
mix.

`biotype/biotype_mirna_counts.tsv` (or `biotype_putative_mirna_counts.tsv` with
`mirna_prepass`): counts per RNAcentral miRNA locus from the genome pass (`feature`
is the merged-locus id, with `chr/start/end/strand`; one column per sample; `total`
sums the samples). Rows are loci, not ids: a multi-copy RNA gives the same `feature`
in several rows. The per-sample column sums equal the matching class row of
`biotype_counts.tsv` (`miRNA`, or `putative_miRNA` with the pre-pass); there is no DE
here (miRNA DE comes from mirtop).

`biotype/*_multimap.tsv`: per sample, that class split into `mirna_single_reads` /
`mirna_multi_reads` (with `mirna_multi_frac` and `n_loci`), so a gap driven by
multi-mapping reads (counted whole here, 1/k in mirtop) is visible.

`biotype/biotype_comparison.tsv`: per sample, biotype counts/percent vs the mirtop/mirTrace
estimates — `biotype_miRNA` vs `mirtop_miRNA`, `biotype_tRNA` vs `mirtrace_tRNA`,
`biotype_rRNA` vs `mirtrace_rRNA`. All percentages are over the mirTrace-passed total
(`mirtrace_total`), the same read universe the biotype counts. With `mirna_prepass`
`biotype_miRNA` follows the mirtop read set by construction (it sits ~+0.4 % above the
raw mirtop table; the ~+2 % against `mirtop_miRNA` is the isomiR filter that only the
DE applies).

`biotype/de/<class>/<contrast_id>/de_*.tsv`: feature-level DE per RNA class, same
columns as the miRNA `de_*.tsv`, one row per merged annotated feature.

## Column dictionary — optional tables

`functional/functional_summary.tsv`: `contrast_id, miRNA_direction,
n_sig_mirnas_total, n_sig_mirnas_targeted, n_target_genes, n_go_terms_tested,
n_go_terms_sig, top_term, top_padjust, top_mirnas, status` — one row per contrast
and miRNA direction (`miRNA_direction` is the direction of the miRNA, not of the
target genes). `n_go_terms_sig` counts terms with `p.adjust < alpha` (not every
tested term). Enrichment runs only when `n_sig_mirnas_targeted >= min_sig_mirnas`
and `n_target_genes >= min_target_genes`; otherwise `status` records the reason
and only the target table is written. Targets use miRTarBase evidence
`mirtarbase_evidence` (`strong` drops `Functional MTI (Weak)`).
`functional/<contrast_id>/ora_up.tsv` and `ora_down.tsv` are the clusterProfiler
`enrichGO` (BP) tables for the up and down significant miRNAs.

`functional/targets.tsv`: `contrast_id, mirna, miRNA_direction, target_gene,
entrez_id` — one row per contrast, significant miRNA (at the `sig_lfc1`
threshold) and validated target. `functional/<contrast_id>/targets.tsv` is the
same table for one contrast. This is the export table to check how the target
genes appear in other data (e.g. bulkAnnex). `functional/targets_per_mirna.tsv`:
`contrast_id, miRNA_direction, mirna, n_targets, targets` — one row per contrast
and miRNA with the target list collapsed comma-separated (`target_gene`, falling
back to `entrez_id`).

`functional/mirtarbase_targets.tsv`: `mirna, target_gene, entrez_id` — the
validated miRNA-target map for every tested miRNA (miRTarBase evidence
`mirtarbase_evidence`). Single source of truth reused by the bulk cross-check.

`functional/bulk_target_summary.tsv`: `contrast_id, miRNA_direction,
n_de_mirnas_total, n_de_mirnas_targeted, n_target_genes_bulk, n_background,
n_bulk_tested, median_shift_log2FC, ci_lo, ci_hi, p_wilcoxon, status, padj_bh,
n_tests_bh` — one row per contrast and miRNA direction. The bulk log2FC of the
targets of the DE miRNAs is tested against the expressed-gene background
(two-sided Wilcoxon; `median_shift_log2FC` is the primary effect). `padj_bh` is
BH over the testable cells only; `status` marks a cell *not testable by power*
(fewer than `min_mirnas` DE miRNAs with a target in bulk or fewer than
`min_targets` such genes). miRNA up is expected to shift its targets down.

`functional/bulk_target_mirna.tsv`: per DE miRNA with a target in bulk —
`mirna_log2FC`, `mirna_padj`, `n_targets`, `n_targets_sig_up`,
`n_targets_sig_down`, `n_targets_concordant` and `median_target_log2FC`.
`functional/bulk_target_pairs.tsv`: per miRNA-target pair — both statistics and
`concordant` (miRNA up with the gene down, or the reverse).
`functional/bulk_target_control.tsv`: the negative control (targets of expressed
but non-DE miRNAs). `functional/bulk_sample_overlap.tsv`: `contrast_id,
n_smrna, n_bulk, n_shared, only_smrna, only_bulk` — a contrast with a non-empty
`only_smrna`/`only_bulk` is starred in the report.

`isomir/isomir_summary.tsv`: `contrast_id, n_tested, n_up, n_down, n_sig_lfc1` —
isomiR-level DE per contrast.

## Notes

- Composition percentages are relative to the small-RNA content of each sample
  (compositional, not absolute).
- DE is relative to the total miRNA fraction, not absolute abundance.
- Small n: interpret each contrast with care; see `de/concordance.tsv`.
