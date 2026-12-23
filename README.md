# smrna-nextflow

Downstream analysis of small RNA-seq on top of [nf-core/smrnaseq](https://nf-co.re/smrnaseq) 2.4.x results: count matrix, QC flags, biotype composition, PCA, differential expression (DESeq2) and an HTML report. Optional modules: full biotype composition, isomiRs and miRNA target enrichment.

## Requirements

- Nextflow >= 24.10
- Singularity/Apptainer or Docker (the image is built by GitHub Actions and published to GHCR)

## Quick start

```bash
nextflow run . -profile singularity,slurm -params-file params.yaml
```

```yaml
# params.yaml
nfcore_dir:  /path/to/nfcore_smrnaseq/results
samplesheet: samplesheet.csv
contrasts:   contrasts.csv
outdir:      results
```

Generic templates are in `assets/`; a working example (with mock fixtures) is in `demo/mock/`.

## Inputs

**samplesheet.csv** — one row per sample. It selects the subset to analyse: nf-core samples not listed here are ignored, and contrasts whose levels are missing are dropped with a warning.

| column | required | description |
| --- | --- | --- |
| `sample_id` | yes | same name as in nf-core |
| `condition` | yes | label used in `contrasts.csv` |
| `norm_group` | yes | samples sharing a model and normalisation |
| `batch` | no | batch (e.g. `Exp4`); the design is `~ batch + condition` per group when it has >= 2 levels |

**contrasts.csv** — one row per contrast; log2FC = comparison / reference (the
comparison level is the `treatment` column).

```csv
contrast_id,variable,reference,treatment,norm_group
treated_vs_control,condition,control,treated,groupA
```

## Main parameters

| parameter | default | description |
| --- | --- | --- |
| `batch_col` | `batch` | samplesheet column with the batch; used per group when it has >= 2 levels |
| `count_source` | `mirtop` | `mirtop` or `mature` |
| `alpha`, `lfc_flag` | 0.05, 1 | FDR and `sig_lfc1` log2FC threshold |
| `qc_max_dominant_frac` | 0.10 | `DOMINANT_SEQ` annotation flag: top `unknown` sequence fraction of passed reads |
| `run_biotype`, `run_isomir`, `run_functional` | false | enable optional modules |
| `biotype_run_de` | true | per-class DE in the biotype module; false = composition only |
| `biotype_proportion_test` | true | biotype module: per-class proportion test over the three composition views (`annotated` primary, `endogenous`/`all` sensitivity; logit; batch-blocked `lm` when available, else Welch t; BH within contrast and view), exploratory |
| `trna_fasta`, `trna_trim3p`, `trna_add_cca` | null, 0, true | biotype module: mature/spliced tRNA reference for the tRNA pre-pass; `trna_add_cca` appends the 3' `CCA` to each reference sequence, `trna_trim3p` stays at 0 so the `CCA` end is not trimmed |
| `mirna_prepass` | false | biotype module: reads mirtop calls miRNA become class `miRNA` (the same universe as the DE) and leave the genome pass; the RNAcentral miRNA loci become `putative_miRNA` (runs before the tRNA pre-pass; needs the mirtop table under `nfcore_dir`) |
| `isomir_min_reads` | 500 | isomiR module: min weighted reads per miRNA/sample to profile it |
| `min_sig_mirnas` | 5 | functional module: min significant miRNAs per direction to run GO enrichment |
| `probe_sequences`, `probe_file`, `probe_mismatches`, `probe_min_frac` | null, null, 1, 0.8 | construct reads: sequences to look up in the collapsed FASTA; the match needs a stretch of at least `probe_min_frac` of the probe length in either orientation with at most `probe_mismatches` substitutions |
| `probe_min_len` | 18 | READ_PROBES only: minimum probe substring length in the collapsed FASTA. READ_PROBES asks "which reads are contained in a probe"; it does not count a probe stretch inside a longer read (that is the `construct` counts in `qc/construct_by_probe.tsv`, which use `probe_min_frac`) |
| `probe_top_unknown_n` | 0 | read probes: also dump the top N `unknown` sequences per sample |

All defaults live in `nextflow.config`.

## Optional resources

Large files are never downloaded by the pipeline. Download them once and set the path in `params.yaml` or `nextflow.config`.

```bash
# ncrna_bed (run_biotype): tRNA, snoRNA, rRNA, miRNA, snRNA... coordinates (skip if you already have it)
wget https://ftp.ebi.ac.uk/pub/databases/RNAcentral/current_release/genome_coordinates/bed/homo_sapiens.GRCh38.bed.gz
gunzip homo_sapiens.GRCh38.bed.gz

# genome_fasta and gtf (run_biotype): same Ensembl release for both
wget https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
wget https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz

# bowtie_index (run_biotype): if the nf-core/smrnaseq run published an index,
# reuse it — set bowtie_index to
# results/bowtie_index/genome/bowtie/<genome>.fa (Bowtie1, .1.ebwt files) and
# nothing is rebuilt. Otherwise build a Bowtie1 index once from genome_fasta:
bowtie-build --threads 8 <(zcat Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz) GRCh38

# mirtarbase_file (run_functional): miRTarBase 2025 MTI (Release 11.0), all species (~1.7 GB).
# The module filters to `species` and keeps functional MTIs. Pin the release in the path.
# Portal: https://awi.cuhk.edu.cn/miRTarBase/downloads/ (the old mirtarbase.cuhk.edu.cn URL is
# retired; the server rate-limits per IP, so a browser download may be needed).
wget https://awi.cuhk.edu.cn/miRTarBase/downloads/files/11.0/miRTarBase_MTI.csv

# trna_fasta (run_biotype, optional): a mature/spliced tRNA transcriptome (GtRNAdb hg38
# mature tRNAs). Without it, reads spanning a tRNA splice junction, carrying processed
# ends or including the 3' CCA do not map to the genome and tRNA is underestimated.
# Aligning to this reference first recovers them; trna_add_cca (default true) appends the
# 3' CCA to every reference sequence, so no hand-edited FASTA is needed. Pin the path.
# Do not use the MINTmap tRNAspace as a "deduplicated" reference: it is not (one entry
# per genomic locus, with duplicate sequences).
```

## Upstream note

Set `three_prime_adapter` in the nf-core run to the adapter of your kit. A wrong adapter leaves one adapter base on most reads and distorts isomiR and canonical counts; the pipeline warns about it. Pass `mature`, `hairpin` and `mirna_gtf` from the same miRBase release, pinned by path (e.g. `.../mirbase/v23.1/`), never by a `CURRENT` URL. To use a newer release, download it into a new `mirbase/vX.Y/` folder and change the three paths; results will differ because miRNA names and sequences change between releases.

## Biotype composition and the miRNA class

The biotype module assigns every collapsed read to one class (`miRNA`, `tRNA`, `rRNA`, `snoRNA`, `snRNA`, `scaRNA`, `Y_RNA`, `vault_RNA`, `lncRNA`, `protein_coding`, plus `construct`, `mapped_unannotated`, `multimap_gt_max` and `unmapped`). The classes sum to the input total per sample.

With `mirna_prepass` (recommended), the `miRNA` class is the read set that **mirtop assigns to a miRNA** — by sequence, counted with the collapsed-FASTA integer counts — i.e. the same universe the DE uses; the RNAcentral miRNA loci mirtop does not claim become `putative_miRNA`. Without it, the class is RNAcentral's miRNA annotation directly. `putative_miRNA` ranks **below** the specific ncRNA classes, so a read over both a doubtful miRNA entry and a better-supported one (e.g. an Rfam Y RNA) is counted in the latter.

`putative_miRNA` is a catch-all: *RNAcentral labels it miRNA but mirtop/miRBase does not*. It is mostly reads over loci whose only miRNA evidence is a non-miRBase source — e.g. `URS0000CBDC77` (21 nt, 21 genomic copies, sources ENA/GeneCards), a fragment of the Y RNA pseudogene `RNY4P25` (~2.8 M reads in one NB4 sh2 sample). Because the `miRNA` class follows mirtop, its definition depends on the miRBase release used upstream; the composition counts every mirtop-assigned read, while the DE matrix also filters isomiRs, so the two differ by ~1–2 % by construction.

Per-locus counts are published as `biotype_mirna_counts.tsv`, or `biotype_putative_mirna_counts.tsv` with the pre-pass (and the matching `*_multimap.tsv`).

## Outputs

The run writes three trees under `outdir` (`results/` by default):

- `deliverables/` — tables and figures for the wet lab.
- `raw/` — native per-tool dumps kept for internal audit; not needed to read the results.
- `run_info/` — validated inputs, parameters, thresholds and the Nextflow `pipeline_info/`.

```
results/
├── deliverables/
│   ├── README.md      what to open and the column dictionary
│   ├── counts/        miRNA count matrices
│   ├── qc/            QC table, flags, read funnel, top unknown sequences,
│   │                  composition (+ plots/), per-group PCA
│   ├── de/            DESeq2 per contrast: de_master.tsv, de_significant.tsv,
│   │                  de_significant_lfc1.tsv (+ plots/), and
│   │                  contrast_comparison/ (2 x 3 Venn/UpSet + membership tables)
│   ├── probes/        optional (read probes): probe_summary.tsv, probe_hits.tsv, top_unknown_by_sample.tsv
│   ├── biotype/       optional (run_biotype): biotype_*.tsv, composition_*,
│   │                  composition_proportion_test.tsv, de/<class>/<contrast>/,
│   │                  contrast_comparison/<class>/ (same 2 x 3 comparison per class)
│   ├── isomir/        optional (run_isomir): isomir_profile_by_sample.tsv, isomir_counts.tsv,
│   │                  isomir_summary.tsv, de_isomir/<contrast>/, delta_5p_shift_*.tsv, figures
│   ├── functional/    optional (run_functional): targets.tsv (per-contrast export table),
│   │                  targets_per_mirna.tsv, functional_summary.tsv,
│   │                  unmatched_mirnas.tsv, <contrast>/{targets,ora_up,ora_down}.tsv, ora_top_terms_<contrast>.*
│   └── reports/       global_smrna_report.html
├── raw/               native dumps for internal audit
│   ├── counts/        counts_mature.tsv, isomir_filtered.tsv.gz
│   ├── deseq2/        dds.rds, size_factors, filtered_counts, sensitivity runs
│   └── biotype/       alignment_stats, feature_counts
└── run_info/          audit.md, validated samplesheet, sample_index, design_check/,
                       params_used, thresholds_used, software_versions, run_manifest,
                       qa_report, deseq2_fit_summary
    └── pipeline_info/ params.json, execution_report.html, execution_trace.txt
```

Each contrast ships `de_master.tsv` (everything tested), `de_significant.tsv` (`padj < alpha`) and `de_significant_lfc1.tsv` (`padj < alpha` and `|log2FC_shrunk| >= lfc_flag`). Sensitivity runs (`sens_condition`, `sens_mature`, `sens_no_qc_flagged`, `sens_total_norm`) and intermediate objects stay in `raw/`.

## Reusing the output directory

Use a **clean `outdir` per run**. The downstream steps discover contrasts and groups by listing directories under `deliverables/` (and read `run_info/contrasts_validated.csv` only for the report). Launching into a dirty `outdir` with `-resume` after editing `contrasts.csv` or renaming a group can leave stale `<contrast>/` or group directories that then enter the summary, contrast comparison, functional enrichment and report. Starting from an empty `outdir` avoids this.
