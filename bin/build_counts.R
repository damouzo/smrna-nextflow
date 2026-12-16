#!/usr/bin/env Rscript
# Build the miRNA count matrix and the QC table from an nf-core/smrnaseq run.
# Multi-assigned reads are split 1/k across their miRNAs, then rounded.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

option_list <- list(
  make_option("--nfcore_dir", type = "character",
              help = "nf-core/smrnaseq results directory [required]"),
  make_option("--samplesheet", type = "character",
              help = "samplesheet_validated.csv [required]"),
  make_option("--isomir_exclude_variants", type = "character",
              help = "comma-separated Variant tags to drop [required]"),
  make_option("--isomir_max_shift_5p", type = "integer",
              help = "max absolute 5' shift kept [required]"),
  make_option("--isomir_max_shift_3p", type = "integer",
              help = "max absolute 3' shift kept [required]"),
  make_option("--isomir_min_len", type = "integer",
              help = "min read length kept [required]"),
  make_option("--min_cpm", type = "double",
              help = "min CPM used by the DE expression filter [required]"),
  make_option("--min_total_count", type = "double",
              help = "min total count used by the DE expression filter [required]"),
  make_option("--probe_sequences", type = "character", default = NULL,
              help = "inline construct sequences, one 'id sequence' per line [optional]"),
  make_option("--probe_file", type = "character", default = NULL,
              help = "probes.tsv with columns probe_id, sequence [optional]"),
  make_option("--probe_mismatches", type = "integer", default = 1,
              help = "substitutions allowed in the probe stretch, 0 or 1 [default 1]"),
  make_option("--probe_min_frac", type = "double", default = 0.8,
              help = "minimum stretch of the probe, as a fraction of its length [default 0.8]"),
  make_option("--construct_match_script", type = "character",
              help = "construct_match.R shared matcher [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Build the miRNA count matrix and QC table."))

for (a in c("nfcore_dir", "samplesheet", "isomir_exclude_variants",
            "isomir_max_shift_5p", "isomir_max_shift_3p", "isomir_min_len",
            "min_cpm", "min_total_count", "construct_match_script")) {
  if (is.null(opt[[a]]) || !nzchar(as.character(opt[[a]]))) {
    stop(sprintf("Missing required argument --%s. Run with --help for usage.", a), call. = FALSE)
  }
}
if (!dir.exists(opt$nfcore_dir)) {
  stop(sprintf("--nfcore_dir does not exist: %s", opt$nfcore_dir), call. = FALSE)
}
if (!file.exists(opt$samplesheet)) {
  stop(sprintf("--samplesheet does not exist: %s", opt$samplesheet), call. = FALSE)
}

die <- function(msg) stop(msg, call. = FALSE)
excl_tags <- trimws(strsplit(opt$isomir_exclude_variants, ",", fixed = TRUE)[[1]])

# ------------------------------------------------------------------------
# Construct (shRNA) probes: configurable via params, empty means none. The
# matching rule lives in the shared bin/construct_match.R, sourced from the
# staged input so -resume keeps it in the task hash.
# ------------------------------------------------------------------------
if (!file.exists(opt$construct_match_script)) {
  stop(sprintf("construct_match.R not found: %s", opt$construct_match_script), call. = FALSE)
}
source(opt$construct_match_script)
if (!(opt$probe_min_frac > 0 && opt$probe_min_frac <= 1)) {
  stop("--probe_min_frac must be in (0, 1].", call. = FALSE)
}
if (!opt$probe_mismatches %in% c(0L, 1L)) {
  stop("--probe_mismatches must be 0 or 1.", call. = FALSE)
}

construct_probes <- parse_construct_probes(opt$probe_sequences, opt$probe_file)
has_probes <- nrow(construct_probes) > 0
if (has_probes) {
  message(sprintf("build_counts: %d construct probe(s); stretch >= ceiling(%.2f * probe length) with <=%d mismatch(es).",
                  nrow(construct_probes), opt$probe_min_frac, opt$probe_mismatches))
} else {
  message("build_counts: no construct probes configured (skipping construct class).")
}


# BuenColors "corona" (30 colours), hardcoded to keep BuenColors out of the
# container dependencies and consistent with the other figures.
CORONA <- c(
  "#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f",
  "#bcbd22", "#17becf", "#ad494a", "#e7ba52", "#8ca252", "#756bb1", "#636363", "#aec7e8",
  "#ff9896", "#98df8a", "#ffbb78", "#c5b0d5", "#c49c94", "#f7b6d2", "#c7c7c7", "#dbdb8d",
  "#9edae5", "#e7969c", "#e7cb94", "#c7e9c0", "#de9ed6", "#d9d9d9")
corona_pal <- function(levels) {
  levels <- as.character(levels)
  n <- length(levels)
  cols <- if (n <= length(CORONA)) CORONA[seq_len(n)] else
    c(CORONA, grDevices::hcl.colors(n - length(CORONA), "Dark 3"))
  stats::setNames(cols[seq_len(n)], levels)
}

nfcore_dir    <- opt$nfcore_dir
joined_tsv    <- file.path(nfcore_dir, "mirna_quant/mirtop/joined_samples_mirtop.tsv")
mature_csv    <- file.path(nfcore_dir, "mirna_quant/edger_qc/mature_counts.csv")
fastp_dir     <- file.path(nfcore_dir, "fastp/on_raw")
mirtrace_dir  <- file.path(nfcore_dir, "mirtrace")

for (p in c(joined_tsv, mature_csv)) {
  if (!file.exists(p)) die(sprintf("Missing nf-core file: %s", p))
}
if (!dir.exists(fastp_dir))    die(sprintf("Missing fastp directory: %s", fastp_dir))
if (!dir.exists(mirtrace_dir)) die(sprintf("Missing mirtrace directory: %s", mirtrace_dir))

meta    <- fread(opt$samplesheet)
samples <- as.character(meta$sample_id)

# ------------------------------------------------------------------------
# mirtop counts: filter isomiRs, split 1/k, round
# ------------------------------------------------------------------------
dt <- fread(joined_tsv, sep = "\t", header = TRUE)
ann_cols <- c("UID", "Read", "miRNA", "Variant",
              "iso_5p", "iso_3p", "iso_add3p", "iso_snp")
missing_cols <- setdiff(c(ann_cols, samples), names(dt))
if (length(missing_cols) > 0) {
  die(paste0("joined_samples_mirtop.tsv is missing columns: ",
             paste(missing_cols, collapse = ", "),
             "\nCheck that samplesheet sample_id matches the nf-core sample names."))
}

m_full <- as.matrix(dt[, ..samples])
mirtop_raw_total <- colSums(m_full)

has_excl <- vapply(strsplit(dt$Variant, ",", fixed = TRUE),
                   function(tags) any(tags %in% excl_tags), logical(1))
read_len <- nchar(dt$Read)
keep <- !has_excl &
  abs(as.integer(dt$iso_5p)) <= opt$isomir_max_shift_5p &
  abs(as.integer(dt$iso_3p)) <= opt$isomir_max_shift_3p &
  read_len >= opt$isomir_min_len
dt_f <- dt[keep]

removed_pct <- 100 * (mirtop_raw_total - colSums(as.matrix(dt_f[, ..samples]))) / mirtop_raw_total
message(sprintf("isomiR filter removed %.1f%%-%.1f%% of mirtop reads per sample.",
                min(removed_pct), max(removed_pct)))

dt_f[, k := uniqueN(miRNA), by = UID]
contrib <- as.matrix(dt_f[, ..samples]) * (1 / dt_f$k)

agg_raw        <- rowsum(contrib, group = dt_f$miRNA)
counts_mirtop  <- round(agg_raw)                       # miRNA x sample
# rowsum keeps first-appearance order; sort by name so reruns diff cleanly.
counts_mirtop  <- counts_mirtop[order(rownames(counts_mirtop)), , drop = FALSE]
read_tot       <- colSums(contrib)
# Rounded total kept after the isomiR filter. Defining it from the rounded
# matrix (not the pre-rounding split) keeps the funnel asserts exact: every
# downstream subset (DE-matrix filter) is <= this total.
reads_after_isomir <- colSums(counts_mirtop)

canon <- as.integer(dt_f$iso_5p) == 0 & as.integer(dt_f$iso_3p) == 0 &
  as.integer(dt_f$iso_add3p) == 0 & as.integer(dt_f$iso_snp) == 0
canonical_frac <- colSums(contrib[canon, , drop = FALSE]) / read_tot
multi_frac     <- colSums(contrib[dt_f$k > 1, , drop = FALSE]) / read_tot

# ------------------------------------------------------------------------
# mature source (sensitivity): mature_counts.csv is samples x miRNA
# ------------------------------------------------------------------------
mature_dt   <- fread(mature_csv)
mature_samp <- as.character(mature_dt[[1]])
mature_mat  <- as.matrix(mature_dt[, -1, with = FALSE])
rownames(mature_mat) <- mature_samp
missing_mature <- setdiff(samples, mature_samp)
if (length(missing_mature) > 0) {
  die(paste0("mature_counts.csv is missing samples: ", paste(missing_mature, collapse = ", ")))
}
mature_mat     <- mature_mat[samples, , drop = FALSE]
mature_total   <- rowSums(mature_mat)
counts_mature  <- t(mature_mat)                        # miRNA x sample

unmatched <- setdiff(rownames(counts_mature), rownames(counts_mirtop))
message(sprintf("mature miRNAs not present in mirtop: %d (kept, sensitivity only).",
                length(unmatched)))

# ------------------------------------------------------------------------
# QC table: fastp, mirTrace + mirtop/mature totals
# ------------------------------------------------------------------------
fastp_reads <- function(s) {
  p <- file.path(fastp_dir, paste0(s, ".fastp.json"))
  if (!file.exists(p)) die(sprintf("Missing fastp report: %s", p))
  j <- fromJSON(p)
  c(raw = j$summary$before_filtering$total_reads,
    passed = j$summary$after_filtering$total_reads)
}
fp <- vapply(samples, fastp_reads, numeric(2))         # 2 x n
reads_raw    <- fp["raw", ]
reads_passed <- fp["passed", ]

# Per-sample mirTrace categories: percentage and total classified reads.
rnatype_totals <- function(s) {
  p <- file.path(mirtrace_dir, s, "mirtrace-stats-rnatype.tsv")
  if (!file.exists(p)) die(sprintf("Missing mirTrace rnatype file: %s", p))
  rt <- fread(p)
  setnames(rt, names(rt), c("RNA_TYPE", "value"))
  v <- setNames(as.numeric(rt$value), rt$RNA_TYPE)
  cats <- c("miRNA", "tRNA", "rRNA", "artifact", "unknown")
  tot <- sapply(cats, function(k) if (k %in% names(v)) v[[k]] else 0)
  list(pct = 100 * tot / sum(v), total = sum(v))
}
rt_all <- lapply(samples, rnatype_totals); names(rt_all) <- samples
mt <- vapply(rt_all, function(x) x$pct, numeric(5))    # 5 x n
reads_mirtrace_passed <- vapply(rt_all, function(x) x$total, numeric(1))

# Collapsed FASTA reader (headers '>seq_N_xCOUNT [rnatype:CLASS]').
parse_collapsed_fasta <- function(path) {
  lines <- readLines(path, warn = FALSE)
  is_hdr <- startsWith(lines, ">")
  hdr  <- lines[is_hdr]
  seqs <- toupper(lines[!is_hdr])
  if (length(hdr) != length(seqs)) die(sprintf("Malformed collapsed FASTA: %s", path))
  name  <- sub("^>", "", hdr)
  count <- suppressWarnings(as.numeric(sub(".*_x", "", sub(" .*$", "", name))))
  data.table(seq = seqs, count = count)[!is.na(seq) & nzchar(seq) & !is.na(count)]
}
all_fasta_path <- function(s) file.path(mirtrace_dir, s, "qc_passed_reads.all.collapsed",
                                        paste0(s, ".fastp.fasta"))
unk_fasta_path <- function(s) file.path(mirtrace_dir, s, "qc_passed_reads.rnatype_unknown.collapsed",
                                        paste0(s, ".fastp.fasta"))

end_stats <- list(); top_unknown_rows <- list(); probe_rows <- list()
construct_by_sample <- setNames(numeric(0), character(0))
kmin_probe <- if (has_probes) min(construct_min_k(construct_probes, opt$probe_min_frac)) else NA_integer_
for (s in samples) {
  fa <- all_fasta_path(s)
  if (!file.exists(fa)) die(sprintf("Missing collapsed FASTA: %s", fa))
  reads <- parse_collapsed_fasta(fa)
  if (has_probes) {
    # Short unique sequences cannot contain a probe stretch, so skip them.
    ok <- which(nchar(reads$seq) >= kmin_probe)
    cres <- construct_match_reads(reads$seq[ok], construct_probes, opt$probe_min_frac, opt$probe_mismatches)
    matched <- data.table(probe_id = cres$probe_id, orientation = cres$orientation,
                          count = reads$count[ok])[!is.na(probe_id)]
    construct_by_sample[s] <- sum(matched$count)
    rows <- list()
    for (pid in as.character(construct_probes$probe_id)) {
      for (ori in c("sense", "antisense")) {
        rows[[length(rows) + 1L]] <- data.table(
          sample_id = s, probe_id = pid, orientation = ori,
          n_reads = sum(matched$count[matched$probe_id == pid & matched$orientation == ori]))
      }
    }
    rows[[length(rows) + 1L]] <- data.table(
      sample_id = s, probe_id = "ambiguous", orientation = NA_character_,
      n_reads = sum(matched$count[matched$probe_id == "ambiguous"]))
    probe_rows[[s]] <- rbindlist(rows, fill = TRUE)
  } else {
    construct_by_sample[s] <- 0
  }

  last  <- reads[, .(n = sum(count)), by = .(last = substr(seq, nchar(seq), nchar(seq)))]
  last  <- last[order(-n)]
  end_stats[[s]] <- data.table(
    sample_id = s,
    last_base = last$last[1],
    pct_last_base = 100 * last$n[1] / sum(last$n),
    pct_ends_ggg = 100 * mean(grepl("G{3,}$", reads$seq))   # unique sequences
  )

  uf <- unk_fasta_path(s)
  if (!file.exists(uf)) die(sprintf("Missing mirTrace unknown FASTA: %s", uf))
  unk <- parse_collapsed_fasta(uf)
  unk <- unk[, .(count = sum(count)), by = seq][order(-count)]
  t5  <- head(unk, 5)
  top_unknown_rows[[s]] <- data.table(
    sample_id = s, rank = seq_len(nrow(t5)), sequence = t5$seq,
    length = nchar(t5$seq), reads = t5$count,
    pct_of_passed = 100 * t5$count / reads_passed[s]
  )
}
end_stats_dt <- rbindlist(end_stats)
top_unknown  <- rbindlist(top_unknown_rows)

# Per-sample construct counts by probe and orientation, plus the ambiguous reads.
# The columns of this table sum to construct_reads/construct_frac in qc_table.
construct_by_probe <- if (length(probe_rows) > 0) rbindlist(probe_rows, fill = TRUE) else
  data.table(sample_id = character(), probe_id = character(), orientation = character(), n_reads = numeric())
if (nrow(construct_by_probe) > 0) {
  construct_by_probe[, pct_passed := 100 * n_reads / reads_mirtrace_passed[match(sample_id, samples)]]
  setcolorder(construct_by_probe, c("sample_id", "probe_id", "orientation", "n_reads", "pct_passed"))
}

# Hint for the report: a DOMINANT_SEQ sequence that matches no declared probe.
construct_hint <- data.table(sample_id = character(), dominant_seq = character(), matches_probe = logical())
if (has_probes) {
  t1 <- top_unknown[rank == 1L, .(sample_id, dominant_seq = sequence)]
  if (nrow(t1) > 0) {
    hres <- construct_match_reads(t1$dominant_seq, construct_probes, opt$probe_min_frac, opt$probe_mismatches)
    t1[, matches_probe := !is.na(hres$probe_id)]
    construct_hint <- t1
  }
}

# Reads entering the DE matrix, per sample: the group's rounded counts after the
# same CPM/count filter DESeq2 applies for the group's main run. Mirrors the
# filter in deseq2_group.R (single source: the counts are identical).
de_tot <- setNames(rep(NA_real_, length(samples)), samples)
for (g in unique(as.character(meta$norm_group))) {
  sel <- samples[as.character(meta$norm_group) == g]
  if (length(sel) == 0) next
  cond <- as.character(meta$condition[match(sel, samples)])
  mat  <- counts_mirtop[, sel, drop = FALSE]
  cpm  <- sweep(mat, 2, pmax(colSums(mat), 1), "/") * 1e6
  min_samples <- min(table(cond))
  keep <- rowSums(cpm >= opt$min_cpm) >= min_samples & rowSums(mat) >= opt$min_total_count
  de_tot[sel] <- colSums(mat[keep, , drop = FALSE])
}

# Construct read counts (from --probe_sequences / --probe_file). The endogenous
# denominator removes the construct so LOW_MIRNA_FRAC measures real miRNA loss,
# not dilution by the shRNA.
construct_reads_v  <- as.numeric(construct_by_sample[samples])
construct_frac_v   <- 100 * construct_reads_v / pmax(as.numeric(reads_mirtrace_passed), 1)
mirna_cnt_mirtrace <- (as.numeric(mt["miRNA", ]) / 100) * as.numeric(reads_mirtrace_passed)
mirna_frac_endog   <- 100 * mirna_cnt_mirtrace / pmax(as.numeric(reads_mirtrace_passed) - construct_reads_v, 1)

qc <- data.table(
  sample_id             = samples,
  condition             = as.character(meta$condition),
  norm_group            = as.character(meta$norm_group),
  batch                 = if ("batch" %in% names(meta)) as.character(meta$batch) else NA_character_,
  reads_raw             = as.numeric(reads_raw),
  reads_passed_fastp    = as.numeric(reads_passed),
  pct_passed            = 100 * reads_passed / reads_raw,
  mirtrace_pct_miRNA    = as.numeric(mt["miRNA", ]),
  mirtrace_pct_tRNA     = as.numeric(mt["tRNA", ]),
  mirtrace_pct_rRNA     = as.numeric(mt["rRNA", ]),
  mirtrace_pct_artifact = as.numeric(mt["artifact", ]),
  mirtrace_pct_unknown  = as.numeric(mt["unknown", ]),
  mirtop_raw_total      = as.numeric(mirtop_raw_total),
  mirna_reads_mirtop    = as.numeric(read_tot),
  mature_total          = as.numeric(mature_total),
  canonical_frac        = as.numeric(canonical_frac),
  multi_assigned_frac   = as.numeric(multi_frac),
  construct_reads       = construct_reads_v,
  construct_frac        = construct_frac_v,
  mirna_frac_endogenous = mirna_frac_endog
)

# ------------------------------------------------------------------------
# Read funnel (base): coherence table built by code, never by hand
# ------------------------------------------------------------------------
top1      <- top_unknown[rank == 1]
top1_seq  <- top1$sequence[match(samples, top1$sample_id)]
top1_pct  <- top1$pct_of_passed[match(samples, top1$sample_id)]
top5_pct  <- top_unknown[, .(pct = sum(pct_of_passed)), by = sample_id]
top5_pct  <- top5_pct$pct[match(samples, top5_pct$sample_id)]

funnel <- data.table(
  sample_id              = samples,
  condition              = as.character(meta$condition),
  norm_group             = as.character(meta$norm_group),
  reads_raw              = as.numeric(reads_raw),
  reads_passed_fastp     = as.numeric(reads_passed),
  pct_passed             = 100 * reads_passed / reads_raw,
  reads_mirtrace_passed  = as.numeric(reads_mirtrace_passed),
  pct_mirtrace_of_passed = 100 * reads_mirtrace_passed / reads_passed,
  reads_mirtop_assigned  = as.numeric(mirtop_raw_total),
  pct_mirtop_of_passed   = 100 * mirtop_raw_total / reads_passed,
  reads_after_isomir     = as.numeric(reads_after_isomir),
  pct_isomir_kept        = 100 * reads_after_isomir / mirtop_raw_total,
  multi_assigned_frac    = as.numeric(multi_frac),
  reads_in_de_matrix     = as.numeric(de_tot[samples]),
  pct_de_of_passed       = 100 * de_tot[samples] / reads_passed,
  last_base              = end_stats_dt$last_base,
  pct_last_base          = end_stats_dt$pct_last_base,
  pct_ends_ggg           = end_stats_dt$pct_ends_ggg,
  top1_unknown_seq       = top1_seq,
  top1_unknown_pct       = top1_pct,
  top5_unknown_pct       = top5_pct,
  construct_reads        = construct_reads_v,
  construct_frac         = construct_frac_v
)

# Coherence asserts: fail the task on any impossible row. A 0.1% tolerance
# absorbs the rounding of the 1/k split (reads_after_isomir) and mirTrace's
# own counting; the strict ordering reads_raw >= reads_passed holds exactly.
tol <- 1e-3
assert_le <- function(a, b, label) {
  bad <- which(as.numeric(a) > as.numeric(b) * (1 + tol) + 1)
  if (length(bad) > 0) {
    die(sprintf("read_funnel coherence failed: %s for %s (%.0f > %.0f)",
                label, paste(samples[bad], collapse = ", "), a[bad], b[bad]))
  }
}
assert_le(reads_passed,          reads_raw,              "reads_passed_fastp > reads_raw")
assert_le(reads_mirtrace_passed, reads_passed,           "reads_mirtrace_passed > reads_passed_fastp")
assert_le(mirtop_raw_total,      reads_mirtrace_passed,  "reads_mirtop_assigned > reads_mirtrace_passed")
assert_le(reads_after_isomir,    mirtop_raw_total,       "reads_after_isomir > reads_mirtop_assigned")
assert_le(de_tot[samples],       reads_after_isomir,     "reads_in_de_matrix > reads_after_isomir")
pct_cols <- c("pct_passed", "pct_mirtrace_of_passed", "pct_mirtop_of_passed",
              "pct_isomir_kept", "pct_de_of_passed", "pct_last_base", "pct_ends_ggg",
              "top1_unknown_pct", "top5_unknown_pct")
for (col in pct_cols) {
  v <- funnel[[col]]
  bad <- which(!is.na(v) & (v < -tol | v > 100 + tol))
  if (length(bad) > 0) {
    die(sprintf("read_funnel coherence failed: %s out of [0,100] for %s",
                col, paste(samples[bad], collapse = ", ")))
  }
}
message(sprintf("read_funnel asserts ok: %d samples coherent.", length(samples)))

# ------------------------------------------------------------------------
# Read length distribution (mirTrace)
# ------------------------------------------------------------------------
len_rows <- lapply(samples, function(s) {
  p <- file.path(mirtrace_dir, s, "mirtrace-stats-length.tsv")
  if (!file.exists(p)) die(sprintf("Missing mirTrace length file: %s", p))
  lt <- fread(p); setnames(lt, names(lt), c("length", "reads"))
  lt[, sample_id := s]
  lt
})
len_dt <- rbindlist(len_rows)
len_dt[, length := as.integer(length)]
len_dt[, frac := reads / sum(reads), by = sample_id]
mean_len <- len_dt[, .(frac = mean(frac)), by = length]

# Individual samples are coloured by norm_group so a group that departs from the
# rest is visible; the red mean is drawn last (on top) and stays dominant.
len_dt <- merge(len_dt, meta[, .(sample_id, norm_group)], by = "sample_id", all.x = TRUE)
if (anyNA(len_dt$norm_group)) die("read length: some samples are missing from the samplesheet.")
len_dt[, norm_group := factor(norm_group)]

dir.create("deliverables/qc/plots", recursive = TRUE, showWarnings = FALSE)
p_len <- ggplot(len_dt, aes(length, frac, group = sample_id, colour = norm_group)) +
  geom_line(alpha = 0.25, linewidth = 0.3) +
  geom_line(data = mean_len, aes(length, frac), inherit.aes = FALSE,
            colour = "firebrick", linewidth = 1.1) +
  scale_colour_manual(values = corona_pal(levels(len_dt$norm_group))) +
  coord_cartesian(xlim = c(0, 60)) +
  labs(x = "read length (nt)", y = "fraction of reads", colour = "norm_group",
       title = "Read length distribution (mirTrace)",
       caption = "lines: individual samples, coloured by norm_group; red: mean per-length fraction across samples") +
  theme_bw()
ggsave("deliverables/qc/plots/read_length_distribution.pdf", p_len, width = 7, height = 5, device = "pdf")
ggsave("deliverables/qc/plots/read_length_distribution.png", p_len, width = 7, height = 5, dpi = 150)

# ------------------------------------------------------------------------
# Outputs (published by Nextflow: deliverables/ and raw/ subtrees)
# ------------------------------------------------------------------------
dir.create("deliverables/counts", recursive = TRUE, showWarnings = FALSE)
dir.create("deliverables/qc",     recursive = TRUE, showWarnings = FALSE)
dir.create("raw/counts",          recursive = TRUE, showWarnings = FALSE)
dir.create("raw/qc",              recursive = TRUE, showWarnings = FALSE)

fwrite(qc, "deliverables/qc/qc_table.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(funnel, "raw/qc/read_funnel_base.tsv", sep = "\t", quote = FALSE, na = "")

# Endogenous small RNA total per sample (mirTrace-passed reads minus the declared
# construct). deseq2_group.R uses it as an external size factor for the
# sens_total_norm sensitivity: normalising the miRNA counts on the whole
# endogenous small RNA pool instead of on the miRNA composition alone.
smallrna_totals <- data.table(
  sample_id      = samples,
  total_smallrna = pmax(as.numeric(reads_mirtrace_passed) - construct_reads_v, 0)
)
fwrite(smallrna_totals, "deliverables/qc/smallrna_totals.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(top_unknown, "deliverables/qc/top_unknown_sequences.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(construct_by_probe, "deliverables/qc/construct_by_probe.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(construct_hint, "deliverables/qc/construct_probe_hint.tsv", sep = "\t", quote = FALSE, na = "")

counts_out <- data.table(mirna = rownames(counts_mirtop), as.data.table(counts_mirtop))
setnames(counts_out, c("mirna", samples))
fwrite(counts_out, "deliverables/counts/counts_mirtop.tsv", sep = "\t", quote = FALSE)

mature_out <- data.table(mirna = rownames(counts_mature), as.data.table(counts_mature))
setnames(mature_out, c("mirna", samples))
fwrite(mature_out, "raw/counts/counts_mature.tsv", sep = "\t", quote = FALSE)

isomir_out <- data.table(
  UID = dt_f$UID, Read = dt_f$Read, miRNA = dt_f$miRNA, Variant = dt_f$Variant,
  iso_5p = dt_f$iso_5p, iso_3p = dt_f$iso_3p, iso_add3p = dt_f$iso_add3p, iso_snp = dt_f$iso_snp,
  k = dt_f$k, weight = 1 / dt_f$k
)
isomir_out <- cbind(isomir_out, dt_f[, ..samples])
fwrite(isomir_out, "raw/counts/isomir_filtered.tsv.gz",
       sep = "\t", quote = FALSE, compress = "gzip")

message(sprintf("build_counts ok: %d miRNAs x %d samples; %d mature miRNAs in raw/.",
                nrow(counts_mirtop), length(samples), nrow(counts_mature)))
