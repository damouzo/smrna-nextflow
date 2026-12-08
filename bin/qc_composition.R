#!/usr/bin/env Rscript
# QC flags and mirTrace composition. Samples are flagged, never excluded.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
})

option_list <- list(
  make_option("--qc_table", type = "character", help = "qc_table.tsv [required]"),
  make_option("--read_funnel", type = "character", help = "read_funnel_base.tsv [required]"),
  make_option("--samplesheet", type = "character", help = "samplesheet_validated.csv [required]"),
  make_option("--contrasts", type = "character", help = "contrasts_validated.csv [required]"),
  make_option("--qc_min_mirna_frac", type = "double", help = "LOW_MIRNA_FRAC threshold, fraction [required]"),
  make_option("--qc_max_trna_frac", type = "double", help = "HIGH_TRNA_FRAC threshold, fraction [required]"),
  make_option("--qc_max_rrna_frac", type = "double", help = "HIGH_RRNA_FRAC threshold, fraction [required]"),
  make_option("--qc_min_mirna_reads", type = "double", help = "LOW_DEPTH threshold, miRNA reads [required]"),
  make_option("--qc_max_dominant_frac", type = "double", help = "DOMINANT_SEQ threshold, fraction [required]"),
  make_option("--seed", type = "integer", help = "random seed [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "QC flags and mirTrace composition."))

for (a in c("qc_table", "read_funnel", "samplesheet", "contrasts", "qc_min_mirna_frac",
            "qc_max_trna_frac", "qc_max_rrna_frac", "qc_min_mirna_reads",
            "qc_max_dominant_frac", "seed")) {
  if (is.null(opt[[a]])) stop(sprintf("Missing required argument --%s. Run with --help.", a), call. = FALSE)
}
for (p in c(opt$qc_table, opt$read_funnel, opt$samplesheet, opt$contrasts)) {
  if (!file.exists(p)) stop(sprintf("File not found: %s", p), call. = FALSE)
}
set.seed(opt$seed)

# BuenColors "corona" (30 colours), hardcoded to keep BuenColors out of the
# container dependencies. Recycled only past 30 categories.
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

qc     <- fread(opt$qc_table)
funnel <- fread(opt$read_funnel)
meta   <- fread(opt$samplesheet)
con    <- fread(opt$contrasts)

categories <- c("miRNA", "tRNA", "rRNA", "artifact", "unknown")
pct_cols   <- paste0("mirtrace_pct_", categories)
stopifnot(all(c("sample_id", pct_cols, "mirna_reads_mirtop") %in% names(qc)))
if (!all(c("sample_id", "top1_unknown_pct", "top1_unknown_seq") %in% names(funnel))) {
  stop("read_funnel is missing the expected columns (sample_id, top1_unknown_pct, top1_unknown_seq).", call. = FALSE)
}

qc[, sample_id := factor(sample_id, levels = sort(as.character(sample_id)))]
# Align the funnel to the qc sample order.
funnel <- funnel[match(as.character(qc$sample_id), funnel$sample_id)]
if (anyNA(funnel$sample_id)) stop("read_funnel does not cover every qc sample.", call. = FALSE)
sid <- as.character(qc$sample_id)

# ------------------------------------------------------------------------
# Flags (marked, not excluded)
# ------------------------------------------------------------------------
# Exclusion-relevant flags: these drive flagged_samples.txt (and therefore
# sens_no_flagged). DOMINANT_SEQ is an annotation and is added afterwards, so
# it never enters flagged_samples.txt.
flag_specs <- list(
  LOW_MIRNA_FRAC = list(value = qc$mirtrace_pct_miRNA / 100, threshold = opt$qc_min_mirna_frac, lower = TRUE),
  HIGH_TRNA_FRAC = list(value = qc$mirtrace_pct_tRNA  / 100, threshold = opt$qc_max_trna_frac,  lower = FALSE),
  HIGH_RRNA_FRAC = list(value = qc$mirtrace_pct_rRNA  / 100, threshold = opt$qc_max_rrna_frac,  lower = FALSE),
  LOW_DEPTH      = list(value = qc$mirna_reads_mirtop,       threshold = opt$qc_min_mirna_reads, lower = TRUE)
)
flag_rows <- rbindlist(lapply(names(flag_specs), function(f) {
  s <- flag_specs[[f]]
  hit <- if (s$lower) which(s$value < s$threshold) else which(s$value > s$threshold)
  if (length(hit) == 0) return(NULL)
  data.table(sample_id = as.character(qc$sample_id)[hit], flag = f,
             value = s$value[hit], threshold = s$threshold)
}))
if (is.null(flag_rows)) flag_rows <- data.table(sample_id = character(), flag = character(),
                                                value = numeric(), threshold = numeric())
flagged <- sort(unique(flag_rows$sample_id))

# Annotation flag: the most abundant 'unknown' sequence dominates the sample.
# Written to qc_flags.tsv / qa_report.tsv only, never to flagged_samples.txt.
dom_value <- funnel$top1_unknown_pct / 100
dom_hit   <- which(dom_value > opt$qc_max_dominant_frac)
dom_rows  <- if (length(dom_hit) == 0) {
  data.table(sample_id = character(), flag = character(), value = numeric(), threshold = numeric())
} else {
  data.table(sample_id = sid[dom_hit],
             flag      = "DOMINANT_SEQ",
             value     = dom_value[dom_hit],
             threshold = opt$qc_max_dominant_frac)
}
if (length(dom_hit) > 0) {
  message(sprintf("qc_composition: DOMINANT_SEQ annotation on %d sample(s): %s",
                  length(dom_hit), paste(sid[dom_hit], collapse = ", ")))
}
all_flags <- rbindlist(list(flag_rows, dom_rows), fill = TRUE)

# Two-letter codes so a sample's flag is readable in the QC figures without
# opening qc_flags.tsv; two letters keep LOW_DEPTH and DOMINANT_SEQ apart.
flag_abbrev <- c(LOW_MIRNA_FRAC = "LM", HIGH_TRNA_FRAC = "HT", HIGH_RRNA_FRAC = "HR",
                 LOW_DEPTH = "LD", DOMINANT_SEQ = "DS")
all_flags[, code := unname(flag_abbrev[as.character(flag)])]

# ------------------------------------------------------------------------
# Composition per sample and per-contrast delta
# ------------------------------------------------------------------------
comp <- data.table(
  sample_id = as.character(qc$sample_id),
  condition = qc$condition,
  norm_group = qc$norm_group
)
for (cat in categories) comp[[cat]] <- qc[[paste0("mirtrace_pct_", cat)]]

comp_long <- melt(comp, id.vars = c("sample_id", "condition", "norm_group"),
                  measure.vars = categories, variable.name = "category", value.name = "pct")

delta_rows <- list()
for (i in seq_len(nrow(con))) {
  r        <- con[i]
  variable <- as.character(r$variable)
  if (!variable %in% names(meta)) {
    warning(sprintf("contrast '%s': variable '%s' not in samplesheet; skipped.", r$contrast_id, variable), call. = FALSE)
    next
  }
  grp <- meta[norm_group == r$norm_group]
  ref <- as.character(grp$sample_id[grp[[variable]] == r$reference])
  trt <- as.character(grp$sample_id[grp[[variable]] == r$treatment])
  if (length(ref) == 0 || length(trt) == 0) {
    warning(sprintf("contrast '%s': empty reference/treatment in '%s'; skipped.", r$contrast_id, r$norm_group), call. = FALSE)
    next
  }
  for (cat in categories) {
    mr <- mean(comp[[cat]][comp$sample_id %in% ref])
    mt <- mean(comp[[cat]][comp$sample_id %in% trt])
    delta_rows[[length(delta_rows) + 1]] <- data.table(
      contrast_id = r$contrast_id, category = cat,
      mean_ref = mr, mean_trt = mt, delta_pp = mt - mr
    )
  }
}
comp_delta <- if (length(delta_rows) > 0) rbindlist(delta_rows) else
  data.table(contrast_id = character(), category = character(),
             mean_ref = numeric(), mean_trt = numeric(), delta_pp = numeric())

# ------------------------------------------------------------------------
# Flag vs condition confound: if every replicate of a condition level shares a
# flag, sens_no_flagged removes that whole level and is not informative.
# ------------------------------------------------------------------------
confound_rows <- list()
for (i in seq_len(nrow(con))) {
  r <- con[i]
  variable <- as.character(r$variable)
  if (!variable %in% names(meta)) next
  grp <- meta[norm_group == r$norm_group]
  for (lvl in c(as.character(r$reference), as.character(r$treatment))) {
    members <- as.character(grp$sample_id[grp[[variable]] == lvl])
    if (length(members) == 0) next
    for (f in unique(as.character(flag_rows$flag))) {
      is_f <- members %in% as.character(flag_rows$sample_id[flag_rows$flag == f])
      if (all(is_f)) {
        confound_rows[[length(confound_rows) + 1]] <- data.table(
          contrast_id = as.character(r$contrast_id),
          norm_group = as.character(r$norm_group),
          condition_level = lvl,
          flag = f,
          n_samples = length(members),
          n_flagged = sum(is_f),
          note = sprintf("sens_no_flagged not informative: all %d sample(s) of level '%s' carry %s",
                         length(members), lvl, f))
      }
    }
  }
}
flag_confounds <- if (length(confound_rows) > 0) rbindlist(confound_rows) else
  data.table(contrast_id = character(), norm_group = character(), condition_level = character(),
             flag = character(), n_samples = integer(), n_flagged = integer(), note = character())
if (nrow(flag_confounds) > 0) {
  warning(sprintf("flag/condition confound in %d level(s); sens_no_flagged is not informative there.",
                  nrow(flag_confounds)), call. = FALSE)
}

# ------------------------------------------------------------------------
# Figures (PDF + PNG)
# ------------------------------------------------------------------------
dir.create("deliverables/qc/plots", recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot, stem, width, height) {
  ggsave(paste0(stem, ".pdf"), plot, width = width, height = height, device = "pdf")
  ggsave(paste0(stem, ".png"), plot, width = width, height = height, dpi = 150)
}

ov <- melt(qc, id.vars = "sample_id",
           measure.vars = c("mirtrace_pct_miRNA", "mirtrace_pct_tRNA", "mirtrace_pct_rRNA",
                            "mirtrace_pct_unknown", "mirna_reads_mirtop"))
ov[, flagged := sample_id %in% flagged]
# Each panel is annotated with the two-letter code of the flag it visualises, so
# the flag is readable without opening qc_flags.tsv.
ov_var_flag <- c(mirtrace_pct_miRNA = "LOW_MIRNA_FRAC", mirtrace_pct_tRNA = "HIGH_TRNA_FRAC",
                 mirtrace_pct_rRNA = "HIGH_RRNA_FRAC", mirna_reads_mirtop = "LOW_DEPTH",
                 mirtrace_pct_unknown = "DOMINANT_SEQ")
code_lookup <- function(f) {
  setNames(all_flags$code[all_flags$flag == f],
           as.character(all_flags$sample_id[all_flags$flag == f]))
}
# One plot per QC feature; the report shows them behind a tabset.
ov_plots <- lapply(unique(as.character(ov$variable)), function(v) {
  d <- ov[variable == v]
  cmap <- code_lookup(ov_var_flag[[v]])
  d[, code := unname(cmap[as.character(sample_id)])]
  ggplot(d, aes(sample_id, value, fill = flagged)) +
    geom_col() +
    geom_text(data = d[!is.na(code)], aes(x = sample_id, y = value, label = code),
              hjust = -0.15, size = 2.8, colour = "black") +
    coord_flip() +
    scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick")) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = NULL, y = NULL, fill = "flagged", title = v) +
    theme_bw()
})
names(ov_plots) <- unique(as.character(ov$variable))

comp_long[, sample_id := factor(sample_id, levels = levels(qc$sample_id))]
comp_long[, category := factor(category, levels = categories)]
p_stack <- ggplot(comp_long, aes(sample_id, pct, fill = category)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = corona_pal(categories)) +
  labs(x = NULL, y = "percent of reads", fill = NULL) +
  theme_bw()

# Continuous miRNA fraction with the flag threshold drawn: marks are
# annotations, not exclusions.
qc_frac <- data.table(
  sample_id = sid,
  pct       = as.numeric(qc$mirtrace_pct_miRNA),
  flagged   = sid %in% flagged,
  dominant  = sid %in% as.character(dom_rows$sample_id)
)
qc_frac[, sample_id := factor(sample_id, levels = levels(qc$sample_id))]
p_frac <- ggplot(qc_frac, aes(sample_id, pct, colour = flagged)) +
  geom_point(size = 2) +
  geom_hline(yintercept = 100 * opt$qc_min_mirna_frac, linetype = "dashed", colour = "grey30") +
  geom_text(data = qc_frac[dominant == TRUE], aes(x = sample_id, y = pct, label = "DS"),
            vjust = -0.8, size = 3, colour = "firebrick") +
  coord_flip() +
  scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "firebrick")) +
  labs(x = NULL, y = "% miRNA (mirTrace)", colour = "flagged",
       caption = "dashed: LOW_MIRNA_FRAC threshold; DS: DOMINANT_SEQ annotation") +
  theme_bw()

# ------------------------------------------------------------------------
# Outputs (published by Nextflow into deliverables/qc/)
# ------------------------------------------------------------------------
fwrite(all_flags, "deliverables/qc/qc_flags.tsv", sep = "\t", quote = FALSE, na = "")
# flagged_samples.txt keeps only the exclusion-relevant flags so that
# sens_no_flagged (deseq2_group.R) and the PCA highlight are unchanged.
writeLines(flagged, "deliverables/qc/flagged_samples.txt")
fwrite(flag_confounds, "deliverables/qc/flag_condition_confounds.tsv", sep = "\t", quote = FALSE, na = "")

flag_by_sample <- split(as.character(all_flags$flag), as.character(all_flags$sample_id))
funnel_out <- copy(funnel)
funnel_out[, flags := vapply(sample_id, function(s) {
  f <- flag_by_sample[[s]]
  if (is.null(f) || length(f) == 0) "none" else paste(f, collapse = ",")
}, character(1))]
fwrite(funnel_out, "deliverables/qc/read_funnel.tsv", sep = "\t", quote = FALSE, na = "")

comp_out <- copy(comp)
setcolorder(comp_out, c("sample_id", "condition", "norm_group", categories))
fwrite(comp_out, "deliverables/qc/composition_by_sample.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(comp_delta, "deliverables/qc/composition_delta.tsv", sep = "\t", quote = FALSE, na = "")

# run_info/qa_report.tsv: per-sample pass/flag summary (includes DOMINANT_SEQ).
dir.create("run_info", recursive = TRUE, showWarnings = FALSE)
qa <- data.frame(
  sample_id = sid,
  condition = as.character(qc$condition),
  norm_group = as.character(qc$norm_group),
  n_flags   = as.integer(vapply(sid, function(s) length(flag_by_sample[[s]]), integer(1))),
  flags     = vapply(sid, function(s) paste(flag_by_sample[[s]], collapse = ","), character(1)),
  pass_qc   = vapply(sid, function(s) length(flag_by_sample[[s]]) == 0, logical(1)),
  stringsAsFactors = FALSE
)
write.table(qa, "run_info/qa_report.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ------------------------------------------------------------------------
# Figures (PDF + PNG) — after the tables so a plotting problem cannot lose them
# ------------------------------------------------------------------------
for (v in names(ov_plots)) {
  save_plot(ov_plots[[v]], file.path("deliverables/qc/plots", paste0("qc_overview_", v)),
            width = 9, height = 8)
}
save_plot(p_stack,    "deliverables/qc/plots/composition_stacked_bar", width = 9, height = 10)
save_plot(p_frac,     "deliverables/qc/plots/mirna_frac_continuous", width = 8, height = 10)

message(sprintf("qc_composition ok: %d flagged samples, %d flag rows (%d DOMINANT_SEQ), %d contrasts.",
                length(flagged), nrow(all_flags), nrow(dom_rows), uniqueN(comp_delta$contrast_id)))
