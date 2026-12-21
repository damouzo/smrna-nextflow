#!/usr/bin/env Rscript
# QC flags, annotation flags and mirTrace composition.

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
  make_option("--construct_by_probe", type = "character", default = NULL,
              help = "construct_by_probe.tsv from build_counts.R [optional]"),
  make_option("--qc_min_mirna_frac", type = "double", help = "LOW_MIRNA_FRAC threshold, fraction [required]"),
  make_option("--qc_max_trna_frac", type = "double", help = "HIGH_TRNA_FRAC threshold, fraction [required]"),
  make_option("--qc_max_rrna_frac", type = "double", help = "HIGH_RRNA_FRAC threshold, fraction [required]"),
  make_option("--qc_min_mirna_reads", type = "double", help = "LOW_DEPTH threshold, miRNA reads [required]"),
  make_option("--qc_max_dominant_frac", type = "double", help = "DOMINANT_SEQ annotation flag threshold, fraction [required]"),
  make_option("--qc_max_construct_frac", type = "double", default = 1,
              help = "CONSTRUCT_FRAC annotation flag threshold, fraction [default off]"),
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
# Endogenous fraction: mirTrace-passed reads minus construct reads. The three
# composition flags and their figures use this denominator so a strong construct
# does not dilute a class fraction; without a construct it equals the mirTrace
# fraction, so nothing changes. LOW_MIRNA_FRAC already used it (build_counts
# column); HIGH_TRNA_FRAC / HIGH_RRNA_FRAC now do too.
# ------------------------------------------------------------------------
passed      <- as.numeric(funnel$reads_mirtrace_passed)
construct   <- if ("construct_reads" %in% names(qc)) as.numeric(qc$construct_reads) else rep(0, nrow(qc))
endog_denom <- pmax(passed - construct, 1)
endog_pct   <- function(col) pmin(100, as.numeric(qc[[col]]) * passed / endog_denom)
mirna_frac_used <- if ("mirna_frac_endogenous" %in% names(qc)) qc$mirna_frac_endogenous / 100 else endog_pct("mirtrace_pct_miRNA") / 100
trna_frac_used  <- endog_pct("mirtrace_pct_tRNA") / 100
rrna_frac_used  <- endog_pct("mirtrace_pct_rRNA") / 100

# ------------------------------------------------------------------------
# Flags
# ------------------------------------------------------------------------
# QC flags drive qc_flagged_samples.txt (and therefore sens_no_qc_flagged).
# Annotation flags are informational: they are written to qc_flags.tsv and
# qa_report.tsv, but never to qc_flagged_samples.txt. The three composition flags
# use the endogenous denominator so they measure real class loss rather than
# dilution by the shRNA.
qc_flag_specs <- list(
  LOW_MIRNA_FRAC = list(value = mirna_frac_used, threshold = opt$qc_min_mirna_frac, lower = TRUE),
  HIGH_TRNA_FRAC = list(value = trna_frac_used,  threshold = opt$qc_max_trna_frac,  lower = FALSE),
  HIGH_RRNA_FRAC = list(value = rrna_frac_used,  threshold = opt$qc_max_rrna_frac,  lower = FALSE),
  LOW_DEPTH      = list(value = qc$mirna_reads_mirtop, threshold = opt$qc_min_mirna_reads, lower = TRUE)
)
qc_flag_rows <- rbindlist(lapply(names(qc_flag_specs), function(f) {
  s <- qc_flag_specs[[f]]
  hit <- if (s$lower) which(s$value < s$threshold) else which(s$value > s$threshold)
  if (length(hit) == 0) return(NULL)
  data.table(sample_id = as.character(qc$sample_id)[hit], flag = f,
             value = s$value[hit], threshold = s$threshold)
}))
if (is.null(qc_flag_rows)) qc_flag_rows <- data.table(sample_id = character(), flag = character(),
                                                      value = numeric(), threshold = numeric())
qc_flagged <- sort(unique(qc_flag_rows$sample_id))

# Annotation flag: the most abundant 'unknown' sequence dominates the sample.
# Informational; never written to qc_flagged_samples.txt.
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
  message(sprintf("qc_composition: DOMINANT_SEQ annotation flag on %d sample(s): %s",
                  length(dom_hit), paste(sid[dom_hit], collapse = ", ")))
}

# Annotation flag: fraction of reads derived from the construct (shRNA). Like
# DOMINANT_SEQ it is informational and never enters qc_flagged_samples.txt. Only
# present when construct probes were configured (build_counts adds the column).
con_rows <- data.table(sample_id = character(), flag = character(), value = numeric(), threshold = numeric())
if ("construct_frac" %in% names(qc)) {
  con_value <- qc$construct_frac / 100
  con_hit   <- which(con_value > opt$qc_max_construct_frac)
  if (length(con_hit) > 0) {
    con_rows <- data.table(sample_id = sid[con_hit], flag = "CONSTRUCT_FRAC",
                           value = con_value[con_hit], threshold = opt$qc_max_construct_frac)
    message(sprintf("qc_composition: CONSTRUCT_FRAC annotation flag on %d sample(s): %s",
                    length(con_hit), paste(sid[con_hit], collapse = ", ")))
  }
}

all_flags <- rbindlist(list(qc_flag_rows, dom_rows, con_rows), fill = TRUE)
all_flags[, flag_type := fifelse(flag %in% c("DOMINANT_SEQ", "CONSTRUCT_FRAC"),
                                 "annotation", "QC")]

# Two-letter codes so a sample's flag is readable in the QC figures without
# opening qc_flags.tsv; two letters keep LOW_DEPTH and DOMINANT_SEQ apart.
flag_abbrev <- c(LOW_MIRNA_FRAC = "LM", HIGH_TRNA_FRAC = "HT", HIGH_RRNA_FRAC = "HR",
                 LOW_DEPTH = "LD", DOMINANT_SEQ = "DS", CONSTRUCT_FRAC = "CF")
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
  cmp <- as.character(grp$sample_id[grp[[variable]] == r$treatment])
  if (length(ref) == 0 || length(cmp) == 0) {
    warning(sprintf("contrast '%s': empty reference/comparison in '%s'; skipped.", r$contrast_id, r$norm_group), call. = FALSE)
    next
  }
  for (cat in categories) {
    mr <- mean(comp[[cat]][comp$sample_id %in% ref])
    mt <- mean(comp[[cat]][comp$sample_id %in% cmp])
    delta_rows[[length(delta_rows) + 1]] <- data.table(
      contrast_id = r$contrast_id, category = cat,
      mean_reference = mr, mean_comparison = mt, delta_pp = mt - mr
    )
  }
}
comp_delta <- if (length(delta_rows) > 0) rbindlist(delta_rows) else
  data.table(contrast_id = character(), category = character(),
             mean_reference = numeric(), mean_comparison = numeric(), delta_pp = numeric())

# ------------------------------------------------------------------------
# QC flag vs condition confound: if every replicate of a condition level shares
# a QC flag, sens_no_qc_flagged removes that whole level and is not informative.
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
    for (f in unique(as.character(qc_flag_rows$flag))) {
      is_f <- members %in% as.character(qc_flag_rows$sample_id[qc_flag_rows$flag == f])
      if (all(is_f)) {
        confound_rows[[length(confound_rows) + 1]] <- data.table(
          contrast_id = as.character(r$contrast_id),
          norm_group = as.character(r$norm_group),
          condition_level = lvl,
          flag = f,
          n_samples = length(members),
          n_qc_flagged = sum(is_f),
          note = sprintf("sens_no_qc_flagged not informative: all %d sample(s) of level '%s' carry %s",
                         length(members), lvl, f))
      }
    }
  }
}
flag_confounds <- if (length(confound_rows) > 0) rbindlist(confound_rows) else
  data.table(contrast_id = character(), norm_group = character(), condition_level = character(),
             flag = character(), n_samples = integer(), n_qc_flagged = integer(), note = character())
if (nrow(flag_confounds) > 0) {
  warning(sprintf("QC flag/condition confound in %d level(s); sens_no_qc_flagged is not informative there.",
                  nrow(flag_confounds)), call. = FALSE)
}

# ------------------------------------------------------------------------
# Figures (PDF + PNG)
# ------------------------------------------------------------------------
dir.create("deliverables/qc/plots", recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot, stem, width, height, dpi = 150) {
  ggsave(paste0(stem, ".pdf"), plot, width = width, height = height, device = "pdf")
  ggsave(paste0(stem, ".png"), plot, width = width, height = height, dpi = dpi)
}

CAT_PAL <- corona_pal(categories)

# Overview bars: endogenous fraction for the flagged classes (miRNA/tRNA/rRNA),
# raw mirTrace for the rest, so each bar matches the flag that labels it.
qc_plot <- copy(qc)
qc_plot[, `:=`(mirtrace_pct_miRNA = mirna_frac_used * 100,
               mirtrace_pct_tRNA  = trna_frac_used  * 100,
               mirtrace_pct_rRNA  = rrna_frac_used  * 100)]
ov <- melt(qc_plot, id.vars = "sample_id",
           measure.vars = c("mirtrace_pct_miRNA", "mirtrace_pct_tRNA", "mirtrace_pct_rRNA",
                            "mirtrace_pct_unknown", "mirna_reads_mirtop"))
ov[, qc_flagged := sample_id %in% qc_flagged]
ov_label <- c(mirtrace_pct_miRNA = "miRNA percent (endogenous denominator)",
              mirtrace_pct_tRNA = "tRNA percent (endogenous denominator)",
              mirtrace_pct_rRNA = "rRNA percent (endogenous denominator)",
              mirtrace_pct_unknown = "unknown percent (mirTrace denominator)",
              mirna_reads_mirtop = "miRNA reads (mirtop)")

# All flag codes per sample, comma-separated (e.g. "LM,LD"). QC-flagged samples
# get a red label with every code they carry; annotation-only samples get a
# black label. The colour says which kind of flag drove the label.
sample_codes <- all_flags[, .(code = paste(code, collapse = ",")), by = sample_id]
label_map    <- setNames(as.character(sample_codes$code), as.character(sample_codes$sample_id))
qc_samples   <- unique(as.character(qc_flag_rows$sample_id))
ann_only     <- setdiff(unique(as.character(all_flags[flag_type == "annotation", sample_id])), qc_samples)
ov[, label_qc  := ifelse(sample_id %in% qc_samples, unname(label_map[as.character(sample_id)]), NA_character_)]
ov[, label_ann := ifelse(sample_id %in% ann_only,   unname(label_map[as.character(sample_id)]), NA_character_)]

# One plot per QC feature; the report shows them behind a tabset.
ov_plots <- lapply(unique(as.character(ov$variable)), function(v) {
  d <- ov[variable == v]
  ggplot(d, aes(sample_id, value, fill = qc_flagged)) +
    geom_col() +
    geom_text(data = d[!is.na(label_qc)], aes(x = sample_id, y = value, label = label_qc),
              hjust = -0.15, size = 2.8, colour = "firebrick") +
    geom_text(data = d[!is.na(label_ann)], aes(x = sample_id, y = value, label = label_ann),
              hjust = -0.15, size = 2.8, colour = "black") +
    coord_flip() +
    scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick")) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = NULL, y = NULL, fill = "QC flagged", title = unname(ov_label[as.character(v)])) +
    theme_bw()
})
names(ov_plots) <- unique(as.character(ov$variable))

comp_long[, sample_id := factor(sample_id, levels = levels(qc$sample_id))]
comp_long[, category := factor(category, levels = categories)]
p_stack <- ggplot(comp_long, aes(sample_id, pct, fill = category)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = CAT_PAL) +
  labs(x = NULL, y = "percent of reads", fill = NULL) +
  theme_bw()

# mirTrace composition views: group mean percent, per-sample counts and group
# mean counts. Counts use the mirTrace-passed total from the read funnel.
base_cnt <- funnel$reads_mirtrace_passed
comp_cnt <- copy(comp)
for (cat in categories) comp_cnt[[cat]] <- comp[[cat]] / 100 * base_cnt
comp_cnt_long <- melt(comp_cnt, id.vars = c("sample_id", "condition", "norm_group"),
                      measure.vars = categories, variable.name = "category", value.name = "value")
comp_cnt_long[, sample_id := factor(sample_id, levels = levels(qc$sample_id))]
comp_cnt_long[, category := factor(category, levels = categories)]

comp_group_pct <- comp_long[, .(value = mean(pct)), by = .(norm_group, category)]
comp_group_pct[, category := factor(category, levels = categories)]
comp_group_cnt <- comp_cnt_long[, .(value = mean(value)), by = .(norm_group, category)]
comp_group_cnt[, category := factor(category, levels = categories)]

p_stack_group_pct <- ggplot(comp_group_pct, aes(norm_group, value, fill = category)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = CAT_PAL) +
  labs(x = NULL, y = "mean percent of reads", fill = NULL) + theme_bw()
p_stack_sample_cnt <- ggplot(comp_cnt_long, aes(sample_id, value, fill = category)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = CAT_PAL) +
  labs(x = NULL, y = "reads", fill = NULL) + theme_bw()
p_stack_group_cnt <- ggplot(comp_group_cnt, aes(norm_group, value, fill = category)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = CAT_PAL) +
  labs(x = NULL, y = "mean reads", fill = NULL) + theme_bw()

# Continuous miRNA fraction with the QC threshold drawn. Red dots are QC-flagged;
# black labels are annotation flags on samples without a QC flag.
qc_frac <- data.table(
  sample_id = sid,
  pct       = mirna_frac_used * 100,
  qc_flagged = sid %in% qc_flagged
)
qc_frac[, label_qc  := ifelse(sample_id %in% qc_samples, unname(label_map[as.character(sample_id)]), NA_character_)]
qc_frac[, label_ann := ifelse(sample_id %in% ann_only,   unname(label_map[as.character(sample_id)]), NA_character_)]
qc_frac[, sample_id := factor(sample_id, levels = levels(qc$sample_id))]
p_frac <- ggplot(qc_frac, aes(sample_id, pct, colour = qc_flagged)) +
  geom_point(size = 2) +
  geom_hline(yintercept = 100 * opt$qc_min_mirna_frac, linetype = "dashed", colour = "grey30") +
  geom_text(data = qc_frac[!is.na(label_qc)], aes(x = sample_id, y = pct, label = label_qc),
            vjust = -0.8, size = 3, colour = "firebrick") +
  geom_text(data = qc_frac[!is.na(label_ann)], aes(x = sample_id, y = pct, label = label_ann),
            vjust = -0.8, size = 3, colour = "black") +
  coord_flip() +
  scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "firebrick")) +
  labs(x = NULL, y = "% miRNA (endogenous)", colour = "QC flagged",
       caption = "dashed: LOW_MIRNA_FRAC threshold on the endogenous fraction; red dots = QC flagged; black labels = annotation flags") +
  theme_bw()

# ------------------------------------------------------------------------
# Outputs (published by Nextflow into deliverables/qc/)
# ------------------------------------------------------------------------
fwrite(all_flags, "deliverables/qc/qc_flags.tsv", sep = "\t", quote = FALSE, na = "")
# qc_flagged_samples.txt holds QC flags only; annotation flags never enter it.
writeLines(qc_flagged, "deliverables/qc/qc_flagged_samples.txt")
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

# run_info/qa_report.tsv: per-sample flag summary. `flags` lists every flag;
# `qc_flags` and `annotation_flags` split them by type. `pass_qc` is driven by
# QC flags only, so a sample carrying just annotation flags still passes.
qc_by_sample  <- split(as.character(qc_flag_rows$flag), as.character(qc_flag_rows$sample_id))
ann_by_sample <- split(as.character(all_flags[flag_type == "annotation", flag]),
                       as.character(all_flags[flag_type == "annotation", sample_id]))
n_by <- function(lst, s) { f <- lst[[s]]; if (is.null(f)) 0L else length(f) }
paste_by <- function(lst, s) { f <- lst[[s]]; if (is.null(f) || length(f) == 0) "" else paste(f, collapse = ",") }
dir.create("run_info", recursive = TRUE, showWarnings = FALSE)
qa <- data.frame(
  sample_id = sid,
  condition = as.character(qc$condition),
  norm_group = as.character(qc$norm_group),
  n_flags            = as.integer(vapply(sid, function(s) n_by(flag_by_sample, s), integer(1))),
  flags              = vapply(sid, function(s) paste_by(flag_by_sample, s), character(1)),
  n_qc_flags         = as.integer(vapply(sid, function(s) n_by(qc_by_sample, s), integer(1))),
  qc_flags           = vapply(sid, function(s) paste_by(qc_by_sample, s), character(1)),
  n_annotation_flags = as.integer(vapply(sid, function(s) n_by(ann_by_sample, s), integer(1))),
  annotation_flags   = vapply(sid, function(s) paste_by(ann_by_sample, s), character(1)),
  pass_qc   = !(sid %in% qc_flagged),
  stringsAsFactors = FALSE
)
write.table(qa, "run_info/qa_report.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ------------------------------------------------------------------------
# Construct probes heatmap (only when build_counts published the table)
# ------------------------------------------------------------------------
fmt_count <- function(x) {
  ifelse(is.na(x), "",
         ifelse(x >= 1e6, sprintf("%.1f M", x / 1e6),
                ifelse(x >= 1e3, sprintf("%.1f k", x / 1e3), sprintf("%.0f", x))))
}
construct_heatmap <- NULL
cprobe <- if (!is.null(opt$construct_by_probe) && file.exists(opt$construct_by_probe)) {
  fread(opt$construct_by_probe)
} else NULL
if (!is.null(cprobe) && nrow(cprobe) > 0) {
  cp <- merge(cprobe, meta[, .(sample_id, condition)], by = "sample_id", all.x = TRUE)
  cp[is.na(condition), condition := "NA"]
  cond_levels <- unique(as.character(meta$condition))
  cp[, sample_id := factor(sample_id, levels = as.character(meta$sample_id))]
  probe_levels <- unique(as.character(cprobe$probe_id[cprobe$probe_id != "ambiguous"]))
  col_levels   <- c(probe_levels, "ambiguous", "total")
  col_tot <- cp[, .(total_reads = sum(n_reads)), by = probe_id]
  samp_tot <- cp[, .(n_reads = sum(n_reads), pct_passed = sum(pct_passed)),
                 by = .(sample_id, condition)]
  samp_tot[, probe_id := "total"]
  cp[, probe_id := ifelse(probe_id == "ambiguous", "ambiguous", probe_id)]
  long <- rbind(cp[, .(sample_id, condition, probe_id, n_reads, pct_passed)],
                samp_tot[, .(sample_id, condition, probe_id, n_reads, pct_passed)], fill = TRUE)
  long[, fill_val := ifelse(probe_id == "total", NA_real_, pct_passed)]
  long[, label := sprintf("%.1f %% \u00b7 %s", pct_passed, fmt_count(n_reads))]
  long[, probe_id := factor(probe_id, levels = col_levels)]
  long[, condition := factor(condition, levels = cond_levels)]
  setorder(long, condition, sample_id, probe_id)
  col_tot_v <- col_tot$total_reads[match(col_levels, col_tot$probe_id)]
  col_tot_v[is.na(col_tot_v)] <- 0
  col_lab <- setNames(sprintf("%s (%s)", col_levels, fmt_count(col_tot_v)), col_levels)
  col_lab["total"] <- "total"
  construct_heatmap <- ggplot(long, aes(probe_id, sample_id, fill = fill_val)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = label), size = 3) +
    scale_fill_gradient(low = "white", high = "#1f77b4", trans = "sqrt",
                        na.value = "grey92", name = "% of passed") +
    scale_x_discrete(labels = col_lab, drop = FALSE) +
    labs(x = NULL, y = NULL, title = "Construct reads by probe (rows grouped by condition)",
         caption = "Each probe should only be present in its own condition; off-target cells close to zero indicate specific matching.") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# ------------------------------------------------------------------------
# Figures (PDF + PNG) — after the tables so a plotting problem cannot lose them
# ------------------------------------------------------------------------
for (v in names(ov_plots)) {
  save_plot(ov_plots[[v]], file.path("deliverables/qc/plots", paste0("qc_overview_", v)),
            width = 9, height = 8)
}
save_plot(p_stack,    "deliverables/qc/plots/composition_stacked_bar", width = 9, height = 10)
save_plot(p_stack_group_pct,  "deliverables/qc/plots/composition_stacked_bar_by_group_pct", width = 9, height = 10)
save_plot(p_stack_sample_cnt, "deliverables/qc/plots/composition_stacked_bar_by_sample_counts", width = 9, height = 10)
save_plot(p_stack_group_cnt,  "deliverables/qc/plots/composition_stacked_bar_by_group_counts", width = 9, height = 10)
save_plot(p_frac,     "deliverables/qc/plots/mirna_frac_continuous", width = 8, height = 10)
if (!is.null(construct_heatmap)) {
  # 300 dpi: the per-cell counts are read off the figure in the report, so the
  # PNG needs more resolution than the other QC plots.
  save_plot(construct_heatmap, "deliverables/qc/plots/construct_by_probe_heatmap", width = 10, height = 9, dpi = 300)
}

message(sprintf("qc_composition ok: %d QC-flagged samples, %d QC flag rows, %d annotation flag rows (%d DOMINANT_SEQ, %d CONSTRUCT_FRAC), %d contrasts.",
                length(qc_flagged), nrow(qc_flag_rows), nrow(dom_rows) + nrow(con_rows),
                nrow(dom_rows), nrow(con_rows), uniqueN(comp_delta$contrast_id)))
