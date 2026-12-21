#!/usr/bin/env Rscript
# Summarize DE runs and compare main against each sensitivity.
# Reads the published outdir tree (deliverables/de and raw/deseq2).

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
})

option_list <- list(
  make_option("--outdir", type = "character", help = "pipeline outdir [required]"),
  make_option("--alpha", type = "double", help = "FDR threshold [required]"),
  make_option("--delta_warn", type = "double",
              help = "warn when |median dlog2FC| (run_b - run_a) exceeds this [required]"),
  make_option("--expected_runs", type = "character",
              default = "main,sens_condition,sens_mature,sens_no_qc_flagged,sens_total_norm",
              help = "comma-separated sensitivity run names; any other raw/deseq2/sens_* is an error")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Summarize DE runs and concordance."))

for (a in c("outdir", "alpha", "delta_warn")) {
  if (is.null(opt[[a]])) stop(sprintf("Missing required argument --%s. Run with --help.", a), call. = FALSE)
}
if (is.null(opt$expected_runs) || !nzchar(opt$expected_runs)) {
  stop("--expected_runs is empty.", call. = FALSE)
}
if (!dir.exists(opt$outdir)) stop(sprintf("--outdir does not exist: %s", opt$outdir), call. = FALSE)

alpha     <- opt$alpha
expected  <- trimws(strsplit(opt$expected_runs, ",", fixed = TRUE)[[1]])
main_root <- file.path(opt$outdir, "deliverables/de")
sens_root <- file.path(opt$outdir, "raw/deseq2")

de_path <- function(run, cid) {
  if (identical(run, "main")) file.path(main_root, cid, "de_master.tsv")
  else file.path(sens_root, run, cid, "de_master.tsv")
}
contrast_ids <- function(dir) {
  if (!dir.exists(dir)) return(character(0))
  sub <- list.dirs(dir, recursive = FALSE)
  sub[file.exists(file.path(sub, "de_master.tsv"))]
}

# main contrasts + sensitivity runs
main_dirs   <- contrast_ids(main_root)
main_cids   <- basename(main_dirs)
sens_runs   <- list.dirs(sens_root, recursive = FALSE)
sens_runs   <- basename(sens_runs[startsWith(basename(sens_runs), "sens_")])
sens_runs   <- sens_runs[order(sens_runs)]
# Stale or hand-made sensitivity directories would silently pollute de_summary and
# concordance (e.g. an old sens_no_flagged next to the current sens_no_qc_flagged).
unexpected <- setdiff(sens_runs, expected)
if (length(unexpected) > 0) {
  stop(sprintf(paste0("Unexpected DE run(s) under %s: %s\n",
                      "  Expected: %s\n",
                      "  Fix:     remove the stale directory, or add the run to expected_runs."),
               file.path(opt$outdir, "raw/deseq2"),
               paste(unexpected, collapse = ", "),
               paste(expected, collapse = ", ")), call. = FALSE)
}

read_de <- function(run, cid) {
  p <- de_path(run, cid)
  if (file.exists(p)) fread(p) else NULL
}

# ------------------------------------------------------------------------
# de_summary.tsv
# ------------------------------------------------------------------------
summarize <- function(dt, run, cid) {
  data.table(
    run         = run,
    contrast_id = cid,
    n_tested    = sum(!is.na(dt$pvalue)),
    n_up        = sum(dt$direction == "up", na.rm = TRUE),
    n_down      = sum(dt$direction == "down", na.rm = TRUE),
    n_sig_lfc1  = sum(dt$sig_lfc1, na.rm = TRUE)
  )
}

sens_cids <- unlist(lapply(sens_runs, function(r) basename(contrast_ids(file.path(sens_root, r)))))
all_cids  <- sort(unique(c(main_cids, sens_cids)))

summary_rows <- list()
for (cid in all_cids) {
  for (run in c("main", sens_runs)) {
    dt <- read_de(run, cid)
    if (!is.null(dt) && nrow(dt) > 0) summary_rows[[length(summary_rows) + 1]] <- summarize(dt, run, cid)
  }
}
de_summary <- if (length(summary_rows) > 0) rbindlist(summary_rows) else
  data.table(run = character(), contrast_id = character(), n_tested = integer(),
             n_up = integer(), n_down = integer(), n_sig_lfc1 = integer())

# ------------------------------------------------------------------------
# concordance.tsv — main vs each sensitivity, per contrast
# ------------------------------------------------------------------------
conc_rows <- list()
for (cid in main_cids) {
  m <- read_de("main", cid)
  if (is.null(m)) next
  for (run in sens_runs) {
    s <- read_de(run, cid)
    if (is.null(s)) next
    j <- merge(m[, .(mirna, lfc_main = log2FC_shrunk, padj_main = padj)],
               s[, .(mirna, lfc_sens = log2FC_shrunk, padj_sens = padj)],
               by = "mirna")
    ok <- !is.na(j$lfc_main) & !is.na(j$lfc_sens)
    # A rank correlation is blind to a constant shift, so it stays near 1 when a
    # normalisation change moves every log2FC. The median delta (run_b - run_a)
    # and the slope expose that; the n_sig_* columns show how the significant set
    # moves (shared / main-only / sens-only / opposite sign).
    rho    <- if (sum(ok) >= 3) stats::cor(j$lfc_main[ok], j$lfc_sens[ok], method = "spearman") else NA_real_
    slope  <- if (sum(ok) >= 3) unname(stats::coef(stats::lm(j$lfc_sens[ok] ~ j$lfc_main[ok]))[2]) else NA_real_
    med_d  <- if (sum(ok) >= 1) stats::median(j$lfc_sens[ok] - j$lfc_main[ok]) else NA_real_
    sig_main <- !is.na(j$padj_main) & j$padj_main < alpha
    sig_sens <- !is.na(j$padj_sens) & j$padj_sens < alpha
    shared   <- sig_main & sig_sens & ok
    conc_rows[[length(conc_rows) + 1]] <- data.table(
      contrast_id         = cid,
      run_a               = "main",
      run_b               = run,
      n_common            = sum(ok),
      spearman_log2fc     = rho,
      median_delta_log2fc = med_d,
      slope_log2fc        = slope,
      n_sig_shared        = sum(sig_main & sig_sens),
      n_sig_main_only     = sum(sig_main & !sig_sens),
      n_sig_sens_only     = sum(!sig_main & sig_sens),
      n_sig_discordant    = sum(shared & ((j$lfc_main > 0) != (j$lfc_sens > 0)))
    )
  }
}
concordance <- if (length(conc_rows) > 0) rbindlist(conc_rows) else
  data.table(contrast_id = character(), run_a = character(), run_b = character(),
             n_common = integer(), spearman_log2fc = numeric(),
             median_delta_log2fc = numeric(), slope_log2fc = numeric(),
             n_sig_shared = integer(), n_sig_main_only = integer(),
             n_sig_sens_only = integer(), n_sig_discordant = integer())

# Warn (do not fail): a large shift means the sensitivity changes the result, not
# just the ranking. The report shows the same flag.
if (nrow(concordance) > 0) {
  big <- concordance[!is.na(median_delta_log2fc) & abs(median_delta_log2fc) > opt$delta_warn]
  if (nrow(big) > 0) {
    warning(sprintf(paste0("concordance: %d row(s) with |median dlog2FC| > %s: %s\n",
                           "  a normalisation change moves the log2FC, so read past the Spearman value."),
                    nrow(big), opt$delta_warn,
                    paste(sprintf("%s %s (%.2f)", big$contrast_id, big$run_b, big$median_delta_log2fc),
                          collapse = "; ")),
            call. = FALSE)
  }
}

# ------------------------------------------------------------------------
# deseq2_fit_summary.tsv — join the per-group fit summaries written by deseq2_group.R
# ------------------------------------------------------------------------
fit_files <- list.files(sens_root, pattern = "^fit_summary\\.tsv$",
                        recursive = TRUE, full.names = TRUE)
fit_summary <- if (length(fit_files) > 0) rbindlist(lapply(fit_files, fread), fill = TRUE) else
  data.table()
if (nrow(fit_summary) > 0) setorder(fit_summary, group, run, contrast_id)

# ------------------------------------------------------------------------
# Outputs (published to deliverables/de/ and run_info/). Written before the
# figures so a plotting problem never loses the tables.
# ------------------------------------------------------------------------
dir.create(file.path("deliverables/de"), recursive = TRUE, showWarnings = FALSE)
fwrite(de_summary,  "deliverables/de/de_summary.tsv",  sep = "\t", quote = FALSE, na = "")
fwrite(concordance, "deliverables/de/concordance.tsv", sep = "\t", quote = FALSE, na = "")

dir.create("run_info", recursive = TRUE, showWarnings = FALSE)
fwrite(fit_summary, "run_info/deseq2_fit_summary.tsv", sep = "\t", quote = FALSE, na = "")

# ------------------------------------------------------------------------
# size_factor_vs_depth — per-sample DE size factor vs miRNA depth, by group
# ------------------------------------------------------------------------
qc_path <- file.path(opt$outdir, "deliverables/qc/qc_table.tsv")
sf_files <- list.files(sens_root, pattern = "^size_factors\\.tsv$",
                       recursive = TRUE, full.names = TRUE)
sf_files <- sf_files[basename(dirname(sf_files)) != "all"]
plot_dt <- data.table(sample_id = character(), mirna_reads_mirtop = numeric(),
                      size_factor = numeric(), norm_group = character())
if (length(sf_files) > 0 && file.exists(qc_path)) {
  qc <- fread(qc_path)[, .(sample_id, mirna_reads_mirtop, condition, norm_group)]
  sf_all <- rbindlist(lapply(sf_files, function(p) {
    d <- fread(p); d[, group := basename(dirname(p))]; d
  }))
  plot_dt <- merge(sf_all, qc, by = "sample_id")
}
dir.create("deliverables/qc/plots", recursive = TRUE, showWarnings = FALSE)
p_sf <- ggplot(plot_dt, aes(mirna_reads_mirtop, size_factor, color = norm_group)) +
  geom_point(size = 2.2) +
  scale_x_log10() +
  labs(x = "miRNA reads (mirtop)", y = "DE size factor", color = "norm_group",
       title = "Size factor vs miRNA depth") +
  theme_bw()
ggsave("deliverables/qc/plots/size_factor_vs_depth.pdf", p_sf, width = 7, height = 5, device = "pdf")
ggsave("deliverables/qc/plots/size_factor_vs_depth.png", p_sf, width = 7, height = 5, dpi = 150)

message(sprintf("summarize_de ok: %d summary rows, %d concordance rows, %d sensitivity runs, %d fit rows.",
                nrow(de_summary), nrow(concordance), length(sens_runs), nrow(fit_summary)))
