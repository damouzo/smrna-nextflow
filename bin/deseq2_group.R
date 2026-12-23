#!/usr/bin/env Rscript
# DESeq2 per norm_group. One invocation handles one group (or "all") and
# every run (main + sensitivities). main writes deliverables; sensitivities raw.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

option_list <- list(
  make_option("--counts_mirtop", type = "character", help = "counts_mirtop.tsv [required]"),
  make_option("--counts_mature", type = "character", help = "counts_mature.tsv [required]"),
  make_option("--samplesheet", type = "character", help = "samplesheet_validated.csv [required]"),
  make_option("--contrasts", type = "character", help = "contrasts_validated.csv [required]"),
  make_option("--qc_flagged", type = "character", help = "qc_flagged_samples.txt [required]"),
  make_option("--smallrna_totals", type = "character", default = NULL,
              help = "smallrna_totals.tsv (endogenous small RNA total per sample) [optional]"),
  make_option("--group", type = "character", help = "norm_group value, or 'all' [required]"),
  make_option("--count_source", type = "character", help = "mirtop or mature [required]"),
  make_option("--min_cpm", type = "double", help = "min CPM [required]"),
  make_option("--min_total_count", type = "double", help = "min total count [required]"),
  make_option("--alpha", type = "double", help = "FDR threshold [required]"),
  make_option("--lfc_flag", type = "double", help = "sig_lfc1 |log2FC| threshold [required]"),
  make_option("--shrink_type", type = "character", help = "lfcShrink type [required]"),
  make_option("--n_top_var", type = "integer", help = "miRNAs used for PCA [required]"),
  make_option("--batch_col", type = "character", default = NULL, help = "samplesheet batch column (e.g. batch) [optional]"),
  make_option("--seed", type = "integer", help = "random seed [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "DESeq2 per norm_group."))

for (a in c("counts_mirtop", "counts_mature", "samplesheet", "contrasts", "qc_flagged",
            "group", "count_source", "min_cpm", "min_total_count", "alpha",
            "lfc_flag", "shrink_type", "n_top_var", "seed")) {
  if (is.null(opt[[a]])) stop(sprintf("Missing required argument --%s. Run with --help.", a), call. = FALSE)
}
for (p in c(opt$counts_mirtop, opt$counts_mature, opt$samplesheet, opt$contrasts)) {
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

group <- opt$group
meta  <- fread(opt$samplesheet)
con   <- fread(opt$contrasts)
qc_flagged <- if (file.exists(opt$qc_flagged)) readLines(opt$qc_flagged, warn = FALSE) else character(0)

read_counts <- function(path) {
  m <- fread(path)
  mat <- as.matrix(m[, -1, with = FALSE])
  rownames(mat) <- m[[1]]
  mat
}
counts_mirtop <- read_counts(opt$counts_mirtop)
counts_mature <- read_counts(opt$counts_mature)
main_counts   <- if (identical(opt$count_source, "mature")) counts_mature else counts_mirtop

# Endogenous small RNA total per sample, used as an external size factor by the
# sens_total_norm sensitivity. NULL when the file is absent, so the run is skipped.
smallrna_total <- NULL
if (!is.null(opt$smallrna_totals) && nzchar(opt$smallrna_totals) && file.exists(opt$smallrna_totals)) {
  srt <- fread(opt$smallrna_totals)
  if (all(c("sample_id", "total_smallrna") %in% names(srt))) {
    smallrna_total <- stats::setNames(as.numeric(srt$total_smallrna), as.character(srt$sample_id))
  } else {
    warning("smallrna_totals is missing sample_id/total_smallrna; sens_total_norm skipped.", call. = FALSE)
  }
}

grp_samples <- if (identical(group, "all")) as.character(meta$sample_id) else
  as.character(meta$sample_id[meta$norm_group == group])
if (length(grp_samples) == 0) stop(sprintf("norm_group '%s' has no samples.", group), call. = FALSE)

grp_con <- if (identical(group, "all")) con[0] else con[norm_group == group]
if (nrow(grp_con) > 0 && any(as.character(grp_con$variable) != "condition")) {
  warning("Some contrasts use a variable other than 'condition'; condition is always in the model.", call. = FALSE)
}

meta_idx <- setNames(seq_len(nrow(meta)), as.character(meta$sample_id))

# ------------------------------------------------------------------------
# Design: per group, ~ <batch_col> + condition when the batch column has >= 2
# non-empty levels and the design matrix is full rank; else ~ condition.
# Donor groups with an empty batch column fall back to ~ condition and do not
# block the cell-line groups.
# ------------------------------------------------------------------------
batch_col <- if (!is.null(opt$batch_col) && nzchar(opt$batch_col)) opt$batch_col else NULL
batch_usable <- FALSE
if (!is.null(batch_col)) {
  if (!batch_col %in% names(meta)) {
    message(sprintf("batch_col '%s' is not a samplesheet column; using ~ condition.", batch_col))
  } else {
    v <- as.character(meta[[batch_col]][meta_idx[grp_samples]])
    v[is.na(v)] <- ""
    if (all(nzchar(v)) && length(unique(v)) >= 2) {
      col_tmp <- data.frame(batch = factor(v),
                            condition = factor(as.character(meta$condition[meta_idx[grp_samples]])))
      mm <- model.matrix(~ batch + condition, data = col_tmp)
      batch_usable <- qr(mm)$rank == ncol(mm)
      if (!batch_usable) {
        message(sprintf("group '%s': batch '%s' is confounded with condition; using ~ condition.", group, batch_col))
      }
    }
  }
}
main_design <- if (batch_usable) sprintf("~ %s + condition", batch_col) else "~ condition"
message(sprintf("group '%s': main design %s", group, main_design))

# ------------------------------------------------------------------------
# DESeq2 helpers. build_dds/fit_dds return the method that was actually used
# (ratio/poscounts, parametric/local/mean) plus the filter counts, so the fit
# summary can record what happened per group and run.
# ------------------------------------------------------------------------
build_dds <- function(counts, sel, design_str, ext_sf = NULL) {
  sel <- sel[sel %in% colnames(counts)]
  col <- data.frame(row.names = sel,
                    condition = factor(as.character(meta$condition[meta_idx[sel]])))
  if (!is.null(batch_col) && batch_col %in% names(meta)) {
    col[[batch_col]] <- factor(as.character(meta[[batch_col]][meta_idx[sel]]))
  }
  mat <- counts[, sel, drop = FALSE]
  cpm <- sweep(mat, 2, pmax(colSums(mat), 1), "/") * 1e6
  min_samples <- min(table(col$condition))
  fail_cpm <- rowSums(cpm >= opt$min_cpm) < min_samples
  fail_tot <- rowSums(mat) < opt$min_total_count
  keep <- !fail_cpm & !fail_tot
  sf_method <- "ratio"
  dds <- DESeqDataSetFromMatrix(mat[keep, , drop = FALSE], col, design = as.formula(design_str))
  if (!is.null(ext_sf)) {
    # External size factors (e.g. the endogenous small RNA total). Centred to a
    # geometric mean of 1 so the normalised counts stay on the usual scale; only
    # the ratios between samples matter for the fold changes.
    sf <- ext_sf[sel]
    if (anyNA(sf) || any(!is.finite(sf)) || any(sf <= 0)) {
      stop(sprintf("sens_total_norm: total small RNA is missing or non-positive for group '%s'.", group), call. = FALSE)
    }
    sf <- sf / exp(mean(log(sf)))
    sizeFactors(dds) <- sf
    sf_method <- "external_smallrna"
  } else {
    dds <- tryCatch(estimateSizeFactors(dds, type = "ratio"),
                    error = function(e) {
                      message("size factors: ratio failed, using poscounts")
                      sf_method <<- "poscounts"
                      estimateSizeFactors(dds, type = "poscounts")
                    })
  }
  list(dds = dds, sf_method = sf_method,
       n_genes_in = nrow(mat), n_fail_cpm = sum(fail_cpm),
       n_fail_min_total = sum(fail_tot), n_fail_any = sum(!keep),
       n_genes_after_filter = sum(keep))
}

fit_dds <- function(dds) {
  fit_type <- "parametric"
  dds <- tryCatch(DESeq(dds, fitType = "parametric", quiet = TRUE),
           error = function(e) {
             message("fitType parametric failed, trying local")
             fit_type <<- "local"
             tryCatch(DESeq(dds, fitType = "local", quiet = TRUE),
                      error = function(e2) {
                        message("fitType local failed, using mean")
                        fit_type <<- "mean"
                        DESeq(dds, fitType = "mean", quiet = TRUE)
                      })
           })
  list(dds = dds, fit_type = fit_type)
}

# One row of deseq2_fit_summary.tsv. build_info/fit_type/dds may be NULL for a
# run that was skipped entirely (NA diagnostics).
fit_row <- function(run_name, design, build_info = NULL, fit_type = NA_character_,
                    dds = NULL, contrast_id = "", n_padj_NA = NA_integer_,
                    n_cook_outlier = NA_integer_, n_tested = NA_integer_,
                    sens_skipped_reason = "") {
  sf_min <- sf_max <- NA_real_
  if (!is.null(dds)) {
    sf <- sizeFactors(dds)
    sf_min <- min(sf); sf_max <- max(sf)
  }
  data.table(
    group = group, run = run_name, contrast_id = contrast_id, design = design,
    size_factors_method = if (is.null(build_info)) NA_character_ else build_info$sf_method,
    fitType_used = fit_type,
    n_genes_in = if (is.null(build_info)) NA_integer_ else build_info$n_genes_in,
    n_fail_cpm = if (is.null(build_info)) NA_integer_ else build_info$n_fail_cpm,
    n_fail_min_total = if (is.null(build_info)) NA_integer_ else build_info$n_fail_min_total,
    n_fail_any = if (is.null(build_info)) NA_integer_ else build_info$n_fail_any,
    n_genes_after_filter = if (is.null(build_info)) NA_integer_ else build_info$n_genes_after_filter,
    size_factor_min = sf_min, size_factor_max = sf_max,
    n_padj_NA = n_padj_NA, n_cook_outlier = n_cook_outlier, n_tested = n_tested,
    sens_skipped_reason = sens_skipped_reason
  )
}

de_table <- function(dds, contrast_id, reference, treatment) {
  res <- results(dds, contrast = c("condition", treatment, reference))
  shr <- lfcShrink(dds, contrast = c("condition", treatment, reference),
                   type = opt$shrink_type, quiet = TRUE)
  norm <- counts(dds, normalized = TRUE)
  is_ref <- colData(dds)$condition == reference
  is_trt <- colData(dds)$condition == treatment
  dt <- data.table(
    mirna          = rownames(res),
    baseMean       = res$baseMean,
    log2FC_mle     = res$log2FoldChange,
    log2FC_shrunk  = shr$log2FoldChange,
    lfcSE          = res$lfcSE,
    stat           = res$stat,
    pvalue         = res$pvalue,
    padj           = res$padj
  )
  dt[, direction := fifelse(!is.na(padj) & padj < opt$alpha,
                            fifelse(log2FC_shrunk > 0, "up", "down"), "ns")]
  dt[, sig_lfc1 := !is.na(padj) & padj < opt$alpha & abs(log2FC_shrunk) >= opt$lfc_flag]
  dt[, n_reference := sum(is_ref)]
  dt[, n_comparison := sum(is_trt)]
  dt[, mean_norm_count_reference := rowMeans(norm[, is_ref, drop = FALSE])]
  dt[, mean_norm_count_comparison := rowMeans(norm[, is_trt, drop = FALSE])]
  dt[]
}

write_de <- function(dt, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(dt, file.path(dir, "de_master.tsv"), sep = "\t", quote = FALSE, na = "")
  fwrite(dt[!is.na(padj) & padj < opt$alpha], file.path(dir, "de_significant.tsv"),
         sep = "\t", quote = FALSE, na = "")
  fwrite(dt[!is.na(padj) & padj < opt$alpha & abs(log2FC_shrunk) >= opt$lfc_flag],
         file.path(dir, "de_significant_lfc1.tsv"), sep = "\t", quote = FALSE, na = "")
}

# Per-sample normalized counts of the top significant miRNAs, so a hit driven
# by a single sample is visible. Written next to the contrast deliverables.
write_norm_counts <- function(dds, dt, out_dir, n_top = 20) {
  sig <- dt[!is.na(padj) & padj < opt$alpha & abs(log2FC_shrunk) >= opt$lfc_flag]
  if (nrow(sig) == 0) return(invisible(NULL))
  mirs <- sig[order(-abs(log2FC_shrunk))][seq_len(min(n_top, .N))]$mirna
  norm <- counts(dds, normalized = TRUE)
  mirs <- mirs[mirs %in% rownames(norm)]
  if (length(mirs) == 0) return(invisible(NULL))
  long <- data.table(
    sample_id  = rep(colnames(norm), each = length(mirs)),
    mirna      = rep(mirs, times = ncol(norm)),
    norm_count = as.vector(norm[mirs, , drop = FALSE])
  )
  cond <- data.table(sample_id = colnames(norm),
                     condition = as.character(colData(dds)$condition))
  long <- merge(long, cond, by = "sample_id")
  long[, mirna := factor(mirna, levels = mirs)]
  fwrite(long, file.path(out_dir, "norm_counts_top.tsv"), sep = "\t", quote = FALSE, na = "")
  p <- ggplot(long, aes(sample_id, norm_count, color = condition)) +
    geom_point(size = 2) +
    scale_y_log10() +
    facet_wrap(~ mirna, scales = "free_y") +
    labs(x = NULL, y = "normalized counts (log10)", color = NULL,
         title = "Normalized counts of top DE miRNAs") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  ggsave(file.path(out_dir, "plots", "norm_counts_top.pdf"), p, width = 9, height = 7, device = "pdf")
  ggsave(file.path(out_dir, "plots", "norm_counts_top.png"), p, width = 9, height = 7, dpi = 150)
  invisible(NULL)
}

# ------------------------------------------------------------------------
# Exploration (main only): VST, PCA, sample distances
# ------------------------------------------------------------------------
explore <- function(dds, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # vst() subsamples nsub=1000 rows and errors when there are fewer; fall back
  # to the full transformation for small designs.
  vsd <- if (nrow(dds) < 1000) varianceStabilizingTransformation(dds, blind = TRUE) else vst(dds, blind = TRUE)
  v <- assay(vsd)
  ntop <- min(opt$n_top_var, nrow(v))
  v <- v[order(apply(v, 1, stats::var), decreasing = TRUE)[seq_len(ntop)], , drop = FALSE]
  pca <- prcomp(t(v))

  coords <- data.table(sample_id = rownames(pca$x),
                       PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                       condition = colData(dds)$condition,
                       norm_group = as.character(meta$norm_group[match(rownames(pca$x), as.character(meta$sample_id))]),
                       batch = if (!is.null(batch_col) && batch_col %in% names(colData(dds)))
                                 as.character(colData(dds)[[batch_col]]) else NA_character_)
  coords[, qc_flagged := sample_id %in% qc_flagged]
  fwrite(coords, file.path(out_dir, "pca_coords.tsv"), sep = "\t", quote = FALSE, na = "")

  # One PCA per colour variable: condition (corona) and, when every sample has
  # a batch, batch (default hue). Each is saved twice: without the QC-flagged ring
  # ("clean") and with it ("flagged"), so the report can toggle the third tab.
  save_pca <- function(p, stem) {
    ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = 7, height = 6, device = "pdf")
    ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = 7, height = 6, dpi = 150)
  }
  pca_base <- function(col_aes, rings) {
    p <- ggplot(coords, col_aes) +
      geom_point(size = 3, stroke = 0.5)
    if (rings) p <- p + geom_point(data = coords[qc_flagged == TRUE], color = "black", size = 3, shape = 1)
    p + ggrepel::geom_text_repel(aes(label = sample_id), size = 2.5, show.legend = FALSE) +
      theme_bw()
  }
  cond_clean <- pca_base(aes(PC1, PC2, color = condition), rings = FALSE) +
    scale_color_manual(values = corona_pal(levels(coords$condition))) + labs(color = "condition")
  cond_ring  <- pca_base(aes(PC1, PC2, color = condition), rings = TRUE) +
    scale_color_manual(values = corona_pal(levels(coords$condition))) + labs(color = "condition")
  save_pca(cond_clean, "pca_condition_clean")
  save_pca(cond_ring,  "pca_condition_flagged")
  save_pca(cond_ring,  "pca_condition")   # kept for backward compatibility
  # Batch PCA only when every sample has one: an all-NA column would map every
  # point to NA (the donor groups have no batch).
  if (!anyNA(coords$batch) && uniqueN(coords$batch) > 1) {
    batch_clean <- pca_base(aes(PC1, PC2, color = batch), rings = FALSE) + labs(color = "batch")
    batch_ring  <- pca_base(aes(PC1, PC2, color = batch), rings = TRUE)  + labs(color = "batch")
    save_pca(batch_clean, "pca_batch_clean")
    save_pca(batch_ring,  "pca_batch_flagged")
    save_pca(batch_ring,  "pca_batch")   # kept for backward compatibility
  }
  # Colour by norm_group only for the all-samples PCA: inside a single group it is
  # constant. Drives the third colour-by tab in the report.
  if (basename(out_dir) == "all" && uniqueN(coords$norm_group) > 1) {
    grp_clean <- pca_base(aes(PC1, PC2, color = norm_group), rings = FALSE) +
      scale_color_manual(values = corona_pal(levels(factor(coords$norm_group)))) + labs(color = "norm_group")
    grp_ring  <- pca_base(aes(PC1, PC2, color = norm_group), rings = TRUE) +
      scale_color_manual(values = corona_pal(levels(factor(coords$norm_group)))) + labs(color = "norm_group")
    save_pca(grp_clean, "pca_group_clean")
    save_pca(grp_ring,  "pca_group_flagged")
  }

  # Euclidean sample-to-sample distance on the VST values; the legend spans the
  # observed min..max (0 = a sample against itself), not a correlation.
  samp_dists <- dist(t(assay(vsd)))
  m <- as.matrix(samp_dists)
  cd <- as.data.frame(colData(dds))
  ann <- data.frame(condition = as.character(cd[rownames(m), "condition"]), row.names = rownames(m))
  pheatmap(m, filename = file.path(out_dir, "sample_distance_heatmap.pdf"),
           main = "Sample-distance heatmap", annotation_col = ann)
  grDevices::png(file.path(out_dir, "sample_distance_heatmap.png"), width = 1400, height = 1200, res = 150)
  pheatmap(m, main = "Sample-distance heatmap", annotation_col = ann)
  grDevices::dev.off()
}

# ------------------------------------------------------------------------
# Contrast PCA (main only): VST/PCA restricted to the contrast's own samples
# (reference + comparison), so the plot shows only that comparison.
# ------------------------------------------------------------------------
contrast_pca <- function(dds, ref, trt, out_dir) {
  sel <- colnames(dds)[colData(dds)$condition %in% c(ref, trt)]
  if (length(sel) < 3) return(invisible(NULL))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  sub <- dds[, sel]
  vsd <- if (nrow(sub) < 1000) varianceStabilizingTransformation(sub, blind = TRUE) else vst(sub, blind = TRUE)
  v <- assay(vsd)
  ntop <- min(opt$n_top_var, nrow(v))
  v <- v[order(apply(v, 1, stats::var), decreasing = TRUE)[seq_len(ntop)], , drop = FALSE]
  pca <- prcomp(t(v))

  coords <- data.table(sample_id = rownames(pca$x),
                       PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                       condition = colData(sub)$condition)
  coords[, qc_flagged := sample_id %in% qc_flagged]
  fwrite(coords, file.path(out_dir, "pca_coords.tsv"), sep = "\t", quote = FALSE, na = "")

  pca_plot <- ggplot(coords, aes(PC1, PC2, color = condition)) +
    geom_point(size = 3, stroke = 0.5) +
    geom_point(data = coords[qc_flagged == TRUE], color = "black", size = 3, shape = 1) +
    ggrepel::geom_text_repel(aes(label = sample_id), size = 2.5, show.legend = FALSE) +
    labs(color = "condition") +
    theme_bw()
  ggsave(file.path(out_dir, "pca.pdf"), pca_plot, width = 6, height = 5, device = "pdf")
  ggsave(file.path(out_dir, "pca.png"), pca_plot, width = 6, height = 5, dpi = 150)
  invisible(NULL)
}

# ------------------------------------------------------------------------
# Runs
# ------------------------------------------------------------------------
runs <- list(main = list(counts = main_counts, samples = grp_samples, design = main_design))
if (!identical(group, "all")) {
  if (!identical(opt$count_source, "mature")) {
    runs$sens_mature <- list(counts = counts_mature, samples = grp_samples, design = main_design)
  }
  nf_samples <- setdiff(grp_samples, qc_flagged)
  if (length(nf_samples) < length(grp_samples)) {
    runs$sens_no_qc_flagged <- list(counts = main_counts, samples = nf_samples, design = main_design)
  }
  if (batch_usable) {
    runs$sens_condition <- list(counts = main_counts, samples = grp_samples, design = "~ condition")
  }
  if (!is.null(smallrna_total) && all(grp_samples %in% names(smallrna_total))) {
    srt_v <- smallrna_total[grp_samples]
    if (all(is.finite(srt_v)) && all(srt_v > 0)) {
      runs$sens_total_norm <- list(counts = main_counts, samples = grp_samples,
                                   design = main_design, ext_sf = smallrna_total)
    } else {
      warning(sprintf("sens_total_norm skipped: total small RNA is missing or non-positive for some sample in group '%s'.", group), call. = FALSE)
    }
  }
}

fit_rows <- list()
add_fit <- function(x) fit_rows[[length(fit_rows) + 1]] <<- x

for (run_name in names(runs)) {
  r  <- runs[[run_name]]
  bi <- build_dds(r$counts, r$samples, r$design, r$ext_sf)
  dds <- bi$dds

  if (identical(run_name, "main")) {
    dir.create(file.path("raw/deseq2", group), recursive = TRUE, showWarnings = FALSE)
    sf <- data.table(sample_id = colnames(dds), size_factor = sizeFactors(dds))
    fwrite(sf, file.path("raw/deseq2", group, "size_factors.tsv"), sep = "\t", quote = FALSE)
    fc <- data.table(mirna = rownames(counts(dds)), as.data.table(counts(dds)))
    fwrite(fc, file.path("raw/deseq2", group, "filtered_counts.tsv"), sep = "\t", quote = FALSE)
  }

  # All group: exploration only, no DE
  if (identical(group, "all")) {
    if (identical(run_name, "main")) {
      fi <- fit_dds(dds); dds <- fi$dds
      explore(dds, file.path("deliverables/qc", group))
      saveRDS(dds, file.path("raw/deseq2", group, "dds.rds"))
      add_fit(fit_row(run_name, r$design, bi, fi$fit_type, dds))
    }
    next
  }

  fi  <- fit_dds(dds); dds <- fi$dds
  if (identical(run_name, "main")) {
    saveRDS(dds, file.path("raw/deseq2", group, "dds.rds"))
    explore(dds, file.path("deliverables/qc", group))
  }

  for (i in seq_len(nrow(grp_con))) {
    cid <- as.character(grp_con$contrast_id[i])
    ref <- as.character(grp_con$reference[i])
    trt <- as.character(grp_con$treatment[i])
    n_ref <- sum(colData(dds)$condition == ref)
    n_trt <- sum(colData(dds)$condition == trt)
    if (n_ref < 2 || n_trt < 2) {
      lvl    <- if (n_ref < 2) ref else trt
      n_lvl  <- if (n_ref < 2) n_ref else n_trt
      reason <- sprintf("skipped: %d samples in level '%s'", n_lvl, lvl)
      message(sprintf("%s / %s: %s", run_name, cid, reason))
      add_fit(fit_row(run_name, r$design, bi, fi$fit_type, dds,
                      contrast_id = cid, sens_skipped_reason = reason))
      next
    }
    res <- results(dds, contrast = c("condition", trt, ref))
    add_fit(fit_row(run_name, r$design, bi, fi$fit_type, dds, contrast_id = cid,
                    n_padj_NA = sum(is.na(res$padj)),
                    n_cook_outlier = sum(is.na(res$pvalue) & res$baseMean > 0),
                    n_tested = sum(!is.na(res$pvalue))))
    dt <- de_table(dds, cid, ref, trt)
    if (identical(run_name, "main")) {
      write_de(dt, file.path("deliverables/de", cid))
      dir.create(file.path("deliverables/de", cid, "plots"), recursive = TRUE, showWarnings = FALSE)
      sig <- dt[!is.na(padj) & padj < opt$alpha & abs(log2FC_shrunk) >= opt$lfc_flag]
      lab <- sig[order(padj)][seq_len(min(15, nrow(sig)))]
      volcano <- ggplot(dt, aes(log2FC_shrunk, -log10(padj), color = direction)) +
        geom_point(alpha = 0.6) +
        geom_text_repel(data = lab, aes(label = mirna), size = 2.5, show.legend = FALSE) +
        scale_color_manual(values = c(up = "#d73027", down = "#4575b4", ns = "grey70"),
                           breaks = c("up", "down", "ns"), drop = FALSE) +
        labs(x = "log2FC (shrunken)", y = "-log10(padj)", color = NULL) +
        theme_bw()
      ggsave(file.path("deliverables/de", cid, "plots", "volcano.pdf"), volcano, width = 7, height = 6, device = "pdf")
      ggsave(file.path("deliverables/de", cid, "plots", "volcano.png"), volcano, width = 7, height = 6, dpi = 150)
      contrast_pca(dds, ref, trt, file.path("deliverables/de", cid, "plots"))
      write_norm_counts(dds, dt, file.path("deliverables/de", cid))
    } else {
      write_de(dt, file.path("raw/deseq2", run_name, cid))
    }
  }
}

# Runs omitted entirely for this group: record a row (per contrast) with the
# reason, so a missing sensitivity is visible rather than absent.
expected_runs <- c("main", "sens_mature", "sens_no_qc_flagged", "sens_condition", "sens_total_norm")
if (identical(group, "all")) expected_runs <- "main"
for (rn in setdiff(expected_runs, names(runs))) {
  reason <- switch(rn,
    sens_mature          = "skipped: count_source is mature",
    sens_no_qc_flagged   = "skipped: no QC-flagged samples in group",
    sens_condition       = "skipped: batch not estimable (~ condition)",
    sens_total_norm      = "skipped: small RNA totals not provided",
    "skipped")
  if (nrow(grp_con) > 0) {
    for (i in seq_len(nrow(grp_con))) {
      add_fit(fit_row(rn, main_design, NULL, NA_character_, NULL,
                      contrast_id = as.character(grp_con$contrast_id[i]),
                      sens_skipped_reason = reason))
    }
  } else {
    add_fit(fit_row(rn, main_design, NULL, NA_character_, NULL, sens_skipped_reason = reason))
  }
}

fit_summary <- rbindlist(fit_rows, fill = TRUE)
dir.create(file.path("raw/deseq2", group), recursive = TRUE, showWarnings = FALSE)
fwrite(fit_summary, file.path("raw/deseq2", group, "fit_summary.tsv"),
       sep = "\t", quote = FALSE, na = "")

# Completion stamp for downstream ordering
dir.create("raw/deseq2", recursive = TRUE, showWarnings = FALSE)
writeLines(group, "deseq_group.done")
message(sprintf("deseq2_group ok: group '%s', runs: %s.", group, paste(names(runs), collapse = ", ")))
