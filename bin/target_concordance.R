#!/usr/bin/env Rscript
# Cross-check smRNA miRNA targets against bulk RNA-seq differential expression.
#
# For each contrast, the bulk log2FC of the validated targets of the DE miRNAs
# is compared with the expressed-gene background (ECDF + Wilcoxon). The miRNA
# sets come from the published de_master.tsv (no sig_lfc1 filter is inherited);
# the miRNA->target map comes from functional.R, the single source of truth for
# the miRTarBase evidence filter. A gene targeted by both up and down miRNAs in
# the same contrast is dropped as ambiguous. miRNA up is expected to shift its
# targets down in bulk and vice versa; the result is "consistent with" miRNA
# regulation, never causal.
#
# Bulk columns are the bulkAnnex convention (gene_id, gene_name, baseMean,
# log2FoldChange, lfcSE, pvalue, padj); override with --col_* if they differ.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(jsonlite)
})

option_list <- list(
  make_option("--outdir", type = "character", help = "pipeline outdir [required]"),
  make_option("--target_map", type = "character", help = "validated miRNA-target map from functional.R [required]"),
  make_option("--bulk_map", type = "character", help = "JSON contrast_id -> bulk DE csv (staged filename) [required]"),
  make_option("--bulk_samplesheet", type = "character", default = NA,
              help = "bulk samplesheet, for the sample-overlap check [optional]"),
  make_option("--species", type = "character", default = "hsa", help = "species prefix (hsa, mmu) [optional]"),
  make_option("--min_basemean", type = "double", default = 10,
              help = "bulk background: minimum baseMean [optional]"),
  make_option("--min_mirnas", type = "integer", default = 5,
              help = "min DE miRNAs with a target in bulk to run the test [optional]"),
  make_option("--min_targets", type = "integer", default = 20,
              help = "min target genes present in bulk to run the test [optional]"),
  make_option("--mirna_threshold", type = "character", default = "padj",
              help = "DE miRNA set: padj | lfc1 [optional]"),
  make_option("--alpha", type = "double", help = "FDR threshold [required]"),
  make_option("--lfc_flag", type = "double", help = "|log2FC_shrunk| threshold for lfc1 [required]"),
  make_option("--col_gene_id", type = "character", default = "gene_id", help = "bulk gene id column [optional]"),
  make_option("--col_gene_name", type = "character", default = "gene_name", help = "bulk gene symbol column [optional]"),
  make_option("--col_basemean", type = "character", default = "baseMean", help = "bulk baseMean column [optional]"),
  make_option("--col_log2fc", type = "character", default = "log2FoldChange", help = "bulk log2FC column [optional]"),
  make_option("--col_lfcse", type = "character", default = "lfcSE", help = "bulk lfcSE column [optional]"),
  make_option("--col_padj", type = "character", default = "padj", help = "bulk padj column [optional]"),
  make_option("--seed", type = "integer", help = "random seed [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "miRNA-target vs bulk DE concordance."))

req <- c("outdir", "target_map", "bulk_map", "alpha", "lfc_flag", "seed")
for (a in req) if (is.null(opt[[a]])) stop(sprintf("Missing required argument --%s. Run with --help.", a), call. = FALSE)
if (!dir.exists(opt$outdir)) stop(sprintf("--outdir does not exist: %s", opt$outdir), call. = FALSE)
if (!file.exists(opt$target_map)) stop(sprintf("File not found: %s", opt$target_map), call. = FALSE)
mirna_threshold <- match.arg(opt$mirna_threshold, c("padj", "lfc1"))
set.seed(opt$seed)

# OrgDb per species; add new rows here (and to the container) to support more.
orgdb_name <- switch(opt$species,
  hsa = "org.Hs.eg.db",
  mmu = "org.Mm.eg.db",
  stop(sprintf("No OrgDb mapped for species '%s'. Add one to target_concordance.R and the container.",
               opt$species), call. = FALSE)
)
suppressPackageStartupMessages(library(orgdb_name, character.only = TRUE))
orgdb <- get(orgdb_name)

alpha <- opt$alpha

read_tsv_safe <- function(p) if (file.exists(p)) fread(p) else NULL

# ------------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------------
map <- fread(opt$target_map)
if (nrow(map) == 0) {
  stop(sprintf(paste0("Target map is empty: %s\n",
                      "  The functional module found no validated target for any tested miRNA.\n",
                      "  Fix: check mirtarbase_evidence and the miRBase version match."), opt$target_map),
       call. = FALSE)
}
for (c in c("mirna", "target_gene", "entrez_id")) {
  if (!c %in% names(map)) stop(sprintf("Target map is missing column '%s': %s", c, opt$target_map), call. = FALSE)
}
map[, entrez_id := as.character(entrez_id)]
map <- map[!is.na(entrez_id) & entrez_id != ""]

bulk_map <- fromJSON(opt$bulk_map)
if (!is.list(bulk_map) || length(bulk_map) == 0) {
  stop("--bulk_map is empty; nothing to cross-check. Set bulk_dge in params.yaml.", call. = FALSE)
}

ss_sm   <- read_tsv_safe(file.path(opt$outdir, "run_info/samplesheet_validated.csv"))
con     <- read_tsv_safe(file.path(opt$outdir, "run_info/contrasts_validated.csv"))
bulk_ss <- if (!is.na(opt$bulk_samplesheet) && file.exists(opt$bulk_samplesheet)) fread(opt$bulk_samplesheet) else NULL

# Map Ensembl gene ids to Entrez once per contrast (the target map is keyed by
# Entrez, the bulk file by Ensembl id). Unmapped ids are dropped and counted.
ensg2entrez <- function(ensg) {
  ensg <- sub("\\..*$", "", trimws(as.character(ensg)))
  u <- unique(ensg[!is.na(ensg) & nzchar(ensg)])
  if (length(u) == 0) return(data.table(ensg = character(), entrez_id = character()))
  m <- suppressWarnings(tryCatch(
    AnnotationDbi::select(orgdb, keys = u, keytype = "ENSEMBL", columns = "ENTREZID"),
    error = function(e) NULL))
  if (is.null(m) || nrow(m) == 0) return(data.table(ensg = u, entrez_id = NA_character_))
  setDT(m)
  m <- m[!is.na(ENTREZID) & !duplicated(ENSEMBL)]
  data.table(ensg = m$ENSEMBL, entrez_id = as.character(m$ENTREZID))
}

# 95% bootstrap CI of the median difference (targets - background).
boot_ci <- function(x, y, n = 1000) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < 3 || length(y) < 3) return(c(NA_real_, NA_real_))
  d <- replicate(n, stats::median(sample(x, replace = TRUE)) - stats::median(sample(y, replace = TRUE)))
  unname(stats::quantile(d, c(0.025, 0.975)))
}

dir.create("deliverables/functional", recursive = TRUE, showWarnings = FALSE)

summary_rows <- list(); mirna_rows <- list(); pair_rows <- list()
overlap_rows <- list(); ctrl_rows <- list(); shift_rows <- list(); pv_rows <- list()

for (cid in names(bulk_map)) {
  bf <- as.character(bulk_map[[cid]])
  if (!file.exists(bf)) bf <- file.path(".", basename(bf))
  if (!file.exists(bf)) { warning(sprintf("bulk DE file for '%s' not found: %s", cid, bulk_map[[cid]]), call. = FALSE); next }

  bulk <- fread(bf)
  need <- c(opt$col_gene_id, opt$col_gene_name, opt$col_basemean, opt$col_log2fc, opt$col_lfcse, opt$col_padj)
  miss <- setdiff(need, names(bulk))
  if (length(miss) > 0) {
    stop(sprintf(paste0("bulk DE file for '%s' is missing column(s): %s\n",
                        "  Expected columns: %s\n",
                        "  Fix: set the bulk_col_* params to the file's column names."),
                 cid, paste(miss, collapse = ", "), paste(need, collapse = ", ")), call. = FALSE)
  }

  # Expression filter: baseMean only. padj NA is kept: a high-baseMean NA padj is
  # an outlier that still carries a statistic (log2FC/lfcSE), and low-expression
  # genes are removed by baseMean rather than by a padj NA check.
  bulk <- bulk[!is.na(get(opt$col_basemean)) & get(opt$col_basemean) >= opt$min_basemean &
               !is.na(get(opt$col_log2fc)) & !is.na(get(opt$col_lfcse))]
  n_bulk_tested <- nrow(bulk)
  bulk[, stat := get(opt$col_log2fc) / get(opt$col_lfcse)]
  bulk[, ensg := sub("\\..*$", "", trimws(as.character(get(opt$col_gene_id))))]
  bulk <- merge(bulk, ensg2entrez(bulk$ensg), by = "ensg", all.x = TRUE)
  n_bulk_entrez <- sum(!is.na(bulk$entrez_id))
  bulk <- bulk[!is.na(entrez_id) & !duplicated(entrez_id)]
  bulk[, entrez_id := as.character(entrez_id)]
  message(sprintf("bulk '%s': %d rows >= baseMean %s, %d with Entrez id.", cid, n_bulk_tested, opt$min_basemean, n_bulk_entrez))

  bsub <- bulk[, .(entrez_id, bulk_log2FC = get(opt$col_log2fc),
                   bulk_padj = get(opt$col_padj), bulk_stat = stat)]
  bg_all <- bsub$entrez_id
  lfc_bg <- bsub$bulk_log2FC

  # DE miRNAs from the published table, classified by the chosen threshold.
  dm <- fread(file.path(opt$outdir, "deliverables/de", cid, "de_master.tsv"))
  dm[, mirna := as.character(mirna)]
  if (mirna_threshold == "lfc1") {
    dm[, is_de := sig_lfc1 %in% TRUE]
  } else {
    dm[, is_de := !is.na(padj) & padj < alpha]
  }
  dm[, cls := fifelse(is_de & !is.na(log2FC_shrunk) & log2FC_shrunk > 0, "up",
               fifelse(is_de & !is.na(log2FC_shrunk) & log2FC_shrunk < 0, "down", "ns"))]
  up_mir <- dm[cls == "up", mirna]; down_mir <- dm[cls == "down", mirna]; ns_mir <- dm[cls == "ns", mirna]

  # Gene-level target sets (Entrez); a gene targeted by both an up and a down
  # miRNA is ambiguous and dropped from both.
  up_g   <- unique(map[mirna %in% up_mir, entrez_id])
  down_g <- unique(map[mirna %in% down_mir, entrez_id])
  ambig  <- intersect(up_g, down_g)
  up_g   <- setdiff(up_g, ambig); down_g <- setdiff(down_g, ambig)
  ctrl_g <- setdiff(unique(map[mirna %in% ns_mir, entrez_id]), union(up_g, down_g))
  bg_g   <- setdiff(bg_all, Reduce(union, list(up_g, down_g, ctrl_g)))

  for (dir in c("up", "down")) {
    set_g   <- if (dir == "up") up_g else down_g
    dir_mir <- if (dir == "up") up_mir else down_mir
    in_bulk <- intersect(set_g, bg_all)
    contrib <- unique(map[mirna %in% dir_mir & entrez_id %in% in_bulk, mirna])
    n_mir   <- length(contrib)
    n_genes <- length(in_bulk)
    testable <- n_mir >= opt$min_mirnas && n_genes >= opt$min_targets
    med_shift <- NA_real_; ci_lo <- NA_real_; ci_hi <- NA_real_; p <- NA_real_
    status <- ""
    if (testable) {
      x <- bsub[entrez_id %in% in_bulk, bulk_log2FC]
      y <- bsub[entrez_id %in% bg_g,   bulk_log2FC]
      med_shift <- stats::median(x) - stats::median(y)
      ci <- boot_ci(x, y); ci_lo <- ci[1]; ci_hi <- ci[2]
      p <- suppressWarnings(stats::wilcox.test(x, y)$p.value)
      pv_rows[[length(pv_rows) + 1]] <- data.table(contrast_id = cid, miRNA_direction = dir, p = p)
    } else {
      status <- sprintf("not testable by power: %d DE miRNAs with a target in bulk, %d target genes", n_mir, n_genes)
    }
    summary_rows[[length(summary_rows) + 1]] <- data.table(
      contrast_id = cid, miRNA_direction = dir,
      n_de_mirnas_total = length(dir_mir), n_de_mirnas_targeted = n_mir,
      n_target_genes_bulk = n_genes, n_background = length(bg_g),
      n_bulk_tested = n_bulk_tested, median_shift_log2FC = med_shift,
      ci_lo = ci_lo, ci_hi = ci_hi, p_wilcoxon = p, status = status)
    if (testable) {
      shift_rows[[length(shift_rows) + 1]] <- data.table(
        contrast_id = cid, miRNA_direction = dir, median_shift_log2FC = med_shift,
        ci_lo = ci_lo, ci_hi = ci_hi)
    }
  }

  # Negative control: targets of expressed but non-DE miRNAs, disjoint from the
  # tested sets. If it also shifts, the main signal is a background artefact.
  ctrl_exp <- intersect(ctrl_g, bg_all)
  ctrl_med <- NA_real_; ctrl_p <- NA_real_
  if (length(ctrl_exp) >= opt$min_targets && length(bg_g) >= opt$min_targets) {
    xc <- bsub[entrez_id %in% ctrl_exp, bulk_log2FC]
    yc <- bsub[entrez_id %in% bg_g,    bulk_log2FC]
    ctrl_med <- stats::median(xc) - stats::median(yc)
    ctrl_p <- suppressWarnings(stats::wilcox.test(xc, yc)$p.value)
  }
  ctrl_rows[[length(ctrl_rows) + 1]] <- data.table(
    contrast_id = cid, n_control_genes = length(ctrl_exp),
    control_median_shift_log2FC = ctrl_med, control_p_wilcoxon = ctrl_p)

  # Per miRNA/target pair with both statistics and a concordance flag.
  pairs <- merge(
    dm[cls %in% c("up", "down"), .(mirna, miRNA_direction = cls, mirna_log2FC = log2FC_shrunk, mirna_padj = padj)],
    map[, .(mirna, entrez_id, target_gene)], by = "mirna", allow.cartesian = TRUE)
  pairs <- merge(pairs, bsub, by = "entrez_id")
  pairs[, concordant := fifelse(miRNA_direction == "up", bulk_log2FC < 0,
                        fifelse(miRNA_direction == "down", bulk_log2FC > 0, NA))]
  pairs[, contrast_id := cid]
  setcolorder(pairs, c("contrast_id", "mirna", "miRNA_direction", "mirna_log2FC", "mirna_padj",
                       "target_gene", "entrez_id", "bulk_log2FC", "bulk_padj", "bulk_stat", "concordant"))
  setorder(pairs, miRNA_direction, mirna, bulk_padj)
  pair_rows[[length(pair_rows) + 1]] <- pairs

  if (nrow(pairs) > 0) {
    agg <- pairs[, .(
      n_targets             = .N,
      n_targets_sig_up      = sum(!is.na(bulk_padj) & bulk_padj < alpha & bulk_log2FC > 0),
      n_targets_sig_down    = sum(!is.na(bulk_padj) & bulk_padj < alpha & bulk_log2FC < 0),
      n_targets_concordant  = sum(concordant %in% TRUE),
      median_target_log2FC  = stats::median(bulk_log2FC, na.rm = TRUE)
    ), by = .(contrast_id, mirna, miRNA_direction, mirna_log2FC, mirna_padj)]
    setorder(agg, miRNA_direction, mirna)
    mirna_rows[[length(mirna_rows) + 1]] <- agg
  }

  # Sample overlap between smRNA-seq and bulk for this contrast (asterisk in the
  # report when they differ; the module never blocks on it).
  if (!is.null(ss_sm) && !is.null(con) && !is.null(bulk_ss) && cid %in% con$contrast_id) {
    sm_col <- if ("sample_id" %in% names(ss_sm)) "sample_id" else "sample"
    bk_col <- if ("sample" %in% names(bulk_ss)) "sample" else if ("sample_id" %in% names(bulk_ss)) "sample_id" else NA_character_
    if (!is.na(bk_col) && all(c("condition") %in% names(ss_sm)) && all(c("condition") %in% names(bulk_ss))) {
      ref <- con[contrast_id == cid, reference]; trt <- con[contrast_id == cid, treatment]
      s_sm <- as.character(ss_sm[condition %in% c(ref, trt)][[sm_col]])
      s_bk <- as.character(bulk_ss[condition %in% c(ref, trt)][[bk_col]])
      overlap_rows[[length(overlap_rows) + 1]] <- data.table(
        contrast_id = cid, n_smrna = length(s_sm), n_bulk = length(s_bk),
        n_shared = length(intersect(s_sm, s_bk)),
        only_smrna = paste(sort(setdiff(s_sm, s_bk)), collapse = ","),
        only_bulk  = paste(sort(setdiff(s_bk, s_sm)), collapse = ","))
    }
  }

  # --- Figures ---------------------------------------------------------
  up_x   <- bsub[entrez_id %in% intersect(up_g, bg_all), bulk_log2FC]
  down_x <- bsub[entrez_id %in% intersect(down_g, bg_all), bulk_log2FC]
  mk <- function(panel, group, x) data.table(panel = panel, group = group, x = x)
  ecdf_dt <- rbind(
    mk("targets of miRNAs up",   "background", lfc_bg),
    mk("targets of miRNAs up",   "targets",    up_x),
    mk("targets of miRNAs up",   "control",    bsub[entrez_id %in% ctrl_exp, bulk_log2FC]),
    mk("targets of miRNAs down", "background", lfc_bg),
    mk("targets of miRNAs down", "targets",    down_x),
    mk("targets of miRNAs down", "control",    bsub[entrez_id %in% ctrl_exp, bulk_log2FC]))
  ecdf_dt[, panel := factor(panel, levels = c("targets of miRNAs up", "targets of miRNAs down"))]
  ecdf_dt[, group := factor(group, levels = c("background", "targets", "control"))]
  # Annotation: the up row then the down row written just above.
  sr <- rbindlist(summary_rows)[contrast_id == cid]
  lab <- data.table(
    panel = factor(c("targets of miRNAs up", "targets of miRNAs down"),
                   levels = c("targets of miRNAs up", "targets of miRNAs down")),
    x = -0.95, y = c(0.9, 0.9),
    label = vapply(c("up", "down"), function(d) {
      r <- sr[miRNA_direction == d]
      if (nrow(r) == 0 || is.na(r$p_wilcoxon)) sprintf("%s: not testable", d)
      else sprintf("n=%d, median shift=%.3f, p=%.3g", r$n_target_genes_bulk, r$median_shift_log2FC, r$p_wilcoxon)
    }, character(1)))
  p_ecdf <- ggplot(ecdf_dt, aes(x, colour = group)) +
    stat_ecdf() +
    facet_wrap(~panel) +
    geom_text(data = lab, aes(x = x, y = y, label = label), inherit.aes = FALSE, hjust = 0, size = 3) +
    scale_colour_manual(values = c(background = "grey50", targets = "#d73027", control = "#4575b4")) +
    coord_cartesian(xlim = c(-1, 1)) +
    labs(x = "bulk log2FC (unshrunk)", y = "ECDF", colour = NULL,
         title = sprintf("Bulk log2FC of miRNA targets - %s", cid)) +
    theme_bw()
  ggsave(file.path("deliverables/functional", paste0("bulk_target_ecdf_", cid, ".pdf")), p_ecdf, width = 10, height = 4.5, device = "pdf")
  ggsave(file.path("deliverables/functional", paste0("bulk_target_ecdf_", cid, ".png")), p_ecdf, width = 10, height = 4.5, dpi = 150)

  vd <- copy(bulk)[, .(bulk_log2FC = get(opt$col_log2fc), bulk_padj = get(opt$col_padj),
                       gene = as.character(get(opt$col_gene_name)), entrez_id)]
  vd[, cls := "background"]
  vd[entrez_id %in% intersect(up_g, bg_all),   cls := "targets_up"]
  vd[entrez_id %in% intersect(down_g, bg_all), cls := "targets_down"]
  vd[, y := -log10(bulk_padj)]
  # Label only concordant, significant pairs (miRNA up -> gene down, and back).
  vd[, label := ""]
  vd[cls == "targets_up"   & !is.na(bulk_padj) & bulk_padj < alpha & bulk_log2FC < 0, label := gene]
  vd[cls == "targets_down" & !is.na(bulk_padj) & bulk_padj < alpha & bulk_log2FC > 0, label := gene]
  p_vol <- ggplot(vd, aes(bulk_log2FC, y)) +
    geom_point(data = vd[cls == "background"], colour = "grey75", size = 0.5, alpha = 0.4) +
    geom_point(data = vd[cls != "background"], aes(colour = cls), size = 1.3) +
    geom_text_repel(data = vd[label != ""], aes(label = label), size = 2.6, max.overlaps = 20, min.segment.length = 0) +
    scale_colour_manual(values = c(targets_up = "#d73027", targets_down = "#4575b4"),
                        labels = c(targets_up = "targets of miRNAs up", targets_down = "targets of miRNAs down")) +
    labs(x = "bulk log2FC (unshrunk)", y = "-log10(padj)", colour = NULL,
         title = sprintf("miRNA targets in bulk RNA-seq - %s", cid)) +
    theme_bw()
  ggsave(file.path("deliverables/functional", paste0("bulk_target_volcano_", cid, ".pdf")), p_vol, width = 8, height = 6, device = "pdf")
  ggsave(file.path("deliverables/functional", paste0("bulk_target_volcano_", cid, ".png")), p_vol, width = 8, height = 6, dpi = 150)
}

# ------------------------------------------------------------------------
# Outputs (tables first, then the cross-contrast figure)
# ------------------------------------------------------------------------
empty_summary <- function() data.table(
  contrast_id = character(), miRNA_direction = character(), n_de_mirnas_total = integer(),
  n_de_mirnas_targeted = integer(), n_target_genes_bulk = integer(), n_background = integer(),
  n_bulk_tested = integer(), median_shift_log2FC = numeric(), ci_lo = numeric(), ci_hi = numeric(),
  p_wilcoxon = numeric(), status = character())
summary_dt <- if (length(summary_rows) > 0) rbindlist(summary_rows) else empty_summary()

# BH over the testable cells only; report how many tests were run.
pv <- if (length(pv_rows) > 0) rbindlist(pv_rows) else
  data.table(contrast_id = character(), miRNA_direction = character(), p = numeric())
n_tests <- nrow(pv)
if (n_tests > 0) pv[, padj_bh := stats::p.adjust(p, method = "BH")] else pv[, padj_bh := numeric()]
summary_dt <- merge(summary_dt, pv[, .(contrast_id, miRNA_direction, padj_bh)],
                    by = c("contrast_id", "miRNA_direction"), all.x = TRUE)
summary_dt[, n_tests_bh := n_tests]
setorder(summary_dt, contrast_id, miRNA_direction)
fwrite(summary_dt, "deliverables/functional/bulk_target_summary.tsv", sep = "\t", quote = FALSE, na = "")

mirna_dt <- if (length(mirna_rows) > 0) rbindlist(mirna_rows) else
  data.table(contrast_id = character(), mirna = character(), miRNA_direction = character(),
             mirna_log2FC = numeric(), mirna_padj = numeric(), n_targets = integer(),
             n_targets_sig_up = integer(), n_targets_sig_down = integer(),
             n_targets_concordant = integer(), median_target_log2FC = numeric())
fwrite(mirna_dt, "deliverables/functional/bulk_target_mirna.tsv", sep = "\t", quote = FALSE, na = "")

pairs_dt <- if (length(pair_rows) > 0) rbindlist(pair_rows) else
  data.table(contrast_id = character(), mirna = character(), miRNA_direction = character(),
             mirna_log2FC = numeric(), mirna_padj = numeric(), target_gene = character(),
             entrez_id = character(), bulk_log2FC = numeric(), bulk_padj = numeric(),
             bulk_stat = numeric(), concordant = logical())
fwrite(pairs_dt, "deliverables/functional/bulk_target_pairs.tsv", sep = "\t", quote = FALSE, na = "")

ctrl_dt <- if (length(ctrl_rows) > 0) rbindlist(ctrl_rows) else
  data.table(contrast_id = character(), n_control_genes = integer(),
             control_median_shift_log2FC = numeric(), control_p_wilcoxon = numeric())
setorder(ctrl_dt, contrast_id)
fwrite(ctrl_dt, "deliverables/functional/bulk_target_control.tsv", sep = "\t", quote = FALSE, na = "")

overlap_dt <- if (length(overlap_rows) > 0) rbindlist(overlap_rows) else
  data.table(contrast_id = character(), n_smrna = integer(), n_bulk = integer(),
             n_shared = integer(), only_smrna = character(), only_bulk = character())
setorder(overlap_dt, contrast_id)
fwrite(overlap_dt, "deliverables/functional/bulk_sample_overlap.tsv", sep = "\t", quote = FALSE, na = "")

if (length(shift_rows) > 0) {
  sh <- rbindlist(shift_rows)
  sh[, miRNA_direction := factor(miRNA_direction, levels = c("up", "down"))]
  p_sh <- ggplot(sh, aes(median_shift_log2FC, contrast_id, colour = miRNA_direction)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.2) +
    geom_point(size = 2.4) +
    scale_colour_manual(values = c(up = "#d73027", down = "#4575b4")) +
    labs(x = "median bulk log2FC shift (targets - background)", y = NULL, colour = "miRNA_direction",
         title = "miRNA targets in bulk: shift per contrast",
         subtitle = "miRNA up expects a negative shift (repression); miRNA down, positive") +
    theme_bw()
  ggsave("deliverables/functional/bulk_target_shift_summary.pdf", p_sh, width = 8, height = 4.5, device = "pdf")
  ggsave("deliverables/functional/bulk_target_shift_summary.png", p_sh, width = 8, height = 4.5, dpi = 150)
}

message(sprintf("target_concordance ok: %d contrasts, %d testable cells, %d tests (BH), %d pairs.",
                length(names(bulk_map)), n_tests, n_tests, nrow(pairs_dt)))
