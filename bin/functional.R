#!/usr/bin/env Rscript
# miRNA target enrichment. Validated miRTarBase targets, matched by
# mature miRNA name, and GO BP over-representation per contrast and direction.
# Reads the published de_master tables and writes deliverables/functional/.
#
# The evidence level is configurable: 'strong' keeps Functional MTI only,
# 'weak' keeps Functional MTI (incl. Weak), 'all' keeps every support type.
# Enrichment is omitted (target table only) when a direction has fewer than
# min_sig_mirnas significant miRNAs with a target or fewer than min_target_genes.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(clusterProfiler)
})

option_list <- list(
  make_option("--outdir", type = "character", help = "pipeline outdir [required]"),
  make_option("--mirtarbase_file", type = "character", help = "miRTarBase MTI file [required]"),
  make_option("--species", type = "character", help = "species prefix (hsa, mmu) [required]"),
  make_option("--min_sig_mirnas", type = "integer", help = "min significant miRNAs with a target per direction [required]"),
  make_option("--mirtarbase_evidence", type = "character", default = "strong",
              help = "strong | weak | all [optional]"),
  make_option("--min_target_genes", type = "integer", default = 20,
              help = "min target genes to run enrichment [optional]"),
  make_option("--alpha", type = "double", help = "FDR threshold [required]"),
  make_option("--lfc_flag", type = "double", help = "sig_lfc1 |log2FC| [required]"),
  make_option("--seed", type = "integer", help = "random seed [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "miRNA target enrichment."))

req <- c("outdir", "mirtarbase_file", "species", "min_sig_mirnas", "alpha", "lfc_flag", "seed")
for (a in req) if (is.null(opt[[a]])) stop(sprintf("Missing required argument --%s. Run with --help.", a), call. = FALSE)
if (!dir.exists(opt$outdir)) stop(sprintf("--outdir does not exist: %s", opt$outdir), call. = FALSE)
if (!file.exists(opt$mirtarbase_file)) stop(sprintf("File not found: %s", opt$mirtarbase_file), call. = FALSE)
evidence <- match.arg(opt$mirtarbase_evidence, c("strong", "weak", "all"))
set.seed(opt$seed)

# OrgDb per species; add new rows here (and to the container) to support more.
orgdb_name <- switch(opt$species,
  hsa = "org.Hs.eg.db",
  mmu = "org.Mm.eg.db",
  stop(sprintf("No OrgDb mapped for species '%s'. Add one to functional.R and the container.",
               opt$species), call. = FALSE)
)
suppressPackageStartupMessages(library(orgdb_name, character.only = TRUE))
orgdb <- get(orgdb_name)

# ------------------------------------------------------------------------
# miRTarBase: detect columns by name so the exact header does not matter.
# ------------------------------------------------------------------------
read_mti <- function(path) {
  dt <- fread(path)
  norm <- gsub("[^a-z0-9]", "", tolower(names(dt)))
  pick <- function(pred) { i <- which(pred(norm)); if (length(i) == 0) NA_integer_ else i[1] }
  i_mirna   <- pick(function(x) x == "mirna")
  i_species <- pick(function(x) startsWith(x, "species"))
  i_entrez  <- pick(function(x) grepl("entrez", x))
  i_gene    <- pick(function(x) x == "targetgene")
  i_support <- pick(function(x) grepl("supporttype", x))
  if (is.na(i_mirna) || is.na(i_entrez)) {
    stop("miRTarBase file has no miRNA column and/or no Entrez ID column; check the download.", call. = FALSE)
  }
  data.table(
    mirna    = as.character(dt[[i_mirna]]),
    entrez   = as.character(dt[[i_entrez]]),
    gene     = if (is.na(i_gene))    NA_character_ else as.character(dt[[i_gene]]),
    support  = if (is.na(i_support)) NA_character_ else as.character(dt[[i_support]]),
    sp       = if (is.na(i_species)) opt$species    else as.character(dt[[i_species]])
  )
}

mti <- read_mti(opt$mirtarbase_file)
n0 <- nrow(mti)
if (!all(is.na(mti$sp))) mti <- mti[sp == opt$species]
mti <- mti[!is.na(entrez) & entrez != "" & toupper(entrez) != "NA"]
mti[, entrez := sub("\\..*$", "", trimws(entrez))]

# Names present in the species file regardless of support type: a significant
# miRNA absent here is a miRBase-version mismatch, not a missing target.
names_in_mirtar <- unique(mti$mirna)

# Evidence filter on the Support Type column.
if (!all(is.na(mti$support))) {
  sup <- tolower(mti$support)
  is_functional <- grepl("functional", sup) & !grepl("non[- ]?functional", sup)
  keep <- switch(evidence,
    strong = is_functional & !grepl("weak", sup),
    weak   = is_functional,
    all    = rep(TRUE, nrow(mti)))
  message(sprintf("mirtarbase: evidence '%s' kept %d/%d rows after species filter.",
                  evidence, sum(keep), nrow(mti)))
  mti <- mti[keep]
}
mti <- unique(mti, by = c("mirna", "entrez"))
message(sprintf("mirtarbase: %d/%d rows for species '%s', %d miRNAs, %d target genes.",
                nrow(mti), n0, opt$species, uniqueN(mti$mirna), uniqueN(mti$entrez)))
if (nrow(mti) == 0) {
  warning(sprintf("No miRTarBase rows left at evidence '%s'; writing empty target tables.", evidence),
          call. = FALSE)
}

# ------------------------------------------------------------------------
# Contrasts with a main de_master.tsv.
# ------------------------------------------------------------------------
de_root <- file.path(opt$outdir, "deliverables/de")
cids <- basename(list.dirs(de_root, recursive = FALSE))
cids <- cids[file.exists(file.path(de_root, cids, "de_master.tsv"))]
cids <- sort(cids)
if (length(cids) == 0) stop(sprintf("No deliverables/de/<contrast_id>/de_master.tsv under %s.", de_root), call. = FALSE)

# Universe: targets of every miRNA tested in at least one contrast.
tested <- unique(unlist(lapply(cids, function(c) fread(file.path(de_root, c, "de_master.tsv"))$mirna)))
universe <- unique(mti[mirna %in% tested, entrez])
if (length(universe) == 0) {
  warning(sprintf("No tested miRNA (%d) matched a miRTarBase name at evidence '%s'; enrichment will be omitted.",
                  length(tested), evidence), call. = FALSE)
}

empty_ora <- function() data.table(
  ID = character(), Description = character(), GeneRatio = character(), BgRatio = character(),
  pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer())

targets_all      <- list()
per_mirna_all    <- list()
summary_rows     <- list()
fig_rows         <- list()
unmatched_all    <- list()

for (cid in cids) {
  dm <- fread(file.path(de_root, cid, "de_master.tsv"))
  dm[, direction := fifelse(sig_lfc1 & !is.na(log2FC_shrunk) & log2FC_shrunk > 0, "up",
                     fifelse(sig_lfc1 & !is.na(log2FC_shrunk) & log2FC_shrunk < 0, "down", "ns"))]
  sig <- dm[direction != "ns", .(mirna, direction)]
  cid_dir <- file.path("deliverables/functional", cid)
  dir.create(cid_dir, recursive = TRUE, showWarnings = FALSE)

  # Two distinct reasons a significant miRNA has no target.
  not_in_mirtar <- setdiff(unique(sig$mirna), names_in_mirtar)
  if (length(not_in_mirtar) > 0) {
    unmatched_all[[length(unmatched_all) + 1]] <- data.table(
      contrast_id = cid, mirna = not_in_mirtar, reason = "not_in_mirtarbase")
  }

  tg <- merge(sig, mti[, .(mirna, target_gene = gene, entrez_id = entrez)],
              by = "mirna", allow.cartesian = TRUE)
  if (nrow(tg) > 0) {
    tg[, contrast_id := cid]
    setcolorder(tg, c("contrast_id", "mirna", "direction", "target_gene", "entrez_id"))
    setorder(tg, direction, mirna, entrez_id)
    targets_all[[length(targets_all) + 1]] <- tg
  }
  tg_out <- copy(tg)
  if ("direction" %in% names(tg_out)) setnames(tg_out, "direction", "miRNA_direction")
  fwrite(tg_out, file.path(cid_dir, "targets.tsv"), sep = "\t", quote = FALSE, na = "")

  for (dir in c("up", "down")) {
    sig_dir <- unique(sig[direction == dir, mirna])
    if (length(sig_dir) == 0) next
    # A name in the species file but with no target at this evidence level.
    no_target <- setdiff(sig_dir, unique(tg[direction == dir, mirna]))
    no_target <- intersect(no_target, names_in_mirtar)
    if (length(no_target) > 0) {
      unmatched_all[[length(unmatched_all) + 1]] <- data.table(
        contrast_id = cid, mirna = no_target, reason = "no_target_at_evidence")
    }

    per_mir <- tg[direction == dir, .(n_targets = uniqueN(entrez_id),
                                      targets = paste(sort(unique(ifelse(is.na(target_gene), entrez_id, target_gene))), collapse = ",")),
                  by = mirna]
    if (nrow(per_mir) > 0) {
      per_mir[, `:=`(contrast_id = cid, direction = dir)]
      setcolorder(per_mir, c("contrast_id", "direction", "mirna", "n_targets", "targets"))
      setorder(per_mir, -n_targets, mirna)
      per_mirna_all[[length(per_mirna_all) + 1]] <- per_mir
    }

    genes <- unique(tg[direction == dir, entrez_id])
    n_mir <- length(unique(tg[direction == dir, mirna]))
    res <- empty_ora()
    status <- ""
    if (n_mir < opt$min_sig_mirnas || length(genes) < opt$min_target_genes) {
      status <- sprintf("enrichment omitted: %d sig miRNAs with a target, %d target genes", n_mir, length(genes))
    } else {
      res <- tryCatch({
        eg <- enrichGO(gene = genes, universe = universe, OrgDb = orgdb,
                       keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                       pvalueCutoff = 1, qvalueCutoff = 1, readable = FALSE)
        if (is.null(eg) || nrow(as.data.frame(eg)) == 0) empty_ora() else as.data.table(as.data.frame(eg))
      }, error = function(e) {
        warning(sprintf("enrichGO failed for %s/%s: %s", cid, dir, conditionMessage(e)), call. = FALSE)
        empty_ora()
      })
      if (nrow(res) == 0) status <- "enrichment ran but returned no terms"
    }
    fwrite(res, file.path(cid_dir, paste0("ora_", dir, ".tsv")), sep = "\t", quote = FALSE, na = "")

    ord <- if (nrow(res) > 0) res[!is.na(p.adjust)][order(p.adjust)] else res[0]
    sig_terms <- if (nrow(res) > 0) sum(!is.na(res$p.adjust) & res$p.adjust < opt$alpha) else 0L
    top_mirs <- if (nrow(per_mir) > 0) paste(head(per_mir$mirna, 10), collapse = ",") else ""
    summary_rows[[length(summary_rows) + 1]] <- data.table(
      contrast_id = cid, direction = dir,
      n_sig_mirnas_total = length(sig_dir),
      n_sig_mirnas_targeted = n_mir,
      n_target_genes = length(genes),
      n_go_terms_tested = nrow(res),
      n_go_terms_sig = sig_terms,
      top_term = if (nrow(ord) > 0) ord$Description[1] else NA_character_,
      top_padjust = if (nrow(ord) > 0) ord$p.adjust[1] else NA_real_,
      top_mirnas = top_mirs,
      status = status)
    if (sig_terms > 0) {
      top <- ord[!is.na(p.adjust) & p.adjust < opt$alpha][seq_len(min(10, sum(!is.na(ord$p.adjust) & ord$p.adjust < opt$alpha)))]
      fig_rows[[length(fig_rows) + 1]] <- data.table(
        contrast_id = cid, direction = dir, term = top$Description,
        p_adjust = top$p.adjust, count = top$Count)
    }
  }
}

# ------------------------------------------------------------------------
# Outputs. Tables first, then the figure.
# ------------------------------------------------------------------------
dir.create("deliverables/functional", recursive = TRUE, showWarnings = FALSE)

# Global validated map (miRNA -> target gene) for every tested miRNA. Single
# source of truth for the evidence filter, so a downstream module can cross the
# targets with another analysis (e.g. bulk RNA-seq DE) without re-reading
# miRTarBase. One row per miRNA/target pair.
mirna_map <- unique(mti[mirna %in% tested, .(mirna, target_gene = gene, entrez_id = entrez)])
setorder(mirna_map, mirna, entrez_id)
fwrite(mirna_map, "deliverables/functional/mirtarbase_targets.tsv", sep = "\t", quote = FALSE, na = "")

targets <- if (length(targets_all) > 0) rbindlist(targets_all) else
  data.table(contrast_id = character(), mirna = character(), miRNA_direction = character(),
             target_gene = character(), entrez_id = character())
if ("direction" %in% names(targets)) setnames(targets, "direction", "miRNA_direction")
fwrite(targets, "deliverables/functional/targets.tsv", sep = "\t", quote = FALSE, na = "")

per_mirna <- if (length(per_mirna_all) > 0) rbindlist(per_mirna_all) else
  data.table(contrast_id = character(), miRNA_direction = character(), mirna = character(),
             n_targets = integer(), targets = character())
if ("direction" %in% names(per_mirna)) setnames(per_mirna, "direction", "miRNA_direction")
fwrite(per_mirna, "deliverables/functional/targets_per_mirna.tsv", sep = "\t", quote = FALSE, na = "")

unmatched <- if (length(unmatched_all) > 0) rbindlist(unmatched_all) else
  data.table(contrast_id = character(), mirna = character(), reason = character())
setorder(unmatched, contrast_id, reason, mirna)
fwrite(unmatched, "deliverables/functional/unmatched_mirnas.tsv", sep = "\t", quote = FALSE, na = "")

functional_summary <- if (length(summary_rows) > 0) rbindlist(summary_rows) else
  data.table(contrast_id = character(), miRNA_direction = character(), n_sig_mirnas_total = integer(),
             n_sig_mirnas_targeted = integer(), n_target_genes = integer(),
             n_go_terms_tested = integer(), n_go_terms_sig = integer(), top_term = character(),
             top_padjust = numeric(), top_mirnas = character(), status = character())
if ("direction" %in% names(functional_summary)) setnames(functional_summary, "direction", "miRNA_direction")
setorder(functional_summary, contrast_id, miRNA_direction)
fwrite(functional_summary, "deliverables/functional/functional_summary.tsv", sep = "\t", quote = FALSE, na = "")

if (length(fig_rows) > 0) {
  fr <- rbindlist(fig_rows)
  # One figure per contrast so the report can show them behind a tabset
  # instead of a single, cramped facet.
  for (cid in unique(fr$contrast_id)) {
    sub <- fr[contrast_id == cid]
    sub[, direction := factor(direction, levels = c("up", "down"))]
    sub[, label := sprintf("%s (targets of %s miRNAs)", term, direction)]
    sub[, label := factor(label, levels = rev(unique(label[order(direction, p_adjust)])))]
    p <- ggplot(sub, aes(-log10(p_adjust), label, fill = direction)) +
      geom_col() +
      scale_fill_manual(values = c(up = "#d73027", down = "#4575b4")) +
      labs(x = "-log10(p.adjust)", y = NULL, fill = "miRNA_direction",
           title = sprintf("Top GO BP terms - %s", cid)) +
      theme_bw()
    ggsave(file.path("deliverables/functional", paste0("ora_top_terms_", cid, ".pdf")),
           p, width = 10, height = 6, device = "pdf")
    ggsave(file.path("deliverables/functional", paste0("ora_top_terms_", cid, ".png")),
           p, width = 10, height = 6, dpi = 150)
  }
}

message(sprintf("functional ok: evidence '%s', %d contrasts, %d target rows, %d map rows, %d unmatched, %d summary rows.",
                evidence, length(cids), nrow(targets), nrow(mirna_map), nrow(unmatched), nrow(functional_summary)))
