#!/usr/bin/env Rscript
# miRNA target enrichment (phase 3). Validated miRTarBase targets, matched by
# mature miRNA name, and GO BP over-representation per contrast and direction.
# Reads the published de_master tables and writes deliverables/functional/.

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
  make_option("--min_sig_mirnas", type = "integer", help = "min significant miRNAs per direction [required]"),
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
if (!all(is.na(mti$support))) {
  sup <- tolower(mti$support)
  keep <- grepl("functional", sup) & !grepl("non[- ]?functional", sup)
  message(sprintf("mirtarbase: kept %d/%d rows as functional MTIs.", sum(keep), nrow(mti)))
  mti <- mti[keep]
}
mti <- mti[!is.na(entrez) & entrez != "" & toupper(entrez) != "NA"]
mti[, entrez := sub("\\..*$", "", trimws(entrez))]
mti <- unique(mti, by = c("mirna", "entrez"))
message(sprintf("mirtarbase: %d/%d rows for species '%s', %d miRNAs, %d target genes.",
                nrow(mti), n0, opt$species, uniqueN(mti$mirna), uniqueN(mti$entrez)))
if (nrow(mti) == 0) stop("No miRTarBase rows left after filtering; check --species and the file.", call. = FALSE)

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
  stop(sprintf("No tested miRNA (%d) matched a miRTarBase name; check --species and the file.", length(tested)), call. = FALSE)
}

empty_ora <- function() data.table(
  ID = character(), Description = character(), GeneRatio = character(), BgRatio = character(),
  pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer())

targets_all   <- list()
summary_rows  <- list()
fig_rows      <- list()
unmatched_all <- list()

for (cid in cids) {
  dm <- fread(file.path(de_root, cid, "de_master.tsv"))
  dm[, direction := fifelse(sig_lfc1 & !is.na(log2FC_shrunk) & log2FC_shrunk > 0, "up",
                     fifelse(sig_lfc1 & !is.na(log2FC_shrunk) & log2FC_shrunk < 0, "down", "ns"))]
  sig <- dm[direction != "ns", .(mirna, direction)]
  cid_dir <- file.path("deliverables/functional", cid)
  dir.create(cid_dir, recursive = TRUE, showWarnings = FALSE)

  um <- setdiff(unique(sig$mirna), unique(mti$mirna))
  if (length(um) > 0) unmatched_all[[length(unmatched_all) + 1]] <- data.table(contrast_id = cid, mirna = um)

  tg <- merge(sig, mti[, .(mirna, target_gene = gene, entrez_id = entrez)],
              by = "mirna", allow.cartesian = TRUE)
  if (nrow(tg) > 0) {
    tg[, contrast_id := cid]
    setcolorder(tg, c("contrast_id", "mirna", "direction", "target_gene", "entrez_id"))
    setorder(tg, direction, mirna, entrez_id)
    targets_all[[length(targets_all) + 1]] <- tg
  }
  fwrite(tg, file.path(cid_dir, "targets.tsv"), sep = "\t", quote = FALSE, na = "")

  for (dir in c("up", "down")) {
    genes <- unique(tg[direction == dir, entrez_id])
    n_mir <- uniqueN(tg[direction == dir, mirna])
    res <- empty_ora()
    if (n_mir >= opt$min_sig_mirnas && length(genes) > 0) {
      res <- tryCatch({
        eg <- enrichGO(gene = genes, universe = universe, OrgDb = orgdb,
                       keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                       pvalueCutoff = 1, qvalueCutoff = 1, readable = FALSE)
        if (is.null(eg) || nrow(as.data.frame(eg)) == 0) empty_ora() else as.data.table(as.data.frame(eg))
      }, error = function(e) {
        warning(sprintf("enrichGO failed for %s/%s: %s", cid, dir, conditionMessage(e)), call. = FALSE)
        empty_ora()
      })
    }
    fwrite(res, file.path(cid_dir, paste0("ora_", dir, ".tsv")), sep = "\t", quote = FALSE, na = "")

    ord <- if (nrow(res) > 0) res[!is.na(p.adjust)][order(p.adjust)] else res[0]
    summary_rows[[length(summary_rows) + 1]] <- data.table(
      contrast_id = cid, direction = dir, n_sig_mirnas = n_mir, n_target_genes = length(genes),
      n_go_terms = nrow(res),
      top_term = if (nrow(ord) > 0) ord$Description[1] else NA_character_,
      top_padjust = if (nrow(ord) > 0) ord$p.adjust[1] else NA_real_)
    if (nrow(ord) > 0) {
      top <- ord[seq_len(min(10, .N))]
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

targets <- if (length(targets_all) > 0) rbindlist(targets_all) else
  data.table(contrast_id = character(), mirna = character(), direction = character(),
             target_gene = character(), entrez_id = character())
fwrite(targets, "deliverables/functional/targets.tsv", sep = "\t", quote = FALSE, na = "")

unmatched <- if (length(unmatched_all) > 0) rbindlist(unmatched_all) else
  data.table(contrast_id = character(), mirna = character())
fwrite(unmatched, "deliverables/functional/unmatched_mirnas.tsv", sep = "\t", quote = FALSE, na = "")

functional_summary <- if (length(summary_rows) > 0) rbindlist(summary_rows) else
  data.table(contrast_id = character(), direction = character(), n_sig_mirnas = integer(),
             n_target_genes = integer(), n_go_terms = integer(), top_term = character(),
             top_padjust = numeric())
fwrite(functional_summary, "deliverables/functional/functional_summary.tsv", sep = "\t", quote = FALSE, na = "")

if (length(fig_rows) > 0) {
  fr <- rbindlist(fig_rows)
  fr[, label := sprintf("%s (%s)", term, direction)]
  fr[, label := factor(label, levels = rev(unique(label[order(contrast_id, direction, p_adjust)])))]
  p <- ggplot(fr, aes(-log10(p_adjust), label, fill = direction)) +
    geom_col() +
    facet_wrap(~ contrast_id, scales = "free_y") +
    labs(x = "-log10(p.adjust)", y = NULL, fill = NULL) +
    theme_bw()
  ggsave("deliverables/functional/ora_top_terms.pdf", p, width = 10, height = 8, device = "pdf")
  ggsave("deliverables/functional/ora_top_terms.png", p, width = 10, height = 8, dpi = 150)
}

message(sprintf("functional ok: %d contrasts, %d target rows, %d unmatched miRNAs, %d summary rows.",
                length(cids), nrow(targets), nrow(unmatched), nrow(functional_summary)))
