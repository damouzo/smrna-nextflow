#!/usr/bin/env Rscript
# Cross-contrast comparison of DE miRNAs.
#
# Reads every per-contrast de_significant.tsv / de_significant_lfc1.tsv under
# <outdir>/deliverables/de/ and compares the contrasts as sets, in three views:
#   combined  miRNAs significant in either direction (padj < alpha)
#   up        miRNAs significant and up     (padj < alpha & log2FC > lfc_flag)
#   down      miRNAs significant and down   (padj < alpha & log2FC < -lfc_flag)
#
# Plots: Venn (ggVennDiagram; a short placeholder replaces the diagram above
# --venn_max contrasts) and UpSet (ComplexUpset), written as .pdf and .png.
# Tables: contrast_count_<view>.tsv - one row per miRNA, one column per contrast
# (direction encoded as +/-), plus n_contrasts and direction counts.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(ggVennDiagram)
  library(ComplexUpset)
})

option_list <- list(
  make_option("--outdir", type = "character", help = "pipeline outdir [required]"),
  make_option("--venn_max", type = "integer", default = 4, help = "max contrasts drawn as a Venn [optional]"),
  make_option("--alpha", type = "double", default = 0.05, help = "padj threshold, plot subtitle only [optional]"),
  make_option("--lfc_flag", type = "double", default = 1, help = "|log2FC| threshold, plot subtitle only [optional]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Cross-contrast DE comparison."))
if (is.null(opt$outdir)) stop("Missing required argument --outdir. Run with --help.", call. = FALSE)
if (!dir.exists(opt$outdir)) stop(sprintf("--outdir does not exist: %s", opt$outdir), call. = FALSE)

de_root <- file.path(opt$outdir, "deliverables/de")
out_dir <- file.path("deliverables/de/contrast_comparison")
dir.create(file.path(out_dir, "plots/venn"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots/upset"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "tables"),       recursive = TRUE, showWarnings = FALSE)

# Discover contrasts that produced a significance table.
cids <- character(0)
if (dir.exists(de_root)) {
  dirs <- list.dirs(de_root, recursive = FALSE)
  cids <- basename(dirs[file.exists(file.path(dirs, "de_significant.tsv"))])
}
cids <- sort(cids)

if (length(cids) < 2) {
  writeLines(sprintf("Cross-contrast comparison skipped: %d contrast(s); at least 2 are needed.",
                     length(cids)),
             file.path(out_dir, "notes.txt"))
  message(sprintf("contrast_comparison ok: skipped (%d contrasts).", length(cids)))
  quit(save = "no", status = 0)
}

read_de <- function(cid, file) {
  p <- file.path(de_root, cid, file)
  if (!file.exists(p)) return(NULL)
  dt <- fread(p)
  if (!nrow(dt) || !"mirna" %in% names(dt)) return(NULL)
  dt
}

# Per contrast: membership set and signed membership (+ up / - down).
# combined uses de_significant (padj < alpha); the up/down views use
# de_significant_lfc1 (padj < alpha & |log2FC| >= lfc_flag).
signed_set <- function(cid, file) {
  dt <- read_de(cid, file)
  if (is.null(dt)) return(list(set = character(0), dir = character(0)))
  m <- as.character(dt$mirna)
  d <- ifelse(dt$log2FC_shrunk > 0, "+", "-")
  names(d) <- m
  list(set = m, dir = d)
}

combined_sets <- list(); combined_dirs <- list()
lfc1_sets     <- list(); lfc1_dirs     <- list()
tested_sets   <- list(); metrics       <- list()
for (cid in cids) {
  sig  <- signed_set(cid, "de_significant.tsv")
  lfc1 <- signed_set(cid, "de_significant_lfc1.tsv")
  combined_sets[[cid]] <- sig$set;  combined_dirs[[cid]] <- sig$dir
  lfc1_sets[[cid]]     <- lfc1$set; lfc1_dirs[[cid]]     <- lfc1$dir
  # de_master membership: a miRNA absent here was not tested in this contrast,
  # which the tables mark 'NA' (distinct from '' = tested but not significant).
  dm <- read_de(cid, "de_master.tsv")
  tested_sets[[cid]] <- if (is.null(dm)) character(0) else as.character(dm$mirna)
  # log2FC / padj per miRNA, to annotate the published membership table.
  metrics[[cid]] <- if (is.null(dm)) NULL else list(
    log2FC = setNames(dm$log2FC_shrunk, as.character(dm$mirna)),
    padj   = setNames(dm$padj,         as.character(dm$mirna))
  )
}

split_dir <- function(set, dirs, want) {
  set[!is.na(dirs[set]) & dirs[set] == want]
}
up_sets   <- lapply(cids, function(cid) split_dir(lfc1_sets[[cid]], lfc1_dirs[[cid]], "+"))
down_sets <- lapply(cids, function(cid) split_dir(lfc1_sets[[cid]], lfc1_dirs[[cid]], "-"))
names(up_sets) <- names(down_sets) <- cids

# ------------------------------------------------------------------------
# Plots
# ------------------------------------------------------------------------
placeholder <- function(msg) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = msg, size = 5, colour = "grey40") +
    theme_void()
}

save_plot <- function(p, prefix, width = 10, height = 7) {
  dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
  tryCatch({
    grDevices::pdf(paste0(prefix, ".pdf"), width = width, height = height)
    print(p); grDevices::dev.off()
    grDevices::png(paste0(prefix, ".png"), width = width, height = height, units = "in", res = 150)
    print(p); grDevices::dev.off()
  }, error = function(e) {
    message("[contrast_comparison] save failed (", prefix, "): ", conditionMessage(e))
    if (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
  })
  invisible(NULL)
}

make_venn <- function(sets, title, colour) {
  n <- length(sets)
  if (n > opt$venn_max) {
    return(placeholder(paste0("Venn diagram skipped: ", n, " contrasts exceed the ",
                              opt$venn_max, "-set limit.\nSee the UpSet plot instead.")))
  }
  if (all(vapply(sets, length, integer(1)) == 0)) {
    return(placeholder("No significant miRNAs for this comparison."))
  }
  tryCatch({
    ggVennDiagram::ggVennDiagram(sets, label = "both", set_color = rep(colour, n)) +
      scale_fill_gradient(low = "white", high = colour) +
      ggtitle(title) +
      theme(legend.position = "none",
            plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
  }, error = function(e) {
    message("[contrast_comparison] venn failed: ", conditionMessage(e))
    placeholder("Venn diagram unavailable.")
  })
}

make_upset <- function(sets, title, colour) {
  items <- unique(unlist(sets, use.names = FALSE))
  if (length(items) == 0) {
    return(placeholder("No significant miRNAs for this comparison."))
  }
  mat <- as.data.frame(lapply(sets, function(s) items %in% s), check.names = FALSE)
  mat[] <- lapply(mat, as.logical)
  tryCatch({
    ComplexUpset::upset(
      mat,
      intersect = names(sets),
      name      = "Contrast",
      base_annotations = list(
        "Intersection\nsize" = ComplexUpset::intersection_size(counts = TRUE)
      ),
      set_sizes = ComplexUpset::upset_set_size(geom = geom_bar(fill = colour)),
      width_ratio = 0.25,
      sort_sets = FALSE,
      sort_intersections_by = "cardinality",
      n_intersections = 40
    ) +
      ggtitle(title) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
  }, error = function(e) {
    message("[contrast_comparison] upset failed: ", conditionMessage(e))
    placeholder("UpSet plot unavailable.")
  })
}

# ------------------------------------------------------------------------
# Membership tables
# ------------------------------------------------------------------------
write_table <- function(path, sets, dirs, mark = "1", tested = NULL, metrics = NULL) {
  keys <- sort(unique(unlist(sets, use.names = FALSE)))
  df <- data.frame(mirna = keys, stringsAsFactors = FALSE)
  for (cid in names(sets)) {
    cell <- rep("", length(keys))
    present <- keys %in% sets[[cid]]
    if (any(present)) {
      cell[present] <- if (!is.null(dirs)) {
        d <- dirs[[cid]]
        ifelse(!is.na(d[keys[present]]) & d[keys[present]] == "-", "-", "+")
      } else mark
    }
    if (!is.null(tested) && !is.null(tested[[cid]])) {
      not_tested <- !(keys %in% tested[[cid]])
      cell[not_tested] <- "NA"
    }
    df[[cid]] <- cell
    # Per-contrast log2FC (shrunk) and padj, kept in the published TSV; NA where
    # the miRNA was not tested in that contrast.
    if (!is.null(metrics) && !is.null(metrics[[cid]])) {
      df[[paste0(cid, "_log2FC")]] <- as.numeric(metrics[[cid]]$log2FC[keys])
      df[[paste0(cid, "_padj")]]   <- as.numeric(metrics[[cid]]$padj[keys])
    }
  }
  cellmat <- as.matrix(df[, names(sets), drop = FALSE])
  sig_cell      <- cellmat != "" & cellmat != "NA"
  df$n_contrasts     <- rowSums(sig_cell)
  df$n_contrasts_pos <- rowSums(cellmat == "+")
  df$n_contrasts_neg <- rowSums(cellmat == "-")
  df$contrasts <- apply(cellmat, 1, function(r) paste(names(sets)[r != "" & r != "NA"], collapse = ","))
  df <- df[order(-df$n_contrasts, df$mirna), , drop = FALSE]
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# ------------------------------------------------------------------------
# Emit the three views
# ------------------------------------------------------------------------
sub_combined <- sprintf("padj < %g", opt$alpha)
sub_up       <- sprintf("padj < %g & log2FC > %g (up)",   opt$alpha, opt$lfc_flag)
sub_down     <- sprintf("padj < %g & log2FC < -%g (down)", opt$alpha, opt$lfc_flag)

views <- list(
  combined = list(sets = combined_sets, dirs = combined_dirs, sub = sub_combined, colour = "#1a9850", mark = "1"),
  up       = list(sets = up_sets,       dirs = NULL,          sub = sub_up,       colour = "#d73027", mark = "+"),
  down     = list(sets = down_sets,     dirs = NULL,          sub = sub_down,     colour = "#4575b4", mark = "-")
)

for (vname in names(views)) {
  v <- views[[vname]]
  title <- sprintf("DE miRNAs across contrasts - %s\n%s", vname, v$sub)
  write_table(file.path(out_dir, "tables", sprintf("contrast_count_%s.tsv", vname)),
              v$sets, v$dirs, v$mark, tested = tested_sets, metrics = metrics)
  save_plot(make_venn(v$sets, title, v$colour),
            file.path(out_dir, "plots", "venn", vname))
  save_plot(make_upset(v$sets, title, v$colour),
            file.path(out_dir, "plots", "upset", vname))
}

message(sprintf("contrast_comparison ok: %d contrasts, 3 views.", length(cids)))
