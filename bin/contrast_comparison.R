#!/usr/bin/env Rscript
# Cross-contrast comparison of DE features.
#
# Compares contrasts as sets in a 2 x 3 matrix:
#   threshold  padj       padj < alpha
#   threshold  padj_lfc1  padj < alpha & |log2FC_shrunk| >= lfc_flag
#   direction  combined / up / down (sign of log2FC_shrunk)
#
# With --mode mirna reads deliverables/de/<contrast_id>/de_master.tsv and
# writes deliverables/de/contrast_comparison/. With --mode class reads
# deliverables/biotype/de/<class>/<contrast_id>/de_master.tsv for each class in
# --classes (or every class directory present) and writes
# deliverables/biotype/contrast_comparison/<class>/. Per-class DE is keyed by
# feature; duplicated multicopy rows are collapsed before comparing.
#
# Plots: Venn (ggVennDiagram; a short placeholder replaces the diagram above
# --venn_max contrasts) and UpSet (ComplexUpset), written as .pdf and .png.
# Tables: contrast_count_<threshold>_<direction>.tsv - one row per feature, one
# column per contrast (direction encoded as +/-), plus n_contrasts and counts.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(ggVennDiagram)
  library(ComplexUpset)
})

option_list <- list(
  make_option("--outdir", type = "character", help = "pipeline outdir [required]"),
  make_option("--mode", type = "character", default = "mirna",
              help = "mirna | class [optional]"),
  make_option("--classes", type = "character", default = NULL,
              help = "comma-separated biotype classes for --mode class [optional]"),
  make_option("--venn_max", type = "integer", default = 4, help = "max contrasts drawn as a Venn [optional]"),
  make_option("--alpha", type = "double", default = 0.05, help = "padj threshold [optional]"),
  make_option("--lfc_flag", type = "double", default = 1, help = "|log2FC| threshold [optional]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Cross-contrast DE comparison."))
if (is.null(opt$outdir)) stop("Missing required argument --outdir. Run with --help.", call. = FALSE)
if (!dir.exists(opt$outdir)) stop(sprintf("--outdir does not exist: %s", opt$outdir), call. = FALSE)
mode <- match.arg(opt$mode, c("mirna", "class"))
if (!is.finite(opt$alpha) || opt$alpha <= 0 || opt$alpha >= 1) {
  stop(sprintf("--alpha must be between 0 and 1 (got %s).", opt$alpha), call. = FALSE)
}
if (!is.finite(opt$lfc_flag) || opt$lfc_flag < 0) {
  stop(sprintf("--lfc_flag must be >= 0 (got %s).", opt$lfc_flag), call. = FALSE)
}
if (!is.finite(opt$venn_max) || opt$venn_max < 2) {
  stop(sprintf("--venn_max must be an integer >= 2 (got %s).", opt$venn_max), call. = FALSE)
}

# ------------------------------------------------------------------------
# Helpers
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
    return(placeholder("No significant features for this comparison."))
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
    return(placeholder("No significant features for this comparison."))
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

split_dir <- function(set, dirs, want) {
  set[!is.na(dirs[set]) & dirs[set] == want]
}

split_sets <- function(sets, dirs) {
  up <- lapply(names(sets), function(cid) split_dir(sets[[cid]], dirs[[cid]], "+"))
  down <- lapply(names(sets), function(cid) split_dir(sets[[cid]], dirs[[cid]], "-"))
  names(up) <- names(down) <- names(sets)
  list(up = up, down = down)
}

write_table <- function(path, sets, dirs, key_col, mark = "1", tested = NULL, metrics = NULL) {
  keys <- sort(unique(unlist(sets, use.names = FALSE)))
  df <- data.frame(keys, stringsAsFactors = FALSE)
  names(df) <- key_col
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
    # the feature was not tested in that contrast.
    if (!is.null(metrics) && !is.null(metrics[[cid]])) {
      df[[paste0(cid, "_log2FC")]] <- as.numeric(metrics[[cid]]$log2FC[keys])
      df[[paste0(cid, "_padj")]]   <- as.numeric(metrics[[cid]]$padj[keys])
    }
  }
  if (length(keys) > 0) {
    cellmat <- as.matrix(df[, names(sets), drop = FALSE])
    sig_cell <- cellmat != "" & cellmat != "NA"
    df$n_contrasts     <- rowSums(sig_cell)
    df$n_contrasts_pos <- rowSums(cellmat == "+")
    df$n_contrasts_neg <- rowSums(cellmat == "-")
    df$contrasts <- apply(cellmat, 1, function(r) {
      paste(names(sets)[r != "" & r != "NA"], collapse = ",")
    })
    df <- df[order(-df$n_contrasts, df[[key_col]]), , drop = FALSE]
  } else {
    df$n_contrasts     <- integer(0)
    df$n_contrasts_pos <- integer(0)
    df$n_contrasts_neg <- integer(0)
    df$contrasts       <- character(0)
  }
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

read_members <- function(root, cid, key_col) {
  p <- file.path(root, cid, "de_master.tsv")
  hdr <- names(fread(p, nrows = 0))
  miss <- setdiff(c(key_col, "padj", "log2FC_shrunk"), hdr)
  if (length(miss) > 0) {
    stop(sprintf("Column(s) missing in %s: %s. Expected at least %s, padj and log2FC_shrunk; check the DE output.",
                 p, paste(miss, collapse = ", "), key_col), call. = FALSE)
  }
  dt <- fread(p, select = c(key_col, "padj", "log2FC_shrunk"))
  setnames(dt, c("key", "padj", "log2FC"))
  dt[, key := as.character(key)]
  dt <- dt[!is.na(key) & nzchar(key)]
  n0 <- nrow(dt)
  dt <- unique(dt, by = "key")
  if (nrow(dt) < n0) {
    message(sprintf("[contrast_comparison] %s/%s: %d duplicate row(s) collapsed by %s",
                    basename(root), cid, n0 - nrow(dt), key_col))
  }
  tested <- dt$key
  padj_sig <- dt[!is.na(padj) & padj < opt$alpha]
  lfc1_sig <- padj_sig[!is.na(log2FC) & abs(log2FC) >= opt$lfc_flag]
  sign_of <- function(d) {
    if (nrow(d) == 0) return(setNames(character(0), character(0)))
    setNames(ifelse(!is.na(d$log2FC) & d$log2FC > 0, "+", "-"), d$key)
  }
  list(
    tested  = tested,
    metrics = list(
      log2FC = setNames(as.numeric(dt$log2FC), dt$key),
      padj   = setNames(as.numeric(dt$padj), dt$key)
    ),
    sets    = list(padj = padj_sig$key, padj_lfc1 = lfc1_sig$key),
    dirs    = list(padj = sign_of(padj_sig), padj_lfc1 = sign_of(lfc1_sig))
  )
}

run_comparison <- function(root, out_dir, key_col, entity_label, title_prefix) {
  dir.create(file.path(out_dir, "plots", "venn"),  recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "plots", "upset"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "tables"),         recursive = TRUE, showWarnings = FALSE)

  cids <- character(0)
  if (dir.exists(root)) {
    dirs <- list.dirs(root, recursive = FALSE)
    cids <- basename(dirs[file.exists(file.path(dirs, "de_master.tsv"))])
  }
  cids <- sort(cids)

  if (length(cids) < 2) {
    writeLines(sprintf("Cross-contrast comparison skipped: %d contrast(s); at least 2 are needed.",
                       length(cids)),
               file.path(out_dir, "notes.txt"))
    message(sprintf("contrast_comparison %s: skipped (%d contrasts).", entity_label, length(cids)))
    return(invisible(0L))
  }
  unlink(file.path(out_dir, "notes.txt"))

  sets_padj <- list(); dirs_padj <- list()
  sets_lfc  <- list(); dirs_lfc  <- list()
  tested_sets <- list(); metrics <- list()
  for (cid in cids) {
    m <- read_members(root, cid, key_col)
    sets_padj[[cid]] <- m$sets$padj; dirs_padj[[cid]] <- m$dirs$padj
    sets_lfc[[cid]]  <- m$sets$padj_lfc1; dirs_lfc[[cid]] <- m$dirs$padj_lfc1
    tested_sets[[cid]] <- m$tested
    metrics[[cid]] <- m$metrics
  }
  split_padj <- split_sets(sets_padj, dirs_padj)
  split_lfc  <- split_sets(sets_lfc,  dirs_lfc)

  views <- list(
    padj_combined = list(
      sets = sets_padj, dirs = dirs_padj,
      sub = sprintf("padj < %g", opt$alpha),
      colour = "#1a9850", mark = "1"),
    padj_up = list(
      sets = split_padj$up, dirs = NULL,
      sub = sprintf("padj < %g & log2FC > 0 (up)", opt$alpha),
      colour = "#d73027", mark = "+"),
    padj_down = list(
      sets = split_padj$down, dirs = NULL,
      sub = sprintf("padj < %g & log2FC <= 0 (down)", opt$alpha),
      colour = "#4575b4", mark = "-"),
    padj_lfc1_combined = list(
      sets = sets_lfc, dirs = dirs_lfc,
      sub = sprintf("padj < %g & |log2FC| >= %g", opt$alpha, opt$lfc_flag),
      colour = "#1a9850", mark = "1"),
    padj_lfc1_up = list(
      sets = split_lfc$up, dirs = NULL,
      sub = sprintf("padj < %g & log2FC >= %g (up)", opt$alpha, opt$lfc_flag),
      colour = "#d73027", mark = "+"),
    padj_lfc1_down = list(
      sets = split_lfc$down, dirs = NULL,
      sub = sprintf("padj < %g & log2FC <= -%g (down)", opt$alpha, opt$lfc_flag),
      colour = "#4575b4", mark = "-")
  )

  for (vname in names(views)) {
    v <- views[[vname]]
    title <- sprintf("%s - %s\n%s", title_prefix, vname, v$sub)
    write_table(file.path(out_dir, "tables", sprintf("contrast_count_%s.tsv", vname)),
                v$sets, v$dirs, key_col, v$mark, tested = tested_sets, metrics = metrics)
    save_plot(make_venn(v$sets, title, v$colour),
              file.path(out_dir, "plots", "venn", vname))
    save_plot(make_upset(v$sets, title, v$colour),
              file.path(out_dir, "plots", "upset", vname))
  }

  message(sprintf("contrast_comparison ok: %s (%d contrasts, 6 views).", entity_label, length(cids)))
  invisible(length(cids))
}

# ------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------
if (mode == "mirna") {
  run_comparison(
    root        = file.path(opt$outdir, "deliverables/de"),
    out_dir     = file.path("deliverables/de/contrast_comparison"),
    key_col     = "mirna",
    entity_label = "miRNAs",
    title_prefix = "DE miRNAs across contrasts"
  )
} else {
  root     <- file.path(opt$outdir, "deliverables/biotype/de")
  out_root <- file.path("deliverables/biotype/contrast_comparison")
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  classes <- character(0)
  if (!is.null(opt$classes) && nzchar(trimws(opt$classes))) {
    classes <- trimws(strsplit(opt$classes, ",", fixed = TRUE)[[1]])
  } else if (dir.exists(root)) {
    classes <- basename(list.dirs(root, recursive = FALSE))
  }
  classes <- sort(unique(classes[nzchar(classes)]))

  if (length(classes) == 0) {
    writeLines("Per-class contrast comparison skipped: no biotype class with feature-level DE.",
               file.path(out_root, "notes.txt"))
    message("contrast_comparison class: skipped (no classes).")
  } else {
    unlink(file.path(out_root, "notes.txt"))
    n_ok <- 0L
    for (cl in classes) {
      cl_root <- file.path(root, cl)
      cl_out  <- file.path(out_root, cl)
      if (!dir.exists(cl_root)) {
        dir.create(cl_out, recursive = TRUE, showWarnings = FALSE)
        writeLines(sprintf("Contrast comparison per class skipped: no feature-level DE directory for class '%s'.",
                           cl),
                   file.path(cl_out, "notes.txt"))
        message(sprintf("contrast_comparison class %s: skipped (no DE directory).", cl))
        next
      }
      n <- run_comparison(
        root         = cl_root,
        out_dir      = cl_out,
        key_col      = "feature",
        entity_label = sprintf("class %s", cl),
        title_prefix = sprintf("DE %s features across contrasts", cl)
      )
      if (n >= 2) n_ok <- n_ok + 1L
    }
    message(sprintf("contrast_comparison class ok: %d/%d classes compared.", n_ok, length(classes)))
  }
}
