#!/usr/bin/env Rscript
# Full biotype composition from the mirtrace collapsed FASTA (phase 2).
# Builds annotation once, aligns every sample with bowtie, intersects with bedtools,
# assigns each alignment to the highest-priority overlapped feature, then counts.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(DESeq2)
  library(ggplot2)
})

option_list <- list(
  make_option("--nfcore_dir", type = "character", help = "nf-core results dir [required]"),
  make_option("--genome_fasta", type = "character", default = NULL, help = "genome FASTA [optional if index given]"),
  make_option("--bowtie_index", type = "character", default = NULL, help = "bowtie1 index prefix [optional]"),
  make_option("--gtf", type = "character", help = "Ensembl GTF [required]"),
  make_option("--ncrna_bed", type = "character", help = "RNAcentral BED12 [required]"),
  make_option("--samplesheet", type = "character", help = "samplesheet_validated.csv [required]"),
  make_option("--contrasts", type = "character", help = "contrasts_validated.csv [required]"),
  make_option("--qc_table", type = "character", help = "qc_table.tsv from phase 1 [required]"),
  make_option("--top_unknown", type = "character", default = NULL, help = "top_unknown_sequences.tsv from phase 1 [optional]"),
  make_option("--trim3p", type = "integer", help = "nt trimmed from 3' end [required]"),
  make_option("--bowtie_mismatches", type = "integer", help = "bowtie -v [required]"),
  make_option("--bowtie_max_hits", type = "integer", help = "max alignments kept [required]"),
  make_option("--min_overlap_frac", type = "double", help = "bedtools -f [required]"),
  make_option("--biotype_priority", type = "character", help = "comma-separated class priority [required]"),
  make_option("--de_classes", type = "character", help = "comma-separated classes with feature-level DE [required]"),
  make_option("--run_de", type = "logical", default = TRUE, help = "run per-class DE (false = composition only) [default TRUE]"),
  make_option("--min_cpm", type = "double", help = "min CPM [required]"),
  make_option("--min_total_count", type = "double", help = "min total count [required]"),
  make_option("--alpha", type = "double", help = "FDR threshold [required]"),
  make_option("--lfc_flag", type = "double", help = "sig_lfc1 |log2FC| [required]"),
  make_option("--shrink_type", type = "character", help = "lfcShrink type [required]"),
  make_option("--batch_col", type = "character", default = NULL, help = "samplesheet batch column [optional]"),
  make_option("--threads", type = "integer", help = "bowtie threads [required]"),
  make_option("--seed", type = "integer", help = "random seed [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Full biotype composition."))

req <- c("nfcore_dir", "gtf", "ncrna_bed", "samplesheet", "contrasts", "qc_table", "trim3p",
         "bowtie_mismatches", "bowtie_max_hits", "min_overlap_frac", "biotype_priority",
         "de_classes", "min_cpm", "min_total_count", "alpha", "lfc_flag",
         "shrink_type", "threads", "seed")
for (a in req) if (is.null(opt[[a]])) stop(sprintf("Missing required argument --%s.", a), call. = FALSE)
if (is.null(opt$bowtie_index) && is.null(opt$genome_fasta)) {
  stop("Provide --bowtie_index or --genome_fasta.", call. = FALSE)
}
for (p in c(opt$gtf, opt$ncrna_bed, opt$samplesheet, opt$contrasts, opt$qc_table)) {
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

priority <- trimws(strsplit(opt$biotype_priority, ",", fixed = TRUE)[[1]])
de_classes <- trimws(strsplit(opt$de_classes, ",", fixed = TRUE)[[1]])
meta <- fread(opt$samplesheet)
con  <- fread(opt$contrasts)
samples <- as.character(meta$sample_id)

# Top 'unknown' sequences per sample from phase 1, to annotate with the biotype class.
top_unknown <- NULL
if (!is.null(opt$top_unknown) && file.exists(opt$top_unknown)) {
  top_unknown <- fread(opt$top_unknown)
  if (!all(c("sample_id", "sequence") %in% names(top_unknown))) {
    warning("top_unknown file lacks sample_id/sequence; skipping the biotype class annotation.", call. = FALSE)
    top_unknown <- NULL
  }
}

harmonize_chr <- function(x) {
  x <- sub("^chr", "", x)
  x[x == "M"] <- "MT"
  x
}

# ------------------------------------------------------------------------
# 1. Annotation once: ncRNA from BED12 (drop circRNA/piRNA/lncRNA) + GTF gene lines
# ------------------------------------------------------------------------
build_annotation <- function(path) {
  bed <- fread(opt$ncrna_bed, header = FALSE, sep = "\t", select = c(1, 2, 3, 4, 6, 14))
  setnames(bed, c("chr", "start", "end", "feature_id", "strand", "class"))
  bed <- bed[class %in% priority & !class %in% c("lncRNA", "protein_coding")]
  bed[, chr := harmonize_chr(chr)]
  bed[, `:=`(score = ".")]

  # Ensembl GTF headers start with '#!' (not '##'), so fread's skip search does
  # not apply. Only 'gene' rows are needed (~70k of 7.7M), so stream them out
  # with awk instead of loading the whole 3 GB file; fread then reads a small table.
  gtf_cmd <- if (grepl("\\.gz$", opt$gtf)) {
    sprintf("zcat %s | awk -F'\\t' '$3==\"gene\"'", shQuote(opt$gtf))
  } else {
    sprintf("awk -F'\\t' '$3==\"gene\"' %s", shQuote(opt$gtf))
  }
  gtf <- fread(cmd = gtf_cmd, header = FALSE, sep = "\t", quote = "",
               select = c(1, 4, 5, 7, 9))
  setnames(gtf, c("chr", "start", "end", "strand", "attr"))
  gtf[, class := sub('.*gene_biotype "([^"]+)".*', "\\1", attr)]
  gtf <- gtf[class %in% c("protein_coding", "lncRNA")]
  gtf[, feature_id := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
  gtf[, chr := harmonize_chr(chr)]
  gtf[, start := start - 1L]
  gtf[, score := "."]

  ann <- rbind(bed[, .(chr, start, end, feature_id, score, strand, class)],
               gtf[, .(chr, start, end, feature_id, score, strand, class)])
  ann[, start := as.integer(start)]
  ann[, end := as.integer(end)]
  ann
}

# Collapse overlapping intervals within each class: RNAcentral carries many
# redundant entries per locus (rRNA: 53.7k entries -> ~580 loci), and a -wo
# intersect on the raw annotation grows to tens of GB. After merging, an
# alignment overlaps at most one interval per class. The representative
# feature_id is the first distinct id in each merged block.
merge_annotation <- function(ann) {
  out <- list()
  for (cl in unique(ann$class)) {
    sub <- ann[class == cl, .(chr, start, end, feature_id, score, strand)]
    f <- tempfile(pattern = "ann_", fileext = ".bed")
    fwrite(sub, f, sep = "\t", col.names = FALSE, quote = FALSE)
    cmd <- sprintf("bedtools sort -i %s | bedtools merge -s -d 0 -c 4,6 -o distinct,distinct 2>/dev/null",
                   shQuote(f))
    m <- fread(cmd = cmd, header = FALSE, sep = "\t")
    unlink(f)
    if (nrow(m) == 0) next
    setnames(m, c("chr", "start", "end", "ids", "strand"))
    m[, `:=`(feature_id = sub(",.*$", "", ids), score = ".", class = cl)]
    out[[cl]] <- m[, .(chr, start, end, feature_id, score, strand, class)]
  }
  rbindlist(out)
}

ann <- build_annotation(opt$ncrna_bed)
ann <- unique(ann, by = c("chr", "start", "end", "strand", "class"))
ann <- merge_annotation(ann)
fwrite(ann, "annotation.bed", sep = "\t", col.names = FALSE, quote = FALSE)
message(sprintf("annotation: %d features, %d classes", nrow(ann), uniqueN(ann$class)))

# Merged-locus coordinates per feature_id, for manual lookup in the class DE.
feature_coords <- unique(ann[, .(feature = feature_id, chr, start, end, strand)])

# ------------------------------------------------------------------------
# 2. bowtie index (build once if not provided)
# ------------------------------------------------------------------------
index_prefix <- opt$bowtie_index
if (is.null(index_prefix) || !file.exists(paste0(index_prefix, ".1.ebwt"))) {
  index_prefix <- file.path(getwd(), "bowtie_index")
  fa <- opt$genome_fasta
  if (grepl("\\.gz$", fa)) {
    # bowtie-build cannot read gzip, stdin or a process-substitution pipe (it
    # seeks the input); decode to a real temp file, build, then drop it.
    tmpfa <- tempfile("genome_", tmpdir = getwd(), fileext = ".fa")
    system2("bash", c("-c", shQuote(sprintf("zcat %s > %s", shQuote(fa), shQuote(tmpfa)))))
    system2("bowtie-build", c("-f", shQuote(tmpfa), shQuote(index_prefix)),
            stdout = "bowtie-build.out", stderr = "bowtie-build.log")
    unlink(tmpfa)
  } else {
    system2("bowtie-build", c("-f", shQuote(fa), shQuote(index_prefix)),
            stdout = "bowtie-build.out", stderr = "bowtie-build.log")
  }
  if (!file.exists(paste0(index_prefix, ".1.ebwt"))) stop("bowtie-build failed; see bowtie-build.log", call. = FALSE)
}

# ------------------------------------------------------------------------
# 3. Per sample: align, intersect, assign, count
# ------------------------------------------------------------------------
read_fasta_reads <- function(fa) {
  lines <- readLines(fa, warn = FALSE)
  is_hdr <- startsWith(lines, ">")
  hdr <- lines[is_hdr]
  seqs <- lines[!is_hdr]
  if (length(hdr) == 0 || length(hdr) != length(seqs)) {
    stop(sprintf("Collapsed FASTA is not header/sequence pairs: %s", fa), call. = FALSE)
  }
  name  <- sub("^>", "", sub(" .*$", "", hdr))
  count <- as.numeric(sub(".*_x", "", name))
  data.table(qname = name, count = count, seq = toupper(seqs))
}

# Label the sample's top 'unknown' sequences with the biotype class assigned to the
# read carrying that sequence (unmapped/multimap_gt_max/mapped_unannotated or a
# feature class). Returns an empty table when no top sequences are provided.
top_seqs_annot <- function(sample, reads, read_class, top_seqs) {
  if (is.null(top_seqs) || length(top_seqs) == 0) return(data.table())
  if (nrow(read_class) == 0) {
    out <- reads[seq %in% top_seqs, .(sample = sample, sequence = seq,
                                      m6_class = "unmapped", reads = count)]
  } else {
    m <- merge(reads[, .(qname, seq, count)], read_class, by = "qname")
    out <- m[seq %in% top_seqs, .(sample = sample, sequence = seq,
                                  m6_class = class, reads = count)]
  }
  if (nrow(out) == 0) return(data.table())
  out[, .(reads = sum(reads)), by = .(sample, sequence, m6_class)]
}

assign_sample <- function(sample, top_seqs = NULL) {
  fa <- file.path(opt$nfcore_dir, "mirtrace", sample,
                  "qc_passed_reads.all.collapsed", paste0(sample, ".fastp.fasta"))
  if (!file.exists(fa)) stop(sprintf("Missing collapsed FASTA: %s", fa), call. = FALSE)

  reads <- read_fasta_reads(fa)
  total_reads <- sum(reads$count)

  sam_file <- paste0(sample, ".sam")
  system2("bowtie",
          c("-S", "--sam-nohead", "-f", "-v", opt$bowtie_mismatches,
            "-k", opt$bowtie_max_hits + 1,
            "--best", "--strata", "-3", opt$trim3p, "-p", opt$threads,
            shQuote(index_prefix), shQuote(fa)),
          stdout = sam_file, stderr = paste0(sample, ".bowtie.log"))

  # No header lines (--sam-nohead). bowtie1 appends optional SAM tags (XA, MD,
  # NM, XM) and unmapped reads have none, so read exactly the 11 core columns
  # with cut instead of letting fread guess an inconsistent field count.
  sam <- fread(cmd = sprintf("cut -f1-11 %s", shQuote(sam_file)),
               header = FALSE, sep = "\t")
  if (nrow(sam) == 0) {
    top_annot <- top_seqs_annot(sample, reads, data.table(qname = character(), class = character()), top_seqs)
    return(list(counts = data.table(class = "unmapped", count = total_reads),
                features = data.table(), top_annot = top_annot, stats = data.table(
                  sample = sample, total_reads = total_reads, unmapped = total_reads,
                  multimap_gt_max = 0, annotated = 0, mapped_unannotated = 0)))
  }
  setnames(sam, c("qname", "flag", "rname", "pos", "mapq", "cigar",
                  "rnext", "pnext", "tlen", "seq", "qual"),
           skip_absent = TRUE)
  sam <- sam[bitwAnd(flag, 4L) == 0L]
  sam[, read_len := nchar(seq)]
  sam[, strand := fifelse(bitwAnd(flag, 16L) != 0L, "-", "+")]
  sam[, start := pos - 1L]
  sam[, end := pos - 1L + read_len]

  n_by_read <- sam[, .(n_align = .N), by = qname]
  reads <- merge(reads, n_by_read, by = "qname", all.x = TRUE)
  reads[is.na(n_align), n_align := 0L]

  unmapped  <- sum(reads$count[reads$n_align == 0L])
  multimap  <- sum(reads$count[reads$n_align > opt$bowtie_max_hits])

  assignable <- reads[n_align >= 1L & n_align <= opt$bowtie_max_hits]
  aln <- sam[qname %in% assignable$qname]
  aln <- merge(aln, assignable[, .(qname, count, n_align)], by = "qname")

  records <- 0; mapped_unannotated <- 0; feature_dt <- data.table()
  class_counts <- data.table(class = character(), count = numeric())
  best <- data.table()
  if (nrow(aln) > 0) {
    reads_bed <- paste0(sample, ".reads.bed")
    fwrite(aln[, .(rname, start, end, qname, score = ".", strand)], reads_bed,
           sep = "\t", col.names = FALSE, quote = FALSE)
    inter_file <- paste0(sample, ".intersect.tsv")
    system2("bedtools",
            c("intersect", "-wo", "-s", "-f", opt$min_overlap_frac,
              "-a", shQuote(reads_bed), "-b", "annotation.bed"),
            stdout = inter_file, stderr = paste0(sample, ".bedtools.log"))

    # A (6) + B (7) + -wo overlap (1) = 14 columns; keep only what we need.
    # B's class (col 13) is already here, so no merge with the annotation.
    hits <- fread(inter_file, header = FALSE, sep = "\t",
                  select = c(1, 2, 3, 4, 6, 10, 13),
                  col.names = c("r_chr", "r_start", "r_end", "r_name", "r_strand",
                                "a_feature", "a_class"))
    if (nrow(hits) > 0) {
      hits[, prio := match(a_class, priority)]
      setorder(hits, r_chr, r_start, r_end, r_name, prio, a_feature)
      best <- hits[, .SD[1L], by = .(r_chr, r_start, r_end, r_name, r_strand)]
      best <- merge(best, assignable[, .(qname, count, n_align)], by.x = "r_name", by.y = "qname")
      best[, w := count / n_align]

      class_counts <- best[, .(count = sum(w)), by = .(class = a_class)]
      feature_dt <- best[a_class %in% de_classes,
                         .(count = sum(w)), by = .(feature = a_feature, class = a_class)]
      annotated_w <- sum(best$w)
      mapped_unannotated <- sum(assignable$count) - annotated_w
    } else {
      annotated_w <- 0
      mapped_unannotated <- sum(assignable$count)
    }
  }

  counts <- rbindlist(list(
    class_counts[, .(class, count)],
    data.table(class = "unmapped", count = unmapped),
    data.table(class = "multimap_gt_max", count = multimap),
    data.table(class = "mapped_unannotated", count = mapped_unannotated)
  ), fill = TRUE)

  # Per-read class, used to label the top 'unknown' sequences with the biotype class.
  read_class <- data.table(qname = reads$qname, class = "unmapped")
  mm <- reads$qname[reads$n_align > opt$bowtie_max_hits]
  if (length(mm) > 0) read_class[qname %in% mm, class := "multimap_gt_max"]
  if (nrow(best) > 0) {
    bc <- unique(best[, .(qname = r_name, class = a_class)])
    read_class[bc, on = "qname", class := i.class]
  }
  unann <- setdiff(assignable$qname, best$r_name)
  if (length(unann) > 0) read_class[qname %in% unann, class := "mapped_unannotated"]
  top_annot <- top_seqs_annot(sample, reads, read_class, top_seqs)

  stats <- data.table(sample = sample, total_reads = total_reads, unmapped = unmapped,
                      multimap_gt_max = multimap,
                      annotated = total_reads - unmapped - multimap - mapped_unannotated,
                      mapped_unannotated = mapped_unannotated)
  file.remove(sam_file)
  list(counts = counts, features = feature_dt, top_annot = top_annot, stats = stats)
}

all_counts <- list(); all_features <- list(); all_stats <- list(); all_top_annot <- list()
top_seqs_by_sample <- if (!is.null(top_unknown)) split(top_unknown$sequence, top_unknown$sample_id) else list()
for (s in samples) {
  res <- assign_sample(s, top_seqs_by_sample[[s]])
  ct <- res$counts; ct[, sample := s]
  all_counts[[s]] <- ct
  if (nrow(res$features) > 0) { res$features[, sample := s]; all_features[[s]] <- res$features }
  if (nrow(res$top_annot) > 0) all_top_annot[[s]] <- res$top_annot
  all_stats[[s]] <- res$stats
  message(sprintf("biotype %s done", s))
}

counts_long <- rbindlist(all_counts, fill = TRUE)
counts_long <- counts_long[, .(count = sum(count)), by = .(class, sample)]

class_order <- c(priority, "mapped_unannotated", "multimap_gt_max", "unmapped")
counts_wide <- dcast(counts_long, class ~ sample, value.var = "count", fill = 0)
counts_wide[, class := factor(class, levels = intersect(class_order, class))]
setorder(counts_wide, class)
counts_wide[, class := as.character(class)]

# composition per sample (percent of total assigned per sample)
comp <- copy(counts_wide)
tot <- colSums(as.matrix(comp[, -1, with = FALSE]))
comp[, (samples) := lapply(samples, function(s) 100 * comp[[s]] / max(tot[[s]], 1))]

comp_wide <- data.table(sample_id = samples)
for (cl in comp$class) comp_wide[[cl]] <- as.numeric(unlist(comp[class == cl, ..samples]))
setnames(comp_wide, c("sample_id", comp$class))
comp_wide <- merge(data.table(sample_id = samples,
                              condition = as.character(meta$condition),
                              norm_group = as.character(meta$norm_group)),
                   comp_wide, by = "sample_id")

# per-contrast delta on composition
delta_rows <- list()
for (i in seq_len(nrow(con))) {
  r <- con[i]
  variable <- as.character(r$variable)
  grp <- meta[norm_group == r$norm_group]
  ref <- as.character(grp$sample_id[grp[[variable]] == r$reference])
  trt <- as.character(grp$sample_id[grp[[variable]] == r$treatment])
  if (length(ref) == 0 || length(trt) == 0) next
  for (cl in comp$class) {
    mr <- mean(comp_wide[[cl]][comp_wide$sample_id %in% ref])
    mt <- mean(comp_wide[[cl]][comp_wide$sample_id %in% trt])
    delta_rows[[length(delta_rows) + 1]] <- data.table(
      contrast_id = r$contrast_id, category = cl, mean_ref = mr, mean_trt = mt, delta_pp = mt - mr)
  }
}
comp_delta <- if (length(delta_rows) > 0) rbindlist(delta_rows) else
  data.table(contrast_id = character(), category = character(), mean_ref = numeric(),
             mean_trt = numeric(), delta_pp = numeric())

# ------------------------------------------------------------------------
# comparison vs phase-1 estimates (per sample)
# ------------------------------------------------------------------------
# biotype vs mirtop for miRNA, and biotype vs mirTrace for tRNA/rRNA. All percentages use
# the mirTrace-passed total (the same read universe the biotype counts).
rnatype_counts <- function(s) {
  p <- file.path(opt$nfcore_dir, "mirtrace", s, "mirtrace-stats-rnatype.tsv")
  if (!file.exists(p)) stop(sprintf("Missing mirTrace rnatype file: %s", p), call. = FALSE)
  rt <- fread(p)
  setnames(rt, names(rt), c("RNA_TYPE", "value"))
  v <- setNames(as.numeric(rt$value), rt$RNA_TYPE)
  data.table(sample_id = s, mirtrace_total = sum(v),
             mirtrace_miRNA = if ("miRNA" %in% names(v)) v[["miRNA"]] else 0,
             mirtrace_tRNA  = if ("tRNA"  %in% names(v)) v[["tRNA"]]  else 0,
             mirtrace_rRNA  = if ("rRNA"  %in% names(v)) v[["rRNA"]]  else 0)
}
mtr <- rbindlist(lapply(samples, rnatype_counts))
m6_row <- function(cl) {
  if (cl %in% counts_wide$class) as.numeric(counts_wide[class == cl, ..samples][1]) else rep(0, length(samples))
}
cmp <- data.table(sample_id = samples,
                  m6_total = colSums(as.matrix(counts_wide[, ..samples])),
                  m6_miRNA = m6_row("miRNA"), m6_tRNA = m6_row("tRNA"), m6_rRNA = m6_row("rRNA"))
cmp <- merge(mtr, cmp, by = "sample_id")
qc_tab <- fread(opt$qc_table)
cmp <- merge(cmp, qc_tab[, .(sample_id, mirtop_miRNA = mirna_reads_mirtop)],
             by = "sample_id", all.x = TRUE)
cmp[, `:=`(
  m6_miRNA_pct      = 100 * m6_miRNA / mirtrace_total,
  mirtop_miRNA_pct  = 100 * mirtop_miRNA / mirtrace_total,
  m6_tRNA_pct       = 100 * m6_tRNA / mirtrace_total,
  mirtrace_tRNA_pct = 100 * mirtrace_tRNA / mirtrace_total,
  m6_rRNA_pct       = 100 * m6_rRNA / mirtrace_total,
  mirtrace_rRNA_pct = 100 * mirtrace_rRNA / mirtrace_total
)]
cmp <- merge(data.table(sample_id = samples, condition = as.character(meta$condition),
                        norm_group = as.character(meta$norm_group)), cmp, by = "sample_id")
setcolorder(cmp, c("sample_id", "condition", "norm_group", "mirtrace_total", "m6_total",
                   "m6_miRNA", "mirtop_miRNA", "m6_miRNA_pct", "mirtop_miRNA_pct",
                   "m6_tRNA", "mirtrace_tRNA", "m6_tRNA_pct", "mirtrace_tRNA_pct",
                   "m6_rRNA", "mirtrace_rRNA", "m6_rRNA_pct", "mirtrace_rRNA_pct"))

# ------------------------------------------------------------------------
# feature-level DE per de_class
# ------------------------------------------------------------------------
feat_long <- if (length(all_features) > 0) rbindlist(all_features, fill = TRUE) else data.table()

run_de_class <- function(cl) {
  f <- feat_long[class == cl]
  if (nrow(f) == 0) return(invisible(NULL))
  mat <- dcast(f, feature ~ sample, value.var = "count", fill = 0)
  feats <- mat$feature
  # Sequences with N locations contribute n/N per feature, so the matrix is
  # fractional; DESeq2 requires integer-valued counts. Round once here (as build_counts
  # does for the 1/k miRNA split); this matrix is local to the DE.
  m <- round(as.matrix(mat[, -1, with = FALSE])); rownames(m) <- feats
  for (cid in unique(con$contrast_id)) {
    cr <- con[contrast_id == cid]
    grp <- as.character(cr$norm_group)
    sel <- samples[meta$norm_group == grp & as.character(meta$condition) %in% c(cr$reference, cr$treatment)]
    if (length(unique(as.character(meta$condition[meta$sample_id %in% sel]))) < 2) next
    col <- data.frame(row.names = sel,
                      condition = factor(as.character(meta$condition[match(sel, meta$sample_id)])))
    msel <- m[, sel, drop = FALSE]
    cpm <- sweep(msel, 2, pmax(colSums(msel), 1), "/") * 1e6
    min_samples <- min(table(col$condition))
    keep <- rowSums(cpm >= opt$min_cpm) >= min_samples & rowSums(msel) >= opt$min_total_count
    if (sum(keep) < 2) next
    dds <- DESeqDataSetFromMatrix(msel[keep, , drop = FALSE], col, design = ~ condition)
    dds <- tryCatch(DESeq(dds, fitType = "parametric", quiet = TRUE),
                    error = function(e) DESeq(dds, fitType = "mean", quiet = TRUE))
    res <- results(dds, contrast = c("condition", as.character(cr$treatment), as.character(cr$reference)))
    shr <- lfcShrink(dds, contrast = c("condition", as.character(cr$treatment), as.character(cr$reference)),
                     type = opt$shrink_type, quiet = TRUE)
    dt <- data.table(feature = rownames(res), baseMean = res$baseMean,
                     log2FC_mle = res$log2FoldChange, log2FC_shrunk = shr$log2FoldChange,
                     lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj)
    dt[, direction := fifelse(!is.na(padj) & padj < opt$alpha, fifelse(log2FC_shrunk > 0, "up", "down"), "ns")]
    dt[, sig_lfc1 := !is.na(padj) & padj < opt$alpha & abs(log2FC_shrunk) >= opt$lfc_flag]
    # Add the merged-locus coordinates so a URS id can be located by hand.
    dt <- merge(feature_coords, dt, by = "feature", all.y = TRUE)
    setcolorder(dt, c("feature", "chr", "start", "end", "strand", "baseMean",
                      "log2FC_mle", "log2FC_shrunk", "lfcSE", "stat", "pvalue", "padj",
                      "direction", "sig_lfc1"))
    dir.create(file.path("deliverables/biotype/de", cl, cid), recursive = TRUE, showWarnings = FALSE)
    fwrite(dt, file.path("deliverables/biotype/de", cl, cid, "de_master.tsv"),
           sep = "\t", quote = FALSE, na = "")
    fwrite(dt[!is.na(padj) & padj < opt$alpha],
           file.path("deliverables/biotype/de", cl, cid, "de_significant.tsv"),
           sep = "\t", quote = FALSE, na = "")
  }
}
if (isTRUE(opt$run_de)) for (cl in de_classes) run_de_class(cl)

# ------------------------------------------------------------------------
# Outputs
# ------------------------------------------------------------------------
dir.create("deliverables/biotype", recursive = TRUE, showWarnings = FALSE)
dir.create("raw/biotype/feature_counts", recursive = TRUE, showWarnings = FALSE)

fwrite(counts_wide, "deliverables/biotype/biotype_counts.tsv", sep = "\t", quote = FALSE)
fwrite(comp_wide,  "deliverables/biotype/biotype_composition.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(comp_delta, "deliverables/biotype/composition_delta.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(cmp,        "deliverables/biotype/biotype_comparison.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(rbindlist(all_stats, fill = TRUE), "raw/biotype/alignment_stats.tsv", sep = "\t", quote = FALSE)

# Top 'unknown' sequences labelled with the biotype class, keeping the phase-1 rank
# and abundance so the report can show that 'unknown' is not necessarily junk.
if (length(all_top_annot) > 0) {
  top_annot_all <- rbindlist(all_top_annot, fill = TRUE)
  if (!is.null(top_unknown) && "rank" %in% names(top_unknown)) {
    top_annot_all <- merge(top_annot_all,
                           top_unknown[, .(sample = sample_id, sequence, rank, pct_of_passed)],
                           by = c("sample", "sequence"), all.x = TRUE)
    setorder(top_annot_all, sample, rank)
  }
  fwrite(top_annot_all, "deliverables/biotype/top_unknown_annotated.tsv",
         sep = "\t", quote = FALSE, na = "")
}

if (nrow(feat_long) > 0) {
  for (cl in unique(feat_long$class)) {
    w <- dcast(feat_long[class == cl], feature ~ sample, value.var = "count", fill = 0)
    fwrite(w, file.path("raw/biotype/feature_counts", paste0(cl, ".tsv")), sep = "\t", quote = FALSE)
  }
}

# ------------------------------------------------------------------------
# Composition stacked bars: four views (per sample / group mean, x percent / counts)
# ------------------------------------------------------------------------
CLASSES <- setdiff(names(comp_wide), c("sample_id", "condition", "norm_group"))

pct_sample <- melt(comp_wide, id.vars = c("sample_id", "condition", "norm_group"),
                   measure.vars = CLASSES, variable.name = "category", value.name = "value")
pct_sample[, x := factor(sample_id, levels = sort(unique(as.character(sample_id))))]
pct_group <- pct_sample[, .(value = mean(value)), by = .(norm_group, category)]
pct_group[, x := factor(norm_group, levels = sort(unique(as.character(norm_group))))]

cnt_sample <- melt(counts_wide, id.vars = "class", variable.name = "sample_id", value.name = "value")
setnames(cnt_sample, "class", "category")
cnt_sample <- merge(cnt_sample, meta[, .(sample_id, norm_group)], by = "sample_id")
cnt_sample[, x := factor(sample_id, levels = sort(unique(as.character(sample_id))))]
cnt_group <- cnt_sample[, .(value = mean(value)), by = .(norm_group, category)]
cnt_group[, x := factor(norm_group, levels = sort(unique(as.character(norm_group))))]

stack_bar <- function(dt, ylab) {
  dt <- copy(dt)
  dt[, category := factor(category, levels = CLASSES)]
  ggplot(dt, aes(x, value, fill = category)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = corona_pal(CLASSES)) +
    labs(x = NULL, y = ylab, fill = NULL) + theme_bw()
}
views <- list(
  by_sample_pct    = stack_bar(pct_sample, "percent of reads"),
  by_group_pct     = stack_bar(pct_group,  "mean percent of reads"),
  by_sample_counts = stack_bar(cnt_sample, "reads"),
  by_group_counts  = stack_bar(cnt_group,  "mean reads")
)
for (nm in names(views)) {
  ggsave(file.path("deliverables/biotype", paste0("composition_stacked_bar_", nm, ".pdf")),
         views[[nm]], width = 9, height = 10, device = "pdf")
  ggsave(file.path("deliverables/biotype", paste0("composition_stacked_bar_", nm, ".png")),
         views[[nm]], width = 9, height = 10, dpi = 150)
}
# Backward-compatible name = the per-sample percent view.
ggsave("deliverables/biotype/composition_stacked_bar.pdf", views$by_sample_pct, width = 9, height = 10, device = "pdf")
ggsave("deliverables/biotype/composition_stacked_bar.png", views$by_sample_pct, width = 9, height = 10, dpi = 150)

message(sprintf("biotype_full ok: %d classes, %d samples.", nrow(counts_wide), length(samples)))
