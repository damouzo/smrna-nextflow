#!/usr/bin/env Rscript
# Full biotype composition from the mirtrace collapsed FASTA.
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
  make_option("--qc_table", type = "character", help = "qc_table.tsv from the count/QC stage [required]"),
  make_option("--top_unknown", type = "character", default = NULL, help = "top_unknown_sequences.tsv from the count/QC stage [optional]"),
  make_option("--trim3p", type = "integer", help = "nt trimmed from 3' end [required]"),
  make_option("--bowtie_mismatches", type = "integer", help = "bowtie -v [required]"),
  make_option("--bowtie_max_hits", type = "integer", help = "max alignments kept [required]"),
  make_option("--min_overlap_frac", type = "double", help = "bedtools -f [required]"),
  make_option("--biotype_priority", type = "character", help = "comma-separated class priority [required]"),
  make_option("--de_classes", type = "character", help = "comma-separated classes with feature-level DE [required]"),
  make_option("--run_de", type = "logical", default = TRUE, help = "run per-class DE (false = composition only) [default TRUE]"),
  make_option("--run_proportion_test", type = "logical", default = TRUE,
              help = "per-contrast class-proportion test over the three composition views (false = skip) [default TRUE]"),
  make_option("--trna_fasta", type = "character", default = NULL,
              help = "mature/spliced tRNA transcriptome FASTA; when set, reads are aligned to it before the genome [optional]"),
  make_option("--trna_trim3p", type = "integer", default = 0,
              help = "nt trimmed from 3' in the tRNA pre-pass (keep 0 to keep the CCA end) [default 0]"),
  make_option("--trna_add_cca", type = "logical", default = TRUE,
              help = "append the post-transcriptional 3' CCA to every tRNA reference sequence [default TRUE]"),
  make_option("--mirna_prepass", type = "logical", default = FALSE,
              help = "miRNA pre-pass: reads mirtop assigns to a miRNA become class 'miRNA' (counted from the collapsed FASTA) and leave the genome pass; the RNAcentral miRNA loci become 'putative_miRNA' [default FALSE]"),
  make_option("--min_cpm", type = "double", help = "min CPM [required]"),
  make_option("--min_total_count", type = "double", help = "min total count [required]"),
  make_option("--alpha", type = "double", help = "FDR threshold [required]"),
  make_option("--lfc_flag", type = "double", help = "sig_lfc1 |log2FC| [required]"),
  make_option("--shrink_type", type = "character", help = "lfcShrink type [required]"),
  make_option("--batch_col", type = "character", default = NULL, help = "samplesheet batch column [optional]"),
  make_option("--threads", type = "integer", help = "bowtie threads [required]"),
  make_option("--seed", type = "integer", help = "random seed [required]"),
  make_option("--probe_sequences", type = "character", default = NULL,
              help = "inline construct sequences, one 'id sequence' per line [optional]"),
  make_option("--probe_file", type = "character", default = NULL,
              help = "probes.tsv with columns probe_id, sequence [optional]"),
  make_option("--probe_mismatches", type = "integer", default = 1,
              help = "substitutions allowed in the probe stretch, 0 or 1 [default 1]"),
  make_option("--probe_min_frac", type = "double", default = 0.8,
              help = "minimum stretch of the probe, as a fraction of its length [default 0.8]"),
  make_option("--construct_match_script", type = "character",
              help = "construct_match.R shared matcher [required]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Full biotype composition."))

req <- c("nfcore_dir", "gtf", "ncrna_bed", "samplesheet", "contrasts", "qc_table", "trim3p",
         "bowtie_mismatches", "bowtie_max_hits", "min_overlap_frac", "biotype_priority",
         "de_classes", "min_cpm", "min_total_count", "alpha", "lfc_flag",
         "shrink_type", "threads", "seed", "construct_match_script")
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

# ------------------------------------------------------------------------
# miRNA pre-pass. When on, the reads mirtop assigns to a miRNA define the
# 'miRNA' class (the same universe the DE uses), so the composition and the DE
# agree; they are removed from the genome pass and counted from the collapsed
# FASTA (integer counts) rather than from mirtop's 1/k split. The RNAcentral
# miRNA loci that mirtop did not claim become 'putative_miRNA' (build_annotation
# relabels them). The set is the sample's sequences with a positive mirtop count.
# ------------------------------------------------------------------------
mirna_prepass <- isTRUE(opt$mirna_prepass)
mirna_class_name <- if (mirna_prepass) "putative_miRNA" else "miRNA"
mirna_file_stem <- if (mirna_prepass) "biotype_putative_mirna" else "biotype_mirna"
mirna_seqs <- list()
if (mirna_prepass) {
  mp <- file.path(opt$nfcore_dir, "mirna_quant", "mirtop", "joined_samples_mirtop.tsv")
  if (!file.exists(mp)) stop(sprintf("mirna_prepass is on but the mirtop table is missing: %s", mp), call. = FALSE)
  mt <- fread(mp)
  if (!"Read" %in% names(mt)) stop("mirtop joined table has no 'Read' column.", call. = FALSE)
  for (s in samples) {
    if (!s %in% names(mt)) {
      warning(sprintf("mirtop table has no column for %s; no miRNA pre-pass for it.", s), call. = FALSE)
      next
    }
    mirna_seqs[[s]] <- unique(toupper(mt$Read[mt[[s]] > 0]))
  }
  message(sprintf("miRNA pre-pass on: sequences for %d/%d samples (class '%s' removed from the genome pass; RNAcentral miRNA loci -> putative_miRNA).",
                  length(mirna_seqs), length(samples), mirna_class_name))
}

# ------------------------------------------------------------------------
# Construct (shRNA) probes: reads matching a probe are labelled 'construct'
# before any genome assignment. Empty when no probes are configured. The
# matching rule is the shared bin/construct_match.R, sourced from the staged
# input so -resume keeps it in the task hash.
# ------------------------------------------------------------------------
if (!file.exists(opt$construct_match_script)) {
  stop(sprintf("construct_match.R not found: %s", opt$construct_match_script), call. = FALSE)
}
source(opt$construct_match_script)
if (!(opt$probe_min_frac > 0 && opt$probe_min_frac <= 1)) {
  stop("--probe_min_frac must be in (0, 1].", call. = FALSE)
}
if (!opt$probe_mismatches %in% c(0L, 1L)) {
  stop("--probe_mismatches must be 0 or 1.", call. = FALSE)
}
construct_probes <- parse_construct_probes(opt$probe_sequences, opt$probe_file)
has_probes <- nrow(construct_probes) > 0
if (has_probes) {
  message(sprintf("biotype_full: %d construct probe(s); stretch >= ceiling(%.2f * probe length) with <=%d mismatch(es).",
                  nrow(construct_probes), opt$probe_min_frac, opt$probe_mismatches))
} else {
  message("biotype_full: no construct probes configured (skipping construct class).")
}


# Top 'unknown' sequences per sample from the count/QC stage, to annotate with the biotype class.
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
  # With the miRNA pre-pass, the RNAcentral 'miRNA' loci only receive reads that
  # mirtop did not claim (the true miRNAs are counted in that pre-pass); relabel
  # them so the 'miRNA' class stays exactly the mirtop universe and the two are
  # never mixed. Without the pre-pass, the class stays 'miRNA'.
  if (mirna_prepass) bed[class == "miRNA", class := mirna_class_name]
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
# 2b. tRNA reference (optional): a mature/spliced tRNA transcriptome. Reads are
# aligned to it before the genome, so reads spanning a tRNA splice junction or
# carrying processed ends (which do not map contiguously on the genome) are
# counted as tRNA instead of falling into unmapped/mapped_unannotated.
# The reference is rewritten to the DNA alphabet: GtRNAdb (and other tRNA
# references) use U while the reads are DNA (T), and bowtie does not align a T
# read against a U reference. With trna_add_cca the post-transcriptional 3' CCA
# is also appended to every sequence.
# ------------------------------------------------------------------------
prepare_trna_fasta <- function(in_fa, out_fa, add_cca) {
  con <- if (grepl("\\.gz$", in_fa)) gzfile(in_fa, "r") else file(in_fa, "r")
  on.exit(close(con))
  out <- file(out_fa, "w")
  on.exit(close(out), add = TRUE)
  tail_cca <- if (add_cca) "CCA" else ""
  name <- NULL; seq <- ""
  flush_rec <- function() if (!is.null(name)) writeLines(c(paste0(">", name), paste0(seq, tail_cca)), out)
  for (ln in readLines(con, warn = FALSE)) {
    if (startsWith(ln, ">")) { flush_rec(); name <- sub("^>", "", ln); seq <- "" }
    else seq <- paste0(seq, gsub("[Uu]", "T", ln))
  }
  flush_rec()
}

trna_index <- NULL
if (!is.null(opt$trna_fasta) && nzchar(opt$trna_fasta)) {
  if (!file.exists(opt$trna_fasta)) stop(sprintf("tRNA reference not found: %s", opt$trna_fasta), call. = FALSE)
  trna_index <- file.path(getwd(), "trna_index")
  # The prepared FASTA is plain text (the input may be gzipped), so build from it directly.
  fa_dna <- file.path(getwd(), "trna_ref_prepared.fa")
  prepare_trna_fasta(opt$trna_fasta, fa_dna, isTRUE(opt$trna_add_cca))
  system2("bowtie-build", c("-f", shQuote(fa_dna), shQuote(trna_index)),
          stdout = "trna-build.out", stderr = "trna-build.log")
  if (!file.exists(paste0(trna_index, ".1.ebwt"))) stop("bowtie-build for the tRNA reference failed; see trna-build.log", call. = FALSE)
  message(sprintf("biotype_full: tRNA pre-pass enabled (RNA->DNA: yes, CCA appended: %s).", isTRUE(opt$trna_add_cca)))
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
                                      biotype_class = "unmapped", reads = count)]
  } else {
    m <- merge(reads[, .(qname, seq, count)], read_class, by = "qname")
    out <- m[seq %in% top_seqs, .(sample = sample, sequence = seq,
                                  biotype_class = class, reads = count)]
  }
  if (nrow(out) == 0) return(data.table())
  out[, .(reads = sum(reads)), by = .(sample, sequence, biotype_class)]
}

unassigned_classes <- c("unmapped", "multimap_gt_max", "mapped_unannotated")

# Top 5 sequences per unassigned class for one sample, from the per-read class.
top_unassigned_seqs <- function(reads, read_class) {
  empty <- data.table(class = character(), rank = integer(), sequence = character(),
                      length = integer(), reads = numeric())
  sc <- merge(reads[, .(qname, seq, count)], read_class, by = "qname")
  sc <- sc[class %in% unassigned_classes]
  if (nrow(sc) == 0) return(empty)
  ag <- sc[, .(reads = sum(count)), by = .(class, seq)]
  setorder(ag, class, -reads)
  ag <- ag[, head(.SD, 5L), by = class]
  ag[, rank := seq_len(.N), by = class]
  ag[, `:=`(sequence = seq, length = nchar(seq))]
  ag[, .(class, rank, sequence, length, reads)]
}

assign_sample <- function(sample, top_seqs = NULL) {
  fa <- file.path(opt$nfcore_dir, "mirtrace", sample,
                  "qc_passed_reads.all.collapsed", paste0(sample, ".fastp.fasta"))
  if (!file.exists(fa)) stop(sprintf("Missing collapsed FASTA: %s", fa), call. = FALSE)

  reads <- read_fasta_reads(fa)
  total_reads <- sum(reads$count)

  # Construct reads: compute the assignment once per sample. is_con keeps them
  # out of the genome-derived classes so every read counts in exactly one class.
  con_q <- character(0)
  if (has_probes) {
    kmin <- min(construct_min_k(construct_probes, opt$probe_min_frac))
    ok <- which(nchar(reads$seq) >= kmin)
    if (length(ok) > 0L) {
      cres  <- construct_match_reads(reads$seq[ok], construct_probes, opt$probe_min_frac, opt$probe_mismatches)
      con_q <- reads$qname[ok[!is.na(cres$probe_id)]]
    }
  }
  is_con <- reads$qname %in% con_q          # aligned to the pre-merge rows
  reads[, is_con := is_con]                 # keep it with the rows through the merge
  construct_count <- if (length(con_q) > 0) sum(reads$count[reads$is_con]) else 0

  # miRNA pre-pass: reads that mirtop assigns to a miRNA become class 'miRNA' and
  # leave the genome pass. Counted from the collapsed FASTA (integer counts); the
  # mirtop counts (1/k, fractional) are used only to define the sequence set. Runs
  # BEFORE the tRNA pre-pass, so a miRBase miRNA of tRNA origin is not lost to tRNA.
  mi_q <- character(0)
  if (length(mirna_seqs) > 0) {
    mi_q <- reads$qname[toupper(reads$seq) %in% mirna_seqs[[sample]] & !reads$is_con]
  }
  reads[, is_mi := qname %in% mi_q]

  # tRNA pre-pass: align to the tRNA reference first. Reads that align (1..max_hits,
  # construct reads excluded) become class 'tRNA' with their own feature ids and are
  # removed from the genome pass, so every read still counts in exactly one class.
  trna_q <- character(0)
  trna_feat <- data.table(qname = character(), trna_feature = character(), w = numeric())
  if (!is.null(trna_index)) {
    tsam <- paste0(sample, ".trna.sam")
    system2("bowtie",
            c("-S", "--sam-nohead", "-f", "-v", opt$bowtie_mismatches,
              "--norc", "-a", "--best", "--strata",
              "-3", opt$trna_trim3p, "-p", opt$threads,
              shQuote(trna_index), shQuote(fa)),
            stdout = tsam, stderr = paste0(sample, ".trna.log"))
    tsam_dt <- fread(cmd = sprintf("cut -f1-6 %s", shQuote(tsam)), header = FALSE, sep = "\t")
    file.remove(tsam)
    if (nrow(tsam_dt) > 0) {
      setnames(tsam_dt, c("qname", "flag", "rname", "pos", "mapq", "cigar"))
      tsam_dt <- tsam_dt[bitwAnd(flag, 4L) == 0L]
    }
    if (nrow(tsam_dt) > 0) {
      tn <- tsam_dt[, .(n_align = .N), by = qname]
      # Unlike the genome pass, the tRNA pre-pass keeps every alignment (-a): the
      # class total is what matters and 1/n_align spreads the read over the copies,
      # so a read matching more than bowtie_max_hits copies is not discarded.
      tn <- tn[!qname %in% con_q & !qname %in% mi_q]
      tsam_dt <- merge(tsam_dt[qname %in% tn$qname], tn, by = "qname")
      tsam_dt <- merge(tsam_dt, reads[, .(qname, count)], by = "qname")
      tsam_dt[, w := count / n_align]
      trna_feat <- tsam_dt[, .(w = sum(w)), by = .(qname, trna_feature = paste0("gtRNAdb|", rname))]
      trna_q <- unique(trna_feat$qname)
    }
    # Diagnostic: how much the pre-pass actually catches (it should be large; a few
    # hundred reads means the reference did not align, e.g. a U/T alphabet mismatch).
    message(sprintf("biotype %s: tRNA pre-pass weight %.0f (%d reads).", sample, sum(trna_feat$w), length(trna_q)))
  }
  reads[, is_trna := qname %in% trna_q]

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
  if (nrow(sam) > 0 && length(trna_q) > 0) sam <- sam[!V1 %in% trna_q]
  if (nrow(sam) > 0 && length(mi_q) > 0) sam <- sam[!V1 %in% mi_q]
  if (nrow(sam) == 0) {
    trna_w0  <- sum(trna_feat$w)
    mirna_w0 <- sum(reads$count[reads$is_mi])
    rc0 <- data.table(qname = reads$qname, class = "unmapped")
    if (length(trna_q) > 0) rc0[qname %in% trna_q, class := "tRNA"]
    if (length(mi_q) > 0)   rc0[qname %in% mi_q,   class := "miRNA"]
    if (length(con_q) > 0) rc0[qname %in% con_q, class := "construct"]
    top_annot <- top_seqs_annot(sample, reads, rc0, top_seqs)
    trna_row0  <- if (length(trna_q) > 0) data.table(class = "tRNA", count = trna_w0) else NULL
    mirna_row0 <- if (length(mi_q) > 0) data.table(class = "miRNA", count = mirna_w0) else NULL
    con_row <- if (has_probes) data.table(class = "construct", count = construct_count) else NULL
    fp0 <- data.table(sample_id = sample, class = "unmapped",
                      n_construct = construct_count, pct_of_construct = if (construct_count > 0) 100 else 0)
    unmapped0 <- total_reads - construct_count - trna_w0 - mirna_w0
    trna_feat0 <- if (length(trna_q) > 0 && "tRNA" %in% de_classes)
      trna_feat[, .(count = sum(w)), by = .(feature = trna_feature)][, class := "tRNA"][, .(feature, class, count)] else
      data.table()
    return(list(counts = rbindlist(list(data.table(class = "unmapped", count = unmapped0), mirna_row0, trna_row0, con_row), fill = TRUE),
                features = trna_feat0, top_annot = top_annot,
                top_unassigned = top_unassigned_seqs(reads, rc0), fp_audit = fp0,
                mirna = data.table(), mirna_mm = data.table(),
                stats = data.table(
                  sample = sample, total_reads = total_reads, unmapped = unmapped0,
                  construct = construct_count, multimap_gt_max = 0,
                  annotated = trna_w0 + mirna_w0, mapped_unannotated = 0)))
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

  unmapped  <- sum(reads$count[reads$n_align == 0L & !reads$is_con & !reads$is_trna & !reads$is_mi])
  multimap  <- sum(reads$count[reads$n_align > opt$bowtie_max_hits & !reads$is_con & !reads$is_trna & !reads$is_mi])

  # Keep construct reads here so the false-positive audit can see the class they
  # would have had; their weight is subtracted from the class counts below.
  assignable <- reads[n_align >= 1L & n_align <= opt$bowtie_max_hits]
  aln <- sam[qname %in% assignable$qname]
  aln <- merge(aln, assignable[, .(qname, count, n_align)], by = "qname")

  mapped_unannotated <- 0; feature_dt <- data.table()
  mirna_dt <- data.table(); mirna_mm <- data.table()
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
                  select = c(1, 2, 3, 4, 6, 7, 8, 9, 10, 12, 13),
                  col.names = c("r_chr", "r_start", "r_end", "r_name", "r_strand",
                                "a_chr", "a_start", "a_end", "a_feature", "a_strand", "a_class"))
    if (nrow(hits) > 0) {
      hits[, prio := match(a_class, priority)]
      setorder(hits, r_chr, r_start, r_end, r_name, prio, a_feature)
      best <- hits[, .SD[1L], by = .(r_chr, r_start, r_end, r_name, r_strand)]
      best <- merge(best, assignable[, .(qname, count, n_align)], by.x = "r_name", by.y = "qname")
      best[, w := count / n_align]

      con_w <- if (length(con_q) > 0) sum(best$w[best$r_name %in% con_q]) else 0
      class_counts <- best[, .(count = sum(w)), by = .(class = a_class)]
      if (con_w > 0) {
        cw <- best[r_name %in% con_q, .(con_w = sum(w)), by = .(class = a_class)]
        class_counts <- merge(class_counts, cw, by = "class", all.x = TRUE)
        class_counts[is.na(con_w), con_w := 0]
        class_counts[, count := count - con_w][, con_w := NULL]
        class_counts <- class_counts[count > 0]
      }
      feature_dt <- best[a_class %in% de_classes & !r_name %in% con_q,
                         .(count = sum(w)), by = .(feature = a_feature, class = a_class)]
      # miRNA loci are exported on their own (per-locus composition counts) even
      # though miRNA is not in de_classes (its DE comes from mirtop). Splitting the
      # class total into single- vs multi-alignment reads lets a biotype-vs-mirtop gap
      # be traced to multi-mapping reads counted whole here vs mirtop's 1/k split.
      mirna_best <- best[a_class == mirna_class_name & !r_name %in% con_q]
      if (nrow(mirna_best) > 0) {
        mirna_dt <- mirna_best[, .(count = sum(w)),
                               by = .(feature = a_feature, chr = a_chr, start = a_start,
                                      end = a_end, strand = a_strand)]
        mirna_mm <- data.table(
          mirna_reads        = sum(mirna_best$w),
          mirna_single_reads = sum(mirna_best$w[mirna_best$n_align == 1L]),
          mirna_multi_reads  = sum(mirna_best$w[mirna_best$n_align > 1L]),
          n_loci             = uniqueN(mirna_best$a_feature))
      }
      annotated_w_all   <- sum(best$w)
      con_unannotated_w <- sum(assignable$count[assignable$qname %in% con_q]) - con_w
      mapped_unannotated <- sum(assignable$count) - annotated_w_all - con_unannotated_w
    } else {
      annotated_w <- 0
      mapped_unannotated <- sum(assignable$count[!assignable$is_con])
    }
  }

  # tRNA pre-pass features (one per tRNA reference entry) join the per-class DE.
  if (length(trna_q) > 0 && "tRNA" %in% de_classes) {
    tf <- trna_feat[, .(count = sum(w)), by = .(feature = trna_feature)]
    tf[, class := "tRNA"]
    feature_dt <- rbindlist(list(feature_dt, tf[, .(feature, class, count)]), fill = TRUE)
  }

  con_row  <- if (has_probes) data.table(class = "construct", count = construct_count) else NULL
  trna_row <- if (length(trna_q) > 0) data.table(class = "tRNA", count = sum(trna_feat$w)) else NULL
  mirna_row <- if (length(mi_q) > 0) data.table(class = "miRNA", count = sum(reads$count[reads$is_mi])) else NULL

  counts <- rbindlist(list(
    class_counts[, .(class, count)],
    mirna_row,
    trna_row,
    data.table(class = "unmapped", count = unmapped),
    data.table(class = "multimap_gt_max", count = multimap),
    data.table(class = "mapped_unannotated", count = mapped_unannotated),
    con_row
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
  if (length(trna_q) > 0) read_class[qname %in% trna_q, class := "tRNA"]
  if (length(mi_q) > 0) read_class[qname %in% mi_q, class := "miRNA"]

  # False-positive audit: the class the construct reads would carry if they were
  # not labelled construct, using the exact biotype assignment above.
  fp_audit <- data.table(sample_id = character(), class = character(),
                         n_construct = numeric(), pct_of_construct = numeric())
  if (length(con_q) > 0) {
    pc  <- merge(reads[, .(qname, count)], read_class[qname %in% con_q], by = "qname")
    agg <- pc[, .(n_construct = sum(count)), by = class]
    if (!"unmapped" %in% agg$class) {
      agg <- rbind(agg, data.table(class = "unmapped", n_construct = 0))
    }
    agg[, `:=`(sample_id = sample,
               pct_of_construct = if (construct_count > 0) 100 * n_construct / construct_count else 0)]
    fp_audit <- agg[, .(sample_id, class, n_construct, pct_of_construct)]
    setorder(fp_audit, class)
  }

  # Construct reads are labelled last, so the top-unassigned/annotated tables do
  # not list shRNA variants as 'unmapped'.
  if (length(con_q) > 0) read_class[qname %in% con_q, class := "construct"]
  top_annot <- top_seqs_annot(sample, reads, read_class, top_seqs)

  stats <- data.table(sample = sample, total_reads = total_reads, unmapped = unmapped,
                      construct = construct_count,
                      multimap_gt_max = multimap,
                      annotated = total_reads - unmapped - construct_count - multimap - mapped_unannotated,
                      mapped_unannotated = mapped_unannotated)
  file.remove(sam_file)
  list(counts = counts, features = feature_dt, top_annot = top_annot, fp_audit = fp_audit,
       top_unassigned = top_unassigned_seqs(reads, read_class),
       mirna = mirna_dt, mirna_mm = mirna_mm, stats = stats)
}

all_counts <- list(); all_features <- list(); all_stats <- list(); all_top_annot <- list()
all_top_un <- list(); all_fp <- list(); all_mirna <- list(); all_mirna_mm <- list()
sample_total <- numeric(0)
top_seqs_by_sample <- if (!is.null(top_unknown)) split(top_unknown$sequence, top_unknown$sample_id) else list()
for (s in samples) {
  res <- assign_sample(s, top_seqs_by_sample[[s]])
  ct <- res$counts; ct[, sample := s]
  all_counts[[s]] <- ct
  if (nrow(res$features) > 0) { res$features[, sample := s]; all_features[[s]] <- res$features }
  if (nrow(res$top_annot) > 0) all_top_annot[[s]] <- res$top_annot
  if (nrow(res$top_unassigned) > 0) { res$top_unassigned[, sample_id := s]; all_top_un[[s]] <- res$top_unassigned }
  if (has_probes && nrow(res$fp_audit) > 0) all_fp[[s]] <- res$fp_audit
  if (nrow(res$mirna) > 0) { res$mirna[, sample := s]; all_mirna[[s]] <- res$mirna }
  if (nrow(res$mirna_mm) > 0) { res$mirna_mm[, sample_id := s]; all_mirna_mm[[s]] <- res$mirna_mm }
  sample_total[s] <- res$stats$total_reads
  all_stats[[s]] <- res$stats
  message(sprintf("biotype %s done", s))
}

counts_long <- rbindlist(all_counts, fill = TRUE)
counts_long <- counts_long[, .(count = sum(count)), by = .(class, sample)]

class_order <- c(priority, "construct", "mapped_unannotated", "multimap_gt_max", "unmapped")
counts_wide <- dcast(counts_long, class ~ sample, value.var = "count", fill = 0)
counts_wide[, class := factor(class, levels = intersect(class_order, class))]
setorder(counts_wide, class)
counts_wide[, class := as.character(class)]

# One colour per class for every composition view, keyed by the full class list
# so a class keeps its colour when the view drops other classes.
CLASS_PAL <- corona_pal(class_order)

# Three composition denominators. Each view keeps only its own classes and
# rescales them to 100 %:
#   endogenous - every read except the construct (the default view)
#   all        - every read (construct included)
#   annotated  - only reads assigned to an annotated class
annotated_classes <- setdiff(class_order, c("construct", "mapped_unannotated", "multimap_gt_max", "unmapped"))
all_classes <- counts_wide$class
view_sets <- list(
  endogenous = setdiff(all_classes, "construct"),
  all        = all_classes,
  annotated  = intersect(annotated_classes, all_classes)
)
counts_m <- as.matrix(counts_wide[, ..samples]); rownames(counts_m) <- counts_wide$class
view_denoms <- lapply(view_sets, function(cl) colSums(counts_m[cl, , drop = FALSE]))
comp_views <- lapply(names(view_sets), function(v) {
  cv <- copy(counts_wide)[class %in% view_sets[[v]]]
  cv[, (samples) := lapply(samples, function(s) 100 * cv[[s]] / max(view_denoms[[v]][[s]], 1))]
  cv
})
names(comp_views) <- names(view_sets)
comp_wide_of <- function(cv) {
  w <- data.table(sample_id = samples)
  for (cl in cv$class) w[[cl]] <- as.numeric(unlist(cv[class == cl, ..samples]))
  setnames(w, c("sample_id", cv$class))
  merge(data.table(sample_id = samples,
                   condition = as.character(meta$condition),
                   norm_group = as.character(meta$norm_group)), w, by = "sample_id")
}
comp_wide_views <- lapply(comp_views, comp_wide_of)
# Main view (the report default) = endogenous denominator.
comp_wide  <- comp_wide_views$endogenous
view_names <- names(comp_wide_views)

# Per-contrast delta on composition, per denominator.
make_delta <- function(cw) {
  rows <- list()
  for (i in seq_len(nrow(con))) {
    r <- con[i]
    variable <- as.character(r$variable)
    grp <- meta[norm_group == r$norm_group]
    ref <- as.character(grp$sample_id[grp[[variable]] == r$reference])
    cmp <- as.character(grp$sample_id[grp[[variable]] == r$treatment])
    if (length(ref) == 0 || length(cmp) == 0) next
    for (cl in setdiff(names(cw), c("sample_id", "condition", "norm_group"))) {
      mr <- mean(cw[[cl]][cw$sample_id %in% ref]); mt <- mean(cw[[cl]][cw$sample_id %in% cmp])
      rows[[length(rows) + 1]] <- data.table(contrast_id = r$contrast_id, category = cl,
                                             mean_reference = mr, mean_comparison = mt, delta_pp = mt - mr)
    }
  }
  if (length(rows) > 0) rbindlist(rows) else
    data.table(contrast_id = character(), category = character(), mean_reference = numeric(),
               mean_comparison = numeric(), delta_pp = numeric())
}
comp_delta       <- make_delta(comp_wide)                     # endogenous (main)
comp_delta_views <- rbindlist(lapply(view_names, function(v) {
  d <- make_delta(comp_wide_views[[v]]); if (nrow(d) > 0) d[, view := v]; d
}), fill = TRUE)
# Long table: percent of each class per sample in the three views.
comp_by_sample_views <- rbindlist(lapply(view_names, function(v) {
  m <- melt(comp_views[[v]], id.vars = "class", variable.name = "sample_id", value.name = "pct")
  m[, view := v]
  merge(m, data.table(sample_id = samples, condition = as.character(meta$condition),
                      norm_group = as.character(meta$norm_group)), by = "sample_id")
}), fill = TRUE)
setnames(comp_by_sample_views, "class", "category")

# ------------------------------------------------------------------------
# Per-class proportion test, one call per composition view. The composition is
# relative, so the share of a class is tested on the logit scale (class vs the
# rest of that view's pool). When the contrast's samples carry a usable batch
# (>= 2 levels, not aliased with condition) the effect of condition is estimated
# from logit ~ batch + condition, so the experiment is blocked; otherwise a
# Welch t-test on the two groups is used. Absolute reads per class and the view
# total are reported alongside. The caller binds the views and BH-adjusts across
# classes within each contrast and view. Exploratory: compositional data and few
# replicates.
# ------------------------------------------------------------------------
run_proportion_test <- function(cw, counts_wide, denoms, view_name) {
  classes <- setdiff(names(cw), c("sample_id", "condition", "norm_group"))
  eps <- 1e-3
  logit <- function(p) log((p + eps) / (1 - p + eps))
  abs_m <- as.matrix(counts_wide[, ..samples]); rownames(abs_m) <- counts_wide$class
  batch_col <- if (!is.null(opt$batch_col) && nzchar(opt$batch_col) &&
                   opt$batch_col %in% names(meta)) opt$batch_col else NULL
  rows <- list()
  for (i in seq_len(nrow(con))) {
    r <- con[i]
    variable <- as.character(r$variable)
    grp <- meta[norm_group == r$norm_group]
    ref <- as.character(grp$sample_id[grp[[variable]] == r$reference])
    cmp <- as.character(grp$sample_id[grp[[variable]] == r$treatment])
    if (length(ref) < 2 || length(cmp) < 2) next
    sel  <- c(ref, cmp)
    cond <- factor(c(rep(as.character(r$reference), length(ref)),
                     rep(as.character(r$treatment), length(cmp))),
                   levels = c(as.character(r$reference), as.character(r$treatment)))
    bv <- if (!is.null(batch_col)) as.character(meta[[batch_col]][match(sel, meta$sample_id)]) else rep(NA_character_, length(sel))
    use_batch <- !is.null(batch_col) && !anyNA(bv) && length(unique(bv)) >= 2
    for (cl in classes) {
      pr <- cw[[cl]][match(ref, cw$sample_id)] / 100
      pc <- cw[[cl]][match(cmp, cw$sample_id)] / 100
      if (length(pr) < 2 || length(pc) < 2) next
      lr <- logit(pr); lc <- logit(pc)
      tst <- NA_real_; pv <- NA_real_; method <- "welch"
      if (use_batch) {
        fit <- tryCatch(stats::lm(y ~ batch + condition,
                                  data = data.frame(y = c(lr, lc), condition = cond, batch = factor(bv))),
                        error = function(e) NULL)
        co <- if (!is.null(fit)) tryCatch(summary(fit)$coefficients, error = function(e) NULL) else NULL
        cidx <- if (!is.null(co)) grep("^condition", rownames(co)) else integer(0)
        if (length(cidx) == 1L && is.finite(co[cidx, "t value"])) {
          tst <- unname(co[cidx, "t value"]); pv <- unname(co[cidx, "Pr(>|t|)"]); method <- "lm_batch"
        }
      }
      if (is.na(pv)) {
        tt <- tryCatch(stats::t.test(lc, lr), error = function(e) NULL)
        tst <- if (is.null(tt)) NA_real_ else unname(tt$statistic)
        pv  <- if (is.null(tt)) NA_real_ else tt$p.value
        method <- "welch"
      }
      rows[[length(rows) + 1]] <- data.table(
        contrast_id = as.character(r$contrast_id), view = view_name, category = cl,
        n_reference = length(pr), n_comparison = length(pc),
        mean_reference = mean(pr), mean_comparison = mean(pc),
        delta_pp = 100 * (mean(pc) - mean(pr)),
        mean_reads_reference = mean(abs_m[cl, ref]), mean_reads_comparison = mean(abs_m[cl, cmp]),
        mean_total_reference = mean(denoms[ref]), mean_total_comparison = mean(denoms[cmp]),
        logit_reference = mean(lr), logit_comparison = mean(lc),
        test = method,
        t_stat = tst, p_value = pv)
    }
  }
  d <- if (length(rows) > 0) rbindlist(rows) else
    data.table(contrast_id = character(), view = character(), category = character(),
               n_reference = integer(), n_comparison = integer(), mean_reference = numeric(),
               mean_comparison = numeric(), delta_pp = numeric(),
               mean_reads_reference = numeric(), mean_reads_comparison = numeric(),
               mean_total_reference = numeric(), mean_total_comparison = numeric(),
               logit_reference = numeric(), logit_comparison = numeric(),
               test = character(), t_stat = numeric(), p_value = numeric())
  d
}

# ------------------------------------------------------------------------
# comparison vs mirtop/mirTrace estimates (per sample)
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
biotype_row <- function(cl) {
  if (cl %in% counts_wide$class) as.numeric(counts_wide[class == cl, ..samples][1]) else rep(0, length(samples))
}
cmp <- data.table(sample_id = samples,
                  biotype_total = colSums(as.matrix(counts_wide[, ..samples])),
                  biotype_miRNA = biotype_row("miRNA"), biotype_tRNA = biotype_row("tRNA"), biotype_rRNA = biotype_row("rRNA"))
cmp <- merge(mtr, cmp, by = "sample_id")
qc_tab <- fread(opt$qc_table)
cmp <- merge(cmp, qc_tab[, .(sample_id, mirtop_miRNA = mirna_reads_mirtop)],
             by = "sample_id", all.x = TRUE)
cmp[, `:=`(
  biotype_miRNA_pct = 100 * biotype_miRNA / mirtrace_total,
  mirtop_miRNA_pct  = 100 * mirtop_miRNA / mirtrace_total,
  biotype_tRNA_pct  = 100 * biotype_tRNA / mirtrace_total,
  mirtrace_tRNA_pct = 100 * mirtrace_tRNA / mirtrace_total,
  biotype_rRNA_pct  = 100 * biotype_rRNA / mirtrace_total,
  mirtrace_rRNA_pct = 100 * mirtrace_rRNA / mirtrace_total
)]
cmp <- merge(data.table(sample_id = samples, condition = as.character(meta$condition),
                        norm_group = as.character(meta$norm_group)), cmp, by = "sample_id")
setcolorder(cmp, c("sample_id", "condition", "norm_group", "mirtrace_total", "biotype_total",
                   "biotype_miRNA", "mirtop_miRNA", "biotype_miRNA_pct", "mirtop_miRNA_pct",
                   "biotype_tRNA", "mirtrace_tRNA", "biotype_tRNA_pct", "mirtrace_tRNA_pct",
                   "biotype_rRNA", "mirtrace_rRNA", "biotype_rRNA_pct", "mirtrace_rRNA_pct"))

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
dir.create("deliverables/qc",     recursive = TRUE, showWarnings = FALSE)
dir.create("raw/biotype/feature_counts", recursive = TRUE, showWarnings = FALSE)

fwrite(counts_wide, "deliverables/biotype/biotype_counts.tsv", sep = "\t", quote = FALSE)
# Endogenous view only; the full set of classes is in composition_by_sample_3views.tsv.
fwrite(comp_wide,  "deliverables/biotype/biotype_composition_endogenous.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(comp_delta, "deliverables/biotype/composition_delta.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(cmp,        "deliverables/biotype/biotype_comparison.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(rbindlist(all_stats, fill = TRUE), "raw/biotype/alignment_stats.tsv", sep = "\t", quote = FALSE)

# Construct false-positive audit: the biotype class each construct read would have had
# without the construct label. `unmapped` is always present and pct_of_construct
# sums to 100 per sample.
fp_out <- if (length(all_fp) > 0) rbindlist(all_fp, fill = TRUE) else
  data.table(sample_id = character(), class = character(), n_construct = numeric(), pct_of_construct = numeric())
setorder(fp_out, sample_id, class)
fwrite(fp_out, "deliverables/qc/construct_fp_audit.tsv", sep = "\t", quote = FALSE, na = "")

# Per-locus counts of the RNAcentral miRNA loci from the genome pass (deliverables,
# no DE). The file name follows the class: `biotype_mirna_*` normally, and
# `biotype_putative_mirna_*` with the miRNA pre-pass (the class is then
# `putative_miRNA`). Column sums equal that class row of biotype_counts.tsv. The
# companion multimap table splits the class into single- vs multi-alignment reads.
if (length(all_mirna) > 0) {
  mirna_long <- rbindlist(all_mirna, fill = TRUE)
  mirna_wide <- dcast(mirna_long, feature + chr + start + end + strand ~ sample,
                      value.var = "count", fill = 0)
  for (sm in samples) if (!sm %in% names(mirna_wide)) mirna_wide[, (sm) := 0]
  mirna_wide[, total := rowSums(.SD), .SDcols = samples]
  setorder(mirna_wide, -total)
  setcolorder(mirna_wide, c("feature", "chr", "start", "end", "strand", samples, "total"))
  fwrite(mirna_wide, sprintf("deliverables/biotype/%s_counts.tsv", mirna_file_stem), sep = "\t", quote = FALSE)
}
if (length(all_mirna_mm) > 0) {
  mm <- rbindlist(all_mirna_mm, fill = TRUE)
  mm[, mirna_multi_frac := ifelse(mirna_reads > 0, mirna_multi_reads / mirna_reads, 0)]
  setcolorder(mm, c("sample_id", "mirna_reads", "mirna_single_reads", "mirna_multi_reads",
                    "mirna_multi_frac", "n_loci"))
  fwrite(mm, sprintf("deliverables/biotype/%s_multimap.tsv", mirna_file_stem), sep = "\t", quote = FALSE)
}

# Top unassigned sequences (unmapped / multimap_gt_max / mapped_unannotated):
# per sample and, aggregated, per norm_group, so the report can show what the
# unassignable reads actually are.
if (length(all_top_un) > 0) {
  tu_s <- rbindlist(all_top_un, fill = TRUE)
  tu_s[, total := as.numeric(sample_total[as.character(sample_id)])]
  tu_s[, pct_of_passed := 100 * reads / total]
  tu_s[, total := NULL]
  setcolorder(tu_s, c("sample_id", "class", "rank", "sequence", "length", "reads", "pct_of_passed"))
  setorder(tu_s, sample_id, class, rank)
  fwrite(tu_s, "deliverables/biotype/top_unassigned_sequences.tsv", sep = "\t", quote = FALSE, na = "")

  tot_by_group <- data.table(sample_id = names(sample_total), total = as.numeric(sample_total))
  tot_by_group <- merge(tot_by_group, meta[, .(sample_id, norm_group)], by = "sample_id")
  tot_by_group <- tot_by_group[, .(total = sum(total)), by = norm_group]

  tu_g <- merge(tu_s[, .(sample_id, class, sequence, length, reads)],
                meta[, .(sample_id, norm_group)], by = "sample_id")
  tu_g <- tu_g[, .(reads = sum(reads)), by = .(norm_group, class, sequence, length)]
  tu_g <- merge(tu_g, tot_by_group, by = "norm_group")
  setorder(tu_g, norm_group, class, -reads)
  tu_g <- tu_g[, head(.SD, 5L), by = .(norm_group, class)]
  tu_g[, rank := seq_len(.N), by = .(norm_group, class)]
  tu_g[, pct_of_passed := 100 * reads / total]
  tu_g[, total := NULL]
  setcolorder(tu_g, c("norm_group", "class", "rank", "sequence", "length", "reads", "pct_of_passed"))
  fwrite(tu_g, "deliverables/biotype/top_unassigned_sequences_by_group.tsv", sep = "\t", quote = FALSE, na = "")
}

# Top 'unknown' sequences labelled with the biotype class, keeping the count/QC-stage rank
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
# Composition tables and stacked bars. Each view has its own class set; the
# percent and count figures both use the denominator of that view.
# ------------------------------------------------------------------------
fwrite(comp_by_sample_views[, .(sample_id, norm_group, condition, view, category, pct)],
       "deliverables/biotype/composition_by_sample_3views.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(comp_delta_views[, .(contrast_id, view, category, mean_reference, mean_comparison, delta_pp)],
       "deliverables/biotype/composition_delta_3views.tsv", sep = "\t", quote = FALSE, na = "")

# Share of the library each class left out of the annotated view takes. If it
# differs between groups, an annotated-view delta is partly driven by what is
# dropped, so the report shows this next to the delta. Denominator = all reads.
excluded_classes <- intersect(c("construct", "unmapped", "mapped_unannotated", "multimap_gt_max"),
                              counts_wide$class)
excl_share <- data.table(sample_id = samples)
for (cl in excluded_classes) {
  excl_share[[paste0("pct_", cl)]] <- 100 * as.numeric(counts_m[cl, ]) / pmax(view_denoms$all, 1)
}
excl_share[, pct_excluded_from_annotated := rowSums(.SD), .SDcols = paste0("pct_", excluded_classes)]
excl_share[, pct_annotated := 100 - pct_excluded_from_annotated]
excl_share <- merge(data.table(sample_id = samples,
                               condition = as.character(meta$condition),
                               norm_group = as.character(meta$norm_group)),
                    excl_share, by = "sample_id")
setcolorder(excl_share, c("sample_id", "condition", "norm_group", paste0("pct_", excluded_classes),
                          "pct_excluded_from_annotated", "pct_annotated"))
excl_share_group <- excl_share[, lapply(.SD, mean), by = norm_group,
                               .SDcols = setdiff(names(excl_share), c("sample_id", "condition", "norm_group"))]
fwrite(excl_share, "deliverables/biotype/composition_excluded_share.tsv", sep = "\t", quote = FALSE, na = "")
fwrite(excl_share_group, "deliverables/biotype/composition_excluded_share_by_group.tsv",
       sep = "\t", quote = FALSE, na = "")

if (isTRUE(opt$run_proportion_test)) {
  prop_test <- rbindlist(lapply(view_names, function(v) {
    run_proportion_test(comp_wide_views[[v]], counts_wide, view_denoms[[v]], v)
  }), fill = TRUE)
  # BH within each contrast and view: the three denominators are alternative
  # descriptions of the same reads, not independent tests.
  if (nrow(prop_test) > 0) {
    prop_test[, p_adj := stats::p.adjust(p_value, method = "BH"), by = .(contrast_id, view)]
  }
  fwrite(prop_test, "deliverables/biotype/composition_proportion_test.tsv",
         sep = "\t", quote = FALSE, na = "")
  message(sprintf("biotype_full: proportion test rows: %d", nrow(prop_test)))
}

stack_bar <- function(dt, ylab, levels) {
  dt <- copy(dt)
  dt[, category := factor(category, levels = levels)]
  ggplot(dt, aes(x, value, fill = category)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = CLASS_PAL[levels]) +
    labs(x = NULL, y = ylab, fill = NULL) + theme_bw()
}
save_stack <- function(p, stem) {
  ggsave(file.path("deliverables/biotype", paste0(stem, ".pdf")), p, width = 9, height = 10, device = "pdf")
  ggsave(file.path("deliverables/biotype", paste0(stem, ".png")), p, width = 9, height = 10, dpi = 150)
}

# Percent views, one figure per denominator. Each view has its own class set, so
# the levels follow the view while the colours stay keyed by CLASS_PAL.
for (v in view_names) {
  cw   <- comp_wide_views[[v]]
  levs <- intersect(class_order, setdiff(names(cw), c("sample_id", "condition", "norm_group")))
  m    <- melt(cw, id.vars = c("sample_id", "condition", "norm_group"),
               measure.vars = levs, variable.name = "category", value.name = "value")
  m[, x := factor(sample_id, levels = sort(unique(as.character(sample_id))))]
  g  <- m[, .(value = mean(value)), by = .(norm_group, category)]
  g[, x := factor(norm_group, levels = sort(unique(as.character(norm_group))))]
  save_stack(stack_bar(m, "percent of reads",      levs), paste0("composition_stacked_bar_by_sample_pct_", v))
  save_stack(stack_bar(g, "mean percent of reads", levs), paste0("composition_stacked_bar_by_group_pct_", v))
}

# Count views for the same class sets: the bar height is the view's denominator.
for (v in view_names) {
  cnt  <- counts_wide[class %in% view_sets[[v]]]
  levs <- intersect(class_order, cnt$class)
  cnt_sample <- melt(cnt, id.vars = "class", variable.name = "sample_id", value.name = "value")
  setnames(cnt_sample, "class", "category")
  cnt_sample <- merge(cnt_sample, meta[, .(sample_id, norm_group)], by = "sample_id")
  cnt_sample[, x := factor(sample_id, levels = sort(unique(as.character(sample_id))))]
  cnt_group <- cnt_sample[, .(value = mean(value)), by = .(norm_group, category)]
  cnt_group[, x := factor(norm_group, levels = sort(unique(as.character(norm_group))))]
  save_stack(stack_bar(cnt_sample, "reads",      levs), paste0("composition_stacked_bar_by_sample_counts_", v))
  save_stack(stack_bar(cnt_group,  "mean reads", levs), paste0("composition_stacked_bar_by_group_counts_", v))
}

# ------------------------------------------------------------------------
# Composition delta (percentage points, comparison - reference), one figure per
# denominator. The annotated view is the biology-facing default (technical
# categories dropped); endogenous and all are kept for QC. Each figure is a
# recomputation on its own denominator, not a hiding of bars.
# ------------------------------------------------------------------------
for (v in view_names) {
  wf <- make_delta(comp_wide_views[[v]])
  if (nrow(wf) == 0) next
  wf[, category := factor(category, levels = intersect(class_order, unique(category)))]
  wf_levs <- levels(wf$category)
  # Each panel keeps its own delta scale (free_x); the strip says the contrast and
  # its max |delta| so a small panel is not read as a big one.
  wf[, max_abs := max(abs(delta_pp), na.rm = TRUE), by = contrast_id]
  wf[, panel := sprintf("%s\nmax |delta| = %.1f pp (free x-scale)", contrast_id, max_abs)]
  p_wf <- ggplot(wf, aes(category, delta_pp, fill = category)) +
    geom_col() +
    geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.3) +
    coord_flip() +
    facet_wrap(~ panel, scales = "free_x") +
    scale_fill_manual(values = CLASS_PAL[wf_levs], guide = "none") +
    labs(x = NULL, y = "delta (percentage points, comparison group - reference group)") +
    theme_bw()
  ggsave(file.path("deliverables/biotype", sprintf("composition_delta_waterfall_%s.pdf", v)),
         p_wf, width = 10, height = 8, device = "pdf")
  ggsave(file.path("deliverables/biotype", sprintf("composition_delta_waterfall_%s.png", v)),
         p_wf, width = 10, height = 8, dpi = 150)
}

message(sprintf("biotype_full ok: %d classes, %d samples.", nrow(counts_wide), length(samples)))
