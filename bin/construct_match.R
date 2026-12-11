#!/usr/bin/env Rscript
# Shared construct (shRNA) probe matching for build_counts.R and biotype_full.R.
#
# Rule: a read is a construct read if it contains a stretch of a probe (or of its
# reverse complement) of at least `min_frac` of the probe length, with at most
# `mismatches` substitutions. Both ends of the read are free, so 5' trimming and
# 3' T-tails are absorbed without an aligner. Each read is assigned to the probe
# with the highest score (matched bases = length - mismatches); a tie between two
# different probes is `ambiguous`. Kept in one file so the count and biotype
# modules cannot drift apart.

norm_seq <- function(x) gsub("U", "T", gsub("[^A-Za-z]", "", toupper(x)))
revcomp1 <- function(s) paste(rev(strsplit(chartr("ACGT", "TGCA", s), "")[[1]]), collapse = "")

# Parse inline 'id sequence' lines and/or a probes.tsv with columns
# probe_id, sequence. Returns a data.table with unique probe_id.
parse_construct_probes <- function(sequences = NULL, file = NULL) {
  rows <- data.table(probe_id = character(), sequence = character())
  if (!is.null(file) && nzchar(file) && file.exists(file)) {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[!startsWith(trimws(lines), "#") & nzchar(trimws(lines))]
    if (length(lines) >= 1) {
      hdr <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
      if (all(c("probe_id", "sequence") %in% hdr)) lines <- lines[-1]
      if (length(lines) > 0) {
        dt <- fread(text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE,
                    col.names = c("probe_id", "sequence"))
        rows <- rbind(rows, dt, fill = TRUE)
      }
    }
  }
  if (!is.null(sequences) && nzchar(trimws(paste(sequences, collapse = "")))) {
    lines <- trimws(strsplit(paste(sequences, collapse = "\n"), "\n", fixed = TRUE)[[1]])
    lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
    if (length(lines) > 0) {
      dt <- fread(text = paste(lines, collapse = "\n"), header = FALSE,
                  col.names = c("probe_id", "sequence"))
      rows <- rbind(rows, dt, fill = TRUE)
    }
  }
  if (nrow(rows) == 0) return(data.table(probe_id = character(), sequence = character()))
  rows <- rows[!is.na(sequence) & nzchar(sequence)]
  rows[, sequence := norm_seq(sequence)]
  bad <- rows[!grepl("^[ACGT]+$", sequence)]
  if (nrow(bad) > 0) {
    stop(sprintf("Invalid probe sequence(s) for: %s", paste(bad$probe_id, collapse = ", ")), call. = FALSE)
  }
  rows <- unique(rows)
  dup <- rows[, .N, by = probe_id][N > 1L]
  if (nrow(dup) > 0) {
    stop(sprintf("Duplicate probe_id in probe_sequences/probe_file: %s",
                 paste(dup$probe_id, collapse = ", ")), call. = FALSE)
  }
  rows
}

# Shortest stretch accepted for a probe: ceiling(min_frac * nchar(probe)).
construct_min_k <- function(probes, min_frac = 0.8) {
  if (nrow(probes) == 0) return(NA_integer_)
  as.integer(ceiling(min_frac * nchar(probes$sequence)))
}

# Exact and up-to-`mismatches` variant sets for every probe stretch of a strand,
# keyed by stretch length.
.construct_variant_sets <- function(strand, min_frac, mismatches) {
  L <- nchar(strand)
  kmin <- max(1L, as.integer(ceiling(min_frac * L)))
  exact <- list(); mm1 <- list()
  bases <- c("A", "C", "G", "T")
  for (k in kmin:L) {
    starts <- seq_len(L - k + 1L)
    subs   <- unique(substring(strand, starts, starts + k - 1L))
    exact[[as.character(k)]] <- subs
    if (mismatches >= 1L) {
      vars <- character(0)
      for (p in subs) {
        for (pos in seq_len(k)) {
          orig <- substr(p, pos, pos)
          for (b in bases[bases != orig]) {
            vars <- c(vars, paste0(substr(p, 1, pos - 1L), b, substr(p, pos + 1L, k)))
          }
        }
      }
      mm1[[as.character(k)]] <- unique(vars)
    }
  }
  list(kmin = kmin, L = L, exact = exact, mismatch = mm1)
}

# Best (score, mismatches) per read for one probe, both orientations in a single
# pass. Reads that already score >= k are skipped at smaller k (score = k - mm
# cannot improve), which keeps the scan cheap when most reads match.
.construct_probe_scores <- function(seqs, probe, min_frac, mismatches) {
  sense <- .construct_variant_sets(probe, min_frac, mismatches)
  anti  <- .construct_variant_sets(revcomp1(probe), min_frac, mismatches)
  L <- sense$L; kmin <- sense$kmin
  n <- length(seqs); ns <- nchar(seqs)
  ss <- rep(NA_integer_, n); sm <- rep(NA_integer_, n)
  as <- rep(NA_integer_, n); am <- rep(NA_integer_, n)

  apply_hits <- function(score, mm, idx, w, k, exact, mism) {
    cs <- rep(NA_integer_, length(w)); cm <- cs
    if (!is.null(mism) && length(mism) > 0) {
      hm <- w %chin% mism; cs[hm] <- k - 1L; cm[hm] <- 1L
    }
    he <- w %chin% exact
    cs[he] <- k; cm[he] <- 0L
    ok <- !is.na(cs)
    if (any(ok)) {
      j <- idx[ok]; c2 <- cs[ok]; m2 <- cm[ok]
      cur <- score[j]
      upd <- is.na(cur) | c2 > cur | (c2 == cur & !is.na(mm[j]) & m2 < mm[j])
      if (any(upd)) { score[j[upd]] <- c2[upd]; mm[j[upd]] <- m2[upd] }
    }
    list(score = score, mm = mm)
  }

  for (k in L:kmin) {
    ks <- as.character(k)
    e1 <- sense$exact[[ks]]; m1 <- sense$mismatch[[ks]]
    e2 <- anti$exact[[ks]];  m2 <- anti$mismatch[[ks]]
    if (is.null(e1) && is.null(e2)) next
    cand <- which((is.na(ss) | ss < k) | (is.na(as) | as < k))
    if (length(cand) == 0L) next
    maxoff <- max(ns[cand] - k + 1L)
    if (is.na(maxoff) || maxoff < 1L) next
    for (off in seq_len(maxoff)) {
      idx <- cand[ns[cand] - k + 1L >= off]
      if (length(idx) == 0L) next
      w <- substr(seqs[idx], off, off + k - 1L)
      if (!is.null(e1)) {
        r <- apply_hits(ss, sm, idx, w, k, e1, m1); ss <- r$score; sm <- r$mm
      }
      if (!is.null(e2)) {
        r <- apply_hits(as, am, idx, w, k, e2, m2); as <- r$score; am <- r$mm
      }
    }
  }
  list(sense = list(score = ss, n_mismatch = sm),
       antisense = list(score = as, n_mismatch = am))
}

# Per-read assignment. Returns one row per read:
#   probe_id   best probe, "ambiguous" on a tie between two probes, NA if no match
#   orientation "sense" / "antisense" (NA for ambiguous or no match)
#   score      matched bases (length - mismatches)
#   n_mismatch substitutions in the winning stretch
#   ambiguous  TRUE when two different probes tie on the best score
construct_match_reads <- function(seqs, probes, min_frac = 0.8, mismatches = 1L) {
  n <- length(seqs)
  if (nrow(probes) == 0 || n == 0) {
    return(data.table(idx = seq_len(n), probe_id = rep(NA_character_, n),
                      orientation = rep(NA_character_, n), score = rep(NA_integer_, n),
                      n_mismatch = rep(NA_integer_, n), ambiguous = rep(FALSE, n)))
  }
  pids <- as.character(probes$probe_id)
  score_m  <- matrix(NA_integer_, nrow = n, ncol = length(pids))
  orient_m <- matrix(NA_character_, nrow = n, ncol = length(pids))
  mm_m     <- matrix(NA_integer_, nrow = n, ncol = length(pids))
  for (i in seq_along(pids)) {
    sc <- .construct_probe_scores(seqs, probes$sequence[i], min_frac, mismatches)
    ss <- sc$sense; as <- sc$antisense
    pscore <- pmax(ss$score, as$score, na.rm = TRUE)
    prefer_sense <- !is.na(ss$score) & (is.na(as$score) | ss$score >= as$score)
    pmm <- ifelse(prefer_sense, ss$n_mismatch, as$n_mismatch)
    score_m[, i]  <- pscore
    orient_m[, i] <- ifelse(is.na(pscore), NA_character_,
                            ifelse(prefer_sense, "sense", "antisense"))
    mm_m[, i]     <- pmm
  }
  overall <- do.call(pmax, c(as.data.frame(score_m), list(na.rm = TRUE)))
  has     <- !is.na(overall)
  ties    <- rowSums(score_m == overall & !is.na(score_m), na.rm = TRUE) > 1L
  chosen  <- max.col(replace(score_m, is.na(score_m), -1L), ties.method = "first")
  probe_out  <- rep(NA_character_, n)
  orient_out <- rep(NA_character_, n)
  mm_out     <- rep(NA_integer_, n)
  idx <- which(has & !ties)
  if (length(idx) > 0) {
    probe_out[idx]  <- pids[chosen[idx]]
    orient_out[idx] <- orient_m[cbind(idx, chosen[idx])]
    mm_out[idx]     <- mm_m[cbind(idx, chosen[idx])]
  }
  amb <- which(has & ties)
  if (length(amb) > 0) probe_out[amb] <- "ambiguous"
  data.table(idx = seq_len(n), probe_id = probe_out, orientation = orient_out,
             score = overall, n_mismatch = mm_out, ambiguous = ties)
}
