#!/usr/bin/env Rscript
# Render the run report and one report per contrast from a single template.
# The template takes a scope parameter: "run" (whole run) or "contrast".

suppressPackageStartupMessages({
  library(optparse)
})

option_list <- list(
  make_option("--template", type = "character", help = "report.Rmd template [required]"),
  make_option("--outdir", type = "character", help = "pipeline outdir [required]"),
  make_option("--report_dir", type = "character", default = "deliverables/reports",
              help = "output directory, relative to the task work dir [optional]")
)
opt <- parse_args(OptionParser(option_list = option_list,
                               description = "Render run and per-contrast reports."))

for (a in c("template", "outdir")) {
  if (is.null(opt[[a]]) || !nzchar(opt[[a]])) {
    stop(sprintf("Missing required argument --%s. Run with --help.", a), call. = FALSE)
  }
}
if (!file.exists(opt$template)) stop(sprintf("Template not found: %s", opt$template), call. = FALSE)
if (!dir.exists(opt$outdir))    stop(sprintf("--outdir does not exist: %s", opt$outdir), call. = FALSE)

outdir     <- normalizePath(opt$outdir)
report_dir <- file.path(getwd(), opt$report_dir)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
intermediates <- file.path(tempdir(), "report_intermediates")
dir.create(intermediates, recursive = TRUE, showWarnings = FALSE)

render_one <- function(output_file, scope, contrast_id) {
  rmarkdown::render(
    input             = opt$template,
    output_file       = output_file,
    output_dir        = report_dir,
    intermediates_dir = intermediates,
    quiet             = TRUE,
    params            = list(outdir = outdir, scope = scope, contrast_id = contrast_id),
    envir             = new.env()
  )
  message(sprintf("[render_reports] wrote %s", file.path(report_dir, output_file)))
}

render_one("global_smrna_report.html", "run", "")

con_csv <- file.path(outdir, "run_info/contrasts_validated.csv")
cids <- character(0)
if (file.exists(con_csv)) {
  con <- utils::read.csv(con_csv, stringsAsFactors = FALSE, check.names = FALSE)
  if ("contrast_id" %in% names(con)) cids <- as.character(con$contrast_id)
}
for (cid in cids) {
  render_one(paste0(cid, ".html"), "contrast", cid)
}

message(sprintf("render_reports ok: 1 run report + %d contrast report(s).", length(cids)))
