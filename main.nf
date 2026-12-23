#!/usr/bin/env nextflow

/*
 * smrna-nextflow — downstream small RNA-seq analysis on nf-core/smrnaseq 2.4.x results.
 *
 * Core: validate inputs -> counts -> QC/composition -> PCA/DE -> summary -> report
 * Optional: full biotype composition
 * Optional: isomiRs, functional enrichment
 */

nextflow.enable.dsl=2

include { VALIDATE_INPUTS; BUILD_COUNTS } from './modules/inputs.nf'
include { QC_COMPOSITION } from './modules/analysis.nf'
include { DESEQ2_GROUP } from './modules/analysis.nf'
include { SUMMARIZE_DE } from './modules/analysis.nf'
include { CONTRAST_COMPARISON } from './modules/analysis.nf'
include { CONTRAST_COMPARISON_CLASS } from './modules/analysis.nf'
include { REPORT } from './modules/extras.nf'
include { ISOMIR_PROFILE } from './modules/extras.nf'
include { FUNCTIONAL } from './modules/extras.nf'
include { TARGET_CONCORDANCE } from './modules/extras.nf'
include { BIOTYPE_FULL } from './modules/reads.nf'
include { READ_PROBES } from './modules/probes.nf'

// Fail early with an actionable message when a top-level input is missing.
def requireInput(name, value) {
    if (value == null || value == '' ) {
        error("Missing required input '${name}'.\n" +
              "  Where: params.${name}\n" +
              "  Fix:   set it in your params.yaml and pass it with -params-file params.yaml")
    }
    def f = file(value)
    if (!f.exists()) {
        error("Input '${name}' not found: ${value}\n" +
              "  Where: params.${name}\n" +
              "  Fix:   check the path (relative paths resolve against the launch directory)")
    }
    return f
}

workflow {

    // ---- Run metadata for traceability -----------------------------------
    // Effective params and thresholds are dumped before any task runs, so a run
    // can be reproduced from run_info/ alone.
    def run_info_dir      = new File("${params.outdir}/run_info")
    def pipeline_info_dir = new File(run_info_dir, "pipeline_info")
    pipeline_info_dir.mkdirs()
    new File(pipeline_info_dir, "params.json").text =
        groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params))

    def pkeys = params.keySet().findAll { k -> params[k] != null }.toList().sort()
    // Values are flattened to a single line: a multiline value (e.g. probe_sequences)
    // would otherwise break the TSV and truncate the report's parameter table.
    new File(run_info_dir, "params_used.tsv").text =
        "parameter\tvalue\n" + pkeys.collect { k -> "${k}\t${params[k].toString().replaceAll('\\r?\\n', ' ')}" }.join("\n") + "\n"

    def thr_keys = ['count_source', 'isomir_exclude_variants', 'isomir_max_shift_5p',
                    'isomir_max_shift_3p', 'isomir_min_len', 'qc_min_mirna_frac',
                    'qc_max_trna_frac', 'qc_max_rrna_frac', 'qc_min_mirna_reads',
                    'qc_max_dominant_frac', 'qc_max_adapter_frac', 'qc_max_construct_frac',
                    'min_cpm', 'min_total_count', 'alpha',
                    'concordance_delta_warn',
                    'lfc_flag', 'venn_max', 'shrink_type', 'n_top_var', 'isomir_min_reads',
                    'min_sig_mirnas', 'mirtarbase_evidence', 'min_target_genes', 'seed',
                    'bulk_min_basemean', 'min_mirnas', 'min_targets', 'mirna_target_threshold',
                    'trim3p', 'bowtie_mismatches',
                    'bowtie_max_hits', 'min_overlap_frac', 'probe_mismatches',
                    'probe_min_frac', 'probe_min_len', 'probe_top_unknown_n', 'probe_top_hits_n',
                    'de_classes', 'biotype_run_de', 'biotype_proportion_test', 'trna_trim3p', 'trna_add_cca', 'mirna_prepass']
    new File(run_info_dir, "thresholds_used.tsv").text =
        "parameter\tvalue\n" + thr_keys.findAll { k -> params[k] != null }
            .collect { k -> "${k}\t${params[k].toString().replaceAll('\\r?\\n', ' ')}" }.join("\n") + "\n"

    // Ship the output-tree READMEs with the results.
    new File("${params.outdir}/deliverables").mkdirs()
    new File("${params.outdir}/raw").mkdirs()
    ['deliverables', 'raw', 'run_info'].each { tree ->
        def readme = new File("${projectDir}/assets/readme_${tree}.md")
        if (readme.exists()) new File("${params.outdir}/${tree}/README.md").text = readme.text
    }

    def nxf_version = nextflow.version.toString()

    // Pipeline version (manifest) and the commit that produced this run, for
    // traceability. Both fall back to 'unknown' when unavailable.
    def pipeline_version = 'unknown'
    try { pipeline_version = nextflow.manifest.version.toString() } catch (Exception e) { }
    if (!pipeline_version || pipeline_version == 'unknown' || pipeline_version == 'null') {
        try {
            def m = (new File(projectDir.toString(), 'nextflow.config').text =~ /(?m)^\s*version\s*=\s*'([0-9][^']*)'/)
            if (m.find()) pipeline_version = m.group(1)
        } catch (Exception e) { }
    }
    def pipeline_commit = 'unknown'
    try {
        def proc = new ProcessBuilder('git', 'rev-parse', '--short', 'HEAD')
                       .directory(new File(projectDir.toString())).redirectErrorStream(true).start()
        proc.waitFor()
        if (proc.exitValue() == 0) pipeline_commit = proc.inputStream.text.trim()
    } catch (Exception e) { }

    // ---- Inputs -----------------------------------------------------------
    ch_nfcore_dir  = requireInput('nfcore_dir',  params.nfcore_dir)
    ch_samplesheet = requireInput('samplesheet', params.samplesheet)
    ch_contrasts   = requireInput('contrasts',   params.contrasts)

    // ---- Validate inputs --------------------------------------------------
    // Writes audit.md, samplesheet_validated.csv and contrasts_validated.csv to run_info/.
    VALIDATE_INPUTS(ch_nfcore_dir, ch_samplesheet, ch_contrasts,
                    file("${projectDir}/bin/validate_inputs.R"), params.batch_col ?: '',
                    params.expected_adapter,
                    params.qc_max_adapter_frac,
                    params.outdir, params.container ?: 'ghcr.io/damouzo/smrna-nextflow:latest',
                    nxf_version, pipeline_version, pipeline_commit)

    // ---- Build counts (bin/build_counts.R) --------------------------------
    BUILD_COUNTS(
        ch_nfcore_dir,
        VALIDATE_INPUTS.out.samplesheet,
        file("${projectDir}/bin/build_counts.R"),
        file("${projectDir}/bin/construct_match.R"),
        params.isomir_exclude_variants,
        params.isomir_max_shift_5p,
        params.isomir_max_shift_3p,
        params.isomir_min_len,
        params.min_cpm,
        params.min_total_count,
        params.probe_sequences ?: '',
        params.probe_file ?: '',
        params.probe_mismatches,
        params.probe_min_frac
    )

    // ---- QC and composition (bin/qc_composition.R) ------------------------
    QC_COMPOSITION(
        BUILD_COUNTS.out.qc_table,
        BUILD_COUNTS.out.read_funnel,
        BUILD_COUNTS.out.construct_by_probe,
        VALIDATE_INPUTS.out.samplesheet,
        VALIDATE_INPUTS.out.contrasts,
        file("${projectDir}/bin/qc_composition.R"),
        params.qc_min_mirna_frac,
        params.qc_max_trna_frac,
        params.qc_max_rrna_frac,
        params.qc_min_mirna_reads,
        params.qc_max_dominant_frac,
        params.qc_max_construct_frac,
        params.seed
    )

    // ---- PCA and DE (bin/deseq2_group.R) ----------------------------------
    // One process per norm_group, plus 'all' (explore only, no DE).
    ch_groups = Channel.of(tuple('all'))
        .mix(
            VALIDATE_INPUTS.out.samplesheet
                .splitCsv(header: true)
                .map { row -> tuple(row.norm_group) }
                .unique()
        )

    ch_deseq_files = VALIDATE_INPUTS.out.samplesheet
        .combine(VALIDATE_INPUTS.out.contrasts)
        .combine(BUILD_COUNTS.out.counts_mirtop)
        .combine(BUILD_COUNTS.out.counts_mature)
        .combine(QC_COMPOSITION.out.qc_flagged_samples)
        .combine(BUILD_COUNTS.out.smallrna_totals)

    ch_deseq_input = ch_groups
        .combine(ch_deseq_files)
        .map { g, meta, con, cm, cmat, qc_flagged, srt -> tuple(g, meta, con, cm, cmat, qc_flagged, srt, file("${projectDir}/bin/deseq2_group.R")) }

    DESEQ2_GROUP(
        ch_deseq_input,
        params.count_source,
        params.min_cpm,
        params.min_total_count,
        params.alpha,
        params.lfc_flag,
        params.shrink_type,
        params.n_top_var,
        params.batch_col ?: '',
        params.seed
    )

    // ---- Summarize DE (bin/summarize_de.R) --------------------------------
    // The expected sensitivity names are passed in; summarize_de.R fails on any
    // other raw/deseq2/sens_* directory instead of silently summarising stale runs.
    def de_expected_runs = 'main,sens_condition,sens_mature,sens_no_qc_flagged,sens_total_norm'
    SUMMARIZE_DE(
        file("${projectDir}/bin/summarize_de.R"),
        DESEQ2_GROUP.out.done.collect(),
        params.outdir,
        params.alpha,
        params.concordance_delta_warn,
        de_expected_runs
    )

    // ---- Cross-contrast comparison (bin/contrast_comparison.R) ------------
    CONTRAST_COMPARISON(
        file("${projectDir}/bin/contrast_comparison.R"),
        DESEQ2_GROUP.out.done.collect(),
        params.outdir,
        params.venn_max,
        params.alpha,
        params.lfc_flag
    )

    // ---- Full biotype composition (bin/biotype_full.R) ---------------------
    if (params.run_biotype) {
        BIOTYPE_FULL(
            ch_nfcore_dir,
            VALIDATE_INPUTS.out.samplesheet,
            VALIDATE_INPUTS.out.contrasts,
            BUILD_COUNTS.out.qc_table,
            BUILD_COUNTS.out.top_unknown,
            file(params.gtf),
            file(params.ncrna_bed),
            file(params.genome_fasta),
            file("${projectDir}/bin/biotype_full.R"),
            file("${projectDir}/bin/construct_match.R"),
            params.bowtie_index ?: '',
            params.trim3p,
            params.trna_fasta ?: '',
            params.trna_trim3p,
            params.trna_add_cca,
            params.mirna_prepass,
            params.bowtie_mismatches,
            params.bowtie_max_hits,
            params.min_overlap_frac,
            params.biotype_priority,
            params.de_classes,
            params.biotype_run_de,
            params.biotype_proportion_test,
            params.min_cpm,
            params.min_total_count,
            params.alpha,
            params.lfc_flag,
            params.shrink_type,
            params.batch_col ?: '',
            params.seed,
            params.probe_sequences ?: '',
            params.probe_file ?: '',
            params.probe_mismatches,
            params.probe_min_frac
        )
        if (params.biotype_run_de) {
            CONTRAST_COMPARISON_CLASS(
                file("${projectDir}/bin/contrast_comparison.R"),
                BIOTYPE_FULL.out.deliverables.collect(),
                params.outdir,
                params.venn_max,
                params.alpha,
                params.lfc_flag,
                params.de_classes
            )
        }
    }

    // ---- isomiR profile (bin/isomir_profile.R) -----------------------------
    if (params.run_isomir) {
        ISOMIR_PROFILE(
            BUILD_COUNTS.out.isomir_filtered,
            VALIDATE_INPUTS.out.samplesheet,
            VALIDATE_INPUTS.out.contrasts,
            file("${projectDir}/bin/isomir_profile.R"),
            params.isomir_min_reads,
            params.min_cpm,
            params.min_total_count,
            params.alpha,
            params.lfc_flag,
            params.shrink_type,
            params.seed
        )
    }

    // ---- Functional enrichment (bin/functional.R) --------------------------
    // Reads the published de_master tables and a miRTarBase MTI file; a hard
    // stop without the file avoids silently skipping the requested module.
    if (params.run_functional) {
        if (!params.mirtarbase_file) {
            error("run_functional is true but params.mirtarbase_file is not set.\n" +
                  "  Where: params.mirtarbase_file\n" +
                  "  Fix:   download the miRTarBase MTI file and set the path in params.yaml")
        }
        FUNCTIONAL(
            DESEQ2_GROUP.out.done.collect(),
            file("${projectDir}/bin/functional.R"),
            params.outdir,
            params.species,
            file(params.mirtarbase_file),
            params.min_sig_mirnas,
            params.mirtarbase_evidence,
            params.min_target_genes,
            params.alpha,
            params.lfc_flag,
            params.seed
        )
    }

    // ---- miRNA-target concordance with bulk RNA-seq (bin/target_concordance.R) --
    // Cross-checks the validated targets of the DE miRNAs against a bulk RNA-seq
    // DE table per contrast. Needs the functional module (the validated target
    // map). Reads the published outdir; the bulk tables are staged inputs.
    if (params.bulk_dge) {
        if (!params.run_functional) {
            error("bulk_dge is set but run_functional is false.\n" +
                  "  Where: params.bulk_dge / params.run_functional\n" +
                  "  Fix:   the validated target map comes from the functional module; set run_functional = true")
        }
        def bulk_map = [:]
        params.bulk_dge.each { cid, p ->
            def f = file(p)
            if (!f.exists()) {
                error("bulk_dge['${cid}'] not found: ${p}\n" +
                      "  Where: params.bulk_dge\n" +
                      "  Fix:   check the path in params.yaml")
            }
            bulk_map[cid] = f.name
        }
        TARGET_CONCORDANCE(
            FUNCTIONAL.out.deliverables.collect(),
            Channel.fromList(params.bulk_dge.values().toList()).map { file(it.toString()) }.collect(),
            params.bulk_samplesheet ? file(params.bulk_samplesheet) : [],
            file("${projectDir}/bin/target_concordance.R"),
            params.outdir,
            groovy.json.JsonOutput.toJson(bulk_map),
            params.species,
            params.bulk_min_basemean,
            params.min_mirnas,
            params.min_targets,
            params.mirna_target_threshold,
            params.alpha,
            params.lfc_flag,
            params.bulk_col_gene_id,
            params.bulk_col_gene_name,
            params.bulk_col_basemean,
            params.bulk_col_log2fc,
            params.bulk_col_lfcse,
            params.bulk_col_padj,
            params.seed
        )
    }

    // ---- Read probes (bin/read_probe.R) ----------------------------------
    // Counts reads derived from given probe sequences (shRNA constructs, etc.)
    // in the mirtrace collapsed FASTA. Runs when a probe file is given or when
    // the top-N unknown table is requested.
    if (params.probe_file || params.probe_top_unknown_n > 0) {
        READ_PROBES(
            ch_nfcore_dir,
            VALIDATE_INPUTS.out.samplesheet,
            params.probe_file ? file(params.probe_file) : file("${projectDir}/assets/probes.tsv"),
            file("${projectDir}/bin/read_probe.R"),
            params.probe_mismatches,
            params.probe_min_len,
            params.probe_top_unknown_n,
            params.probe_top_hits_n,
            params.seed
        )
    }

    // ---- Reports (bin/report.Rmd via bin/render_reports.R) — run last -----
    // Gated by the core pipeline and, when enabled, by the optional modules.
    ch_report_gate = Channel.empty()
    ch_report_gate = ch_report_gate.mix(SUMMARIZE_DE.out.de_summary.collect())
    ch_report_gate = ch_report_gate.mix(CONTRAST_COMPARISON.out.comparison.collect())
    if (params.run_biotype) ch_report_gate = ch_report_gate.mix(BIOTYPE_FULL.out.deliverables.collect())
    if (params.run_biotype && params.biotype_run_de) ch_report_gate = ch_report_gate.mix(CONTRAST_COMPARISON_CLASS.out.comparison.collect())
    if (params.run_isomir)  ch_report_gate = ch_report_gate.mix(ISOMIR_PROFILE.out.deliverables.collect())
    if (params.run_functional) ch_report_gate = ch_report_gate.mix(FUNCTIONAL.out.deliverables.collect())
    if (params.bulk_dge) ch_report_gate = ch_report_gate.mix(TARGET_CONCORDANCE.out.tables.collect())
    if (params.probe_file || params.probe_top_unknown_n > 0) ch_report_gate = ch_report_gate.mix(READ_PROBES.out.deliverables.collect())
    REPORT(
        file("${projectDir}/bin/report.Rmd"),
        file("${projectDir}/bin/render_reports.R"),
        ch_report_gate.collect(),
        params.outdir
    )

}
