/*
 * Validate inputs (validate_inputs.R).
 * Reads the nf-core results dir plus samplesheet/contrasts and writes the audit,
 * the validated tables and the run_info metadata (sample_index, design_check,
 * software_versions, run_manifest) into run_info/.
 */

process VALIDATE_INPUTS {

    tag "validate inputs"
    label 'process_single'

    publishDir "${params.outdir}/run_info", mode: 'copy'

    when:
    params.nfcore_dir && params.samplesheet && params.contrasts

    input:
    path nfcore_dir
    path samplesheet
    path contrasts
    path validate_script
    val  batch_col
    val  expected_adapter
    val  qc_max_adapter_frac
    val  outdir
    val  container
    val  nextflow_version
    val  pipeline_version
    val  pipeline_commit

    output:
    path 'audit.md',                 emit: audit
    path 'samplesheet_validated.csv', emit: samplesheet
    path 'contrasts_validated.csv',  emit: contrasts
    path 'samplesheet.csv',          emit: samplesheet_original
    path 'contrasts.csv',            emit: contrasts_original
    path 'sample_index.tsv',         emit: sample_index
    path 'design_check/*.tsv',       emit: design_check
    path 'software_versions.tsv',    emit: software_versions
    path 'run_manifest.tsv',         emit: run_manifest

    script:
    """
    Rscript ${validate_script} \\
        --nfcore_dir ${nfcore_dir} \\
        --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} \\
        --batch_col "${batch_col}" \\
        --expected_adapter ${expected_adapter} \\
        --qc_max_adapter_frac ${qc_max_adapter_frac} \\
        --source_dir ${params.nfcore_dir} \\
        --outdir ${outdir} \\
        --container ${container} \\
        --nextflow_version ${nextflow_version} \\
        --pipeline_version ${pipeline_version} \\
        --pipeline_commit ${pipeline_commit}
    """
}

/*
 * Build counts (build_counts.R).
 * Produces the miRNA count matrix, the QC table and the sensitivity dumps.
 */

process BUILD_COUNTS {

    tag "build counts"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy'

    when:
    params.nfcore_dir

    input:
    path nfcore_dir
    path samplesheet_validated
    path build_script
    path construct_match_script
    val  isomir_exclude_variants
    val  isomir_max_shift_5p
    val  isomir_max_shift_3p
    val  isomir_min_len
    val  min_cpm
    val  min_total_count
    val  probe_sequences
    val  probe_file
    val  probe_mismatches
    val  probe_min_frac

    output:
    path 'deliverables/counts/counts_mirtop.tsv', emit: counts_mirtop
    path 'deliverables/qc/qc_table.tsv',          emit: qc_table
    path 'deliverables/qc/smallrna_totals.tsv',   emit: smallrna_totals
    path 'deliverables/qc/top_unknown_sequences.tsv', emit: top_unknown
    path 'deliverables/qc/construct_by_probe.tsv',    emit: construct_by_probe
    path 'deliverables/qc/construct_probe_hint.tsv',  emit: construct_probe_hint
    path 'deliverables/qc/plots/read_length_distribution.pdf', emit: read_length_pdf
    path 'deliverables/qc/plots/read_length_distribution.png', emit: read_length_png
    path 'raw/qc/read_funnel_base.tsv',           emit: read_funnel
    path 'raw/counts/counts_mature.tsv',          emit: counts_mature
    path 'raw/counts/isomir_filtered.tsv.gz',     emit: isomir_filtered

    script:
    def ps = (probe_sequences != null && probe_sequences.toString().trim().size() > 0) ? "--probe_sequences \"${probe_sequences}\"" : ""
    def pf = (probe_file != null && probe_file.toString().trim().size() > 0) ? "--probe_file ${probe_file}" : ""
    """
    Rscript ${build_script} \\
        --nfcore_dir ${nfcore_dir} \\
        --samplesheet ${samplesheet_validated} \\
        --construct_match_script ${construct_match_script} \\
        --isomir_exclude_variants "${isomir_exclude_variants}" \\
        --isomir_max_shift_5p ${isomir_max_shift_5p} \\
        --isomir_max_shift_3p ${isomir_max_shift_3p} \\
        --isomir_min_len ${isomir_min_len} \\
        --min_cpm ${min_cpm} \\
        --min_total_count ${min_total_count} \\
        --probe_mismatches ${probe_mismatches} \\
        --probe_min_frac ${probe_min_frac} \\
        ${ps} ${pf}
    """
}
