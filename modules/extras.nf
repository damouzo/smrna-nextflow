/*
 * Phase 3 modules and the report: report, isomiRs, functional.
 */

/*
 * HTML reports (report.Rmd via render_reports.R).
 * Renders one run report and one report per contrast; reads only the published
 * outdir and fails if a phase-1 file is missing.
 */

process REPORT {

    tag "report"
    label 'process_single'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/reports/**'

    input:
    path report_template
    path render_script
    val done
    val outdir

    output:
    path 'deliverables/reports/*.html', emit: reports, arity: '1..*'

    script:
    """
    Rscript ${render_script} \\
        --template ${report_template} \\
        --outdir ${outdir}
    """
}

/*
 * isomiR profile (isomir_profile.R, phase 3, run_isomir).
 * Requires reads with a clean 3' end.
 */

process ISOMIR_PROFILE {

    tag "isomiR profile"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/isomir/**'

    when:
    params.run_isomir

    input:
    path isomir_filtered
    path samplesheet
    path contrasts
    path isomir_script
    val  isomir_min_reads
    val  min_cpm
    val  min_total_count
    val  alpha
    val  lfc_flag
    val  shrink_type
    val  seed

    output:
    path 'deliverables/isomir/**', emit: deliverables, arity: '0..*'

    script:
    """
    Rscript ${isomir_script} \\
        --isomir_filtered ${isomir_filtered} \\
        --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} \\
        --isomir_min_reads ${isomir_min_reads} \\
        --min_cpm ${min_cpm} \\
        --min_total_count ${min_total_count} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag} \\
        --shrink_type ${shrink_type} \\
        --seed ${seed}
    """
}
