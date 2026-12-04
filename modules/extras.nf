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
 * miRNA target enrichment (functional.R, phase 3, run_functional).
 * Validated miRTarBase targets and GO BP over-representation per contrast and
 * direction. Reads the published de_master tables from the outdir.
 */

process FUNCTIONAL {

    tag "functional enrichment"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/functional/**'

    when:
    params.run_functional

    input:
    val  done
    path functional_script
    val  outdir
    val  species
    path mirtarbase_file
    val  min_sig_mirnas
    val  mirtarbase_evidence
    val  min_target_genes
    val  alpha
    val  lfc_flag
    val  seed

    output:
    path 'deliverables/functional/**', emit: deliverables, arity: '0..*'

    script:
    """
    Rscript ${functional_script} \\
        --outdir ${outdir} \\
        --mirtarbase_file ${mirtarbase_file} \\
        --species ${species} \\
        --min_sig_mirnas ${min_sig_mirnas} \\
        --mirtarbase_evidence ${mirtarbase_evidence} \\
        --min_target_genes ${min_target_genes} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag} \\
        --seed ${seed}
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
