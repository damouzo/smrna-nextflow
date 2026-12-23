/*
 * Report and optional modules: report, isomiRs, functional.
 */

/*
 * HTML reports (report.Rmd via render_reports.R).
 * Renders the run report; reads only the published
 * outdir and fails if a required file is missing.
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
 * miRNA target enrichment (functional.R, run_functional).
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
 * miRNA-target concordance with bulk RNA-seq DE (target_concordance.R,
 * params.bulk_dge).
 * Reads the published de_master tables and the validated target map written by
 * the functional module, and cross-checks each contrast against its bulk DE
 * table. Gated by params.bulk_dge; reads the published outdir.
 */

process TARGET_CONCORDANCE {

    tag "target concordance"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/functional/**'

    when:
    params.bulk_dge

    input:
    val  done
    path bulk_files
    path bulk_samplesheet
    path concordance_script
    val  outdir
    val  bulk_map_json
    val  species
    val  min_basemean
    val  min_mirnas
    val  min_targets
    val  mirna_threshold
    val  alpha
    val  lfc_flag
    val  col_gene_id
    val  col_gene_name
    val  col_basemean
    val  col_log2fc
    val  col_lfcse
    val  col_padj
    val  seed

    output:
    path 'deliverables/functional/bulk_*.tsv',              emit: tables,  arity: '0..*'
    path 'deliverables/functional/bulk_target_*.{pdf,png}', emit: figures, arity: '0..*'

    script:
    def bulk_ss = bulk_samplesheet ? "--bulk_samplesheet ${bulk_samplesheet}" : ""
    """
    Rscript ${concordance_script} \\
        --outdir ${outdir} \\
        --target_map ${outdir}/deliverables/functional/mirtarbase_targets.tsv \\
        --bulk_map '${bulk_map_json}' \\
        ${bulk_ss} \\
        --species ${species} \\
        --min_basemean ${min_basemean} \\
        --min_mirnas ${min_mirnas} \\
        --min_targets ${min_targets} \\
        --mirna_threshold ${mirna_threshold} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag} \\
        --col_gene_id ${col_gene_id} \\
        --col_gene_name ${col_gene_name} \\
        --col_basemean ${col_basemean} \\
        --col_log2fc ${col_log2fc} \\
        --col_lfcse ${col_lfcse} \\
        --col_padj ${col_padj} \\
        --seed ${seed}
    """
}

/*
 * isomiR profile (isomir_profile.R, run_isomir).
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
