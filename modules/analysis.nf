/*
 * Core analysis modules: QC and composition, PCA and DE, summarize DE.
 */

/*
 * QC and annotation flags plus mirTrace composition (qc_composition.R).
 * QC flags mark samples for sensitivity analyses; annotation flags are
 * informational. Neither drops samples from main.
 */

process QC_COMPOSITION {

    tag "QC and composition"
    label 'process_single'

    publishDir "${params.outdir}", mode: 'copy'

    when:
    params.nfcore_dir

    input:
    path qc_table
    path read_funnel_base
    path construct_by_probe
    path samplesheet
    path contrasts
    path qc_script
    val  qc_min_mirna_frac
    val  qc_max_trna_frac
    val  qc_max_rrna_frac
    val  qc_min_mirna_reads
    val  qc_max_dominant_frac
    val  qc_max_construct_frac
    val  seed

    output:
    path 'deliverables/qc/qc_flags.tsv',              emit: qc_flags
    path 'deliverables/qc/qc_flagged_samples.txt',    emit: qc_flagged_samples
    path 'deliverables/qc/read_funnel.tsv',           emit: read_funnel
    path 'deliverables/qc/flag_condition_confounds.tsv', emit: flag_condition_confounds
    path 'deliverables/qc/plots/qc_overview_*.pdf',   emit: qc_overview_pdf, arity: '0..*'
    path 'deliverables/qc/plots/qc_overview_*.png',   emit: qc_overview_png, arity: '0..*'
    path 'deliverables/qc/plots/mirna_frac_continuous.pdf', emit: mirna_frac_pdf
    path 'deliverables/qc/plots/mirna_frac_continuous.png', emit: mirna_frac_png
    path 'deliverables/qc/composition_by_sample.tsv', emit: composition_by_sample
    path 'deliverables/qc/composition_delta.tsv',     emit: composition_delta
    path 'deliverables/qc/plots/composition_stacked_bar.pdf', emit: composition_stacked_bar_pdf
    path 'deliverables/qc/plots/composition_stacked_bar.png', emit: composition_stacked_bar_png
    path 'deliverables/qc/plots/composition_stacked_bar_by_group_pct.pdf', emit: composition_group_pct_pdf
    path 'deliverables/qc/plots/composition_stacked_bar_by_group_pct.png', emit: composition_group_pct_png
    path 'deliverables/qc/plots/composition_stacked_bar_by_sample_counts.pdf', emit: composition_sample_counts_pdf
    path 'deliverables/qc/plots/composition_stacked_bar_by_sample_counts.png', emit: composition_sample_counts_png
    path 'deliverables/qc/plots/composition_stacked_bar_by_group_counts.pdf', emit: composition_group_counts_pdf
    path 'deliverables/qc/plots/composition_stacked_bar_by_group_counts.png', emit: composition_group_counts_png
    path 'deliverables/qc/plots/construct_by_probe_heatmap.*', emit: construct_heatmap, arity: '0..*'
    path 'run_info/qa_report.tsv',                    emit: qa_report

    script:
    """
    Rscript ${qc_script} \\
        --qc_table ${qc_table} \\
        --read_funnel ${read_funnel_base} \\
        --construct_by_probe ${construct_by_probe} \\
        --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} \\
        --qc_min_mirna_frac ${qc_min_mirna_frac} \\
        --qc_max_trna_frac ${qc_max_trna_frac} \\
        --qc_max_rrna_frac ${qc_max_rrna_frac} \\
        --qc_min_mirna_reads ${qc_min_mirna_reads} \\
        --qc_max_dominant_frac ${qc_max_dominant_frac} \\
        --qc_max_construct_frac ${qc_max_construct_frac} \\
        --seed ${seed}
    """
}

/*
 * DESeq2 per norm_group (deseq2_group.R).
 * One invocation per group (plus 'all', explore only) and every run.
 * main writes deliverables; sensitivities stay in raw/.
 */

process DESEQ2_GROUP {

    tag "DESeq2 $group"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/**'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'raw/**'

    when:
    params.nfcore_dir

    input:
    tuple val(group), path(samplesheet), path(contrasts), path(counts_mirtop), path(counts_mature), path(qc_flagged), path(smallrna_totals), path(deseq_script)
    val  count_source
    val  min_cpm
    val  min_total_count
    val  alpha
    val  lfc_flag
    val  shrink_type
    val  n_top_var
    val  batch_col
    val  seed

    output:
    path 'deliverables/**',   emit: deliverables, arity: '0..*'
    path 'raw/**',            emit: raw, arity: '0..*'
    path 'deseq_group.done',  emit: done

    script:
    def batch_arg = batch_col ? "--batch_col ${batch_col}" : ""
    """
    Rscript ${deseq_script} \\
        --counts_mirtop ${counts_mirtop} \\
        --counts_mature ${counts_mature} \\
        --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} \\
        --qc_flagged ${qc_flagged} \\
        --smallrna_totals ${smallrna_totals} \\
        --group ${group} \\
        --count_source ${count_source} \\
        --min_cpm ${min_cpm} \\
        --min_total_count ${min_total_count} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag} \\
        --shrink_type ${shrink_type} \\
        --n_top_var ${n_top_var} \\
        ${batch_arg} \\
        --seed ${seed}
    """
}

/*
 * Summarize DE runs and concordance (summarize_de.R).
 * Reads the published outdir; gated by the collected DESeq2 completion stamps.
 */

process SUMMARIZE_DE {

    tag "summarize DE"
    label 'process_single'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/de/**'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/qc/plots/size_factor_vs_depth.*'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'run_info/deseq2_fit_summary.tsv'

    input:
    path sum_script
    val done
    val outdir
    val alpha
    val delta_warn
    val expected_runs

    output:
    path 'deliverables/de/de_summary.tsv',  emit: de_summary
    path 'deliverables/de/concordance.tsv', emit: concordance
    path 'run_info/deseq2_fit_summary.tsv', emit: fit_summary
    path 'deliverables/qc/plots/size_factor_vs_depth.pdf', emit: size_factor_pdf
    path 'deliverables/qc/plots/size_factor_vs_depth.png', emit: size_factor_png

    script:
    """
    Rscript ${sum_script} \\
        --outdir ${outdir} \\
        --alpha ${alpha} \\
        --delta_warn ${delta_warn} \\
        --expected_runs ${expected_runs}
    """
}

/*
 * Cross-contrast comparison (contrast_comparison.R).
 * Reads the published per-contrast DE tables and writes Venn/UpSet plots and
 * membership tables under deliverables/de/contrast_comparison/.
 */

process CONTRAST_COMPARISON {

    tag "contrast comparison"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/de/contrast_comparison/**'

    input:
    path cc_script
    val done
    val outdir
    val venn_max
    val alpha
    val lfc_flag

    output:
    path 'deliverables/de/contrast_comparison/**', emit: comparison, arity: '0..*'

    script:
    """
    Rscript ${cc_script} \\
        --outdir ${outdir} \\
        --venn_max ${venn_max} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag}
    """
}

/*
 * Cross-contrast comparison per biotype class (contrast_comparison.R).
 * Reads the published feature-level DE tables under deliverables/biotype/de
 * and writes Venn/UpSet plots and membership tables per class under
 * deliverables/biotype/contrast_comparison/<class>/.
 */

process CONTRAST_COMPARISON_CLASS {

    tag "contrast comparison per class"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/biotype/contrast_comparison/**'

    when:
    params.run_biotype && params.biotype_run_de

    input:
    path cc_script
    val done
    val outdir
    val venn_max
    val alpha
    val lfc_flag
    val de_classes

    output:
    path 'deliverables/biotype/contrast_comparison/**', emit: comparison, arity: '0..*'

    script:
    """
    Rscript ${cc_script} \\
        --mode class \\
        --outdir ${outdir} \\
        --classes "${de_classes}" \\
        --venn_max ${venn_max} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag}
    """
}
