/*
 * Full biotype composition (biotype_full.R).
 * Aligns the mirtrace collapsed FASTA with bowtie, intersects with bedtools and
 * assigns each read to the highest-priority overlapped feature.
 */

process BIOTYPE_FULL {

    tag "biotype composition"
    label 'process_medium'

    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/biotype/**'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'deliverables/qc/construct_fp_audit.tsv'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'raw/biotype/**'

    when:
    params.run_biotype

    input:
    path nfcore_dir
    path samplesheet
    path contrasts
    path qc_table
    path top_unknown
    path gtf
    path ncrna_bed
    path genome_fasta
    path biotype_script
    path construct_match_script
    val  bowtie_index
    val  trim3p
    val  trna_fasta
    val  trna_trim3p
    val  trna_add_cca
    val  mirna_prepass
    val  bowtie_mismatches
    val  bowtie_max_hits
    val  min_overlap_frac
    val  biotype_priority
    val  de_classes
    val  run_de
    val  run_proportion_test
    val  min_cpm
    val  min_total_count
    val  alpha
    val  lfc_flag
    val  shrink_type
    val  batch_col
    val  seed
    val  probe_sequences
    val  probe_file
    val  probe_mismatches
    val  probe_min_frac

    output:
    path 'deliverables/biotype/**', emit: deliverables, arity: '0..*'
    path 'deliverables/qc/construct_fp_audit.tsv', emit: construct_fp_audit
    path 'raw/biotype/**',          emit: raw, arity: '0..*'

    script:
    def bi = (bowtie_index && bowtie_index.toString().size() > 0) ? "--bowtie_index ${bowtie_index}" : ""
    def tf = (trna_fasta && trna_fasta.toString().trim().size() > 0) ? "--trna_fasta ${trna_fasta}" : ""
    def bc = (batch_col && batch_col.toString().size() > 0) ? "--batch_col ${batch_col}" : ""
    def ps = (probe_sequences != null && probe_sequences.toString().trim().size() > 0) ? "--probe_sequences \"${probe_sequences}\"" : ""
    def pf = (probe_file != null && probe_file.toString().trim().size() > 0) ? "--probe_file ${probe_file}" : ""
    """
    Rscript ${biotype_script} \\
        --nfcore_dir ${nfcore_dir} \\
        --genome_fasta ${genome_fasta} \\
        --construct_match_script ${construct_match_script} \\
        ${bi} \\
        ${tf} \\
        --gtf ${gtf} \\
        --ncrna_bed ${ncrna_bed} \\
        --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} \\
        --qc_table ${qc_table} \\
        --top_unknown ${top_unknown} \\
        --trim3p ${trim3p} \\
        --trna_trim3p ${trna_trim3p} \\
        --trna_add_cca ${trna_add_cca} \\
        --mirna_prepass ${mirna_prepass} \\
        --bowtie_mismatches ${bowtie_mismatches} \\
        --bowtie_max_hits ${bowtie_max_hits} \\
        --min_overlap_frac ${min_overlap_frac} \\
        --biotype_priority "${biotype_priority}" \\
        --de_classes "${de_classes}" \\
        --run_de ${run_de} \\
        --run_proportion_test ${run_proportion_test} \\
        --min_cpm ${min_cpm} \\
        --min_total_count ${min_total_count} \\
        --alpha ${alpha} \\
        --lfc_flag ${lfc_flag} \\
        --shrink_type ${shrink_type} \\
        ${bc} \\
        --probe_mismatches ${probe_mismatches} \\
        --probe_min_frac ${probe_min_frac} \\
        ${ps} ${pf} \\
        --threads ${task.cpus} \\
        --seed ${seed}
    """
}
