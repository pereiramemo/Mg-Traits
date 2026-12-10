// ─────────────────────────────────────────────────────────────────────────────
// MODULE 1: QC + formating (FASTA)
// Input:  non paired reads (R1, R2)
// Output: FASTA
// ─────────────────────────────────────────────────────────────────────────────
process MODULE_1_FASTA {
    tag "${input_file.simpleName}"
    publishDir "${params.outdir}/module1", mode: 'copy'

    input:
    path input_file
    path script_m1

    output:
    path "mg-clust-out/module1/${input_file.simpleName}/*.fasta",                                           emit: fasta_out
    path "mg-clust-out/module1/${input_file.simpleName}/${input_file.simpleName}_${params.m1_out_stats}", emit: stats_out
    path "mg-clust-out/module1/${input_file.simpleName}/*.log",                                             optional: true, emit: log_out

    script:
    def sample_id = input_file.simpleName
    def overwrite_op = params.overwrite ? "--overwrite" : ""
    def out_stats_path = "m1_out/${sample_id}_${params.m1_out_stats}"
    """
    mkdir -p "mg-clust-out/module1/${input_file.simpleName}"
    python3 "${script_m1}" --input_file "${input_file}" --nslots ${params.nslots} --output_dir "mg-clust-out" ${overwrite_op} --sample_name "${input_file.simpleName}" --id_sep '${params.id_sep}' --checksum ${params.checksum} --out_stats "mg-clust-out/module1/${input_file.simpleName}/${input_file.simpleName}_${params.m1_out_stats}" --min_read_length ${params.min_read_length} --max_read_length ${params.max_read_length}
    """
}
