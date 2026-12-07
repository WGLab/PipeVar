// Call mitochondrial SNP/indel variants from long-read alignments using Clair3.
process mito_clair3 {
    container 'hkubal/clair3:v1.2.0'

    input:
    tuple val(out_prefix), path(bam), path(index_file), path(contig_file)
    tuple path(ref_fa), path(fa_index)

    output:
    tuple val(out_prefix), path("${out_prefix}.mito.clair3.raw.vcf.gz")

    script:
    def args = task.ext.args ?: ''

	"""
	source /opt/conda/etc/profile.d/conda.sh
	conda activate clair3

	MITO_CONTIG="\$(cat "$contig_file")"

	run_clair3.sh \\
	    --bam_fn="$bam" \\
	    --ref_fn="$ref_fa" \\
	    --threads="${task.cpus}" \\
	    $args \\
	    --output="${out_prefix}_mito_clair3" \\
	    --ctg_name="\$MITO_CONTIG" \\
	    --haploid_sensitive \\
	    --snp_min_af=0.01 \\
	    --indel_min_af=0.05 \\
	    --var_pct_full=0.1 \\
	    --enable_variant_calling_at_sequence_head_and_tail

	mv "${out_prefix}_mito_clair3/merge_output.vcf.gz" "${out_prefix}.mito.clair3.raw.vcf.gz"
	"""
}
