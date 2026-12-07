// Call mitochondrial variants with Mutect2, split multiallelic records, and emit an indexed VCF.
process mito_mutect2 {
    container 'beoungl/docker_test:mito_mutect2_0.1'

    input:
    tuple val(out_prefix), path(bam), path(index_file), path(metrics_file), path(contig_file)
    tuple path(ref_fa), path(fa_index), path(dict_index)

    output:
    tuple val(out_prefix), path("${out_prefix}.mito.vcf.gz"), path("${out_prefix}.mito.vcf.gz.tbi")

    script:
	"""
	MITO_CONTIG="\$(cat "$contig_file")"

	gatk Mutect2 \
	    -R "$ref_fa" \
	    -I "$bam" \
	    -L "\$MITO_CONTIG" \
	    --mitochondria-mode true \
	    -O "${out_prefix}.mito.raw.vcf.gz"

	gatk FilterMutectCalls \
	    -R "$ref_fa" \
	    -V "${out_prefix}.mito.raw.vcf.gz" \
	    -O "${out_prefix}.mito.filtered.vcf.gz"

	bcftools norm -m -any "${out_prefix}.mito.filtered.vcf.gz" -Oz -o "${out_prefix}.mito.vcf.gz"
	tabix -f -p vcf "${out_prefix}.mito.vcf.gz"
	"""
}
