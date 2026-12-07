// Filter common structural variants from a single ANNOVAR SV VCF.
process common_sv_filter {
    container 'beoungl/docker_test:common_sv_filter_0.6'

    input:
    tuple val(out_prefix), path(vcf)
    val(sequencing_type)

    output:
    tuple val(out_prefix), path("${out_prefix}.common_sv_filtered.vcf"), emit: filtered_vcf
    tuple val(out_prefix), path("${out_prefix}.common_sv_removed.vcf"), emit: removed_vcf
    tuple val(out_prefix), path("${out_prefix}.common_sv_filter.summary.tsv"), emit: summary

    script:
    def common_vcf = sequencing_type.toString().trim().toLowerCase() == 'short'
        ? '/opt/pipevar/resources/common_svs.ngs.vcf.hg38_multianno.vcf.gz'
        : '/opt/pipevar/resources/common_svs_filter.vcf.gz'
    def common_af_ad = params.common_sv_af_ad ? params.common_sv_af_ad.toString().trim() : '0.005'
    def common_af_ar = params.common_sv_af_ar ? params.common_sv_af_ar.toString().trim() : '0.01'
    def reciprocal_overlap = params.common_sv_reciprocal_overlap ? params.common_sv_reciprocal_overlap.toString().trim() : '0.5'
    def distance = params.common_sv_distance ? params.common_sv_distance.toString().trim() : '1000'
    def ins_distance = params.common_sv_ins_distance ? params.common_sv_ins_distance.toString().trim() : '500'
    def ins_identity = params.common_sv_ins_identity ? params.common_sv_ins_identity.toString().trim() : '0.5'
	"""
	python3 /usr/local/bin/filter_common_svs.py \\
	    --common-vcf "$common_vcf" \\
	    --input-vcf $vcf \\
	    --output-vcf ${out_prefix}.common_sv_filtered.vcf \\
	    --removed-vcf ${out_prefix}.common_sv_removed.vcf \\
	    --summary-tsv ${out_prefix}.common_sv_filter.summary.tsv \\
	    --common-af-ad "$common_af_ad" \\
	    --common-af-ar "$common_af_ar" \\
	    --reciprocal-overlap "$reciprocal_overlap" \\
	    --distance "$distance" \\
	    --ins-distance "$ins_distance" \\
	    --ins-identity "$ins_identity"
	"""
}
