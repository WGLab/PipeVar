// Call short-read copy-number variants with CNVnator and emit VCF for PipeVar SV prioritization.
process cnvnator {
    container 'community.wave.seqera.io/library/cnvnator:0.4.1--5a467cfadbbc668d'

    input:
    tuple val(out_prefix), path(bam), path(index)
    tuple path(ref_fa), path(fa_index)
    val bin_size

    output:
    tuple val(out_prefix), path("${out_prefix}_cnvnator.root"), emit: root
    tuple val(out_prefix), path("${out_prefix}_cnvnator.tab"), emit: tab
    tuple val(out_prefix), path("${out_prefix}_cnvnator.vcf"), emit: vcf

    script:
    def args = task.ext.args ?: ''
	"""
	cnvnator -root ${out_prefix}_cnvnator.root -tree $bam $args
	cnvnator -root ${out_prefix}_cnvnator.root -his $bin_size -fasta $ref_fa $args
	cnvnator -root ${out_prefix}_cnvnator.root -stat $bin_size $args
	cnvnator -root ${out_prefix}_cnvnator.root -partition $bin_size $args
	cnvnator -root ${out_prefix}_cnvnator.root -call $bin_size $args > ${out_prefix}_cnvnator.tab
	# The bundled converter otherwise declares its historical GRCh37 default.
	cnvnator2VCF.pl -reference hg38 ${out_prefix}_cnvnator.tab > ${out_prefix}_cnvnator.vcf
	"""
}
