// Resolve the same mitochondrial sequence against both alignment and reference.
process mito_resolve_contig {
    container 'beoungl/docker_test:mito_mutect2_0.1'

    input:
    tuple val(out_prefix), path(alignment), path(alignment_index)
    tuple path(ref_fa), path(fa_index)
    val(preferred_contig)
    path(resolver_script)

    output:
    tuple val(out_prefix), path("${out_prefix}.mito.input.bam"), path("${out_prefix}.mito.input.bam.bai"), path("${out_prefix}.mito.contig.txt")

    script:
    """
    set -euo pipefail
    export REF_PATH="\$PWD"
    export REF_CACHE="\$PWD/reference_cache/%2s/%2s/%s"
    samtools view -H -T "$ref_fa" "$alignment" > ${out_prefix}.alignment.header.sam
    python3 "$resolver_script" \\
        --header ${out_prefix}.alignment.header.sam \\
        --fai "$fa_index" \\
        --preferred "$preferred_contig" \\
        --output ${out_prefix}.mito.contig.txt
    MITO_CONTIG="\$(cat ${out_prefix}.mito.contig.txt)"
    if [[ "$alignment" == *.cram ]]; then
        samtools view -@ ${task.cpus} -b -T "$ref_fa" "$alignment" "\$MITO_CONTIG" \\
            | samtools sort -@ ${task.cpus} -o ${out_prefix}.mito.input.bam -
        samtools index -@ ${task.cpus} ${out_prefix}.mito.input.bam
    else
        ln -s "$alignment" ${out_prefix}.mito.input.bam
        if [[ "$alignment_index" == *.bai ]]; then
            ln -s "$alignment_index" ${out_prefix}.mito.input.bam.bai
        else
            samtools index -@ ${task.cpus} ${out_prefix}.mito.input.bam
        fi
    fi
    """
}
