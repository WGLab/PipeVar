// Reuse complete supplied sidecars or build missing ones in an isolated task directory.
process MITO_REFERENCE_PREP {
    container 'beoungl/docker_test:mito_mutect2_0.1'

    input:
    tuple path(ref_fa), path(fa_index), path(supplied_dict), path(supplied_bwa)

    output:
    tuple path('prepared/reference.fa'), path('prepared/reference.fa.fai'), path('prepared/reference.dict'),
        path('prepared/reference.fa.amb'), path('prepared/reference.fa.ann'), path('prepared/reference.fa.bwt'),
        path('prepared/reference.fa.pac'), path('prepared/reference.fa.sa'), emit: mito
    tuple path('prepared/reference.fa'), path('prepared/reference.fa.fai'), path('prepared/reference.dict'), emit: gatk

    script:
    def dictionary_command = supplied_dict
        ? "cp -- '${supplied_dict}' prepared/reference.dict"
        : 'gatk CreateSequenceDictionary -R prepared/reference.fa -O prepared/reference.dict'
    def bwa_command = supplied_bwa
        ? supplied_bwa.collect { sidecar -> "cp -- '${sidecar}' prepared/reference.fa.${sidecar.extension}" }.join('\n')
        : 'bwa index -p prepared/reference.fa prepared/reference.fa'
    """
    set -euo pipefail
    mkdir prepared
    ln -s "\$(readlink -f "$ref_fa")" prepared/reference.fa
    cp -- "$fa_index" prepared/reference.fa.fai
    $dictionary_command
    $bwa_command
    """
}
