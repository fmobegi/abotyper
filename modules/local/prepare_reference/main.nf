/*
  MODULE: PREPARE_REFERENCE
  Description:
    Strips Windows line endings (CR) from the reference FASTA and the Clair3 region BED, then indexes the
    FASTA with samtools faidx. A FASTA checked out with CRLF line endings, or one copied from Windows, puts
    a CR at the end of every sequence line; a .fai built from other bytes then points at the wrong offsets,
    and Clair3 crashes. Building the index here, from the cleaned FASTA, means it always matches.
    Runs once per run.
*/
process PREPARE_REFERENCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(fasta, name: 'input/*')
    path bed, name: 'input/*'

    output:
    tuple val(meta), path("${fasta.toString().tokenize('/')[-1] - ~/\.gz$/}"), emit: fasta
    tuple val(meta), path("${fasta.toString().tokenize('/')[-1] - ~/\.gz$/}.fai"), emit: fai
    path "*.bed", emit: bed, optional: true
    path "line_endings.txt", emit: report
    tuple val("${task.process}"), val('samtools'), eval('samtools version | sed "1!d;s/.* //"'), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def bed_name  = bed ? bed.toString().tokenize('/')[-1] : ''
    def out_fasta = fasta.toString().tokenize('/')[-1] - ~/\.gz$/
    // the BED lines are left out entirely without a BED: bash parses an empty redirection even in an untaken branch
    def bed_cmd   = bed_name ? """
    n_bed=\$(tr -cd '\\r' < input/${bed_name} | wc -c)
    tr -d '\\r' < input/${bed_name} > ${bed_name}
    printf '%s\\t%s\\n' ${bed_name} \${n_bed} >> line_endings.txt
    """ : ''
    // gzip -cdf reads a gzipped or a plain FASTA; the indexed copy is always plain
    """
    n_fasta=\$(gzip -cdf ${fasta} | tr -cd '\\r' | wc -c)
    gzip -cdf ${fasta} | tr -d '\\r' > ${out_fasta}
    samtools faidx ${out_fasta}
    printf '%s\\t%s\\n' ${out_fasta} \${n_fasta} > line_endings.txt
    ${bed_cmd}
    """

    stub:
    def bed_name  = bed ? bed.toString().tokenize('/')[-1] : ''
    def out_fasta = fasta.toString().tokenize('/')[-1] - ~/\.gz$/
    """
    touch ${out_fasta} ${out_fasta}.fai
    printf '%s\\t0\\n' ${out_fasta} > line_endings.txt
    if [ -n "${bed_name}" ]; then cp input/${bed_name} ${bed_name}; fi
    """
}
