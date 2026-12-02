process PREPAREINPUT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(taxonomy), path(sequences)
    val unresolved_pattern

    output:
    tuple val(meta), path("*.prepared.tax"),   emit: taxonomy
    tuple val(meta), path("*.prepared.fasta"), emit: sequences
    tuple val(meta), path("*.warnings.txt"),   emit: warnings
    tuple val(meta), eval('cat aligned.txt'),  emit: aligned
    path "versions.yml",                       emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // An absent optional path stages as an empty list (falsy), never as the text "[]".
    def taxonomy_in = taxonomy ? "${taxonomy}" : ''
    """
    prepareinput.py "${taxonomy_in}" "${sequences}" "${prefix}.prepared.tax" "${prefix}.prepared.fasta" "${prefix}.warnings.txt" aligned.txt '${unresolved_pattern}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        biopython: \$(python3 -c "import Bio; print(Bio.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.prepared.tax ${prefix}.prepared.fasta ${prefix}.warnings.txt
    echo true > aligned.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        biopython: \$(python3 -c "import Bio; print(Bio.__version__)")
    END_VERSIONS
    """
}
