process SATIVAEPANG_LOOSCORE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/sativa-epang:0.10.3--py315hab16a5f_0' :
        'quay.io/biocontainers/sativa-epang:0.10.3--py315hab16a5f_0' }"

    input:
    tuple val(meta), path(refjson), path(model), path(taskdirs, stageAs: "shard?/*")

    output:
    tuple val(meta), path("*.mis"), emit: mis
    tuple val("${task.process}"), val('sativaepang'), eval("sativa-epang --version | cut -d' ' -f2"), topic: versions, emit: versions_sativaepang

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Each job placed its own folds, but has a directory for every fold, so the union of the shards gives one jplace per fold.
    // Copy, not link: a link into a shard's work dir dangles when a container mounts only part of work/.
    """
    mkdir input
    cp -L shard1/*/manifest.json input/
    for fold in shard*/*/fold_*; do
        d="input/\$(basename "\$fold")"
        mkdir -p "\$d"
        for f in "\$fold"/*; do
            if [ -e "\$f" ]; then cp -fL "\$f" "\$d/"; fi
        done
    done

    # sativa-epang reads <refjson name>.model from the work directory; loo-place does not pass the copy in the task directory on.

    sativa-epang \\
        -stage loo-score \\
        -r ${refjson} \\
        -n ${prefix} \\
        -o . \\
        -taskdir input \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mis
    """
}
