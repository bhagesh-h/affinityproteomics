process NPX_MODULESETS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(members)
    path gene_sets, stageAs: 'gene_sets/*'

    output:
    tuple val(meta), path("${prefix}_group_sets.tsv"), emit: sets
    path "versions.yml"                              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    npx_module_sets.py \\
        --members ${members} \\
        --gene_sets ${gene_sets} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'module\\n' > ${prefix}_group_sets.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
