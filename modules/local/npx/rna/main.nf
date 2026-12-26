process NPX_RNA {
    tag "${meta.id}: ${meta.data}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(rna), path(samples)

    output:
    tuple val(meta), path("${prefix}.parquet"), emit: npx
    path "versions.yml"                       , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${meta.data}"
    """
    npx_rna.py \\
        --rna ${rna} \\
        --samples ${samples} \\
        --output ${prefix}.parquet \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.data}"
    """
    touch ${prefix}.parquet
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
