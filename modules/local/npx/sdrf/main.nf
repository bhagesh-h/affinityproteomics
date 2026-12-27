process NPX_SDRF {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx), path(samples)
    val traits

    output:
    tuple val(meta), path("${prefix}.sdrf.tsv"), emit: sdrf
    path "versions.yml"                        , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    npx_sdrf.py \\
        --npx ${npx} \\
        ${samples ? "--samples ${samples}" : ''} \\
        ${traits ? "--traits ${traits.join(' ')}" : ''} \\
        --product ${meta.product} \\
        --matrix ${meta.matrix} \\
        --pipeline_version ${workflow.manifest.version} \\
        --output ${prefix}.sdrf.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'source name\\n' > ${prefix}.sdrf.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
