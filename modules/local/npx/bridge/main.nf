process NPX_BRIDGE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(plan), path(bridges), path(shifts)

    output:
    tuple val(meta), path("${prefix}.parquet")              , emit: npx
    tuple val(meta), path("${prefix}_bridge_quality.tsv")   , emit: quality
    tuple val(meta), path("${prefix}_bridge_summary.tsv")   , emit: summary
    tuple val(meta), path("${prefix}_bridge_components.tsv"), emit: components
    tuple val(meta), path("${prefix}_*_mqc.tsv")            , emit: multiqc
    path "versions.yml"                                     , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_bridge.py \\
        --npx ${npx} \\
        --plan ${plan} \\
        --bridges ${bridges} \\
        --shifts ${shifts} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
        pyarrow: \$(python3 -c "import pyarrow; print(pyarrow.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.parquet
    printf 'dataset\\n' > ${prefix}_bridge_quality.tsv
    printf 'Dataset\\n' > ${prefix}_bridge_summary.tsv
    printf 'stage\\n' > ${prefix}_bridge_components.tsv
    printf 'Dataset\\tAssays\\nstub\\t0\\n' > ${prefix}_bridging_mqc.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
