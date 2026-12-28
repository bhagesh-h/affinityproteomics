process NPX_BRIDGEPLAN {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*')
    val datasets // JSON list with id, product, matrix and quant_type of each dataset
    path samples, stageAs: 'samples/*'
    path guidance
    path id_map, stageAs: 'given/*' // samples that are the same material in two datasets, or []

    output:
    tuple val(meta), path("${prefix}_bridge_plan.tsv"), emit: plan
    tuple val(meta), path("${prefix}_bridges.tsv")    , emit: bridges
    path "versions.yml"                               , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    printf '%s' '${datasets}' > datasets.json

    npx_bridge_plan.py \\
        --npx ${npx} \\
        --meta datasets.json \\
        --samples ${samples} \\
        --guidance ${guidance} \\
        ${id_map ? "--id_map ${id_map}" : ''} \\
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
    printf 'dataset\\tconnected\\nstub\\tno\\n' > ${prefix}_bridge_plan.tsv
    printf 'dataset\\n' > ${prefix}_bridges.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
