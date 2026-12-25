process NPX_IDENTITY {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(samples)
    path markers

    output:
    tuple val(meta), path("${prefix}_identity.tsv")       , emit: identity
    tuple val(meta), path("${prefix}_identity_checks.tsv"), emit: checks
    tuple val(meta), path("${prefix}_identity_flags.tsv") , emit: flags
    tuple val(meta), path("${prefix}_*_mqc.tsv")          , emit: multiqc
    path "versions.yml"                                   , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def sample_table = samples ? "--samples ${samples}" : ''
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_identity.py \\
        --npx ${npx} \\
        ${sample_table} \\
        --markers ${markers} \\
        --quant_type ${meta.quant_type} \\
        --dataset ${meta.id} \\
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
    printf 'dataset\\tsample_id\\n' > ${prefix}_identity.tsv
    printf 'dataset\\tcheck\\n' > ${prefix}_identity_checks.tsv
    printf 'dataset\\tlevel\\trule\\n' > ${prefix}_identity_flags.tsv
    printf 'Check\\tPossible\\n%s\\tno\\n' "${meta.id}" > ${prefix}_identity_mqc.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
