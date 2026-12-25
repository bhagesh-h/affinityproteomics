process NPX_NORMALISE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(shifts), path(samples)
    val traits

    output:
    tuple val(meta), path("${prefix}.parquet")          , emit: npx
    tuple val(meta), path("${prefix}_plate_effects.tsv"), emit: effects
    tuple val(meta), path("${prefix}_plate_balance.tsv"), emit: balance
    tuple val(meta), path("${prefix}_*_mqc.tsv")        , emit: multiqc
    path "versions.yml"                                 , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def sample_table = samples ? "--samples ${samples}" : ''
    def shift_table = shifts ? "--shifts ${shifts}" : ''
    def trait_list = traits ? "--traits ${traits.join(' ')}" : ''
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_normalise.py \\
        --npx ${npx} \\
        ${sample_table} \\
        ${shift_table} \\
        ${trait_list} \\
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
    touch ${prefix}.parquet
    printf 'dataset\\tfeature_id\\n' > ${prefix}_plate_effects.tsv
    printf 'dataset\\ttrait\\n' > ${prefix}_plate_balance.tsv
    printf 'Dataset\\tPlates\\n%s\\t0\\n' "${meta.id}" > ${prefix}_plates_mqc.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
