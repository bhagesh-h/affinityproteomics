process NPX_HARMONISE {
    tag "${meta.id}: ${npx_file.name.tokenize('/').last()}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx_file, stageAs: 'given/*'), path(inspect)
    path platforms
    path synonyms
    path panel_annotation, stageAs: 'annotation/*'

    output:
    tuple val(meta), path("${prefix}.parquet")          , emit: npx
    tuple val(meta), path("${prefix}_harmonise_log.tsv"), emit: log
    path "versions.yml"                                 , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}_npx"
    def annotation = panel_annotation ? "--panel_annotation \"${panel_annotation}\"" : ''
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_harmonise.py \\
        --input "${npx_file}" \\
        --inspect ${inspect} \\
        --dataset ${meta.id} \\
        --quant_type ${meta.quant_type} \\
        --platform ${meta.platform} \\
        --platforms ${platforms} \\
        --synonyms ${synonyms} \\
        ${annotation} \\
        --prefix ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
        pyarrow: \$(python3 -c "import pyarrow; print(pyarrow.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}_npx"
    """
    touch ${prefix}.parquet
    printf 'dataset\\tfile\\tstep\\titem\\tcount\\tdetail\\trule\\n' > ${prefix}_harmonise_log.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
