process NPX_LOD {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(vendor_lod), path(vendor_status)
    val lod_method

    output:
    tuple val(meta), path("${prefix}.parquet")          , emit: npx
    tuple val(meta), path("${prefix}_detectability.tsv"), emit: detectability
    tuple val(meta), path("${prefix}_lod_sources.tsv")  , emit: sources
    tuple val(meta), path("${prefix}_*_mqc.tsv")        , emit: multiqc
    path "versions.yml"                                 , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def vendor = vendor_lod ? "--vendor_lod ${vendor_lod} --vendor_status ${vendor_status}" : ''
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_lod.py \\
        --npx ${npx} \\
        ${vendor} \\
        --lod_method ${lod_method} \\
        --dataset ${meta.id} \\
        --prefix ${prefix}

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
    printf 'dataset\\tfeature_id\\n' > ${prefix}_detectability.tsv
    printf 'dataset\\tsource\\n' > ${prefix}_lod_sources.tsv
    printf 'Dataset\\tSource\\n%s\\tnone\\n' "${meta.id}" > ${prefix}_lod_source_mqc.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
