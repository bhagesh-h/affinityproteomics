process NPX_QCSUMMARY {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(assay_metrics), path(sample_metrics), path(identity), path(flags), path(vendor_default), path(samples)
    path rules

    output:
    tuple val(meta), path("${prefix}.parquet")           , emit: npx
    tuple val(meta), path("${prefix}_sample_qc.tsv")     , emit: samples
    tuple val(meta), path("${prefix}_assay_qc.tsv")      , emit: assays
    tuple val(meta), path("${prefix}_findings.tsv")      , emit: findings
    tuple val(meta), path("${prefix}_exclusions.tsv")    , emit: exclusions
    tuple val(meta), path("${prefix}_attrition.tsv")     , emit: attrition
    tuple val(meta), path("${prefix}_vendor_default.tsv"), emit: vendor_default
    tuple val(meta), path("${prefix}_*_mqc.tsv")         , emit: multiqc
    path "versions.yml"                                  , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def vendor = vendor_default ? "--vendor_default ${vendor_default}" : ''
    def sample_table = samples ? "--samples ${samples}" : ''
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_qc_summary.py \\
        --npx ${npx} \\
        ${sample_table} \\
        --flags ${flags} \\
        --assay_metrics ${assay_metrics} \\
        --sample_metrics ${sample_metrics} \\
        --identity ${identity} \\
        ${vendor} \\
        --rules ${rules} \\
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
    for table in sample_qc assay_qc findings exclusions attrition vendor_default; do printf 'dataset\\n' > ${prefix}_\$table.tsv; done
    printf 'Dataset\\tSamples passed\\n%s\\t0\\n' "${meta.id}" > ${prefix}_qc_summary_mqc.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
