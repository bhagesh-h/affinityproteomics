process NPX_CHECK {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(logs, stageAs: 'logs/*'), path(inspect, stageAs: 'inspect/*'), path(vendor_checks, stageAs: 'vendor/*')
    path samples, stageAs: 'given/*'
    path platforms
    path rules
    val id_match

    output:
    tuple val(meta), path("${prefix}.parquet")         , emit: npx
    tuple val(meta), path("${prefix}_check.tsv")       , emit: check
    tuple val(meta), path("${prefix}_completeness.tsv"), emit: completeness
    tuple val(meta), path("${prefix}_samples.tsv")     , emit: samples, optional: true
    tuple val(meta), path("${prefix}_sample_table_template.csv"), emit: template, optional: true
    tuple val(meta), path("${prefix}_status.json")     , emit: status
    tuple val(meta), path("${prefix}_*_mqc.tsv")       , emit: multiqc
    path "versions.yml"                                , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def vendor = vendor_checks ? '--vendor_check vendor/*' : ''
    def sample_table = samples ? "--samples \"${samples}\"" : ''
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_check.py \\
        --npx npx/* \\
        --logs logs/* \\
        --inspect inspect/* \\
        ${vendor} \\
        ${sample_table} \\
        --dataset ${meta.id} \\
        --product ${meta.product} \\
        --matrix ${meta.matrix} \\
        --platform ${meta.platform} \\
        --id_match ${id_match} \\
        --platforms ${platforms} \\
        --rules ${rules} \\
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
    printf 'dataset\\trule\\tseverity\\n' > ${prefix}_check.tsv
    printf 'sample_id\\tpanel\\n' > ${prefix}_completeness.tsv
    printf 'dataset\\tsample_id\\n' > ${prefix}_samples.tsv
    printf '{"dataset": "%s", "errors": [], "warnings": 0}\\n' "${meta.id}" > ${prefix}_status.json
    printf 'Dataset\\tSamples\\n%s\\t0\\n' "${meta.id}" > ${prefix}_overview_mqc.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
