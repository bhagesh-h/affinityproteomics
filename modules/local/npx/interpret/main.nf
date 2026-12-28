process NPX_INTERPRET {
    tag "${meta.id}: ${model.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), val(model), path(results), path(model_json), path(design), path(context), path(robustness), path(gene_sets, stageAs: 'sets/*')
    path assay_qc, stageAs: 'assay_qc/*'
    path bridge_quality, stageAs: 'bridge/*'
    path rules
    path replication, stageAs: 'given/*'

    output:
    tuple val(meta), val(model), path("${prefix}_graded.tsv")  , emit: graded
    tuple val(meta), val(model), path("${prefix}_summary.json"), emit: json
    tuple val(meta), val(model), path("${prefix}_summary.md")  , emit: markdown
    path "versions.yml"                                        , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    npx_interpret.py \\
        --results ${results} \\
        --model ${model_json} \\
        --design ${design} \\
        --context ${context} \\
        --robustness ${robustness} \\
        --rules ${rules} \\
        ${replication ? "--replication ${replication}" : ''} \\
        ${gene_sets ? "--gene_sets ${gene_sets}" : ''} \\
        ${assay_qc ? "--assay_qc ${assay_qc}" : ''} \\
        ${bridge_quality ? "--bridge_quality ${bridge_quality}" : ''} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    printf 'contrast\\n' > ${prefix}_graded.tsv
    printf '{}\\n' > ${prefix}_summary.json
    touch ${prefix}_summary.md
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
