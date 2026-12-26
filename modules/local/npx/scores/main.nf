process NPX_SCORES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(matrix), path(features), path(samples), path(gene_sets, stageAs: 'results/*')
    path chosen     , stageAs: 'chosen/*'
    path collections, stageAs: 'collections/*'
    path models     , stageAs: 'models/?/*'

    output:
    tuple val(meta), path("${prefix}_scored_sets.tsv")               , emit: sets
    tuple val(meta), path("${prefix}_scores.tsv")                    , emit: scores
    tuple val(meta), path("${prefix}_scores.parquet"), optional: true, emit: npx
    path "versions.yml"                                              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    npx_scores.py \\
        --matrix ${matrix} \\
        --features ${features} \\
        --samples ${samples} \\
        ${chosen ? "--chosen ${chosen}" : ''} \\
        ${collections ? "--collections ${collections}" : ''} \\
        ${gene_sets ? "--gene_sets ${gene_sets}" : ''} \\
        ${models ? "--models ${models} --platform ${meta.platform ?: 'olink'} --product '${meta.product ?: ''}'" : ''} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'set\\n' > ${prefix}_scored_sets.tsv
    printf 'sample\\n' > ${prefix}_scores.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
