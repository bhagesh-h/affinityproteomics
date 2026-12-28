process NPX_CONTEXT {
    tag "${annotation ? 'own file' : 'download'}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    path features, stageAs: 'features/*'
    path sources
    path annotation, stageAs: 'given/*'

    output:
    path "protein_context.tsv"        , emit: context
    path "protein_links.tsv"          , emit: links
    path "protein_context_sources.tsv", emit: sources
    path "disease_atlas.tsv"          , emit: diseases, optional: true
    path "versions.yml"               , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    npx_context.py \\
        --features ${features} \\
        --sources ${sources} \\
        ${annotation ? "--annotation ${annotation}" : ''} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    for name in protein_context protein_links protein_context_sources; do printf 'uniprot\\n' > \${name}.tsv; done
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
