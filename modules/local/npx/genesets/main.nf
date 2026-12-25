process NPX_GENESETS {
    tag "${gene_sets ? 'own file' : collections}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    path sources
    path gene_sets, stageAs: 'own/*'
    val collections

    output:
    path "*.gmt"        , emit: gmt
    path "gene_sets.tsv", emit: table
    path "versions.yml" , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    npx_genesets.py \\
        --sources ${sources} \\
        --collections '${collections}' \\
        ${gene_sets ? "--gene_sets ${gene_sets}" : ''} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'SET\\tstub\\tA\\n' > stub.gmt
    printf 'collection\\n' > gene_sets.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
