process NPX_CLOCKS {
    tag "${clocks}"
    label 'process_single'

    // This image has the weights (containers/agingclocks), which Wave cannot add. Without it they are downloaded
    conda "${moduleDir}/environment.yml"
    container "docker.io/bhagesh/affinityproteomics-agingclocks@sha256:4e1dbb53998b9e4280b9fa3c919b2865250149b7c16cfb4de0889a3d2d9d8e3c"

    input:
    path sources
    val clocks

    output:
    path "aging_clocks.tsv"        , emit: weights
    path "aging_clocks_sources.tsv", emit: table
    path "versions.yml"            , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    npx_clocks.py \\
        --sources ${sources} \\
        --clocks '${clocks}' \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'score\\n' > aging_clocks.tsv
    printf 'clock\\n' > aging_clocks_sources.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
