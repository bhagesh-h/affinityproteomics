process NPX_COMPARE {
    tag "all models"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    path results, stageAs: 'results/*'
    path samples, stageAs: 'samples/*'
    val traits
    path links
    path profiles, stageAs: 'profiles?/*'

    output:
    path "model_comparison.tsv", emit: models
    path "trait_links.tsv"     , emit: traits
    path "binding_pairs.tsv"   , emit: pairs
    path "disease_*.tsv"       , emit: profiles, optional: true
    path "versions.yml"        , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    npx_compare.py \\
        --results ${results} \\
        ${samples ? "--samples ${samples}" : ''} \\
        ${traits ? "--traits ${traits.join(' ')}" : ''} \\
        ${links ? "--links ${links}" : ''} \\
        ${profiles ? "--profiles ${profiles}" : ''} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'model_1\\n' > model_comparison.tsv
    printf 'trait_1\\n' > trait_links.tsv
    printf 'protein_1\\n' > binding_pairs.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
