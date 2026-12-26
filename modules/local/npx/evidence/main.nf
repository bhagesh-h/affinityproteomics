process NPX_EVIDENCE {
    tag "all outcomes"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(studies), val(models)
    path genetics, stageAs: 'genetics/*'
    path graded, stageAs: 'graded/*'
    path mediation, stageAs: 'mediation/*'
    path regions, stageAs: 'regions/*'
    path context

    output:
    path "causal_evidence.tsv"   , emit: evidence
    path "causal_assumptions.tsv", emit: assumptions
    path "strobe_mr.md"          , emit: checklist
    path "versions.yml"          , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    cat <<-'END_QUESTIONS' > questions.json
    ${groovy.json.JsonOutput.toJson([genetics: studies, models: models])}
    END_QUESTIONS

    npx_evidence.py \\
        --questions questions.json \\
        --genetics ${genetics} \\
        ${graded ? "--graded ${graded}" : ''} \\
        ${mediation ? "--mediation ${mediation}" : ''} \\
        ${regions ? "--regions ${regions}" : ''} \\
        ${context ? "--context ${context}" : ''} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'outcome\\n' > causal_evidence.tsv
    printf 'outcome\\n' > causal_assumptions.tsv
    printf '# Draft\\n' > strobe_mr.md
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
