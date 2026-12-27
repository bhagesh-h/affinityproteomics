process NPX_GENETICS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/procps-ng_r-base_r-coloc_r-data.table_r-jsonlite:2ae4f3cabe2e39d7' :
        'community.wave.seqera.io/library/procps-ng_r-base_r-coloc_r-data.table_r-jsonlite:7d8e394154fdd461' }"

    input:
    tuple val(meta), path(proteins, stageAs: 'proteins/*'), path(outcome, stageAs: 'outcome/*'), path(observed, stageAs: 'observed/*')

    output:
    tuple val(meta), path("${prefix}_genetics.tsv"), emit: genetics
    path "versions.yml"                            , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    npx_genetics.R \\
        --proteins ${proteins} \\
        --protein_study ${meta.proteins} \\
        --protein_n ${meta.protein_n} \\
        ${meta.own ? '--own yes' : ''} \\
        --outcome ${outcome} \\
        --outcome_name ${meta.outcome} \\
        --outcome_type ${meta.outcome_type} \\
        --outcome_n ${meta.outcome_n} \\
        ${meta.case_fraction ? "--case_fraction ${meta.case_fraction}" : ''} \\
        --people ${meta.people} \\
        ${observed ? "--observed ${observed}" : ''} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        coloc: \$(Rscript -e "cat(as.character(packageVersion('coloc')))")
        data.table: \$(Rscript -e "cat(as.character(packageVersion('data.table')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'uniprot\\n' > ${prefix}_genetics.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
