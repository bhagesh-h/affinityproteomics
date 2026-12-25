process NPX_MODULES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), path(experiment)

    output:
    tuple val(meta), path("${prefix}_modules.tsv")                          , emit: modules
    tuple val(meta), path("${prefix}_members.tsv")                          , emit: members
    tuple val(meta), path("${prefix}_module_scores.tsv")                    , emit: scores
    tuple val(meta), path("${prefix}_module_scores.parquet"), optional: true, emit: npx
    tuple val(meta), path("${prefix}_modules_note.txt")                     , emit: note
    path "versions.yml"                                                     , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_modules.R \\
        --experiment ${experiment} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        WGCNA: \$(Rscript -e "cat(as.character(packageVersion('WGCNA')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    for name in modules members module_scores; do printf 'module\\n' > ${prefix}_\${name}.tsv; done
    printf 'stub\\n' > ${prefix}_modules_note.txt
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
