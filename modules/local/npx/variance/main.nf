process NPX_VARIANCE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), path(experiment)
    val traits

    output:
    tuple val(meta), path("${prefix}_variance.tsv"), emit: variance
    path "versions.yml"                            , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    npx_explore.R \\
        --experiment ${experiment} \\
        ${traits ? "--traits ${traits.join(' ')}" : ''} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        variancePartition: \$(Rscript -e "cat(as.character(packageVersion('variancePartition')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'feature_id\\n' > ${prefix}_variance.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
