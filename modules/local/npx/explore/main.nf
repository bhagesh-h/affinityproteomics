process NPX_EXPLORE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), path(npx)
    path samples  , stageAs: 'samples/*'
    path sample_qc, stageAs: 'sample_qc/*'
    val traits

    output:
    tuple val(meta), path("${prefix}_experiment.rds"), emit: experiment
    tuple val(meta), path("${prefix}_matrix.tsv")    , emit: matrix
    tuple val(meta), path("${prefix}_samples.tsv")   , emit: samples
    tuple val(meta), path("${prefix}_features.tsv")  , emit: features
    tuple val(meta), path("${prefix}_pca.tsv")       , emit: pca
    tuple val(meta), path("${prefix}_pca_traits.tsv"), emit: pca_traits
    tuple val(meta), path("${prefix}_variance.tsv")  , emit: variance
    path "versions.yml"                              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    npx_explore.R \\
        --npx ${npx} \\
        ${samples ? "--samples ${samples}" : ''} \\
        --sample_qc ${sample_qc} \\
        ${traits ? "--traits ${traits.join(' ')}" : ''} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        SummarizedExperiment: \$(Rscript -e "cat(as.character(packageVersion('SummarizedExperiment')))")
        variancePartition: \$(Rscript -e "cat(as.character(packageVersion('variancePartition')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_experiment.rds
    for name in matrix samples features pca pca_traits variance; do printf 'sample\\n' > ${prefix}_\${name}.tsv; done
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
