process NPX_PHENOTYPES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), path(npx)
    path samples, stageAs: 'samples/*'
    path genotype_samples, stageAs: 'given/*'
    path positions

    output:
    tuple val(meta), path("${prefix}_phenotypes.tsv"), path("${prefix}_people_covariates.tsv"), path("${prefix}_people.tsv"), path("${prefix}_pqtl_input.tsv"), emit: phenotypes, optional: true
    tuple val(meta), path("${prefix}_phenotypes.json"), emit: json
    path "versions.yml"                               , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    npx_phenotypes.R \\
        --npx ${npx} \\
        --samples ${samples} \\
        ${genotype_samples ? "--genotype_samples ${genotype_samples}" : ''} \\
        --positions ${positions} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        arrow: \$(Rscript -e "cat(as.character(packageVersion('arrow')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'FID\\tIID\\tY1\\n' > ${prefix}_phenotypes.tsv
    for name in people_covariates people pqtl_input; do printf 'phenotype\\n' > ${prefix}_\${name}.tsv; done
    echo '{}' > ${prefix}_phenotypes.json
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
