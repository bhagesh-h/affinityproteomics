process NPX_ENRICHMENT {
    tag "${meta.id}: ${model.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), val(model), path(results)
    path gene_sets

    output:
    tuple val(meta), val(model), path("${prefix}_gene_sets.tsv")     , emit: gene_sets
    tuple val(meta), val(model), path("${prefix}_gene_set_notes.tsv"), emit: notes
    path "versions.yml"                                              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    npx_enrichment.R \\
        --results ${results} \\
        --gene_sets ${gene_sets} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        limma: \$(Rscript -e "cat(as.character(packageVersion('limma')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    printf 'contrast\\n' > ${prefix}_gene_sets.tsv
    printf 'contrast\\n' > ${prefix}_gene_set_notes.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
