process NPX_ASSOCIATION {
    tag "${meta.id}: ${model.name}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), val(model)
    path samples   , stageAs: 'samples/*'
    path sample_qc , stageAs: 'sample_qc/*'
    path assay_qc  , stageAs: 'assay_qc/*'

    output:
    tuple val(meta), val(model), path("${prefix}_results.tsv")   , emit: results
    tuple val(meta), val(model), path("${prefix}_model.json")    , emit: model
    tuple val(meta), val(model), path("${prefix}_design.tsv")    , emit: design
    tuple val(meta), val(model), path("${prefix}_context.tsv")   , emit: context
    tuple val(meta), val(model), path("${prefix}_robustness.tsv"), emit: robustness
    tuple val(meta), val(model), path("${prefix}_untested.tsv")  , emit: untested
    tuple val(meta), val(model), path("${prefix}_values.tsv")    , emit: values
    tuple val(meta), val(model), path("${prefix}_noise.tsv")     , emit: noise
    path "versions.yml"                                          , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    cat <<-'END_MODEL' > model.json
    ${groovy.json.JsonOutput.toJson(model)}
    END_MODEL

    npx_association.R \\
        --npx ${npx} \\
        --samples ${samples} \\
        --sample_qc ${sample_qc} \\
        --assay_qc ${assay_qc} \\
        --model model.json \\
        --analysis ${meta.id} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        limma: \$(Rscript -e "cat(as.character(packageVersion('limma')))")
        variancePartition: \$(Rscript -e "cat(as.character(packageVersion('variancePartition')))")
        lmerTest: \$(Rscript -e "cat(as.character(packageVersion('lmerTest')))")
        survival: \$(Rscript -e "cat(as.character(packageVersion('survival')))")
        metafor: \$(Rscript -e "cat(as.character(packageVersion('metafor')))")
        ashr: \$(Rscript -e "cat(as.character(packageVersion('ashr')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    for name in results design context robustness untested values noise; do printf 'model\\n' > ${prefix}_\${name}.tsv; done
    printf '{"status": "skipped"}\\n' > ${prefix}_model.json
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
