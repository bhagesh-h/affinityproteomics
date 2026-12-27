process NPX_PREDICTION {
    tag "${meta.id}: ${model.name}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:1667754d5c8ea0c1' :
        'community.wave.seqera.io/library/bioconductor-limma_bioconductor-summarizedexperiment_bioconductor-variancepartition_r-wgcna_pruned:4c387e1780b34d99' }"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), val(model)
    path samples, stageAs: 'samples/*'

    output:
    tuple val(meta), val(model), path("${prefix}_prediction.json") , emit: json
    tuple val(meta), val(model), path("${prefix}_performance.tsv") , emit: performance
    tuple val(meta), val(model), path("${prefix}_calibration.tsv") , emit: calibration
    tuple val(meta), val(model), path("${prefix}_decisions.tsv")   , emit: decisions
    tuple val(meta), val(model), path("${prefix}_subgroups.tsv")   , emit: subgroups
    tuple val(meta), val(model), path("${prefix}_proteins.tsv")    , emit: proteins
    tuple val(meta), val(model), path("${prefix}_panels.tsv")      , emit: panels
    tuple val(meta), val(model), path("${prefix}_small_panel.tsv") , emit: small_panel
    tuple val(meta), val(model), path("${prefix}_people.tsv")      , emit: people
    tuple val(meta), val(model), path("${prefix}_final.tsv")       , emit: final_model
    tuple val(meta), val(model), path("${prefix}_score_model.tsv") , emit: score_model, optional: true
    tuple val(meta), val(model), path("${prefix}_tripod_ai.md")    , emit: checklist, optional: true
    path "versions.yml"                                            , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    cat <<-'END_MODEL' > model.json
    ${groovy.json.JsonOutput.toJson(model)}
    END_MODEL

    npx_prediction.R \\
        --npx ${npx} \\
        --samples ${samples} \\
        --model model.json \\
        --analysis ${meta.id} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        glmnet: \$(Rscript -e "cat(as.character(packageVersion('glmnet')))")
        survival: \$(Rscript -e "cat(as.character(packageVersion('survival')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    echo '{}' > ${prefix}_prediction.json
    for name in performance calibration decisions subgroups proteins panels small_panel people final; do
        printf 'model\\n' > ${prefix}_\${name}.tsv
    done
    printf '# Draft\\n' > ${prefix}_tripod_ai.md
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
