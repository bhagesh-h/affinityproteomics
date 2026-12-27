process NPX_MEDIATION {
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
    tuple val(meta), val(model), path("${prefix}_mediation.json"), emit: json
    tuple val(meta), val(model), path("${prefix}_mediation.tsv") , emit: mediation
    path "versions.yml"                                          , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    cat <<-'END_MODEL' > model.json
    ${groovy.json.JsonOutput.toJson(model)}
    END_MODEL

    npx_mediation.R \\
        --npx ${npx} \\
        --samples ${samples} \\
        --model model.json \\
        --analysis ${meta.id} \\
        ${meta.groups ? '--groups yes' : ''} \\
        --cpus ${task.cpus} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        arrow: \$(Rscript -e "cat(as.character(packageVersion('arrow')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    echo '{}' > ${prefix}_mediation.json
    printf 'model\\n' > ${prefix}_mediation.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
