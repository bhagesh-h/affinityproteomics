process NPX_CLASSIFY {
    tag "${meta.id}: ${model.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-mixomics_bioconductor-mofa2_mofapy2_procps-ng_pruned:95da23ade1908bc4' :
        'community.wave.seqera.io/library/bioconductor-mixomics_bioconductor-mofa2_mofapy2_procps-ng_pruned:20e9aeca1b67a567' }"

    input:
    tuple val(meta), path(blocks), path(samples), val(model)

    output:
    tuple val(meta), val(model), path("${prefix}_omics_performance.tsv"), emit: performance
    tuple val(meta), val(model), path("${prefix}_omics_features.tsv")   , emit: features
    tuple val(meta), val(model), path("${prefix}_omics_groups.json")    , emit: json
    path "versions.yml"                                                 , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    cat <<-'END_MODEL' > model.json
    ${groovy.json.JsonOutput.toJson(model)}
    END_MODEL

    npx_classify.R \\
        --blocks ${blocks} \\
        --samples ${samples} \\
        --model model.json \\
        --analysis ${meta.id} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        mixOmics: \$(Rscript -e "cat(as.character(packageVersion('mixOmics')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${model.name}"
    """
    echo '{}' > ${prefix}_omics_groups.json
    printf 'uses\\n' > ${prefix}_omics_performance.tsv
    printf 'data\\n' > ${prefix}_omics_features.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
