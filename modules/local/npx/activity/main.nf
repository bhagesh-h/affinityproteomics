process NPX_ACTIVITY {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-decoupler_bioconductor-progeny_procps-ng_r-arrow_pruned:55f1880500f68a26' :
        'community.wave.seqera.io/library/bioconductor-decoupler_bioconductor-progeny_procps-ng_r-arrow_pruned:ad91f3d65839fd55' }"

    input:
    tuple val(meta), path(matrix), path(features), path(samples), path(rna)
    path signatures, stageAs: 'given/*'

    output:
    tuple val(meta), path("${prefix}_activity_signatures.tsv"), emit: signatures
    tuple val(meta), path("${prefix}_activity_cytokines.tsv") , emit: cytokines
    tuple val(meta), path("${prefix}_activity.json")          , emit: json
    tuple val(meta), path("${prefix}_*_activity.tsv.gz")      , emit: activity, optional: true
    tuple val(meta), path("${prefix}_*.parquet")              , emit: npx, optional: true
    path "versions.yml"                                       , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_activity.R \\
        --matrix ${matrix} \\
        --features ${features} \\
        --samples ${samples} \\
        --rna ${rna} \\
        --signatures ${signatures} \\
        --analysis ${meta.id} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        decoupleR: \$(Rscript -e "cat(as.character(packageVersion('decoupleR')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{}' > ${prefix}_activity.json
    for name in signatures cytokines; do
        printf 'data\\n' > ${prefix}_activity_\${name}.tsv
    done
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
