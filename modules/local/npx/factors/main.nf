process NPX_FACTORS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-mixomics_bioconductor-mofa2_mofapy2_procps-ng_pruned:95da23ade1908bc4' :
        'community.wave.seqera.io/library/bioconductor-mixomics_bioconductor-mofa2_mofapy2_procps-ng_pruned:20e9aeca1b67a567' }"

    input:
    tuple val(meta), path(blocks), path(samples), val(traits)

    output:
    tuple val(meta), path("${prefix}_patterns.tsv")         , emit: patterns
    tuple val(meta), path("${prefix}_pattern_variance.tsv") , emit: variance
    tuple val(meta), path("${prefix}_pattern_features.tsv") , emit: features
    tuple val(meta), path("${prefix}_pattern_traits.tsv")   , emit: traits
    tuple val(meta), path("${prefix}_patterns.json")        , emit: json
    path "versions.yml"                                     , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MPLCONFIGDIR=. NUMBA_CACHE_DIR=.

    npx_factors.R \\
        --blocks ${blocks} \\
        --samples ${samples} \\
        ${traits ? "--traits ${traits.join(',')}" : ''} \\
        --analysis ${meta.id} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        MOFA2: \$(Rscript -e "cat(as.character(packageVersion('MOFA2')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{}' > ${prefix}_patterns.json
    for name in patterns pattern_variance pattern_features pattern_traits; do
        printf 'pattern\\n' > ${prefix}_\${name}.tsv
    done
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
