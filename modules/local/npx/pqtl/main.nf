process NPX_PQTL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/plink2_procps-ng_r-base_r-data.table_pruned:47fe4f709a3a1508' :
        'community.wave.seqera.io/library/plink2_procps-ng_r-base_r-data.table_pruned:6f8450e186a9fb31' }"

    input:
    tuple val(meta), path(kept, stageAs: 'kept/*'), path(counts, stageAs: 'counts/*'), path(pgen), path(pvar), path(psam), path(phenotypes), path(covariates), path(people), path(proteins)
    path consequences, stageAs: 'given/*'
    path published   , stageAs: 'published/*'

    output:
    tuple val(meta), path("${prefix}_pqtl_regions.tsv")              , emit: regions
    tuple val(meta), path("${prefix}_pqtl_causal_variants.tsv")      , emit: causal
    tuple val(meta), path("${prefix}_pqtl_proteins.tsv")             , emit: proteins
    tuple val(meta), path("${prefix}_pqtl_swaps.tsv")                , emit: swaps, optional: true
    tuple val(meta), path("${prefix}_pqtl_published.tsv")            , emit: published, optional: true
    tuple val(meta), path("${prefix}_pqtl_summary_statistics.tsv.gz"), emit: statistics
    tuple val(meta), path("${prefix}_pqtl.json")                     , emit: json
    path "versions.yml"                                              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    npx_pqtl.R \\
        --kept ${kept} \\
        --counts ${counts} \\
        --genotypes ${pgen.baseName} \\
        --phenotypes ${phenotypes} \\
        --covariates ${covariates} \\
        --people ${people} \\
        --proteins ${proteins} \\
        ${consequences ? "--consequences ${consequences}" : ''} \\
        ${published ? "--published ${published}" : ''} \\
        --cpus ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        plink2: \$(plink2 --version | sed 's/^PLINK v//; s/ .*//')
        susieR: \$(Rscript -e "cat(as.character(packageVersion('susieR')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    for name in regions causal_variants proteins swaps; do printf 'uniprot\\n' > ${prefix}_pqtl_\${name}.tsv; done
    echo '' | gzip > ${prefix}_pqtl_summary_statistics.tsv.gz
    echo '{}' > ${prefix}_pqtl.json
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
