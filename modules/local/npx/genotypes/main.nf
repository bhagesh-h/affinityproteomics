process NPX_GENOTYPES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/plink2_procps-ng_r-base_r-data.table_pruned:47fe4f709a3a1508' :
        'community.wave.seqera.io/library/plink2_procps-ng_r-base_r-data.table_pruned:6f8450e186a9fb31' }"

    input:
    tuple val(meta), path(people), path(covariates)
    path genotypes, stageAs: 'genotypes/*'

    output:
    tuple val(meta), path("${prefix}.pgen"), path("${prefix}.pvar"), path("${prefix}.psam")                  , emit: genotypes , optional: true
    tuple val(meta), path("${prefix}_model.pgen"), path("${prefix}_model.pvar"), path("${prefix}_model.psam"), emit: model     , optional: true
    tuple val(meta), path("${prefix}_covariates.tsv")                                                        , emit: covariates, optional: true
    tuple val(meta), path("${prefix}_genotypes.json")                                                        , emit: json
    path "versions.yml"                                                                                      , emit: versions  , topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    // The first file names the format, the others lie next to it
    def main_file = [genotypes].flatten().find { file -> file.name ==~ /.*\.(pgen|bed|bgen|vcf|vcf\.gz|bcf)$/ }
    """
    npx_genotypes.R \\
        --genotypes ${main_file} \\
        --people ${people} \\
        --covariates ${covariates} \\
        --cpus ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --prefix ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        plink2: \$(plink2 --version | sed 's/^PLINK v//; s/ .*//')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.pgen ${prefix}.pvar ${prefix}.psam ${prefix}_model.pgen ${prefix}_model.pvar ${prefix}_model.psam
    printf 'FID\\tIID\\n' > ${prefix}_covariates.tsv
    echo '{}' > ${prefix}_genotypes.json
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
