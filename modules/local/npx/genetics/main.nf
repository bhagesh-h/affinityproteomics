process NPX_GENETICS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/plink2_procps-ng_r-base_r-coloc_pruned:208e613f2a1d9ee9' :
        'community.wave.seqera.io/library/plink2_procps-ng_r-base_r-coloc_pruned:14b8c773679195ab' }"

    input:
    tuple val(meta), path(proteins, stageAs: 'proteins/*'), path(outcome, stageAs: 'outcome/*'), path(observed, stageAs: 'observed/*'), path(linkage, stageAs: 'linkage/*')

    output:
    tuple val(meta), path("${prefix}_genetics.tsv"), emit: genetics
    path "versions.yml"                            , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // The first file names the format, the others lie next to it
    def panel = [linkage].flatten().find { file -> file.name ==~ /.*\.(pgen|bed|bgen|vcf|vcf\.gz|bcf)$/ }
    """
    # The proteins are tested side by side, so each process gets one thread
    export OPENBLAS_NUM_THREADS=1

    npx_genetics.R \\
        --proteins ${proteins} \\
        --protein_study ${meta.proteins} \\
        --protein_n ${meta.protein_n} \\
        ${meta.own ? '--own yes' : ''} \\
        --outcome ${outcome} \\
        --outcome_name ${meta.outcome} \\
        --outcome_type ${meta.outcome_type} \\
        --outcome_n ${meta.outcome_n} \\
        ${meta.case_fraction ? "--case_fraction ${meta.case_fraction}" : ''} \\
        --people ${meta.people} \\
        ${observed ? "--observed ${observed}" : ''} \\
        ${panel ? "--linkage ${panel}" : ''} \\
        --cpus ${task.cpus} \\
        --memory ${(task.memory.toMega() / (task.cpus + 1)) as int} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        coloc: \$(Rscript -e "cat(as.character(packageVersion('coloc')))")
        data.table: \$(Rscript -e "cat(as.character(packageVersion('data.table')))")
        plink2: \$(plink2 --version | sed 's/^PLINK v//; s/ .*//')
        susieR: \$(Rscript -e "cat(as.character(packageVersion('susieR')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'uniprot\\n' > ${prefix}_genetics.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
