process NPX_MASSSPEC {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-limpa_procps-ng_r-arrow_r-base_pruned:86251ee48c2afc69' :
        'community.wave.seqera.io/library/bioconductor-limpa_procps-ng_r-arrow_r-base_pruned:a0e77d0d53659570' }"

    input:
    tuple val(meta), path(peptides, stageAs: 'given/*')

    output:
    tuple val(meta), path("${prefix}.parquet"), emit: proteins
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}_proteins"
    """
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

    npx_massspec.R \\
        --input ${peptides} \\
        --cpus ${task.cpus} \\
        --output ${prefix}.parquet

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(format(getRversion()))')
        limpa: \$(Rscript -e 'cat(format(packageVersion("limpa")))')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}_proteins"
    """
    touch ${prefix}.parquet
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
