process NPX_PQTLSCAN {
    tag "${meta.id}: proteins ${first} to ${last}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7a05bf71ea09adc5ebf9f0c656c9b326c0f16ba8e4966914972e58313469a466/data' :
        'community.wave.seqera.io/library/regenie:4.1.2--5d361f9fcb2f85cf' }"

    input:
    tuple val(meta), path(pgen), path(pvar), path(psam), path(phenotypes), path(covariates), path(predictions), path(loco), path(proteins), val(first), val(last)

    output:
    tuple val(meta), path("*_kept.tsv.gz"), path("*_counts.tsv"), emit: results
    path "versions.yml"                                         , emit: versions, topic: versions

    script:
    def window = task.ext.window ?: 1000000
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    npx_pqtl_scan.sh ${pgen.baseName} ${phenotypes} ${covariates} ${predictions} ${proteins} ${first} ${last} ${window} ${task.cpus} ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        regenie: \$(regenie --version 2>&1 | sed -n '1{s/^v//;s/\\.gz\$//;p}')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '' | gzip > ${prefix}_${first}_kept.tsv.gz
    printf 'phenotype\\n' > ${prefix}_${first}_counts.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
