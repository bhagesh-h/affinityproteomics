process NPX_SIGNATURES {
    tag "CytoSig, PROGENy, CollecTRI"
    label 'process_single'

    // This image has CytoSig and CollecTRI (containers/signatures), which Wave cannot add. Without it they are downloaded
    conda "${moduleDir}/environment.yml"
    container "docker.io/bhagesh/affinityproteomics-signatures@sha256:8bb86dfc7a97c185b8dfd4d88d51462b2287be26718ad5238144acc18c2cdd65"

    input:
    path sources

    output:
    path "activity_signatures.tsv.gz", emit: signatures
    path "activity_sources.tsv"      , emit: table
    path "versions.yml"              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    npx_signatures.R \\
        --sources ${sources} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        progeny: \$(Rscript -e "cat(as.character(packageVersion('progeny')))")
    END_VERSIONS
    """

    stub:
    """
    printf 'type\\tsignature\\tprotein\\tgene\\tweight\\n' | gzip -n > activity_signatures.tsv.gz
    printf 'type\\n' > activity_sources.tsv
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
