process NPX_SIGNATURES {
    tag "CytoSig, PROGENy, CollecTRI"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-decoupler_bioconductor-progeny_procps-ng_r-arrow_pruned:55f1880500f68a26' :
        'community.wave.seqera.io/library/bioconductor-decoupler_bioconductor-progeny_procps-ng_r-arrow_pruned:ad91f3d65839fd55' }"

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
