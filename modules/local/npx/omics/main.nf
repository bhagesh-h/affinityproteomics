process NPX_OMICS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-mixomics_bioconductor-mofa2_mofapy2_procps-ng_pruned:95da23ade1908bc4' :
        'community.wave.seqera.io/library/bioconductor-mixomics_bioconductor-mofa2_mofapy2_procps-ng_pruned:20e9aeca1b67a567' }"

    input:
    tuple val(meta), path(matrix), path(features), path(samples), path(tables, stageAs: 'omics/*'), val(blocks)

    output:
    tuple val(meta), path("${prefix}_omics_people.tsv")              , emit: people
    tuple val(meta), path("${prefix}_omics_pairs.tsv")               , emit: pairs
    tuple val(meta), path("${prefix}_omics_swaps.tsv")               , emit: swaps
    tuple val(meta), path("${prefix}_omics.json")                    , emit: json
    tuple val(meta), path("${prefix}_block_*.tsv.gz"), path(samples), emit: blocks, optional: true
    tuple val(meta), path("rna_*.tsv.gz")                            , emit: rna, optional: true
    path "versions.yml"                                              , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    cat <<-'END_BLOCKS' > blocks.json
    ${groovy.json.JsonOutput.toJson(blocks)}
    END_BLOCKS

    npx_omics.R \\
        --matrix ${matrix} \\
        --features ${features} \\
        --samples ${samples} \\
        --blocks blocks.json \\
        --folder omics \\
        --analysis ${meta.id} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e "cat(as.character(getRversion()))")
        jsonlite: \$(Rscript -e "cat(as.character(packageVersion('jsonlite')))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{}' > ${prefix}_omics.json
    for name in people pairs swaps; do
        printf 'data\\n' > ${prefix}_omics_\${name}.tsv
    done
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
