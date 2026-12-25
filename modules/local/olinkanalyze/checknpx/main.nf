process OLINKANALYZE_CHECKNPX {
    tag "${meta.id}"
    label 'process_low'

    // OlinkAnalyze 5.0.0 or later is needed, conda-forge stops at 4.5.0
    // Tag 5.1.0, built from containers/olinkanalyze. The digest makes sure that it never changes
    container "docker.io/bhagesh/affinityproteomics-olinkanalyze@sha256:6c6fe835a98ddd95ea5a2e666e123cc52dcaf601830c43c0affb4c8f291eb980"

    input:
    tuple val(meta), path(npx)

    output:
    tuple val(meta), path("${prefix}_olinkanalyze.tsv"), emit: check
    path "versions.yml", emit: versions, topic: versions

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("OLINKANALYZE_CHECKNPX cannot run with conda, because conda-forge has no OlinkAnalyze 5.0.0 or later. Use Docker, Singularity, Apptainer or Podman.")
    }
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}"
    template 'checknpx.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}"
    """
    printf 'check\\tstatus\\tcount\\texamples\\n' > ${prefix}_olinkanalyze.tsv
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
