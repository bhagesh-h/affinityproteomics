process OLINKANALYZE_BRIDGE {
    tag "${meta.id}"
    label 'process_low'

    // OlinkAnalyze 5.0.0 or later is needed, conda-forge stops at 4.5.0
    // Tag 5.1.0, built from containers/olinkanalyze. The digest makes sure that it never changes
    container "docker.io/bhagesh/affinityproteomics-olinkanalyze@sha256:6c6fe835a98ddd95ea5a2e666e123cc52dcaf601830c43c0affb4c8f291eb980"

    input:
    tuple val(meta), path(npx, stageAs: 'npx/*'), path(plan), path(bridges)
    val datasets // JSON list with id, product, matrix and quant_type of each dataset

    output:
    tuple val(meta), path("${prefix}_bridge_shifts.parquet"), emit: shifts
    path "versions.yml", emit: versions, topic: versions

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("OLINKANALYZE_BRIDGE cannot run with conda, because conda-forge has no OlinkAnalyze 5.0.0 or later. Use Docker, Singularity, Apptainer or Podman.")
    }
    prefix = task.ext.prefix ?: "${meta.id}"
    products = datasets
    template 'bridge.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_bridge_shifts.parquet
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
