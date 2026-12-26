process NPX_JOINT {
    tag "${meta.id}: ${model.name}, ${meta.data}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), val(model), path(protein_results, stageAs: 'protein/*'), path(protein_sets, stageAs: 'protein/*'), path(rna_results, stageAs: 'rna/*'), path(rna_sets, stageAs: 'rna/*')

    output:
    tuple val(meta), val(model), path("${prefix}_joint_sets.tsv") , emit: sets
    tuple val(meta), val(model), path("${prefix}_joint_genes.tsv"), emit: genes
    tuple val(meta), val(model), path("${prefix}_joint.json")     , emit: json
    path "versions.yml"                                           , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${meta.data}_${model.name}"
    """
    npx_joint.py \\
        --protein_results ${protein_results} \\
        --rna_results ${rna_results} \\
        ${protein_sets && rna_sets ? "--protein_sets ${protein_sets} --rna_sets ${rna_sets}" : ''} \\
        --analysis ${meta.id} \\
        --model ${model.name} \\
        --data ${meta.data} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.data}_${model.name}"
    """
    echo '{}' > ${prefix}_joint.json
    for name in sets genes; do
        printf 'analysis\\n' > ${prefix}_joint_\${name}.tsv
    done
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
