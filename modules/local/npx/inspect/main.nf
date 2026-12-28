process NPX_INSPECT {
    tag "${meta.id}: ${npx_file.name.tokenize('/').last()}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:95060477809f3793' :
        'community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned:64c6158479377b6a' }"

    input:
    tuple val(meta), path(npx_file, stageAs: 'given/*')

    output:
    tuple val(meta), path("${prefix}_inspect.json"), emit: json
    path "versions.yml"                            , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}

    npx_inspect.py --input "${npx_file}" --output ${prefix}_inspect.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c "import platform; print(platform.python_version())")
        pandas: \$(python3 -c "import pandas; print(pandas.__version__)")
        pyarrow: \$(python3 -c "import pyarrow; print(pyarrow.__version__)")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.file_index}"
    """
    printf '{"file": "%s", "layout": "long", "metadata": {}, "notes": []}\\n' "${npx_file.name.tokenize('/').last()}" > ${prefix}_inspect.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
