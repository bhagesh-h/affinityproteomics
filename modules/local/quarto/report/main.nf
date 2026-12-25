process QUARTO_REPORT {
    tag "report"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/quarto_r-base_r-dt_r-ggplot2_pruned:60e9bdd5b6f7cd4c' :
        'community.wave.seqera.io/library/quarto_r-base_r-dt_r-ggplot2_pruned:4bc06e319cdf2e12' }"

    input:
    path notebook
    path tables, stageAs: 'tables/*'

    output:
    path "study_report.html", emit: html
    path "versions.yml"     , emit: versions, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    export HOME=\$PWD XDG_CACHE_HOME=\$PWD/.cache
    # A container does not run the activation scripts of conda, and Quarto needs their settings
    for name in deno quarto; do
        file=\$(dirname \$(command -v quarto))/../etc/conda/activate.d/\$name.sh
        if [ -f "\$file" ]; then . "\$file"; fi
    done

    # The notebook is copied, because Quarto writes next to it
    cp -L ${notebook} study_report.qmd
    quarto render study_report.qmd ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        ggplot2: \$(Rscript -e "cat(as.character(packageVersion('ggplot2')))")
    END_VERSIONS
    """

    stub:
    """
    touch study_report.html
    printf '"%s":\\n    stub: stub\\n' "${task.process}" > versions.yml
    """
}
