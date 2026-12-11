/*
 * MR_SUMMARISE
 * ------------
 * Merges the per-exposure MR tables and the pair-level status rows into
 * gencorr_mr_results.tsv (bin/summarise_mr.py): schema check, no duplicated
 * (exposure, outcome, estimator), LDSC sampling correlation of each pair when
 * LDSC ran (overlap; [] otherwise), per-estimator Bonferroni / BH-FDR.
 */
process MR_SUMMARISE {
    tag "mr"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mauricioroza/gencorr-tools:1.0.0"

    input:
    path tables, stageAs: 'tables/*'
    path overlap     // optional: [] for none

    output:
    path "gencorr_mr_results.tsv", emit: results
    tuple val("${task.process}"), val('python'), eval("python3 -c 'import platform; print(platform.python_version())'"), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'")          , emit: versions_pandas, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def ov   = overlap ? "--overlap ${overlap}" : ''
    """
    summarise_mr.py --out gencorr_mr_results.tsv ${ov} ${args} ${tables}
    """

    stub:
    """
    touch gencorr_mr_results.tsv
    """
}
