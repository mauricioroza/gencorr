/*
 * MR_CLUMP
 * --------
 * Independent instruments for one exposure: PLINK 1.9 clumping of the variants
 * below the instrument threshold against the LD reference of the trait's
 * ancestry:
 *     plink --bfile <ref> --clump <candidates> --clump-p1 .. --clump-p2 ..
 *           --clump-r2 .. --clump-kb ..       (values from ext.args)
 *
 * candidates: export_sumstats.py format 'mr_clump' (SNP, P), already restricted
 *             to P < --mr_pval.
 * Outputs <id>.clumped (PLINK .clumped; empty when no variant is below the
 * threshold or none is in the reference) and <id>.clump.log (PLINK's log: it
 * lists index variants missing from the reference, counted by run_mr.R).
 */
process MR_CLUMP {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21"

    input:
    tuple val(meta), path(candidates), val(ref_prefix), path(ref_files)

    output:
    tuple val(meta), path("${meta.id}.clumped"), path("${meta.id}.clump.log"), emit: clumped
    tuple val("${task.process}"), val('plink'), eval("plink --version | sed -E 's/^PLINK v([^ ]+).*/\\1/'"), emit: versions_plink, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    if [ "\$(grep -c . ${candidates})" -le 1 ]; then
        echo "no instrument candidates for ${meta.id}" > ${meta.id}.clump.log
        touch ${meta.id}.clumped
    else
        plink --bfile ${ref_prefix} \\
            --clump ${candidates} \\
            --clump-snp-field SNP \\
            --clump-field P \\
            ${args} \\
            --threads ${task.cpus} \\
            --memory ${(task.memory.toMega() * 0.9) as long} \\
            --out ${meta.id}.clump
        # PLINK writes no .clumped file when no index variant is in the reference
        if [ -f ${meta.id}.clump.clumped ]; then mv ${meta.id}.clump.clumped ${meta.id}.clumped; else touch ${meta.id}.clumped; fi
    fi
    """

    stub:
    def args = task.ext.args ?: ''
    """
    touch ${meta.id}.clumped
    echo '${args}' > ${meta.id}.clump.log
    """
}
