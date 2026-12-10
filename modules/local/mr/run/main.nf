/*
 * MR_RUN
 * ------
 * Two-sample Mendelian randomization of one exposure on each of its outcomes
 * (bin/run_mr.R, MendelianRandomization): allele alignment, Steiger, IVW,
 * MR-Egger, weighted median, weighted mode, contamination mixture. Options
 * (estimators, palindromes, Steiger filtering, MHC, seed) come from ext.args.
 *
 * meta         : the exposure's samplesheet meta (id, ancestry, n_cases, ...)
 * exposure     : the exposure's 'mr' export (<id>.mr.tsv)
 * clumped/log  : MR_CLUMP output for the exposure (log optional: [])
 * outcome_metas: list of the outcomes' metas, in the order of outcome_files
 * outcome_files: the outcomes' 'mr' exports, staged under outcomes/
 */
process MR_RUN {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mauricioroza/gencorr-mr:0.10.0-1.90b6.21"

    input:
    tuple val(meta), path(exposure), path(clumped), path(clump_log), val(outcome_metas), path(outcome_files, stageAs: 'outcomes/*')

    output:
    tuple val(meta), path("${meta.id}.mr_results.tsv")    , emit: results
    tuple val(meta), path("${meta.id}.mr_instruments.tsv"), emit: instruments
    tuple val("${task.process}"), val('r-base'), eval("Rscript -e 'cat(as.character(getRversion()))'"), emit: versions_r, topic: versions
    tuple val("${task.process}"), val('mendelianrandomization'), eval("Rscript -e 'cat(as.character(packageVersion(\"MendelianRandomization\")))'"), emit: versions_mendelianrandomization, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    // binary trait = case/control counts, a sample prevalence or effect_scale log_odds in the
    // samplesheet (marks the Steiger r2 as approximate). effect_scale (log_odds | linear) is the
    // model behind the file's BETA and sets the unit label; 'auto' = log_odds when binary.
    def files    = outcome_files instanceof List ? outcome_files : [ outcome_files ]
    def manifest = [ 'id\tfile\tbinary\teffect_scale' ] + [ outcome_metas, files ].transpose().collect { om, f ->
        "${om.id}\t${f}\t${((om.n_cases && om.n_controls) || om.samp_prev || om.effect_scale == 'log_odds') ? 'TRUE' : 'FALSE'}\t${om.effect_scale ?: 'auto'}"
    }
    def exp_binary = ((meta.n_cases && meta.n_controls) || meta.samp_prev || meta.effect_scale == 'log_odds') ? 'TRUE' : 'FALSE'
    """
    printf '%s\\n' ${manifest.collect { line -> "'${line}'" }.join(' ')} > ${meta.id}.outcomes.tsv
    run_mr.R \\
        --exposure ${meta.id} \\
        --exposure-file ${exposure} \\
        --exposure-binary ${exp_binary} \\
        --exposure-effect-scale ${meta.effect_scale ?: 'auto'} \\
        --clumped ${clumped} \\
        ${clump_log ? "--clump-log ${clump_log}" : ''} \\
        --outcomes ${meta.id}.outcomes.tsv \\
        --ancestry ${meta.ancestry ?: 'EUR'} \\
        --out ${meta.id} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    // the options are recorded so -stub runs can check them (tests/python/test_cli_options.py)
    """
    printf 'method\\testimator\\texposure\\toutcome\\tn_snps\\testimate\\tse\\tci_low\\tci_high\\tp\\tstatus\\textra\\n' > ${meta.id}.mr_results.tsv
    echo '${args}' > ${meta.id}.mr_instruments.tsv
    """
}
