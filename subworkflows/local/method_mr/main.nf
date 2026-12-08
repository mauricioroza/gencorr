/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    METHOD_MR - two-sample Mendelian randomization (docs/mr.md)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MR estimates the causal effect of an exposure on an outcome, so a pair is
    directional and the results go to their own table (mr/gencorr_mr_results.tsv,
    gencorr_common.MR_RESULT_COLUMNS), not the rg table.

      take:  ch_harmonized  [ meta, harmonized.tsv.gz ]      (traits of the pairs)
             ch_pairs       [ meta1, meta2 ]                 (same-ancestry pairs)
             ch_clump_ref   [ ancestry, ref_prefix, [ bed, bim, fam ] ]
             overlap        value channel: LDSC sampling-correlation matrix or []
             ch_status      TSV(s) of pair-level status rows (cross/multi ancestry)
             direction      'both' (each pair in both directions) or 'forward'
                            (trait1 -> trait2; in pair_mode target the target is
                            the exposure)
      emit:  results        path: gencorr_mr_results.tsv
             instruments    [ meta, <exposure>.mr_instruments.tsv ]

    Steps:
      EXPORT_MR_CLUMP  each exposure: SNP + P of variants below --mr_pval
      MR_CLUMP         each exposure: PLINK clumping with its ancestry's reference
      EXPORT_MR        each trait: BETA/SE (+ derived SE / standardized effects)
                       at the union of all instruments only, so MR_RUN reads
                       small files
      MR_RUN           each exposure against all its outcomes (run_mr.R)
      MR_SUMMARISE     one table
*/

include { EXPORT_SUMSTATS as EXPORT_MR_CLUMP } from '../../../modules/local/export_sumstats'
include { EXPORT_SUMSTATS as EXPORT_MR       } from '../../../modules/local/export_sumstats'
include { MR_CLUMP                           } from '../../../modules/local/mr/clump'
include { MR_RUN                             } from '../../../modules/local/mr/run'
include { MR_SUMMARISE                       } from '../../../modules/local/mr/summarise'
include { traitAncestry; mrOrderedPairs      } from '../utils_nfcore_gencorr_pipeline'

workflow METHOD_MR {

    take:
    ch_harmonized    // channel: [ meta, harmonized ]
    ch_pairs         // channel: [ meta1, meta2 ]  (same-ancestry pairs only)
    ch_clump_ref     // channel: [ ancestry, ref_prefix, [ ref files ] ], one per ancestry
    overlap          // value channel: sampling-correlation matrix, or []
    ch_status        // channel: path(s) with pair-level status rows (may be empty)
    direction        // val: 'both' | 'forward'

    main:
    // [ exposure_meta, outcome_meta ]
    def ch_ordered = ch_pairs.flatMap { m1, m2 -> mrOrderedPairs(m1, m2, direction as String) }

    // ---- instruments of each exposure
    def ch_exposure_ids = ch_ordered.map { e, _o -> e.id }.unique().collect().map { ids -> [ ids ] }
    def ch_exposures = ch_harmonized
        .combine ( ch_exposure_ids )
        .filter  { meta, _f, ids -> meta.id in ids }
        .map     { meta, f, _ids -> [ meta, f ] }

    EXPORT_MR_CLUMP ( ch_exposures, 'mr_clump', [] )

    def ch_clump_in = EXPORT_MR_CLUMP.out.sumstats
        .map     { meta, f -> [ traitAncestry(meta), meta, f ] }
        .combine ( ch_clump_ref, by: 0 )
        .map     { _anc, meta, f, prefix, files -> [ meta, f, prefix, files ] }
    MR_CLUMP ( ch_clump_in )

    // ---- effect sizes of every trait at the union of all instruments
    def ch_union = MR_CLUMP.out.clumped
        .map { _meta, clumped, _log -> clumpedIds(clumped).join('\n') + '\n' }
        .collectFile( name: 'mr_instruments.snplist', seed: 'SNP\n', sort: true )
    EXPORT_MR ( ch_harmonized, 'mr', ch_union.first() )

    // ---- MR: one task per exposure with all its outcomes
    def ch_mr_files = EXPORT_MR.out.sumstats
        .map { meta, f -> [ meta.id, f ] }
        .collect( flat: false )
        .map { list -> [ list.collectEntries { id, f -> [ (id): f ] } ] }   // one item: [ id -> file ]

    def ch_run_in = ch_ordered
        .map        { e, o -> [ e.id, e, o ] }
        .groupTuple ( by: 0 )                                                 // [ eid, [ e.. ], [ o.. ] ]
        .map        { eid, es, os -> [ eid, es[0], os.sort { a, b -> a.id <=> b.id } ] }
        .join       ( MR_CLUMP.out.clumped.map { meta, clumped, log -> [ meta.id, clumped, log ] } )
        .combine    ( ch_mr_files )
        .map        { eid, e, os, clumped, log, files ->
            [ e, files[eid], clumped, log, os, os.collect { o -> files[o.id] } ]
        }
    MR_RUN ( ch_run_in )

    MR_SUMMARISE (
        MR_RUN.out.results.map { _meta, f -> f }.mix( ch_status ).collect( sort: { a, b -> a.name <=> b.name } ),
        overlap
    )

    emit:
    results     = MR_SUMMARISE.out.results   // path: gencorr_mr_results.tsv
    instruments = MR_RUN.out.instruments     // [ meta, <exposure>.mr_instruments.tsv ]
}

// SNP IDs (3rd column) of a PLINK .clumped file; [] for an empty file
def clumpedIds(clumped) {
    return clumped.readLines()
        .collect { line -> line.trim().split(/\s+/) }
        .findAll { fields -> fields.size() > 3 && fields[2] != 'SNP' }
        .collect { fields -> fields[2] }
}
