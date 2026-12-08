/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    GENCORR - main workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    1. HARMONIZE_SUMSTATS  every trait -> one harmonized format (+ QC report)
    2. METHOD_<X>          each selected method, all on the same harmonized
                           files and the same trait pairs
    3. MERGE_RESULTS       all methods -> results/gencorr_results.tsv
                           (one standard table, see docs/output.md)

    Adding a method = a subworkflow with the METHOD_* interface + one block
    below + an entry in methodRegistry() (docs/extending.md).
*/

include { GWASCATALOG_FETCH           } from '../modules/local/gwascatalog/fetch'
include { HARMONIZE_SUMSTATS          } from '../modules/local/harmonize_sumstats'
include { MERGE_RESULTS as MERGE_ALL  } from '../modules/local/merge_results'
include { METHOD_LDSC                 } from '../subworkflows/local/method_ldsc'
include { METHOD_LAVA                 } from '../subworkflows/local/method_lava'
include { METHOD_SUMHER               } from '../subworkflows/local/method_sumher'
include { METHOD_POPCORN              } from '../subworkflows/local/method_popcorn'
include { METHOD_MR                   } from '../subworkflows/local/method_mr'
include { softwareVersionsToYAML      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { traitAncestry; ancestryParam; ancestrySetting; supportedAncestries; isMultiAncestryPair; methodRegistry;
          popcornScoreSources; readPopcornCfiles; mrOrderedPairs } from '../subworkflows/local/utils_nfcore_gencorr_pipeline'

workflow GENCORR {

    take:
    ch_samplesheet   // channel: [ meta, sumstats ]
    ch_pairs         // channel: [ meta1, meta2 ]
    outdir

    main:
    def methods     = params.methods.tokenize(',').collect { m -> m.trim() }
    def ch_versions = channel.empty()
    def ch_results  = channel.empty()
    def ch_overlap  = channel.value([])     // LAVA sample overlap: none unless set below

    //
    // 1. Harmonize all summary statistics
    //
    //    Traits whose IDs are not rsIDs get them from the rsID map for their
    //    build (samplesheet column 'build', default GRCh37). No liftover: every
    //    method matches variants by rsID and uses its reference's positions.
    def rsid_maps = [
        GRCh37: params.rsid_map_grch37 ? file(params.rsid_map_grch37, checkIfExists: true) : [],
        GRCh38: params.rsid_map_grch38 ? file(params.rsid_map_grch38, checkIfExists: true) : [],
    ]
    //
    //    Samplesheet rows with a GWAS Catalog accession (meta.gwas_catalog) are
    //    downloaded first: the study's harmonised file, checked against the
    //    Catalog's md5, plus a JSON with its provenance and sample size.
    //    Harmonised GWAS Catalog files carry rsIDs, so no rsID map is needed.
    def ch_sources = ch_samplesheet.branch { meta, _sumstats ->
        catalog: meta.gwas_catalog
        files:   true
    }
    GWASCATALOG_FETCH ( ch_sources.catalog.map { meta, _sumstats -> meta } )
    def ch_harmonize_in = ch_sources.files
        .map { meta, sumstats -> [ meta, sumstats, rsid_maps[meta.build ?: 'GRCh37'], [] ] }
        .mix( GWASCATALOG_FETCH.out.sumstats.map { meta, sumstats, info -> [ meta, sumstats, [], info ] } )
    HARMONIZE_SUMSTATS ( ch_harmonize_in )
    def ch_harmonized = HARMONIZE_SUMSTATS.out.sumstats

    //
    // Ancestry (samplesheet column, default EUR): LDSC, LAVA and SumHer assume both
    // traits come from one population, so they get same-ancestry pairs, each with
    // its ancestry's references. Cross-ancestry pairs go to Popcorn; each method
    // reports the pairs it does not take with a status row (see below).
    //
    def ch_pairs_split = ch_pairs.branch { m1, m2 ->
        multi: isMultiAncestryPair(m1, m2)          // multi-ancestry meta-analysis: no method
        same:  traitAncestry(m1) == traitAncestry(m2)
        cross: true
    }
    def ch_same_pairs  = ch_pairs_split.same
    def ch_cross_pairs = ch_pairs_split.cross
    // Methods that cannot estimate a pair get one row with a status saying why:
    //   same-ancestry methods (ldsc, lava, sumher) on cross-ancestry pairs -> cross_ancestry
    //   cross-ancestry methods (popcorn) on same-ancestry pairs             -> same_ancestry
    //   every method on pairs with an ancestry MULTI trait                 -> multi_ancestry
    // Each method gets only the traits of the pairs it takes (traitsInPairs), so
    // no trait is exported or munged for a method that will not use it.
    // MR (results: 'mr') writes its own table, so its status rows are made in 2e.
    def rg_methods    = methods.findAll { m -> methodRegistry()[m].results != 'mr' }
    def same_methods  = rg_methods.findAll { m -> !methodRegistry()[m].cross_ancestry }
    def cross_methods = rg_methods.findAll { m ->  methodRegistry()[m].cross_ancestry }
    ch_results = ch_results.mix(
        ch_cross_pairs.flatMap { m1, m2 -> same_methods.collect  { m -> notEstimatedRow(m, m1, m2, 'cross_ancestry') } }
            .mix( ch_same_pairs.flatMap { m1, m2 -> cross_methods.collect { m -> notEstimatedRow(m, m1, m2, 'same_ancestry') } } )
            .mix( ch_pairs_split.multi.flatMap { m1, m2 -> rg_methods.collect { m -> notEstimatedRow(m, m1, m2, 'multi_ancestry') } } )
            .collectFile( name: 'gencorr.not_estimated.tsv', seed: resultHeader() + '\n',
                          newLine: true, sort: true )
    )
    def ch_ldsc_overlap = channel.value([])  // LDSC sampling-correlation matrix, reported by MR

    //
    // 2a. LDSC (global)
    //
    if ('ldsc' in methods) {
        // one entry per ancestry with LD scores: [ ancestry, ld_meta, ref_ld_dir, w_ld_dir ]
        // (file prefix and per-chromosome layout per ancestry, default: the EUR settings)
        def ch_ld = channel.fromList( supportedAncestries().findAll { a -> params[ancestryParam('ldsc_ld', a)] }.collect { a ->
            [ a,
              [ prefix: ancestrySetting(params, 'ldsc_ld_prefix', a) ?: '',
                split_by_chr: ancestrySetting(params, 'ldsc_ld_split_by_chr', a).toString() == 'true' ],
              file(params[ancestryParam('ldsc_ld', a)], checkIfExists: true),
              file(params[ancestryParam('ldsc_w_ld', a)] ?: params[ancestryParam('ldsc_ld', a)], checkIfExists: true) ]
        } )
        def ch_merge_alleles = params.ldsc_merge_alleles
            ? channel.value(file(params.ldsc_merge_alleles, checkIfExists: true))
            : channel.value([])

        METHOD_LDSC ( traitsInPairs(ch_harmonized, ch_same_pairs), ch_same_pairs, ch_ld, ch_merge_alleles, params.ldsc_rg_batch_size )
        ch_results = ch_results.mix( METHOD_LDSC.out.results )
        ch_ldsc_overlap = METHOD_LDSC.out.overlap

        if (params.lava_overlap == 'ldsc') {
            ch_overlap = METHOD_LDSC.out.overlap
        }
    }
    if (params.lava_overlap && !(params.lava_overlap in ['ldsc', 'none'])) {
        ch_overlap = channel.value( file(params.lava_overlap, checkIfExists: true) )
    }

    //
    // 2b. LAVA (local)
    //
    if ('lava' in methods) {
        // one entry per ancestry with a reference: [ ancestry, prefix, [ files ] ]
        def ch_reference = channel.fromList( supportedAncestries().findAll { a -> params[ancestryParam('lava_ref', a)] }.collect { a ->
            [ a ] + resolveLavaReference(params[ancestryParam('lava_ref', a)])
        } )
        def ch_loci      = channel.value( file(params.lava_loci, checkIfExists: true) )
        def ch_snp_list  = params.lava_snp_list
            ? channel.value( file(params.lava_snp_list, checkIfExists: true) )
            : channel.value([])

        METHOD_LAVA (
            traitsInPairs(ch_harmonized, ch_same_pairs), ch_same_pairs, ch_reference, ch_loci, ch_overlap, ch_snp_list,
            params.lava_snp_set, params.lava_loci_per_chunk
        )
        ch_results = ch_results.mix( METHOD_LAVA.out.results )
    }

    //
    // 2c. SumHer (global, LDAK)
    //
    if ('sumher' in methods) {
        // one entry per ancestry with a tagging file: [ ancestry, tagfile ]
        def ch_tagfile = channel.fromList( supportedAncestries().findAll { a -> params[ancestryParam('sumher_tagfile', a)] }.collect { a ->
            [ a, file(params[ancestryParam('sumher_tagfile', a)], checkIfExists: true) ]
        } )
        def ch_positions = params.sumher_snp_positions
            ? channel.value( file(params.sumher_snp_positions, checkIfExists: true) )
            : channel.value([])

        METHOD_SUMHER ( traitsInPairs(ch_harmonized, ch_same_pairs), ch_same_pairs, ch_tagfile, ch_positions )
        ch_results = ch_results.mix( METHOD_SUMHER.out.results )
    }

    //
    // 2d. Popcorn (cross-ancestry pairs)
    //
    if ('popcorn' in methods) {
        // Popcorn assumes non-admixed samples: pairs with an AMR trait get a status row
        def ch_popcorn_split = ch_cross_pairs.branch { m1, m2 ->
            admixed: 'AMR' in [ traitAncestry(m1), traitAncestry(m2) ]
            run:     true
        }
        ch_results = ch_results.mix(
            ch_popcorn_split.admixed.map { m1, m2 -> notEstimatedRow('popcorn', m1, m2, 'admixed_ancestry') }
                .collectFile( name: 'gencorr.popcorn_admixed.tsv', seed: resultHeader() + '\n', newLine: true, sort: true )
        )
        def ch_popcorn_pairs = ch_popcorn_split.run

        // one score file per ancestry pair: given (--popcorn_cfiles / --popcorn_cfile)
        // or computed from --popcorn_ref[_<x>] (checked at start-up, popcornScoreSources)
        def cfile_rows = params.popcorn_cfiles ? readPopcornCfiles(params.popcorn_cfiles as String) : []
        def model      = params.popcorn_gen_effect.toString() == 'true' ? 'effect' : 'impact'
        def ch_cfile_sources = ch_popcorn_pairs
            .map    { m1, m2 -> [ traitAncestry(m1), traitAncestry(m2) ] }
            .unique { pair -> pair.toSet() }
            .map    { pair -> popcornScoreSources(params, cfile_rows, [ pair ])[0] }
            .branch { src ->
                given:   src.cfile
                compute: true
            }
        def ch_cfiles_given = ch_cfile_sources.given.map { src -> [ src.ancestries, file(src.cfile, checkIfExists: true) ] }
        def ch_compute = ch_cfile_sources.compute.map { src ->
            def a1 = src.ancestries[0]
            def a2 = src.ancestries[1]
            def r1 = resolvePlinkReference(params[ancestryParam('popcorn_ref', a1)] as String, ancestryParam('popcorn_ref', a1))
            def r2 = resolvePlinkReference(params[ancestryParam('popcorn_ref', a2)] as String, ancestryParam('popcorn_ref', a2))
            [ [ id: "${a1}_${a2}".toString(), ancestry_1: a1, ancestry_2: a2, model: model ], r1[0], r1[1], r2[0], r2[1] ]
        }
        // SNPs for computed scores: --popcorn_extract, else the LDSC HapMap3 list, else all
        def extract    = params.popcorn_extract ?: params.ldsc_merge_alleles
        def ch_extract = extract ? channel.value( file(extract, checkIfExists: true) ) : channel.value([])

        METHOD_POPCORN ( traitsInPairs(ch_harmonized, ch_popcorn_pairs), ch_popcorn_pairs, ch_cfiles_given, ch_compute, ch_extract )
        ch_results = ch_results.mix( METHOD_POPCORN.out.results )
    }

    //
    // 2e. Mendelian randomization (same-ancestry pairs, both directions by
    //     default; own table mr/gencorr_mr_results.tsv, docs/mr.md)
    //
    if ('mr' in methods) {
        // one entry per ancestry with a clumping reference: [ ancestry, prefix, [ bed, bim, fam ] ]
        def ch_clump_ref = channel.fromList( supportedAncestries().findAll { a -> params[ancestryParam('mr_clump_ref', a)] }.collect { a ->
            [ a ] + resolvePlinkReference(params[ancestryParam('mr_clump_ref', a)] as String, ancestryParam('mr_clump_ref', a))
        } )
        def direction = params.mr_direction as String
        def ch_mr_status = ch_cross_pairs.flatMap { m1, m2 -> mrOrderedPairs(m1, m2, direction).collect { e, o -> mrStatusRow(e, o, 'cross_ancestry') } }
            .mix( ch_pairs_split.multi.flatMap { m1, m2 -> mrOrderedPairs(m1, m2, direction).collect { e, o -> mrStatusRow(e, o, 'multi_ancestry') } } )
            .collectFile( name: 'gencorr.mr_not_estimated.tsv', seed: mrResultHeader() + '\n',
                          newLine: true, sort: true )

        METHOD_MR ( traitsInPairs(ch_harmonized, ch_same_pairs), ch_same_pairs, ch_clump_ref, ch_ldsc_overlap, ch_mr_status, direction )
    }

    //
    // 3. One table for all methods
    //
    MERGE_ALL (
        ch_results
            .collect( sort: { a, b -> a.name <=> b.name } )
            .map { tables -> [ [ id: 'gencorr_results' ], tables ] }
    )

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'gencorr_software_versions.yml',
            sort: true,
            newLine: true
        )

    emit:
    results  = MERGE_ALL.out.results   // [ meta, gencorr_results.tsv ]
    versions = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Harmonized files of the traits that occur in at least one of the pairs:
// [ meta, harmonized ] for every trait in ch_pairs [ meta1, meta2 ].
//
def traitsInPairs(ch_harmonized, ch_pairs) {
    def ch_ids = ch_pairs
        .flatMap { m1, m2 -> [ m1.id, m2.id ] }
        .unique()
        .collect()
        .map     { ids -> [ ids ] }                     // one item: the list of trait IDs
    return ch_harmonized
        .combine ( ch_ids )
        .filter  { meta, _f, ids -> meta.id in ids }
        .map     { meta, f, _ids -> [ meta, f ] }
}

//
// Header of the standard results table (bin/gencorr_common.py RESULT_COLUMNS;
// MERGE_RESULTS validates every table against it, so a mismatch fails loudly).
//
def resultHeader() {
    return ['method', 'scope', 'trait1', 'trait2', 'locus', 'chr', 'start', 'stop', 'n_snps',
            'rg', 'rg_se', 'rg_ci_low', 'rg_ci_high', 'z', 'p', 'h2_1', 'h2_1_se', 'h2_2', 'h2_2_se',
            'confidence', 'status', 'extra'].join('\t')
}

//
// One results row for a pair a method does not estimate because of the traits'
// ancestries: 'cross_ancestry' (same-ancestry methods) or 'same_ancestry'
// (cross-ancestry methods such as Popcorn).
//
def notEstimatedRow(String method, Map m1, Map m2, String status) {
    def extra = "{\"ancestry_1\": \"${traitAncestry(m1)}\", \"ancestry_2\": \"${traitAncestry(m2)}\"}"
    // 15 estimate columns (locus .. h2_2_se) + confidence, all NA
    def cells = [ method, methodRegistry()[method].scope, m1.id, m2.id ] + (['NA'] * 16) + [ status, extra ]
    return cells.join('\t')
}

//
// Header of the Mendelian randomization table (bin/gencorr_common.py MR_RESULT_COLUMNS)
//
def mrResultHeader() {
    return ['method', 'estimator', 'exposure', 'outcome', 'n_snps', 'estimate', 'se',
            'ci_low', 'ci_high', 'p', 'status', 'extra'].join('\t')
}

//
// One MR row for an ordered pair MR does not estimate because of the traits'
// ancestries ('cross_ancestry' or 'multi_ancestry'); estimator NA = whole pair.
//
def mrStatusRow(Map exposure, Map outcome, String status) {
    def extra = "{\"ancestry_exposure\": \"${traitAncestry(exposure)}\", \"ancestry_outcome\": \"${traitAncestry(outcome)}\"}"
    def cells = [ 'mr', 'NA', exposure.id, outcome.id ] + (['NA'] * 6) + [ status, extra ]
    return cells.join('\t')
}

//
// LAVA reference = a prefix, e.g. /refs/g1000_eur (PLINK) or /refs/lava-ukb-v1.1
// (LAVA LD format, per-chromosome files). All files starting with the prefix are
// staged together. For http(s) prefixes only PLINK .bed/.bim/.fam are fetched.
// Returns [ prefix_basename, [ files ] ].
//
def resolveLavaReference(String prefix) {
    def ref_files
    if (prefix ==~ /^(https?|ftp):\/\/.*/) {
        ref_files = ['bed', 'bim', 'fam'].collect { ext -> file("${prefix}.${ext}") }
    } else {
        ref_files = files("${prefix}*").findAll { f -> f.isFile() }
    }
    if (!ref_files) {
        error("--lava_ref: no reference files found with prefix '${prefix}' (expected <prefix>.bed/.bim/.fam or LAVA LD-format files).")
    }
    return [ file(prefix).name, ref_files ]
}

//
// PLINK reference = <prefix>.bed/.bim/.fam (local or http(s)), e.g. for
// --popcorn_ref_afr. Returns [ prefix_basename, [ bed, bim, fam ] ].
//
def resolvePlinkReference(String prefix, String option) {
    def ref_files = ['bed', 'bim', 'fam'].collect { ext -> file("${prefix}.${ext}") }
    def local     = !(prefix ==~ /^(https?|ftp):\/\/.*/)
    if (local && ref_files.any { f -> !f.exists() }) {
        error("--${option}: expected PLINK files ${prefix}.bed/.bim/.fam.")
    }
    return [ file(prefix).name, ref_files ]
}
