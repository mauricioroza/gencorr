# Adding a method

Every method plugs into the same two contracts, so the rest of the pipeline
(harmonization, pairing, merging, comparison tool) works for it unchanged:

| contract         | defined in                                     | what it fixes                                                                   |
| ---------------- | ---------------------------------------------- | ------------------------------------------------------------------------------- |
| harmonized input | `bin/gencorr_common.py` → `HARMONIZED_COLUMNS` | SNP, CHR, BP, A1 (effect), A2, Z, BETA, SE, P, N, EAF, INFO                     |
| standard output  | `bin/gencorr_common.py` → `RESULT_COLUMNS`     | one row per (pair, locus); method-specific values go in the JSON `extra` column |

A method subworkflow therefore always looks like this:

```nextflow
workflow METHOD_X {
    take:
    ch_harmonized   // [ meta, harmonized.tsv.gz ]   the traits of those pairs
    ch_pairs        // [ meta1, meta2 ]              the pairs to analyse
    ...             // the method's own reference data
    main:
    EXPORT_SUMSTATS ( ch_harmonized, 'x', [] )       // 1. format for the tool ([] = no SNP list)
    X_RUN ( ... )                                    // 2. run the tool
    X_PARSE ( ... )                                  // 3. -> standard results table
    emit:
    results = X_PARSE.out.results                    // path: standard table
}
```

## Worked example: SumHer (LDAK) global rg

SumHer was added exactly this way, so the real files are the reference:
`bin/export_sumstats.py` (`FORMATS["sumher"]`), `modules/local/sumher/rg`,
`modules/local/sumher/summarise`, `bin/parse_sumher.py` (+
`tests/python/test_parse_sumher.py` on real LDAK output),
`subworkflows/local/method_sumher`, the `sumher` entry in `methodRegistry()`
and the `2c` block in `workflows/gencorr.nf`. The five steps (shortened;
the real files have the details):

### 1. Input format: one entry in `bin/export_sumstats.py`

SumHer's `--summary` file wants `Predictor A1 A2 n Z`:

```python
FORMATS["sumher"] = {
    "columns": [("Predictor", "SNP"), ("A1", "A1"), ("A2", "A2"), ("n", "N"), ("Z", "Z")],
    "optional": [],
    "min_coverage": 1.0,
    "sep": " ",
    "compress": False,
}
```

### 2. Modules: `modules/local/sumher/rg/main.nf` (+ `environment.yml`)

Copy `modules/local/ldsc/rg/main.nf` as a template. Keep:
`tag`, `label`, `conda`, `container` (pin an exact version; LDAK 6 is on
bioconda as `ldak6`), one `versions_<tool>` output on the `versions` topic for
**every** tool the module calls, `task.ext.args` passed to the tool, a `stub:`
block, and a `meta.yml` in the current nf-core format (copy
`modules/local/ldsc/rg/meta.yml`: `tools:` with `args_id`, inputs/outputs
matching the channels 1:1, `versions_*` outputs and a `topics:` section).
The command:

```bash
ldak6 --sum-cors ${meta.id} --summary ${s1} --summary2 ${s2} \
      --tagfile ${tagfile} ${args}    # options come from ext.args in conf/modules.config
```

### 3. Parser: `bin/parse_sumher.py`

Read the `.cors` output and write `RESULT_COLUMNS` with
`gencorr_common.validate_results()` + `write_tsv()`. Copy the structure of
`bin/parse_ldsc.py`: take every number from the tool's own output, put
anything that has no standard column into `extra`, and give every pair a
`status`. Add unit tests with a real output file as fixture in
`tests/python/fixtures/sumher/`.

### 4. Subworkflow: `subworkflows/local/method_sumher/main.nf`

Same `take:`/`emit:` as `METHOD_LDSC`. Reuse the pair-batching code from
`METHOD_LDSC` if the tool accepts several traits per call.

### 5. Register it (two places)

`subworkflows/local/utils_nfcore_gencorr_pipeline/main.nf`:

```groovy
def methodRegistry() {
    return [
        ldsc:    [ scope: 'global', required_params: ['ldsc_ld'],               ancestry_params: ['ldsc_ld'],        conda_ok: false ],
        lava:    [ scope: 'local',  required_params: ['lava_ref', 'lava_loci'], ancestry_params: ['lava_ref'],       conda_ok: false ],
        sumher:  [ scope: 'global', required_params: ['sumher_tagfile'],        ancestry_params: ['sumher_tagfile'], conda_ok: true  ],
        popcorn: [ scope: 'global', required_params: [],                        ancestry_params: [],                 conda_ok: false, cross_ancestry: true ],
        mr:      [ scope: 'global', required_params: ['mr_clump_ref'],          ancestry_params: ['mr_clump_ref'],   conda_ok: true,  results: 'mr' ],
    ]
}
```

`ancestry_params` are the references that exist per ancestry (`<name>` for
EUR, `<name>_eas` for EAS); `cross_ancestry: true` makes a method take the
cross-ancestry pairs instead (Popcorn). `results: 'mr'` is for a method whose
estimate is not a correlation: it writes `MR_RESULT_COLUMNS` to its own table
and makes its own status rows (Mendelian randomization, `METHOD_MR`).

`workflows/gencorr.nf`:

```groovy
if ('sumher' in methods) {
    // ch_tagfile: [ ancestry, tagging file ] for each ancestry with a tagging file
    METHOD_SUMHER ( traitsInPairs(ch_harmonized, ch_same_pairs), ch_same_pairs, ch_tagfile, ch_positions )
    ch_results = ch_results.mix( METHOD_SUMHER.out.results )
}
```

Then add `sumher_*` params to `nextflow.config`, describe them in
`nextflow_schema.json` (`nf-core pipelines schema build`), and add publishing
rules to `conf/modules.config`.

## Checklist before merging a new method

- [ ] Module(s) with pinned container + conda env (same versions as the
      container), `versions_<tool>` topic output per tool, `task.ext.args`, `stub:`,
      nf-core-format `meta.yml`
- [ ] Parser writes `RESULT_COLUMNS` only (`validate_results` passes)
- [ ] Global method: `extra` reports what the `confidence` tier reads when the
      tool gives it, i.e. `snp_fraction_1/2` (share of the tool's reference SNPs
      each trait covers) and `mean_chi2_1/2`; missing keys only skip that rule
- [ ] Every new `status` value described in `output.md`
- [ ] Module test next to each new module (`modules/local/<name>/tests/main.nf.test`,
      real-data test + `-stub` test, tags `modules`, `modules_local`, `<name>`, plus
      the tag of every module it runs in `setup`);
      see `modules/local/ldsc/rg/tests/` for the `setup` pattern
- [ ] `nf-core modules lint --all --local` and `nf-core pipelines lint`: no failures
- [ ] Unit tests for the parser on real tool output (`tests/python/`)
- [ ] **Oracle test**: the tool run by hand on test data gives the same numbers
      as the pipeline (see `tests/python/test_ldsc_oracle.py` for the pattern)
- [ ] `conf/test.config` exercises it; `nf-test test tests/default.nf.test`
      passes and snapshots are updated (`--update-snapshot`) with a reviewed diff
- [ ] Docs: parameter table in `usage.md`, columns/`extra` keys in `output.md`,
      citation in `CITATIONS.md`

## Candidate methods

| method                      | scope                  | tool                   | note                                                                                                                        |
| --------------------------- | ---------------------- | ---------------------- | --------------------------------------------------------------------------------------------------------------------------- |
| ~~SumHer~~                  | global                 | LDAK                   | **done** (`--methods sumher`)                                                                                               |
| ~~Popcorn~~                 | global, cross-ancestry | Popcorn                | **done** (`--methods popcorn`; registry flag `cross_ancestry: true` makes it take the cross-ancestry pairs)                 |
| ~~Mendelian randomization~~ | causal, directional    | MendelianRandomization | **done** (`--methods mr`; registry flag `results: 'mr'` sends it to its own table, [mr.md](mr.md))                          |
| MR extensions               | causal                 | R packages             | proxies, MR-PRESSO, MR-RAPS, MR-cML, multivariable MR, overlap-corrected MR (MRlap); see [mr.md](mr.md#not-implemented-yet) |
| HDL                         | global                 | R package              | lower variance than LDSC                                                                                                    |
| HDL-L                       | local                  | R package              | random-effects local rg, a useful cross-check of LAVA                                                                       |
| SUPERGNOVA, rho-HESS        | local                  |                        | alternatives with different models                                                                                          |
