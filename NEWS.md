# epimight (development)

## Changed (breaking)

- `run_h2_pooled` reads each stratum's h2 at the end of its h2 table, the last age its population and
  family-history CIF tables share, and leaves out a stratum whose h2 table has no row there (h2 above
  1e-10, with a finite se and interval) (rwaples/epimight#17). `run_h2`'s sandwich columns follow the same
  rule: they are filled at each stratum's row at its table end, and a stratum whose row there was dropped
  gets none. With `meta_analyze`, they are filled at the meta row at the latest age that is some stratum's
  table end and that the meta table has a row at. Before, both read the last row left in the stratum's h2
  table, which could be decades before the end of follow-up, while rg (since #9) reads the table end. On
  the package's test pool, stratified by birth year, 17 of 58 CAD and 18 of 54 SCZ parent strata stepped
  back. The fixed-effects parent pool of CAD now pools 41 strata instead of 58 and moves from 0.0706 to
  0.0798; that of SCZ pools 36 instead of 54 and moves from 0.0688 to 0.0746.
- `run_rg` and `run_default_rg` read each h2 at the end of its h2 table, the last age its population and
  family-history CIF tables share, and give a stratum no rg row when its h2
  has no row in its h2 table there (h2 above 1e-10, with a finite se and interval) (rwaples/epimight#9). With `meta_analyze` in an h2 argument, the meta table's h2 at
  that age is read and only that pooled row gates the stratum. Before, the h2 was read at the table's last row with a finite, positive
  h2, which could be decades earlier, while rhh was still read at the end of follow-up. For a trait with
  itself rg was then not 1: on the package's test pool, stratified by birth year, 17 of 58 CAD and 18 of
  54 SCZ parent strata had rg from -122.18 to -0.036. Those strata now have no rg row, and every
  remaining stratum has rg 1.
- `run_rg` and `run_default_rg` read each input at its own last age. Per stratum, kc and krc at the
  last age the trait 1 population and cross CIFs share, kf at the trait 2 population's last row (its end
  of follow-up), and each h2 at the end of its h2 table (as the entry above states); with `meta_analyze`
  in an h2 argument, the meta table at that stratum's own h2 table end, so the pooled h2 always includes
  the stratum. Results gain
  `age_kc`, `age_kf`, `age_h2_t1` and `age_h2_t2`. Before, all five inputs were read at the last age
  all five tables shared, which the earlier-onset trait sets, so rg
  was biased when the two traits' onsets differ. On 200 simulated replicates with onset midpoints 57
  and 25 (truth 0.90), the full-sibling rg moves from 0.9752 to 0.9025 (with the onsets swapped, from
  0.8711 to 0.9052), and the parent-offspring rg from 0.9556 to 0.9005 (0.8752 to 0.9043). Half-sibling
  and first-cousin rg keep a smaller upward bias at such an onset gap: over 600 replicates of the 57/25
  cell, 0.9206 and 0.9106. A stratum gets rg when the trait 1 population and cross CIFs share an age and
  both h2 tables have a usable row at their ends, even if the five tables share no age. The sandwich SEs follow each input to
  its age.
- Every CIF comes from one estimator: `cmprsk::cuminc`'s `cinc` recursion run on weighted counts, with
  weight 1 for a cohort without weights. Before, a cohort with a `weight` column (family-history and
  cross cohorts with `use_weighted = TRUE`) got Greenwood's formula on weighted counts, and other cohorts
  got `cuminc`. Unweighted tables are unchanged. Weighted tables change in four ways:
  - they gain cuminc's rows: age 0, and the last follow-up age when it has no trait event;
  - their first row is 0, no longer NA;
  - their variance gains the competing-event terms;
  - their variance no longer grows when every weight is divided by the same number.

  Because every table now has a row at its last follow-up age, every h2 and rg headline moves to the
  end of follow-up and counts the trait events of the last event age. On 20 replicates each of three
  simulated designs, rg read all four inputs at one age in 658 of 660 strata (216 had read four
  different ages). Against the simulated truth the headlines moved by at most 0.0048 (h2) and 0.0073
  (rg), each at most 0.31 of the bias's Monte Carlo SE. The weighted CIF `se` fell to a median of
  0.76–0.83 of the old value, and the population `se` did not change. The variance still leaves out
  the covariance of trait and competing events tied at one age, as cuminc does (rwaples/epimight#8).
  cmprsk moves from Imports to Suggests, with survival, as test oracles.
- `run_cif(meta_analyze=)` pools only the rows with a finite, positive `se`, and reports how many strata
  it pooled at each age in a new `n_strata` column. A row with `se` 0 (the age-0 row, and a stratum's
  first cause-1 age, where its CIF is still 0) took an infinite fixed-effect weight. Meta tables no longer
  have an age-0 row. At a stratum's first cause-1 age that stratum now drops out of the pool, which leans
  that age's pooled CIF up; `n_strata` shows where. Random-effects pools change for population cohorts
  too: their between-stratum variance is `var()` over every pooled row, and the zero rows no longer
  enter it. With no row of positive `se` the pool stops with an error, and a random-effects pool needs
  at least 2 such rows, as `run_h2_pooled` needs 2 strata.
- An h2 row is kept only when h2 is above 1e-10, no longer above 0. Where the family-history CIF equals
  the population's in exact arithmetic, h2 is 0 but lands near +-1e-16, its sign decided by round-off;
  such rows now drop out of the h2 table, and so out of every h2 and rg read.
- `run_cif` stops with "No proband has a cause-1 event … so there is no cumulative incidence" when the
  cohort has no positively weighted cause-1 event. Before, a weighted cohort returned an empty table and
  an unweighted one failed with an internal error.
- `get_tte`, and so every CIF, h2 and rg call, stops with "`index_trait` must be one string" when
  `index_trait`, `relatives_trait` or `relatives_kind` holds more than one value or is NA. Before, a vector
  was compared with the pool's `trait` column element by element and recycled, which selected rows by
  their position (#14).
- The pipeline indexes its pool's rows on the first cohort it reads (#14), so reordering or editing the
  pool in place after that gives wrong cohorts. `get_tte` stops when the rows it reads no longer hold the
  requested trait and kind or repeat a person; a reorder within one trait can go unnoticed.

## Added

- `Pipeline$run_h2_pooled()`, the last-age pool of h2: each stratum's h2 at the end of its own h2 table (the row
  `run_h2` returns there), pooled across strata with `method = "fixed"` (default) or `"random"` weights. Strata
  enter when `run_h2` has that row and its SE is positive. One row per `index_trait` with `n_strata`, `age_min`,
  `age_max`, `h2`, `se`, `l95` and `u95`, plus `sandwich_se`, `sandwich_l95` and `sandwich_u95` with a pedigree.
  `run_h2(meta_analyze=)` pools by age instead, so its last row leaves out every stratum whose table ends earlier.
- `run_rg` and `run_default_rg` results carry rhh, the liability-scale genetic covariance, with its native
  `rhh_se`, `rhh_l95` and `rhh_u95` from `calculate_rg`; before, they were computed and dropped. With
  `meta_analyze`, rhh is pooled with its own inverse-variance weights, as rg is with its own. With a pedigree
  and `Pipeline$new(rhh_sandwich = TRUE)`, rg results also gain a pedigree-pair sandwich SE for rhh:
  `rhh_sandwich_se`, `rhh_sandwich_l95` and `rhh_sandwich_u95`, per stratum and pooled. The rg sandwich columns
  keep their names (rwaples/epimight#12). It is off by default because it doubles the columns of the pedigree
  pass: on a synthetic 374,999-row pedigree with 5 strata at 1 thread, `run_rg` took 1.30 times as long with it.
  rhh comes on rg's rows only, so a stratum without a usable h2 at either table end has no rhh. The rhh
  sandwich is checked against derivatives only, not for coverage.

## Changed

- `Pipeline$new` and the first cohort a pipeline reads take less memory. Argument validation tested a
  data.table for NA with `is.na` over the whole table, which builds a logical matrix of all its cells,
  twice; it now reads the columns one by one, with the same outcome. `get_tte`'s row index is built
  in one grouped pass that keeps only row numbers, not grouped copies of the pool's text columns, and
  the integer check skips integer columns. On a synthetic pool of 128 million rows (3 million people,
  19 traits, three relationships), the peak memory of `Pipeline$new` falls from 23.7 to 14.3 GiB and
  that of the first CIF from 24.0 to 14.0 GiB, which also runs in 20.5 s instead of 48.2 s. Results
  are identical.
- The sandwich SEs read each time-to-event cohort through a row index built once per pipeline, not a
  scan and grouped sort of the whole pool per cohort, and join the relatives with `chmatch`. Results are
  identical. On a 375,000-person test pedigree with 42 calls, a run takes about half the time (#14).

- The pipeline guide's sandwich section said only per-stratum outputs had been checked for coverage. The
  coverage checks scored the fixed-effect last-age pool of h2 and the fixed-effect pool of per-stratum rg; the
  guide now says so, and adds a section on pooling h2 across strata.
- `pedigreegraph` is required at 0.16.0 or later. With 0.12.2 installed, sandwich SEs differed from the Python
  port on pedigree-graph 0.16.0 by up to 2.3e-4 relative on the citb port check; with 0.16.0 they agree to
  1.0e-10.

## Fixed

- A stratified CIF (`run_cif` and every estimate built on it) stops when a parallel worker is killed or
  fails, instead of leaving that worker's strata out. `mclapply` returns `NULL`, with only a warning, for
  every stratum a killed worker held (the OOM killer picks one when memory runs out), and those strata
  were dropped as strata with no CIF: the CIF, and the h2 and rg read from it, covered part of the
  strata, or, with every stratum lost, the call stopped with "No proband has a cause-1 event". A
  worker that stopped with an error made `rbindlist` stop with "Item 2 of input is not a data.frame,
  data.table or list"; the stop now gives the worker's error.
- `get_tte` keeps only probands of `index_trait` in a cross-trait cohort (rwaples/epimight#13). It joined
  the relatives' rows with a right join, so a person with rows for `relatives_trait` but none for
  `index_trait` entered the cohort with `trait_status`, `trait_age` and the stratify columns set to `NA`.
  Unstratified, `run_cif` then failed with `invalid 'nrow' value`; stratified, those rows fell in an `NA`
  stratum that the CIF leaves out. When the two traits share no person, `get_tte` now says so, instead of
  reporting that no proband has a relative with the trait.
  An `index_trait` proband with no `relatives_trait` row is still left out, so a cross-trait cohort covers
  only the people both traits cover; the `get_tte` documentation now says so.

# epimight 2.2.0

## Added

- Pedigree-pair sandwich standard errors for h2 and rg. Given a `pedigree` (`person_id`, `mother_id`,
  `father_id`, optional `twin`), `Pipeline$new()` makes `run_h2` and `run_rg`, with or without `meta_analyze`,
  add `sandwich_se`, `sandwich_l95` and `sandwich_u95` at the headline row: each stratum's last h2 age, the
  meta table's last age, and every rg row. The SE sums each estimate's influence over related pairs up to
  `max_degree` (default 3), so it accounts for related probands and for one person entering several cohorts.
  Points and native SEs are unchanged.

# epimight 2.1.4

## Added

- R package `pedigreegraph` for future integration

## Changed

- CIF cases are now scaled by `sum(tte$weight) / sum(tte$weight ^ 2)`

# epimight 2.1.3

## Changed

- Improved performance of CIF calculations
  Brings down total pipeline time (1M individuals, 1 strat) from ~27 seconds to ~12 seconds

# epimight 2.1.2

## Changed

- Renamed output columns of `GeneticCorrelationAnalysis$calculate_rg`:
  - `se`  -> `rhh_se`
  - `l95` -> `rhh_l95`
  - `u95` -> `rhh_u95`
- Added new output column `rg_se` of `GeneticCorrelationAnalysis$calculate_rg`

# epimight 2.1.1

## Changed

- `Pipeline$run_default_rg` passed `meta_analyze` to h2 and rg
- `Pipeline$run_default_rg` doesn't require `meta_analyze` to be given when `stratify_columns` are given

# epimight 2.1.0

## Added

- `meta_analyze` argument to all Pipeline analysis functions
- `Pipeline$run_default_rg` now meta-analyzes `h2` before passing it into `rg` calculation

# epimight 2.0.1

## Added

- `postgresql` dependency in container images

# epimight 2.0.0

With this release the following items has changes that are not backwards-compatible:

- Terminology
- Time-to-event data format
- Pipeline interface

## Terminology

In earlier versions the terminology was centered around disorders and failure status/time.
Now the terminology is more generic and is centered around "traits", since `epimight` can
be used for any type of trait, not only disorders/diseases. This is reflected in source code,
documentation and data.

## Time-to-event data format

In the previous version, you used the following time-to-event data format:

```
| person_id | disorder | failure_status | failure_time | relationship_kind | relatives | relatives_diagnosed |
|-----------+----------+----------------+--------------+-------------------+-----------+---------------------|
|     99996 | CAD      |              2 |           69 | FS                |         5 |                   0 |
|     99996 | CAD      |              2 |           69 | PO                |         5 |                   2 |
|     99996 | SCZ      |              2 |           69 | FS                |         5 |                   0 |
|     99996 | SCZ      |              2 |           69 | PO                |         5 |                   0 |
```

Now you use this format instead:

```
| person_id | trait | trait_status | trait_age | relatives_kind | relatives_n | relatives_n_trait |
|-----------+-------+--------------+-----------+----------------+-------------+-------------------|
|     99997 | SCZ   |            0 |        34 | half_siblings  |           2 |                 1 |
|     99997 | SCZ   |            0 |        34 | parents        |           2 |                 0 |
|     99998 | CAD   |            2 |        67 | half_siblings  |           4 |                 0 |
|     99998 | CAD   |            2 |        67 | parents        |           4 |                 1 |
```

You can use this code to change the column names into the new format:

```R
tte <- tte |>
  rename(
    trait             = disorder,
    trait_status      = failure_status,
    trait_age         = failure_time,
    relatives_kind    = relationship_kind,
    relatives_n       = relatives,
    relatives_n_trait = relatives_diagnosed
  )
```

Before `relationship_kind` referred to the **relationship** between the proband and relative (parent/offspring, cousins, etc.)
That's a problem, because it doesn't say whether the relative is the "parent" or the "offspring" in a "parent/offspring" relationship.

To avoid that ambiguity, you now specify the **relative** kind explicitly (parent, cousing, etc.)

For more details on the new format see: [Time-to-event input format](/guides/pipeline/guide.org#time-to-event-input-format)

## Pipeline interface

In the previous version, you used the `run` function produce the genetic correlations and the `run_meta`
function to meta-analyze the results:

```R
pipeline <- Pipeline$new(pool = tte_data)

results <- pipeline$run(
  disorder1 = list(
    id             = "SCZ",
    earliest_onset = 1,
    latest_onset   = 100
  ),
  disorder2 = list(
    id             = "CAD",
    earliest_onset = 1,
    latest_onset   = 100
  ),
  relationship_kind = "FS",
  stratify_columns = list("born_at_year")
)

meta_out <- pipeline$run_meta(results)
```

The problem with this interface was that:

- There wasn't anyway to only run `cif` or `h2`, you had to run everything
- Intermediate results weren't cached or reused
- You could not finely control how the intermediate results were used in the genetic correlation

Now, instead:

- You can run each analysis (`cif`, `h2`, `rg`) independently
- All results are cached/reused in the `Pipeline` instance
- You can either:
  - Use the simple interface, which produces genetic correlation as the previous version
  - Use the advanced interface, which allows you to produce genetic correlations exactly as you want

The example above for the previous version, would look like this with the new simple interface:

```R
pipeline <- Pipeline$new(pool = tte_data)

out <- pipeline$run_default_rg(
  heritability1 = list(
    trait          = "SCZ",
    relatives_kind = "full_siblings",
    relatedness    = 0.5
  ),
  heritability2 = list(
    trait          = "CAD",
    relatives_kind = "full_siblings",
    relatedness    = 0.5
  ),
  stratify_columns = list("birth_year")
)

meta <- pipeline$run_meta(
  metadata = out$metadata,
  results  = out$results
)

# To avoid having to type out each argument, you can call the function like this:
meta <- do.call(pipeline$run_meta, out)
```

The advanced interface and results caching described in the [pipeline guide](./guides/pipeline/guide.org).

# epimight 1.0.2

## Fixed

- `Pipeline-class$run` weighted CIF method uses weights for wrong set of relatives

# epimight 1.0.1

## Changed

- `Pipeline-class$run` now defaults to using weighted CIF method

# epimight 1.0.0

## Changed

- `CumulativeIncidenceAnalysis-class`
  - `run` function argument `group_columns` renamed to `stratify_columns`
  - `run` function argument `earliest_onset` minimum value allowed changed `0` (was `1` before)
- `HeritabilityAnalysis-class`
  - `run` function argument `estimates$cohort1_estimate` renamed to `estimates$c1_cif`
  - `run` function argument `estimates$cohort1_cases` renamed to `estimates$c1_cif_cases`
  - `run` function argument `estimates$cohort2_estimate` renamed to `estimates$c2_cif`
  - `run` function argument `estimates$cohort2_cases` renamed to `estimates$c2_cif_cases`
- `GeneticCorrelationAnalysis-class`
  - `run` function argument `estimates$re_d1_c1_estimates` renamed to `estimates$d1_c1_cif`
  - `run` function argument `estimates$re_d1_c3_estimates` renamed to `estimates$d1_c3_cif`
  - `run` function argument `estimates$re_d2_c1_estimates` renamed to `estimates$d2_c1_cif`
  - `run` function argument `estimates$re_d1_c1_cases` renamed to `estimates$d1_c1_cif_cases`
  - `run` function argument `estimates$re_d1_c3_cases` renamed to `estimates$d1_c3_cif_cases`
  - `run` function argument `estimates$re_d2_c1_cases` renamed to `estimates$d2_c1_cif_cases`
  - `run` function argument `estimates$h2_d1` renamed to `estimates$d1_h2`
  - `run` function argument `estimates$h2_d2` renamed to `estimates$d2_h2`
  - `run` function argument `estimates` now require that all columns are specified

## Added

- `Pipeline-class` that takes care of data processing and running all analyses

# epimight 0.6.0

## Fixed

- `TTERetriever-class`
  - When joining diagnoses with ICD-codes only `id` is used, when `id` AND `edition` should be used

# epimight 0.5.0

## Changed

- `TTERetriever-class`
  - Adds `icd_edition` as argument to `diagnosis_filters`
  - Adds `cr` valid medical record register origin

# epimight 0.4.1

## Changed

- `TTERetriever-class`
  - Writes arguments and query file before executing the query in the database

# epimight 0.4.0

## Added

- `TTERetriever-class`
  - Patient kind filtering on diagnoses using the new argument `diagnosis_filters.{{disorder}}.patient_kind`

# epimight 0.3.0

## Changed

- `TTERetriever-class`
  - Argument `output_columns` changed into `extra_columns`. Now you can only supply a list of extra columns
    to output, on top of the default ones: `person_id` + `_failure_status`, `_failure_time` and `_failure_at`
    for each disorder in `samples.diagnosis_filters`. When relatives are supplied, it always includes
    `relatives` and `_affected_relatives` for each disorder.

# epimight 0.2.0

## Added

- `TTERetriever-class`
  - New argument `individual_filters.custom` (for samples and relatives) that can be used to
    provide raw SQL for advanced filtering scenarios.
  - New argument `output_columns` which can be used to select which columns to output.
    Defaults to `person_id` + `_failure_status` and `_failure_time` for each disorder
    in `samples.diagnosis_filters`. When relatives are supplied, it always includes
    `relatives` and `_affected_relatives` for each disorder.

# epimight 0.1.0

## Added

- Re-implemented analyses
  - Cumulative Incidence
  - Genetic Correlation
  - Heritability Analysis
  - Meta analysis (random and fixed)
- Re-implemented data processors
  - TTE retriever
- Benchmarks
- Unit tests
- System tests

# epimight 0.0.1

## Added

- Initial project files and infrastructure
