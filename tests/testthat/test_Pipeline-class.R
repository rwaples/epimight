library(testthat, quietly = TRUE, warn.conflicts = FALSE)
library(data.table, quietly = TRUE, warn.conflicts = FALSE)
library(parallel, quietly = TRUE, warn.conflicts = FALSE)

source("../utils.R")

#=================================================================================
# Preparation
#=================================================================================

pipeline_tte <- read_csv(
  "../data/pipeline-tte.csv",
  show_col_type = FALSE,
  col_types=cols(person_id = col_character()),
) |> as.data.table()

pipeline <- Pipeline$new(pool = pipeline_tte)

# Per birth-year stratum, the last age an h2's population and family-history CIF tables share:
# the end of its h2 table, where run_h2's headline, run_h2_pooled and run_rg read it.
h2_table_ends <- function(h2_args, from = pipeline) {
  ages <- function(cif) as.data.table(do.call(from$run_cif, cif)$results)[, .(birth_year, age)]
  merge(ages(h2_args$cif_pop), ages(h2_args$cif_fh), by = c("birth_year", "age"))[
    , .(age = max(age)), by = birth_year
  ]
}

#=================================================================================
# Tests
#=================================================================================

describe("initialize", {
  it("doesn't allow empty arguments", {
    expect_error(Pipeline$new())
  })

  it("doesn't allow wrong tte type", {
    expect_error(Pipeline$new(
      pool = "hello"
    ))

    expect_error(Pipeline$new(
      pool = 21
    ))

    expect_error(Pipeline$new(
      pool = FALSE
    ))
  })

  it("doesn't allow wrong typed relative kinds", {
    expect_error(Pipeline$new(
      pool = data.table(
        person_id         = c("p1", "p1"),
        birth_year        = c(1950, 1951),
        trait             = c("SCZ", "CAD"),
        trait_status      = c(0, 1),
        trait_age         = c(10, 10),
        relatives_kind    = c(10, 20), # Wrong type
        relatives_n       = c(1, 1),
        relatives_n_trait = c(0, 0)
      )
    ))
  })

  it("doesn't allow numeric person IDs", {
    expect_error(Pipeline$new(
      pool = data.table(
        person_id         = c(1, 1),
        birth_year        = c(1950, 1951),
        trait             = c("SCZ", "CAD"),
        trait_status      = c(0, 1),
        trait_age         = c(10, 20),
        relatives_kind    = c("parents", "parents"),
        relatives_n       = c(2, 2),
        relatives_n_trait = c(0, 1)
      )
    ))
  })

  it("allows valid tte", {
    pipeline <- Pipeline$new(
      pool = data.table(
        person_id         = c("p1", "p1"),
        birth_year        = c(1950, 1951),
        trait             = c("SCZ", "CAD"),
        trait_status      = c(0, 1),
        trait_age         = c(10, 20),
        relatives_kind    = c("parents", "parents"),
        relatives_n       = c(2, 2),
        relatives_n_trait = c(0, 1)
      )
    )

    expect_r6_class(pipeline, "Pipeline")
  })
})

describe("get_tte", {
  it("fails on unknown traits", {
    expect_error(pipeline$get_tte(
      index_trait     = "unknown",
      relatives_trait = "SCZ",
      relatives_kind  = "half_siblings"
    ))

    expect_error(pipeline$get_tte(
      index_trait     = "CAD",
      relatives_trait = "unknown",
      relatives_kind  = "half_siblings"
    ))
  })

  it("fails on unknown relatives kind", {
    expect_error(pipeline$get_tte(
      index_trait     = "CAD",
      relatives_trait = "SCZ",
      relatives_kind  = "unknown"
    ))
  })

  it("doesn't add relatives columns when population is requested", {
    tte <- pipeline$get_tte(
      index_trait = "CAD"
    )

    expect_true(!("relatives_kind" %in% colnames(tte)))
    expect_true(!("relatives_n" %in% colnames(tte)))
    expect_true(!("relatives_n_trait" %in% colnames(tte)))
    expect_true(!("weight" %in% colnames(tte)))
  })

  it("adds relatives columns when relatives are requested", {
    tte <- pipeline$get_tte(
      index_trait     = "CAD",
      relatives_trait = "SCZ",
      relatives_kind  = "half_siblings",
      use_weighted    = TRUE
    )

    expect_true("relatives_kind" %in% colnames(tte))
    expect_true("relatives_n" %in% colnames(tte))
    expect_true("relatives_n_trait" %in% colnames(tte))
    expect_true("weight" %in% colnames(tte))

    tte <- pipeline$get_tte(
      index_trait     = "CAD",
      relatives_trait = "SCZ",
      relatives_kind  = "half_siblings",
      use_weighted    = FALSE
    )

    expect_true("relatives_kind" %in% colnames(tte))
    expect_true("relatives_n" %in% colnames(tte))
    expect_true("relatives_n_trait" %in% colnames(tte))
    expect_true(!("weight" %in% colnames(tte)))
  })

  it("returns cross trait tte when different index and relatives trait is supplied", {
    tte_pool <- copy(pipeline_tte) |>
      filter(
        trait %in% c("SCZ", "CAD"),
        relatives_kind == "half_siblings"
      ) |>
      mutate(
        trait_status      = ifelse(trait == "SCZ", 1, 0),
        relatives_n       = ifelse(trait == "CAD", 2, 0),
        relatives_n_trait = ifelse(trait == "CAD", 1, 0)
      )

    test_pipeline <- Pipeline$new(pool = tte_pool)

    result <- test_pipeline$get_tte(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "half_siblings"
    )

    expect_true(all(result$trait_status == 1))
    expect_true(all(result$relatives_n == 2))
    expect_true(all(result$relatives_n_trait == 1))
  })

  # rwaples/epimight#13: trait A lists 300 of the 400 people trait B lists.
  cross_ids  <- sprintf("p%03d", 1:400)
  cross_rows <- function(tr, ids) {
    i <- match(ids, cross_ids)
    data.table(
      person_id         = ids,
      trait             = tr,
      trait_status      = as.integer(i %% 3L == 0L),
      trait_age         = 20L + (i * 7L) %% 40L,
      relatives_kind    = "FS",
      relatives_n       = 2L,
      relatives_n_trait = (i %/% 5L) %% 3L,
      birth_year_bin    = ifelse(i %% 2L == 0L, "1960", "1970")
    )
  }
  cross_args <- list(
    index_trait      = "A",
    relatives_trait  = "B",
    relatives_kind   = "FS",
    stratify_columns = list("birth_year_bin"),
    use_weighted     = TRUE
  )

  it("keeps only index trait probands when the two traits cover different people", {
    mismatched <- Pipeline$new(pool = rbind(cross_rows("A", cross_ids[1:300]), cross_rows("B", cross_ids)))
    shared     <- Pipeline$new(pool = rbind(cross_rows("A", cross_ids[1:300]), cross_rows("B", cross_ids[1:300])))

    result <- do.call(mismatched$get_tte, cross_args)

    expect_true(all(result$person_id %in% cross_ids[1:300]))
    expect_false(anyNA(result))
    expect_equal(result, do.call(shared$get_tte, cross_args))
    # Unstratified, the old join's NA rows broke run_cif; stratified, they fell in an NA stratum.
    for (strata in list(list(), list("birth_year_bin"))) {
      args <- cross_args
      args$stratify_columns <- strata
      expect_equal(do.call(mismatched$run_cif, args)$results, do.call(shared$run_cif, args)$results)
    }
  })

  it("says the traits share no proband when no index trait person has a relatives trait row", {
    disjoint <- Pipeline$new(pool = rbind(cross_rows("A", cross_ids[1:200]), cross_rows("B", cross_ids[201:400])))

    expect_error(
      do.call(disjoint$get_tte, cross_args),
      'No proband of trait "A" has a row for trait "B" and relationship kind "FS"',
      fixed = TRUE
    )
  })
})

describe("get_tte's row index", {
  # The grouped scan and join that get_tte used before it indexed the pool's rows once, with
  # #13's inner join.
  scan_tte <- function(pool, index_trait, relatives_trait = NULL, relatives_kind = NULL,
                       stratify_columns = list(), use_weighted = TRUE) {
    columns <- c("person_id", "trait_status", "trait_age", unlist(stratify_columns))
    it <- index_trait
    tte <- pool[trait == it][, .SD[1], by = "person_id"][, ..columns]
    if (is.null(relatives_trait)) return(tte)
    rt <- relatives_trait
    rk <- relatives_kind
    relatives <- pool[trait == rt & relatives_kind == rk]
    relatives <- relatives[, .SD[1], by = "person_id"]
    relatives <- relatives[, c("person_id", "relatives_kind", "relatives_n", "relatives_n_trait")]
    tte <- tte[relatives, on = .(person_id = person_id), nomatch = NULL][relatives_n_trait > 0]
    if (use_weighted) tte[, weight := ifelse(relatives_n_trait > 0.0, relatives_n_trait / relatives_n, 0.0)]
    tte
  }
  # Ids out of order, a person with two rows of one trait and kind (the first counts), and
  # p6 with rows of B only, so it has no index row when A is the index trait and is left out.
  pool <- data.table(
    person_id = c("p3", "p1", "p2", "p2", "p5", "p4", "p3", "p1", "p2", "p5", "p4", "p6", "p6", "p1", "p3"),
    trait = c(rep("A", 6), rep("B", 7), "A", "A"),
    trait_status = c(1L, 0L, 1L, 0L, 2L, 0L, 0L, 1L, 1L, 0L, 1L, 1L, 1L, 0L, 1L),
    trait_age = c(30, 40, 50, 51, 60, 70, 35, 45, 55, 65, 75, 20, 21, 40, 30),
    relatives_kind = c(rep("FS", 6), rep("FS", 5), "FS", "HS", "HS", "HS"),
    relatives_n = c(2L, 1L, 3L, 3L, 1L, 2L, 1L, 2L, 2L, 1L, 3L, 1L, 2L, 1L, 2L),
    relatives_n_trait = c(1L, 1L, 2L, 0L, 1L, 0L, 1L, 2L, 1L, 0L, 1L, 1L, 1L, 1L, 0L),
    cohort = c("x", "y", "x", "x", "y", "x", "x", "y", "x", "y", "x", "y", "y", "y", "x")
  )
  indexed <- Pipeline$new(pool = copy(pool))

  it("gives the scan's rows, columns and order for every cohort", {
    cases <- list(
      list(index_trait = "A"),
      list(index_trait = "B", stratify_columns = list("cohort")),
      list(index_trait = "A", relatives_trait = "A", relatives_kind = "FS"),
      list(index_trait = "A", relatives_trait = "B", relatives_kind = "FS", use_weighted = TRUE),
      list(index_trait = "B", relatives_trait = "A", relatives_kind = "HS",
           stratify_columns = list("cohort")),
      list(index_trait = "A", relatives_trait = "B", relatives_kind = "FS", use_weighted = FALSE),
      # A stratify column that is also a relatives column: the proband's value stays, and the
      # relatives' value comes in as i.relatives_n, as the join gave it.
      list(index_trait = "A", relatives_trait = "B", relatives_kind = "FS",
           stratify_columns = list("relatives_n"))
    )
    for (case in cases) {
      expect_identical(do.call(indexed$get_tte, case), do.call(scan_tte, c(list(pool), case)),
                       label = paste(unlist(case), collapse = " "))
    }
  })

  it("reads a trait or kind labelled \"\" and never matches a missing one, as the scan did", {
    odd <- copy(pool)
    odd[trait == "A", trait := ""]
    odd[trait == "B" & relatives_kind == "HS", relatives_kind := NA_character_]
    odd[person_id == "p4", trait := NA_character_]
    odd_pipeline <- Pipeline$new(pool = copy(odd))
    for (case in list(list(index_trait = ""),
                      list(index_trait = "", relatives_trait = "B", relatives_kind = "FS"),
                      list(index_trait = "B", relatives_trait = "", relatives_kind = "HS"))) {
      expect_identical(do.call(odd_pipeline$get_tte, case), do.call(scan_tte, c(list(odd), case)),
                       label = paste(unlist(case), collapse = " "))
    }
    expect_equal(nrow(scan_tte(odd, "", "B", "NA")), 0)
    expect_error(odd_pipeline$get_tte(index_trait = "", relatives_trait = "B", relatives_kind = "NA"),
                 "No family history TTE data")
    expect_error(odd_pipeline$get_tte(index_trait = "NA"), "No proband TTE data")
  })

  it("names relatives columns as the join did, also next to an existing i.<name> column", {
    named <- copy(pool)[, i.relatives_n := seq_len(.N) + 90L]
    named_pipeline <- Pipeline$new(pool = copy(named))
    case <- list(index_trait = "A", relatives_trait = "B", relatives_kind = "FS",
                 stratify_columns = list("relatives_n", "i.relatives_n"), use_weighted = FALSE)
    expect_identical(do.call(named_pipeline$get_tte, case), do.call(scan_tte, c(list(named), case)))
    expect_true("i.relatives_n.1" %in% names(do.call(named_pipeline$get_tte, case)))
  })

  it("reads a pool that has a column named `columns`", {
    extra <- copy(pool)[, columns := "x"]
    extra_pipeline <- Pipeline$new(pool = copy(extra))
    for (case in list(list(index_trait = "A"),
                      list(index_trait = "A", relatives_trait = "B", relatives_kind = "FS"))) {
      expect_identical(do.call(extra_pipeline$get_tte, case), do.call(scan_tte, c(list(extra), case)),
                       label = paste(unlist(case), collapse = " "))
    }
  })

  it("stops on a trait or kind that is not one string", {
    expect_error(indexed$get_tte(index_trait = c("A", "B")), "`index_trait` must be one string")
    expect_error(indexed$get_tte(index_trait = "A", relatives_trait = c("A", "B"), relatives_kind = "FS"),
                 "`relatives_trait` must be one string")
    expect_error(indexed$get_tte(index_trait = "A", relatives_trait = "B", relatives_kind = NA_character_),
                 "`relatives_kind` must be one string")
  })

  it("stops when the pool was reordered in place after it was indexed", {
    shared <- copy(pool)
    reordered <- Pipeline$new(pool = shared)
    expect_silent(reordered$get_tte(index_trait = "A"))
    setorder(shared, -trait_age)
    expect_error(reordered$get_tte(index_trait = "A"), "The pool changed after the pipeline indexed it")
    expect_error(reordered$get_tte(index_trait = "B", relatives_trait = "B", relatives_kind = "FS"),
                 "The pool changed after the pipeline indexed it")
  })

  it("indexes the pool on the first cohort it reads, not when it is created", {
    lazy <- Pipeline$new(pool = copy(pool))
    expect_null(lazy$.__enclos_env__$private$tte_index)
    lazy$get_tte(index_trait = "A")
    expect_false(is.null(lazy$.__enclos_env__$private$tte_index))
  })

  it("leaves out a relatives row whose person has no index row (#13)", {
    tte <- indexed$get_tte(index_trait = "A", relatives_trait = "B", relatives_kind = "FS")
    expect_false("p6" %in% tte$person_id)
    expect_false(anyNA(tte$trait_status))
    # B's only HS row is p6's, so the two traits share no person of that kind.
    expect_equal(nrow(scan_tte(pool, "A", "B", "HS")), 0)
    expect_error(indexed$get_tte(index_trait = "A", relatives_trait = "B", relatives_kind = "HS"),
                 "No proband of trait \"A\" has a row for trait \"B\"")
  })
})

describe("get_results", {
  it("fails when given parameters are of wrong type", {
    expect_error(pipeline$get_results("cif", NULL))
    expect_error(pipeline$get_results(1231, list()))
    expect_error(pipeline$get_results(NULL, list()))
  })

  it("successfully retrieves results regardless of arguments order", {
    pipeline$clear_results()

    results <- data.table(
      age = c(1, 2, 1, 2),
      cif = c(0.3, 0.31, 0.21, 0.25),
      se  = c(0.3, 0.31, 0.21, 0.25),
      l95 = c(0.3, 0.31, 0.21, 0.25),
      u95 = c(0.3, 0.31, 0.21, 0.25)
    )

    args <- list(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "parents"
    )

    pipeline$add_results("cif", results, args)

    retrieved_results <- pipeline$get_results("cif", list(
      relatives_trait = "CAD",
      relatives_kind  = "parents",
      index_trait     = "SCZ"
    ))

    expect_dataframe_equal(results, retrieved_results)
  })
})

describe("add_results", {
  it("fails when given parameters are of wrong type", {
    results <- data.table(
      age = c(1, 2, 1, 2),
      cif = c(0.3, 0.31, 0.21, 0.25),
      se  = c(0.3, 0.31, 0.21, 0.25),
      l95 = c(0.3, 0.31, 0.21, 0.25),
      u95 = c(0.3, 0.31, 0.21, 0.25)
    )

    expect_error(pipeline$add_results("cif", "hellO", list()))
    expect_error(pipeline$add_results("cif", results, NULL))
    expect_error(pipeline$add_results(1231, results, list()))
    expect_error(pipeline$add_results(NULL, results, list()))
  })

  it("overwrites results if they already exist with the given analysis arguments", {
    pipeline$clear_results()

    results <- data.table(
      age = c(1, 2, 1, 2),
      cif = c(0.3, 0.31, 0.21, 0.25),
      se  = c(0.3, 0.31, 0.21, 0.25),
      l95 = c(0.3, 0.31, 0.21, 0.25),
      u95 = c(0.3, 0.31, 0.21, 0.25)
    )

    results2 <- data.table(
      age = c(3, 5, 4, 4),
      cif = c(0.1, 0.4, 0.7, 0.5),
      se  = c(0.13, 0.41, 0.72, 0.51),
      l95 = c(0.1, 0.4, 0.7, 0.5),
      u95 = c(0.1, 0.4, 0.7, 0.5)
    )

    args <- list(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "parents"
    )

    pipeline$add_results("cif", results, args)
    retrieved_results <- pipeline$get_results("cif", args)
    expect_dataframe_equal(results, retrieved_results)

    pipeline$add_results("cif", results2, args)
    retrieved_results <- pipeline$get_results("cif", args)
    expect_dataframe_equal(results2, retrieved_results)
  })
})

describe("run_cif", {
  it("returns cached results if they exist", {
    pipeline$clear_results()

    results <- data.table(
      age = c(1, 2, 1, 2),
      cif = c(0.3, 0.31, 0.21, 0.25),
      se  = c(0.3, 0.31, 0.21, 0.25),
      l95 = c(0.3, 0.31, 0.21, 0.25),
      u95 = c(0.3, 0.31, 0.21, 0.25)
    )

    args <- list(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "parents"
    )

    pipeline$add_results("cif", results, args)

    cached <- do.call(pipeline$run_cif, args)

    expect_dataframe_equal(results, cached$results)
  })

  it("produces different results when use_weighted is TRUE/FALSE", {
    pipeline$clear_results()

    cif <- do.call(pipeline$run_cif, list(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "parents",
      use_weighted    = FALSE
    ))

    weighted_cif <- do.call(pipeline$run_cif, list(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "parents",
      use_weighted    = TRUE
    ))

    expect_dataframe_not_equal(cif$results, weighted_cif$results)
  })

  it("produces different results for pop, fh and cross", {
    pipeline$clear_results

    cif_pop <- pipeline$run_cif(
      index_trait = "SCZ"
    )

    cif_fh <- pipeline$run_cif(
      index_trait     = "SCZ",
      relatives_trait = "SCZ",
      relatives_kind  = "half_siblings"
    )

    cif_cross <- pipeline$run_cif(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "half_siblings"
    )

    expect_dataframe_not_equal(cif_pop$results, cif_fh$results)
    expect_dataframe_not_equal(cif_pop$results, cif_cross$results)
    expect_dataframe_not_equal(cif_fh$results, cif_cross$results)
  })

  it("produces different results when meta-analyzing", {
    pipeline$clear_results

    cif_random_meta <- pipeline$run_cif(
      index_trait      = "SCZ",
      stratify_columns = list("birth_year"),
      meta_analyze     = "random"
    )

    cif_fixed_meta <- pipeline$run_cif(
      index_trait      = "SCZ",
      stratify_columns = list("birth_year"),
      meta_analyze     = "fixed"
    )

    cif <- pipeline$run_cif(
      index_trait      = "SCZ",
      stratify_columns = list("birth_year")
    )

    expect_dataframe_not_equal(cif$results, cif_random_meta$results)
    expect_dataframe_not_equal(cif$results, cif_fixed_meta$results)
    expect_dataframe_not_equal(cif_random_meta$results, cif_fixed_meta$results)
  })
})

describe("run_cif on a cohort with no cause-1 event", {
  # Trait A has only competing events and censorings, so neither its population nor any of its
  # weighted family-history cohorts has a cause-1 row.
  pool <- data.table(
    person_id = as.character(rep(1:6, each = 2)), birth_year = 2000L,
    trait = rep(c("A", "B"), 6), trait_status = c(2L, 1L, 0L, 1L, 2L, 0L, 0L, 1L, 2L, 1L, 0L, 0L),
    trait_age = rep(c(3L, 5L, 7L, 4L, 6L, 8L), each = 2), relatives_kind = "sib", relatives_n = 1L,
    relatives_n_trait = 1L
  )
  empty <- Pipeline$new(pool = pool)
  cohorts <- list(
    population = list(index_trait = "A"),
    weighted   = list(index_trait = "A", relatives_trait = "B", relatives_kind = "sib")
  )
  names_cohort <- list(
    population = 'for index_trait "A", so',
    weighted   = 'for index_trait "A", relatives_trait "B" and relatives_kind "sib", so'
  )

  it("stops with a message that names the cohort, stratified or not", {
    for (kind in names(cohorts)) {
      for (strata in list(NULL, list(stratify_columns = list("birth_year")))) {
        expect_error(do.call(empty$run_cif, c(cohorts[[kind]], strata)), "No proband has a cause-1 event")
        expect_error(do.call(empty$run_cif, c(cohorts[[kind]], strata)), names_cohort[[kind]], fixed = TRUE)
      }
    }
  })

  it("names the missing trait when the pool has no rows for it", {
    expect_error(empty$run_cif(index_trait = "Z"), "No proband TTE data found for trait Z", fixed = TRUE)
  })
})

describe("run_cif with meta_analyze", {
  # Inverse-variance pool by hand over the rows with a finite, positive se. The random pool's
  # between-stratum variance is var() over every such row of the table, as run_meta takes it.
  hand_pool <- function(table, method) {
    rows <- table[is.finite(se) & se > 0]
    tau2 <- if (method == "random") var(rows$cif) else 0
    rows[, .(n_strata = .N, cif = sum(cif / (se^2 + tau2)) / sum(1 / (se^2 + tau2)),
             se = sqrt(1 / sum(1 / (se^2 + tau2)))), keyby = age]
  }
  cohorts <- list(
    pop = list(index_trait = "SCZ", stratify_columns = list("birth_year")),
    fh  = list(index_trait = "SCZ", relatives_trait = "SCZ", relatives_kind = "half_siblings",
               stratify_columns = list("birth_year"))
  )

  it("pools only the rows with a finite, positive se, and counts the strata it pools", {
    for (cohort in cohorts) for (method in c("fixed", "random")) {
      pipeline$clear_results()
      table    <- as.data.table(do.call(pipeline$run_cif, cohort)$results)
      pooled   <- as.data.table(do.call(pipeline$run_cif, c(cohort, meta_analyze = method))$results)[order(age)]
      expected <- hand_pool(table, method)

      expect_equal(pooled$age, expected$age)
      expect_equal(pooled$n_strata, expected$n_strata)
      expect_equal(pooled$cif, expected$cif, tolerance = 1e-12)
      expect_equal(pooled$se, expected$se, tolerance = 1e-12)
    }
  })

  # One stratum of three probands: one cause-1 event at `first_age`, two censored at 2.
  one_stratum <- function(first_age) {
    Pipeline$new(pool = data.table(
      person_id = as.character(1:3), trait = "A", trait_status = c(1L, 0L, 0L), trait_age = c(first_age, 2L, 2L),
      relatives_kind = "sib", relatives_n = 1L, relatives_n_trait = 1L, year = 2000L
    ))
  }
  meta_args <- function(method) list(index_trait = "A", stratify_columns = list("year"), meta_analyze = method)

  it("pools a single row with a positive se under fixed weights, and refuses a random pool of one", {
    # The event at 1 leaves one row with se > 0: the trailing row at 2, F = 1/3 with var 1/9.
    pipeline <- one_stratum(1L)
    fixed    <- as.data.table(do.call(pipeline$run_cif, meta_args("fixed"))$results)

    expect_equal(fixed$age, 2L)
    expect_equal(fixed$n_strata, 1L)
    expect_equal(fixed$cif, 1 / 3, tolerance = 1e-12)
    expect_equal(fixed$se, 1 / 3, tolerance = 1e-12)
    expect_error(do.call(pipeline$run_cif, meta_args("random")),
                 "A random-effects CIF pool needs at least 2 rows with a positive se, found 1", fixed = TRUE)
  })

  it("stops when no row has a positive se, under either method", {
    # The only event is at 2, the last age, so every row is a left limit at 0 with se 0.
    pipeline <- one_stratum(2L)
    for (method in c("fixed", "random")) {
      expect_error(do.call(pipeline$run_cif, meta_args(method)), "No CIF row has a positive se to pool", fixed = TRUE)
    }
  })

  it("pools a cohort with an age-0 row as without it", {
    for (cohort in cohorts) {
      pipeline$clear_results()
      table  <- as.data.table(do.call(pipeline$run_cif, cohort)$results)
      pooled <- as.data.table(do.call(pipeline$run_cif, c(cohort, meta_analyze = "fixed"))$results)[order(age)]

      expect_true(any(table$age == 0))
      expect_false(any(pooled$age == 0))
      expect_equal(pooled$cif, hand_pool(table[age != 0], "fixed")$cif, tolerance = 1e-12)
    }
  })

  it("drops a stratum still at F = 0 from that age's pool, which leans the pool up", {
    pipeline$clear_results()
    cohort <- cohorts$pop
    table  <- as.data.table(do.call(pipeline$run_cif, cohort)$results)
    pooled <- as.data.table(do.call(pipeline$run_cif, c(cohort, meta_analyze = "fixed"))$results)
    # A stratum's first cause-1 age carries its left limit, F = 0 with se 0.
    first  <- table[age > 0 & cif == 0, .(birth_year, age)]
    ages   <- intersect(first$age, pooled$age)

    expect_gt(length(ages), 0)
    for (a in ages) {
      others <- table[age == a & se > 0]

      expect_equal(pooled[age == a, n_strata], nrow(others))
      expect_lt(pooled[age == a, n_strata], table[age == a, .N])
      # The pool is the other strata's alone: any weight on the stratum at 0 would lower it.
      expect_equal(pooled[age == a, cif], sum(others$cif / others$se^2) / sum(1 / others$se^2), tolerance = 1e-12)
      expect_gt(pooled[age == a, cif], 0)
    }
  })
})

describe("run_h2", {
  it("returns cached results if they exist", {
    pipeline$clear_results()

    args <- list(
      cif_pop = list(
        index_trait = "SCZ"
      ),
      cif_fh = list(
        index_trait     = "SCZ",
        relatives_trait = "SCZ",
        relatives_kind  = "parents"
      ),
      relatedness = 0.5
    )

    results <- data.table(
      index_trait = c("SCZ"),
      age         = c(1),
      h2          = c(0.098),
      se          = c(0.0254),
      l95         = c(-0.040),
      u95         = c(0.058)
    )

    pipeline$add_results("h2", results, args)

    cached_cif <- do.call(pipeline$run_h2, args)

    expect_dataframe_equal(results, cached_cif$results)
  })

  it("only allows using the same index trait for both CIFs", {
    args <- list(
      cif_pop = list(
        index_trait = "SCZ"
      ),
      cif_fh = list(
        index_trait     = "CAD",
        relatives_trait = "SCZ",
        relatives_kind  = "parents"
      ),
      relatedness = 0.5
    )

    expect_error(do.call(pipeline$run_h2, args))
  })

  it("only allows using the same index trait and relatives trait for family history", {
    args <- list(
      cif_pop = list(
        index_trait = "SCZ"
      ),
      cif_fh = list(
        index_trait     = "SCZ",
        relatives_trait = "CAD",
        relatives_kind  = "parents"
      ),
      relatedness = 0.5
    )

    expect_error(do.call(pipeline$run_h2, args))
  })

  it("only allows using the same stratify_columns for both CIFs", {
    args <- list(
      cif_pop = list(
        index_trait      = "CAD",
        stratify_columns = list("birth_year")
      ),
      cif_fh = list(
        index_trait     = "CAD",
        relatives_trait = "CAD",
        relatives_kind  = "parents"
      ),
      relatedness = 0.5
    )

    expect_error(do.call(pipeline$run_h2, args))
  })

  it("doesn't allow you to use meta-analyzed cifs as input to h2", {
    expect_error(
      pipeline$run_h2(
        cif_pop = list(
          index_trait      = "CAD",
          stratify_columns = list("birth_year"),
          meta_analyze     = "random"
        ),
        cif_fh = list(
          index_trait      = "CAD",
          relatives_trait  = "CAD",
          relatives_kind   = "parents",
          stratify_columns = list("birth_year"),
          meta_analyze     = "random"
        ),
        relatedness  = 0.5
      )
    )
  })

  it("produces different results when meta_analyze is provided", {
    h2 <- pipeline$run_h2(
      cif_pop = list(
        index_trait = "CAD"
      ),
      cif_fh = list(
        index_trait     = "CAD",
        relatives_trait = "CAD",
        relatives_kind  = "parents"
      ),
      relatedness = 0.5
    )

    h2_random_meta <- pipeline$run_h2(
      cif_pop = list(
        index_trait      = "CAD",
        stratify_columns = list("birth_year")
      ),
      cif_fh = list(
        index_trait      = "CAD",
        relatives_trait  = "CAD",
        relatives_kind   = "parents",
        stratify_columns = list("birth_year")
      ),
      relatedness  = 0.5,
      meta_analyze = "random"
    )

    h2_fixed_meta <- pipeline$run_h2(
      cif_pop = list(
        index_trait      = "CAD",
        stratify_columns = list("birth_year")
      ),
      cif_fh = list(
        index_trait      = "CAD",
        relatives_trait  = "CAD",
        relatives_kind   = "parents",
        stratify_columns = list("birth_year")
      ),
      relatedness  = 0.5,
      meta_analyze = "fixed"
    )

    expect_dataframe_not_equal(h2$results, h2_random_meta$results)
    expect_dataframe_not_equal(h2$results, h2_fixed_meta$results)
    expect_dataframe_not_equal(h2_random_meta$results, h2_fixed_meta$results)
  })
})

describe("run_h2_pooled", {
  private     <- pipeline_private(pipeline)
  pooled_args <- function(trait, stratify_columns = list("birth_year")) {
    list(
      cif_pop = list(
        index_trait      = trait,
        stratify_columns = stratify_columns
      ),
      cif_fh = list(
        index_trait      = trait,
        relatives_trait  = trait,
        relatives_kind   = "parents",
        stratify_columns = stratify_columns
      ),
      relatedness = 0.5
    )
  }
  # run_h2's rows at the end of each stratum's h2 table; a stratum whose row there was dropped has none.
  end_rows <- function(args) {
    merge(as.data.table(do.call(pipeline$run_h2, args)$results), h2_table_ends(args), by = c("birth_year", "age"))
  }
  # A pipeline of its own whose cache holds a per-stratum h2 table and population and family-history
  # CIF tables whose h2 tables end at `ends` (birth_year, age), so run_h2_pooled reads the h2 table at
  # those ages. Its stub CIF tables never reach the shared `pipeline`.
  cached_pipeline <- function(args, local, ends) {
    cached <- Pipeline$new(pool = pipeline_tte)
    cif    <- ends[, .(index_trait = "CAD", birth_year, age)]
    cached$add_results("cif", cif, args$cif_pop)
    cached$add_results("cif", cif, args$cif_fh)
    cached$add_results("h2", local, args)
    cached
  }
  hand_pool <- function(rows, weight) {
    h2 <- sum(weight * rows$h2) / sum(weight)
    se <- sqrt(1 / sum(weight))
    c(h2 = h2, se = se, l95 = h2 - 1.96 * se, u95 = h2 + 1.96 * se)
  }
  # A cached per-stratum h2 table: 1991's last row has SE 0, 1992's a missing h2, 1994's an
  # infinite SE and 1995's a negative SE, so only 1990 (at age 2) and 1993 (at age 4) enter.
  cached_local <- data.table(
    index_trait = "CAD",
    age         = c(1, 2, 2, 3, 3, 4, 2, 2),
    birth_year  = c(1990, 1990, 1991, 1991, 1992, 1993, 1994, 1995),
    h2          = c(0.9, 0.3, 0.2, 0.4, NA, 0.5, 0.2, 0.1),
    se          = c(0.1, 0.1, 0.1, 0, 0.1, 0.2, Inf, -0.1),
    l95         = 0,
    u95         = 1
  )
  cached_ends <- cached_local[, .(age = max(age)), by = birth_year]

  it("pools each stratum's run_h2 row at the end of its h2 table with fixed and random weights", {
    args   <- pooled_args("CAD")
    last   <- end_rows(args)
    fixed  <- do.call(pipeline$run_h2_pooled, args)$results
    random <- do.call(pipeline$run_h2_pooled, c(args, method = "random"))$results

    expect_gt(uniqueN(last$age), 1)
    # rwaples/epimight#17: some strata's h2 at their table end was dropped, and they do not enter.
    expect_lt(nrow(last), uniqueN(do.call(pipeline$run_h2, args)$results$birth_year))
    expect_equal(unlist(fixed[, .(h2, se, l95, u95)]), hand_pool(last, 1 / last$se ^ 2))
    expect_equal(unlist(random[, .(h2, se, l95, u95)]), hand_pool(last, 1 / (last$se ^ 2 + var(last$h2))))
  })

  it("reports the strata pooled and the range of their h2 table ends, without sandwich columns", {
    args <- pooled_args("SCZ")
    last <- end_rows(args)
    out  <- do.call(pipeline$run_h2_pooled, args)

    expect_named(out$results, c("index_trait", "n_strata", "age_min", "age_max", "h2", "se", "l95", "u95"))
    expect_equal(out$results$index_trait, "SCZ")
    expect_equal(out$results$n_strata, nrow(last))
    expect_equal(out$results$age_min, min(last$age))
    expect_equal(out$results$age_max, max(last$age))
    expect_null(out$metadata$sandwich)
  })

  it("leaves out strata whose table-end h2 or SE is not finite or whose SE is not positive", {
    args   <- pooled_args("CAD")
    cached <- cached_pipeline(args, cached_local, cached_ends)

    fixed  <- do.call(cached$run_h2_pooled, args)$results
    random <- do.call(cached$run_h2_pooled, c(args, method = "random"))$results
    last   <- cached_local[c(2, 6)]

    expect_equal(fixed$n_strata, 2)
    expect_equal(c(fixed$age_min, fixed$age_max), c(2, 4))
    expect_equal(unlist(fixed[, .(h2, se, l95, u95)]), hand_pool(last, 1 / last$se ^ 2))
    expect_equal(unlist(random[, .(h2, se, l95, u95)]), hand_pool(last, 1 / (last$se ^ 2 + var(last$h2))))
  })

  it("leaves out a stratum whose h2 at the end of its h2 table was dropped, not reading an earlier one", {
    args   <- pooled_args("CAD")
    # 1990's h2 table ends at 3, where it has no row; its row at 2 is not read (rwaples/epimight#17).
    cached <- cached_pipeline(args, cached_local, copy(cached_ends)[birth_year == 1990, age := 3])
    fixed  <- do.call(cached$run_h2_pooled, args)$results

    expect_equal(fixed$n_strata, 1)
    expect_equal(c(fixed$age_min, fixed$age_max), c(4, 4))
    expect_equal(c(fixed$h2, fixed$se), c(0.5, 0.2))
  })

  it("pools a single eligible stratum as that stratum's own row", {
    single <- Pipeline$new(pool = pipeline_tte[birth_year == 2000])
    args   <- pooled_args("CAD")
    last   <- merge(
      as.data.table(do.call(single$run_h2, args)$results), h2_table_ends(args, single), by = c("birth_year", "age")
    )
    pooled <- do.call(single$run_h2_pooled, args)$results

    expect_equal(nrow(last), 1)
    expect_equal(pooled$n_strata, 1)
    expect_identical(pooled$h2, last$h2)
    expect_identical(pooled$se, last$se)
    expect_error(
      do.call(single$run_h2_pooled, c(args, method = "random")),
      "at least 2 eligible strata, found 1"
    )
  })

  it("refuses arguments it cannot pool", {
    expect_error(do.call(pipeline$run_h2_pooled, pooled_args("CAD", list())), "needs `stratify_columns`")
    expect_error(do.call(pipeline$run_h2_pooled, c(pooled_args("CAD"), method = "median")), "not one of allowed values")
    expect_error(do.call(pipeline$run_h2_pooled, c(pooled_args("CAD"), meta_analyze = "fixed")), "not `meta_analyze`")

    args   <- pooled_args("CAD")
    cached <- cached_pipeline(args, cached_local[-c(1, 2, 6)], cached_ends)
    expect_error(do.call(cached$run_h2_pooled, args), "No stratum has a usable h2")
    cached$add_results("h2", cached_local[-(1:2)], args)
    expect_error(do.call(cached$run_h2_pooled, c(args, method = "random")), "found 1")
  })

  it("caches an omitted method as fixed and random separately, until clear_results", {
    pipeline$clear_results()
    args    <- pooled_args("CAD")
    omitted <- do.call(pipeline$run_h2_pooled, args)
    expect_length(private$results$h2_pooled, 1)

    fixed <- do.call(pipeline$run_h2_pooled, c(args, method = "fixed"))
    expect_length(private$results$h2_pooled, 1)
    expect_identical(fixed$results, omitted$results)

    random <- do.call(pipeline$run_h2_pooled, c(args, method = "random"))
    expect_length(private$results$h2_pooled, 2)
    expect_false(isTRUE(all.equal(random$results$h2, fixed$results$h2)))

    pipeline$clear_results()
    expect_length(private$results$h2_pooled, 0)
  })
})

describe("run_rg", {
  rg_args <- list(
    h2_t1 = list(
      cif_pop = list(
        index_trait = "SCZ"
      ),
      cif_fh = list(
        index_trait     = "SCZ",
        relatives_trait = "SCZ",
        relatives_kind  = "half_siblings"
      ),
      relatedness = 0.25
    ),
    h2_t2 = list(
      cif_pop = list(
        index_trait = "CAD"
      ),
      cif_fh = list(
        index_trait     = "CAD",
        relatives_trait = "CAD",
        relatives_kind  = "half_siblings"
      ),
      relatedness = 0.25
    ),
    cif_cross = list(
      index_trait     = "SCZ",
      relatives_trait = "CAD",
      relatives_kind  = "parents"
    ),
    relatedness = 0.5
  )

  it("only allows using the same stratify_columns for both h2s", {
    args <- copy(rg_args)

    args$h2_t1$cif_pop$stratify_columns <- list("birth_year")

    expect_error(do.call(pipeline$run_rg, args))
  })

  it("only allows using the same stratify_columns for h2s and cif_cross", {
    args <- copy(rg_args)

    args$h2_t1$cif_pop$stratify_columns <- list("birth_year")
    args$cif_cross$stratify_columns     <- list()

    expect_error(do.call(pipeline$run_rg, args))
  })

  it("fails when traits are not found", {
    args <- copy(rg_args)
    args$cif_cross$index_trait <- "unknown"
    expect_error(do.call(pipeline$run_rg, args))

    args <- copy(rg_args)
    args$cif_cross$relatives_trait <- "unknown"
    expect_error(do.call(pipeline$run_rg, args))
  })

  it("fails when relatives_kinds are not found", {
    args <- copy(rg_args)
    args$cif_cross$relatives_kind <- "unknown"
    expect_error(do.call(pipeline$run_rg, args))
  })

  it("produces different results when using weighted cif", {
    pipeline$clear_results()

    args <- copy(rg_args)
    args$cif_cross$use_weighted     <- FALSE
    args$h2_t1$cif_pop$use_weighted <- FALSE
    args$h2_t1$cif_fh$use_weighted  <- FALSE
    args$h2_t2$cif_pop$use_weighted <- FALSE
    args$h2_t2$cif_fh$use_weighted  <- FALSE

    rg <- do.call(pipeline$run_rg, args)

    args <- copy(rg_args)
    args$cif_cross$use_weighted     <- TRUE
    args$h2_t1$cif_pop$use_weighted <- TRUE
    args$h2_t1$cif_fh$use_weighted  <- TRUE
    args$h2_t2$cif_pop$use_weighted <- TRUE
    args$h2_t2$cif_fh$use_weighted  <- TRUE

    weighted_rg <- do.call(pipeline$run_rg, args)

    expect_false(rg$results$rg == weighted_rg$results$rg)
  })

  it("produces multiple rows when using stratification", {
    pipeline$clear_results()

    args <- copy(rg_args)
    args$cif_cross$stratify_columns     <- list("birth_year")
    args$h2_t1$cif_pop$stratify_columns <- list("birth_year")
    args$h2_t1$cif_fh$stratify_columns  <- list("birth_year")
    args$h2_t2$cif_pop$stratify_columns <- list("birth_year")
    args$h2_t2$cif_fh$stratify_columns  <- list("birth_year")

    rg <- do.call(pipeline$run_rg, args)

    expect_gt(nrow(rg$results), 1)
  })

  it("produces multiple rows when using stratification", {
    pipeline$clear_results()

    rg <- pipeline$run_rg(
      h2_t1 = list(
        cif_pop = list(
          index_trait      = "SCZ",
          stratify_columns = list("birth_year")
        ),
        cif_fh = list(
          index_trait      = "SCZ",
          relatives_trait  = "SCZ",
          relatives_kind   = "half_siblings",
          stratify_columns = list("birth_year")
        ),
        relatedness  = 0.25
      ),
      h2_t2 = list(
        cif_pop = list(
          index_trait      = "CAD",
          stratify_columns = list("birth_year")
        ),
        cif_fh = list(
          index_trait      = "CAD",
          relatives_trait  = "CAD",
          relatives_kind   = "half_siblings",
          stratify_columns = list("birth_year")
        ),
        relatedness = 0.25
      ),
      cif_cross = list(
        index_trait      = "SCZ",
        relatives_trait  = "CAD",
        relatives_kind   = "parents",
        stratify_columns = list("birth_year")
      ),
      relatedness = 0.5
    )

    expect_gt(nrow(rg$results), 1)
  })

  it("produces single row when using meta_analyze", {
    pipeline$clear_results()

    rg <- pipeline$run_rg(
      h2_t1 = list(
        cif_pop = list(
          index_trait      = "SCZ",
          stratify_columns = list("birth_year")
        ),
        cif_fh = list(
          index_trait      = "SCZ",
          relatives_trait  = "SCZ",
          relatives_kind   = "half_siblings",
          stratify_columns = list("birth_year")
        ),
        relatedness  = 0.25
      ),
      h2_t2 = list(
        cif_pop = list(
          index_trait      = "CAD",
          stratify_columns = list("birth_year")
        ),
        cif_fh = list(
          index_trait      = "CAD",
          relatives_trait  = "CAD",
          relatives_kind   = "half_siblings",
          stratify_columns = list("birth_year")
        ),
        relatedness = 0.25
      ),
      cif_cross = list(
        index_trait      = "SCZ",
        relatives_trait  = "CAD",
        relatives_kind   = "parents",
        stratify_columns = list("birth_year")
      ),
      relatedness  = 0.5,
      meta_analyze = "fixed"
    )

    expect_equal(nrow(rg$results), 1)
  })

  it("returns se/l95/u95 on the rg scale", {
    pipeline$clear_results()

    args <- copy(rg_args)
    args$cif_cross$stratify_columns     <- list("birth_year")
    args$h2_t1$cif_pop$stratify_columns <- list("birth_year")
    args$h2_t1$cif_fh$stratify_columns  <- list("birth_year")
    args$h2_t2$cif_pop$stratify_columns <- list("birth_year")
    args$h2_t2$cif_fh$stratify_columns  <- list("birth_year")

    rg <- do.call(pipeline$run_rg, args)$results

    expect_equal(rg$l95, rg$rg - 1.96 * rg$se)
    expect_equal(rg$u95, rg$rg + 1.96 * rg$se)
  })

  # rwaples/epimight#9: in these birth-year strata, the parents h2 at the end of some strata's h2
  # tables is not positive. Reading an earlier h2 there gave rg of a trait with itself far from 1.
  self_rg_args <- function(trait) {
    h2 <- list(
      cif_pop     = list(index_trait = trait, stratify_columns = list("birth_year")),
      cif_fh      = list(index_trait = trait, relatives_trait = trait, relatives_kind = "parents",
                         stratify_columns = list("birth_year")),
      relatedness = 0.5
    )
    list(h2_t1 = h2, h2_t2 = h2, relatedness = 0.5, cif_cross = h2$cif_fh)
  }
  it("gives rg 1 for a trait with itself in every stratum it reports", {
    for (trait in c("CAD", "SCZ")) {
      rg <- do.call(pipeline$run_rg, self_rg_args(trait))$results

      expect_gt(nrow(rg), 0)
      expect_equal(rg$rg, rep(1, nrow(rg)), tolerance = 1e-10)
      expect_equal(rg$age_h2_t1, rg$age_kc)
    }
  })

  it("drops a stratum whose h2 at the end of its h2 table is not finite and positive", {
    for (trait in c("CAD", "SCZ")) {
      args <- self_rg_args(trait)
      ends <- h2_table_ends(args$h2_t1)
      h2   <- as.data.table(do.call(pipeline$run_h2, args$h2_t1)$results)
      kept <- merge(ends, h2[h2 > 0, .(birth_year, age)], by = c("birth_year", "age"))
      rg   <- do.call(pipeline$run_rg, args)$results

      expect_lt(nrow(kept), uniqueN(h2$birth_year))
      expect_setequal(rg$birth_year, kept$birth_year)
    }
  })

  it("gates a meta-analyzed h2 on the pooled h2 at the stratum's table end, not its own h2", {
    for (trait in c("CAD", "SCZ")) {
      args <- self_rg_args(trait)
      ends <- h2_table_ends(args$h2_t1)
      own  <- as.data.table(do.call(pipeline$run_h2, args$h2_t1)$results)
      args$h2_t1$meta_analyze <- "fixed"
      args$h2_t2$meta_analyze <- "fixed"
      meta <- as.data.table(do.call(pipeline$run_h2, args$h2_t1)$results)
      kept <- ends[age %in% meta[h2 > 0, age]]
      rg   <- do.call(pipeline$run_rg, args)$results

      own_bad <- kept[!own[h2 > 0], on = .(birth_year, age)]$birth_year

      # A kept stratum can still lose its row when calculate_rg is not finite there.
      expect_true(all(rg$birth_year %in% kept$birth_year))
      expect_gt(sum(rg$birth_year %in% own_bad), 0)
    }
  })

  it("says which h2 is not usable when no stratum has a usable h2 at its table end", {
    args <- self_rg_args("CAD")
    ends <- h2_table_ends(args$h2_t1)
    own  <- as.data.table(do.call(pipeline$run_h2, args$h2_t1)$results)
    bad  <- ends[!own[h2 > 0], on = .(birth_year, age)]$birth_year
    keep <- pipeline_tte[!(birth_year %in% setdiff(unique(birth_year), bad))]

    expect_error(
      do.call(Pipeline$new(pool = keep)$run_rg, args),
      'No stratum of the h2 for trait "CAD" has a usable h2 at the end of its h2 table',
      fixed = TRUE
    )
  })
})

describe("run_default_rg", {
  it("produces same results as advanced interface", {
    pipeline$clear_results()

    rg_simple <- pipeline$run_default_rg(
      heritability1 = list(
        trait          = "SCZ",
        relatives_kind = "half_siblings",
        relatedness    = 0.25
      ),
      heritability2 = list(
        trait          = "CAD",
        relatives_kind = "parents",
        relatedness    = 0.5
      )
    )

    rg_advanced <- pipeline$run_rg(
      h2_t1 = list(
        cif_pop = list(
          index_trait = "SCZ"
        ),
        cif_fh = list(
          index_trait     = "SCZ",
          relatives_trait = "SCZ",
          relatives_kind  = "half_siblings"
        ),
        relatedness = 0.25
      ),
      h2_t2 = list(
        cif_pop = list(
          index_trait = "CAD"
        ),
        cif_fh = list(
          index_trait     = "CAD",
          relatives_trait = "CAD",
          relatives_kind  = "parents"
        ),
        relatedness  = 0.5
      ),
      cif_cross = list(
        index_trait     = "SCZ",
        relatives_trait = "CAD",
        relatives_kind  = "parents"
      ),
      relatedness  = 0.5
    )

    expect_dataframe_equal(rg_simple$results, rg_advanced$results)
  })

  it("produces different results when using weighted cif", {
    pipeline$clear_results()

    rg <- pipeline$run_default_rg(
      heritability1 = list(
        trait          = "SCZ",
        relatives_kind = "half_siblings",
        relatedness    = 0.25
      ),
      heritability2 = list(
        trait          = "CAD",
        relatives_kind = "parents",
        relatedness    = 0.5
      ),
      use_weighted_cif = FALSE
    )

    weighted_rg <- pipeline$run_default_rg(
      heritability1 = list(
        trait          = "SCZ",
        relatives_kind = "half_siblings",
        relatedness    = 0.25
      ),
      heritability2 = list(
        trait          = "CAD",
        relatives_kind = "parents",
        relatedness    = 0.5
      ),
      use_weighted_cif = TRUE
    )

    expect_dataframe_not_equal(rg$results, weighted_rg$results)
  })

  it("produces multiple rows when using stratification", {
    pipeline$clear_results()

    rg <- pipeline$run_default_rg(
      heritability1 = list(
        trait          = "SCZ",
        relatives_kind = "half_siblings",
        relatedness    = 0.25
      ),
      heritability2 = list(
        trait          = "CAD",
        relatives_kind = "parents",
        relatedness    = 0.5
      ),
      stratify_columns = list("birth_year")
    )

    expect_gt(nrow(rg$results), 1)
  })

  it("produces single row when using meta-analysis", {
    pipeline$clear_results()

    rg <- pipeline$run_default_rg(
      heritability1 = list(
        trait          = "SCZ",
        relatives_kind = "half_siblings",
        relatedness    = 0.25
      ),
      heritability2 = list(
        trait          = "CAD",
        relatives_kind = "parents",
        relatedness    = 0.5
      ),
      stratify_columns = list("birth_year"),
      meta_analyze     = "fixed"
    )

    expect_equal(nrow(rg$results), 1)
  })
})
