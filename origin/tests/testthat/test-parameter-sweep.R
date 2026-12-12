# Replicated parameter sweeps.
#
# The failure this guards is quiet and was the reason the driver was written:
# a sweep that runs one simulation per grid cell, or that gives every replicate
# of a condition the same seed, produces output that looks like a measurement
# and is noise. So the seeds have to be distinct across every run, the
# replicates have to survive into the output rather than being averaged away,
# and a summary has to carry its spread.

test_that("a grid numbers every combination and requires named axes", {
  grid <- origin_parameter_grid(
    edit_rate = c(0.05, 0.1),
    integrations = c(10L, 50L)
  )
  expect_equal(nrow(grid), 4L)
  expect_equal(grid$condition, 1:4)
  expect_true(all(c('edit_rate', 'integrations') %in% names(grid)))
  expect_error(origin_parameter_grid(c(1, 2)), regexp = 'named')
})

test_that("every run in a sweep gets its own seed", {
  # Distinctness is the property. Replicates sharing a seed are the same run
  # reported twice, and a sweep built that way has error bars of zero.
  seeds <- origin_sweep_seeds(1000L, num_conditions = 6L, replicates = 4L)
  expect_equal(dim(seeds), c(6L, 4L))
  expect_equal(length(unique(as.vector(seeds))), 24L)
})

test_that("seeds are reproducible from the base seed alone", {
  expect_identical(
    origin_sweep_seeds(7L, 3L, 3L),
    origin_sweep_seeds(7L, 3L, 3L)
  )
  expect_false(identical(
    origin_sweep_seeds(7L, 3L, 3L),
    origin_sweep_seeds(8L, 3L, 3L)
  ))
})

test_that("a sweep returns one row per run, keeping replicates apart", {
  grid <- origin_parameter_grid(rate = c(0.1, 0.2, 0.3))
  seen <- list()
  results <- origin_run_parameter_sweep(
    grid,
    replicates = 3L,
    base_seed = 500L,
    run = function(parameters, replicate, seed){
      seen[[length(seen) + 1L]] <<- seed
      list(score = parameters$rate * 100 + replicate)
    }
  )
  expect_equal(nrow(results), 9L)
  expect_true(all(c('rate', 'replicate', 'seed', 'score') %in% names(results)))
  # Replicates are not collapsed: three distinct scores survive per condition.
  expect_equal(length(unique(results$score)), 9L)
  # The seed handed to `run` is the one recorded, so a row can be re-run.
  expect_equal(unlist(seen), results$seed)
  expect_equal(length(unique(results$seed)), 9L)
})

test_that("a run may return a one-row data frame as well as a list", {
  grid <- origin_parameter_grid(rate = 0.1)
  results <- origin_run_parameter_sweep(
    grid,
    replicates = 2L,
    run = function(parameters, replicate, seed){
      data.frame(score = replicate, label = 'a', stringsAsFactors = FALSE)
    }
  )
  expect_equal(results$score, c(1, 2))
  expect_equal(results$label, c('a', 'a'))
})

test_that("a failing run aborts by default and can be recorded instead", {
  grid <- origin_parameter_grid(rate = c(0.1, 0.2))
  failing <- function(parameters, replicate, seed){
    if(parameters$rate > 0.15){
      stop('deliberate failure')
    }
    list(score = 1)
  }
  expect_error(
    origin_run_parameter_sweep(grid, replicates = 1L, run = failing),
    regexp = 'deliberate failure'
  )

  recorded <- origin_run_parameter_sweep(
    grid,
    replicates = 1L,
    run = failing,
    on_error = 'record'
  )
  expect_equal(nrow(recorded), 2L)
  # The surviving condition keeps its score; the failure is a row with the
  # message, not a gap that shifts everything after it.
  expect_equal(recorded$score, c(1, NA))
  expect_true(is.na(recorded$error[1L]))
  expect_match(recorded$error[2L], 'deliberate failure')
})

test_that("the summary reports spread next to the centre", {
  grid <- origin_parameter_grid(rate = c(0.1, 0.2))
  results <- origin_run_parameter_sweep(
    grid,
    replicates = 5L,
    run = function(parameters, replicate, seed){
      list(score = parameters$rate + replicate / 100)
    }
  )
  summary_table <- origin_summarise_sweep(results, 'score', by = 'rate')
  expect_equal(nrow(summary_table), 2L)
  expect_true(all(c('mean', 'sd', 'n', 'n_present') %in% names(summary_table)))
  expect_equal(summary_table$n, c(5L, 5L))
  expect_true(all(summary_table$sd > 0))
  expect_equal(summary_table$mean[1L], 0.1 + mean(1:5) / 100)
})

test_that("a summary of a single replicate reports no standard deviation", {
  # Rather than a misleading zero: one run has no spread to report.
  grid <- origin_parameter_grid(rate = 0.1)
  results <- origin_run_parameter_sweep(
    grid,
    replicates = 1L,
    run = function(parameters, replicate, seed) list(score = 1)
  )
  summary_table <- origin_summarise_sweep(results, 'score', by = 'rate')
  expect_true(is.na(summary_table$sd))
})

test_that("replicates below one are refused", {
  grid <- origin_parameter_grid(rate = 0.1)
  expect_error(
    origin_run_parameter_sweep(
      grid,
      replicates = 0L,
      run = function(parameters, replicate, seed) list(score = 1)
    ),
    regexp = 'at least 1'
  )
})
