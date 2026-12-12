# Replicated parameter sweeps.
#
# A single simulation at a single parameter setting says almost nothing: the
# Gillespie engine is stochastic, and reconstruction accuracy varies as much
# between replicates of one condition as it does between neighbouring
# conditions. Reporting one run per cell of a parameter grid therefore reports
# noise with the confidence of a measurement.
#
# This driver exists so that does not happen by accident. It requires a
# replicate count, derives a reproducible seed for every single run, and returns
# one row per run rather than a per-condition average -- so the spread is in the
# output and summarising it is a deliberate second step.

#' Expand named parameter vectors into a sweep grid
#'
#' @export
#' @param ... Named vectors, one per parameter to vary.
#' @return A data frame with one row per combination and a `condition` column
#'   numbering them.
#' @examples
#' origin_parameter_grid(edit_rate = c(0.05, 0.1), integrations = c(10, 50))
origin_parameter_grid <- function(...){
  axes <- list(...)
  if(length(axes) == 0L || is.null(names(axes)) || any(!nzchar(names(axes)))){
    stop('Every sweep axis must be named.')
  }
  grid <- expand.grid(axes, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  cbind(condition = seq_len(nrow(grid)), grid)
}

#' Reproducible seeds for a sweep
#'
#' One seed per (condition, replicate), derived from a single base seed so a
#' whole sweep is reproducible from one number, and so no two runs share a seed.
#'
#' @export
#' @details
#' Seeds are `base_seed + (condition - 1) * replicates + replicate`, which is
#' injective over the grid. Distinctness is the point: drawing seeds at random,
#' or reusing one seed per condition, produces replicates that are correlated or
#' identical, and a sweep whose error bars are then meaningless.
#' @param base_seed Single whole number anchoring the sweep.
#' @param num_conditions Number of grid rows.
#' @param replicates Replicates per condition.
#' @return An integer matrix with one row per condition and one column per
#'   replicate.
origin_sweep_seeds <- function(base_seed, num_conditions, replicates){
  base_seed <- origin_sweep_whole_number(base_seed, 'base_seed')
  num_conditions <- origin_sweep_whole_number(
    num_conditions,
    'num_conditions',
    minimum = 1L
  )
  replicates <- origin_sweep_whole_number(
    replicates,
    'replicates',
    minimum = 1L
  )
  offsets <- outer(
    (seq_len(num_conditions) - 1L) * replicates,
    seq_len(replicates),
    '+'
  )
  matrix(
    as.integer(base_seed + offsets),
    num_conditions,
    replicates
  )
}

#' @keywords internal
origin_sweep_whole_number <- function(value, label, minimum = NULL){
  if(length(value) != 1L || is.na(value) || !is.finite(value) ||
     value != round(value)){
    stop(sprintf('%s must be a single whole number.', label))
  }
  value <- as.integer(round(value))
  if(!is.null(minimum) && value < minimum){
    stop(sprintf('%s must be at least %d.', label, minimum))
  }
  value
}

#' Run a replicated parameter sweep
#'
#' Calls `run` once per (condition, replicate) and binds the results into a
#' tidy frame. `run` receives the condition's parameters as a one-row data
#' frame plus the replicate index and that run's seed, and should return a
#' named list or one-row data frame of summary statistics -- a quartet
#' divergence, a recovered-cell count, whatever the sweep is measuring.
#'
#' @export
#' @details
#' Replicates are not averaged here. The returned frame has one row per run and
#' carries the seed that produced it, so a surprising row can be re-run exactly
#' and a plot can show the spread rather than hiding it. Use
#' `origin_summarise_sweep()` when a per-condition summary is wanted, and report
#' the spread alongside the centre.
#'
#' @param grid Sweep grid from `origin_parameter_grid()`, or any data frame with
#'   one row per condition.
#' @param replicates Number of replicates per condition. No default: choosing
#'   it is the point of the function.
#' @param run Function called as `run(parameters, replicate, seed)`.
#' @param base_seed Single whole number anchoring every derived seed.
#' @param on_error One of `'stop'` (default) or `'record'`. With `'record'` a
#'   failing run yields a row whose summary columns are `NA` and whose `error`
#'   column holds the message, so a long sweep is not lost to one bad cell.
#' @param progress Optional function called as `progress(completed, total)`
#'   after each run.
#' @return A data frame with the grid columns, `replicate`, `seed`, the summary
#'   columns returned by `run`, and `error` when `on_error = 'record'`.
origin_run_parameter_sweep <- function(grid,
                                       replicates,
                                       run,
                                       base_seed = 1L,
                                       on_error = c('stop', 'record'),
                                       progress = NULL){
  if(!is.data.frame(grid) || nrow(grid) == 0L){
    stop('grid must be a data frame with at least one condition.')
  }
  if(!is.function(run)){
    stop('run must be a function of (parameters, replicate, seed).')
  }
  on_error <- match.arg(on_error)
  replicates <- origin_sweep_whole_number(replicates, 'replicates', minimum = 1L)
  seeds <- origin_sweep_seeds(base_seed, nrow(grid), replicates)

  total <- nrow(grid) * replicates
  rows <- vector('list', total)
  completed <- 0L
  for(condition in seq_len(nrow(grid))){
    parameters <- grid[condition, , drop = FALSE]
    for(replicate in seq_len(replicates)){
      seed <- seeds[condition, replicate]
      message_text <- NA_character_
      summary_row <- NULL
      if(on_error == 'record'){
        attempt <- try(run(parameters, replicate, seed), silent = TRUE)
        if(inherits(attempt, 'try-error')){
          message_text <- conditionMessage(attr(attempt, 'condition'))
        } else{
          summary_row <- attempt
        }
      } else{
        summary_row <- run(parameters, replicate, seed)
      }
      completed <- completed + 1L
      rows[[completed]] <- origin_sweep_row(
        parameters,
        replicate,
        seed,
        summary_row,
        if(on_error == 'record') message_text else NULL
      )
      if(is.function(progress)){
        progress(completed, total)
      }
    }
  }
  origin_bind_sweep_rows(rows)
}

#' @keywords internal
origin_sweep_row <- function(parameters, replicate, seed, summary_row, error){
  base <- parameters
  rownames(base) <- NULL
  base$replicate <- replicate
  base$seed <- seed
  if(!is.null(summary_row)){
    if(is.list(summary_row) && !is.data.frame(summary_row)){
      summary_row <- as.data.frame(
        summary_row,
        stringsAsFactors = FALSE
      )
    }
    if(!is.data.frame(summary_row) || nrow(summary_row) != 1L){
      stop('run must return a named list or a one-row data frame.')
    }
    rownames(summary_row) <- NULL
    base <- cbind(base, summary_row)
  }
  if(!is.null(error)){
    base$error <- error
  }
  base
}

#' @keywords internal
#' Binds rows that may not share columns, because a recorded failure contributes
#' no summary columns. Missing entries become NA rather than dropping the row.
origin_bind_sweep_rows <- function(rows){
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  filled <- lapply(rows, function(row){
    absent <- setdiff(columns, names(row))
    for(column in absent){
      row[[column]] <- NA
    }
    row[, columns, drop = FALSE]
  })
  do.call(rbind, filled)
}

#' Summarise a sweep across replicates
#'
#' @export
#' @details
#' Reports the standard deviation and the replicate count next to the mean, not
#' because every plot needs them but because a mean without them is what the
#' sweep driver exists to stop being reported.
#' @param results Output of `origin_run_parameter_sweep()`.
#' @param value Name of the column to summarise.
#' @param by Grid columns to group on. Defaults to every column that is not
#'   `replicate`, `seed`, `error`, or `value`.
#' @return A data frame with one row per group carrying `mean`, `sd`, `n`, and
#'   the number of non-missing values.
origin_summarise_sweep <- function(results, value, by = NULL){
  if(!is.data.frame(results) || !(value %in% names(results))){
    stop('value must name a column of results.')
  }
  if(is.null(by)){
    by <- setdiff(names(results), c(value, 'replicate', 'seed', 'error'))
  }
  if(length(by) == 0L){
    stop('At least one grouping column is required.')
  }
  groups <- results[, by, drop = FALSE]
  keys <- do.call(paste, c(unname(as.list(groups)), list(sep = '\r')))
  split_values <- split(results[[value]], keys)
  split_groups <- split(seq_len(nrow(results)), keys)
  summary_rows <- lapply(names(split_values), function(key){
    observations <- split_values[[key]]
    present <- observations[!is.na(observations)]
    row <- groups[split_groups[[key]][1L], , drop = FALSE]
    rownames(row) <- NULL
    row$mean <- if(length(present) == 0L) NA_real_ else mean(present)
    row$sd <- if(length(present) < 2L) NA_real_ else stats::sd(present)
    row$n <- length(observations)
    row$n_present <- length(present)
    row
  })
  result <- do.call(rbind, summary_rows)
  result[order(result[[by[1L]]]), , drop = FALSE]
}
