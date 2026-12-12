# Observation of a recorder, as distinct from its state.
#
# Everything else in the package simulates what a recorder *is*. This file
# models what an experiment *sees*, which is never the same thing: an
# integration is only recovered if its molecule is captured and sequenced, and
# a cBit within a recovered integration can still fail to be read.
#
# The distinction matters more here than it would for a nuclease array, because
# the PALINCODE state encoding stores the wild-type state as 0 and the sparse
# matrices leave zeros implicit. A dropped observation and an unedited cBit then
# look identical. So dropout is not applied by zeroing entries -- that would
# silently turn missing data into evidence of no editing, which biases
# reconstruction toward the root. It is applied by returning an explicit
# observation mask alongside the states, and the mask is what downstream
# encoders must consult to emit missing characters.

#' Dropout configuration for recorder observation
#'
#' Validates and fills in the observation parameters used by
#' `origin_apply_recorder_dropout()`. Every probability is the chance a thing
#' is *recovered*, not the chance it is lost, so 1 means a perfect experiment
#' and the defaults describe one.
#'
#' @export
#' @param integration_recovery Probability that an integration is recovered in
#'   a given cell. A single value, or one per integration.
#' @param cbit_recovery Probability that a cBit is read given that its
#'   integration was recovered. A single value, or one per cBit.
#' @param cell_recovery_concentration Optional Beta concentration controlling
#'   how much per-cell recovery varies around `integration_recovery`. `NULL`
#'   gives every cell the same rate; smaller values spread cells further apart.
#'   Must exceed zero.
#' @return A list with the three validated fields.
#' @note Measured values are a better starting point than invented ones. The
#'   293T line in McKenna lab PALINCODE data recovers a median of about 78% of
#'   its 79 recorders per cell, and per-clone A375 recovery runs lower and far
#'   more variable, which is what `cell_recovery_concentration` is for.
origin_recorder_dropout_config <- function(integration_recovery = 1,
                                           cbit_recovery = 1,
                                           cell_recovery_concentration = NULL){
  integration_recovery <- origin_dropout_probability(
    integration_recovery,
    'integration_recovery'
  )
  cbit_recovery <- origin_dropout_probability(cbit_recovery, 'cbit_recovery')
  if(!is.null(cell_recovery_concentration)){
    if(length(cell_recovery_concentration) != 1L ||
       !is.finite(cell_recovery_concentration) ||
       cell_recovery_concentration <= 0){
      stop('cell_recovery_concentration must be a single positive number.')
    }
    cell_recovery_concentration <- as.numeric(cell_recovery_concentration)
  }
  list(
    integration_recovery = integration_recovery,
    cbit_recovery = cbit_recovery,
    cell_recovery_concentration = cell_recovery_concentration
  )
}

#' @keywords internal
origin_dropout_probability <- function(value, label){
  value <- as.numeric(unlist(value, use.names = FALSE))
  if(length(value) == 0L || anyNA(value) || any(!is.finite(value)) ||
     any(value < 0) || any(value > 1)){
    stop(sprintf('%s must hold probabilities between 0 and 1.', label))
  }
  value
}

#' Apply observation dropout to a PALINCODE state matrix
#'
#' Draws which integrations and cBits an experiment recovers, and reports the
#' states together with the mask of what was seen. States are left untouched;
#' nothing is zeroed. Callers that need a character matrix pass the mask to
#' `origin_palincode_observed_characters()` so unobserved cBits become missing
#' data rather than apparent wild type.
#'
#' @export
#' @param state_matrix Cell-by-position PALINCODE state matrix, as
#'   `physicell_sparse_recording_matrix()` produces.
#' @param model Prepared PALINCODE model.
#' @param config Result of `origin_recorder_dropout_config()`.
#' @param seed Optional seed set before the draws.
#' @return A list with `states` (unchanged), `observed` (a logical cell-by-
#'   position matrix, `TRUE` where a cBit was read), `integration_observed`
#'   (cell-by-integration logical), and `cell_recovery` (each cell's realised
#'   fraction of recovered integrations).
#' @section Side effects: Calls `set.seed()` when `seed` is supplied.
origin_apply_recorder_dropout <- function(state_matrix,
                                          model,
                                          config = origin_recorder_dropout_config(),
                                          seed = NULL){
  if(!isTRUE(model$is_palincode)){
    stop('A PALINCODE model is required to apply recorder dropout.')
  }
  if(!is.null(seed)){
    set.seed(seed)
  }
  num_cells <- nrow(state_matrix)
  num_integrations <- model$num_integrations
  num_cbits <- model$palincode$num_cbits_per_integration
  positions_per_integration <- length(model$output_positions)

  integration_recovery <- origin_dropout_recycle(
    config$integration_recovery,
    num_integrations,
    'integration_recovery',
    'integrations'
  )
  cbit_recovery <- origin_dropout_recycle(
    config$cbit_recovery,
    num_cbits,
    'cbit_recovery',
    'cBits'
  )

  # Per-cell capture efficiency. Without a concentration every cell shares the
  # configured rate; with one, each cell draws its own, which is what produces
  # the long left tail of poorly covered cells that real data shows.
  if(is.null(config$cell_recovery_concentration)){
    cell_scale <- rep(1, num_cells)
  } else{
    concentration <- config$cell_recovery_concentration
    mean_recovery <- mean(integration_recovery)
    if(mean_recovery <= 0 || mean_recovery >= 1){
      cell_scale <- rep(1, num_cells)
    } else{
      drawn <- stats::rbeta(
        num_cells,
        mean_recovery * concentration,
        (1 - mean_recovery) * concentration
      )
      cell_scale <- drawn / mean_recovery
    }
  }

  integration_probability <- outer(cell_scale, integration_recovery)
  integration_probability[integration_probability > 1] <- 1
  integration_observed <- matrix(
    stats::runif(num_cells * num_integrations) < integration_probability,
    num_cells,
    num_integrations
  )

  observed <- matrix(FALSE, num_cells, ncol(state_matrix))
  cbit_columns <- match(model$palincode$cbit_positions, model$output_positions)
  for(integration in seq_len(num_integrations)){
    offset <- (integration - 1L) * positions_per_integration
    for(cbit_index in seq_len(num_cbits)){
      column <- offset + cbit_columns[cbit_index]
      observed[, column] <- integration_observed[, integration] &
        (stats::runif(num_cells) < cbit_recovery[cbit_index])
    }
  }
  dimnames(observed) <- dimnames(state_matrix)

  list(
    states = state_matrix,
    observed = observed,
    integration_observed = integration_observed,
    cell_recovery = rowMeans(integration_observed)
  )
}

#' @keywords internal
origin_dropout_recycle <- function(value, length_out, label, unit){
  if(length(value) == 1L){
    return(rep(value, length_out))
  }
  if(length(value) != length_out){
    stop(sprintf(
      '%s must hold one value or one per %s (%d).',
      label, unit, length_out
    ))
  }
  value
}

#' One-hot PALINCODE characters with unobserved cBits marked missing
#'
#' Wraps `physicell_palincode_character_matrix()` and then blanks the three
#' columns of every cBit the experiment did not read, so a reconstruction sees
#' missing data instead of a confident wild-type call.
#'
#' @export
#' @param state_matrix Cell-by-position PALINCODE state matrix.
#' @param model Prepared PALINCODE model.
#' @param observed Logical cell-by-position mask from
#'   `origin_apply_recorder_dropout()`.
#' @return A dense numeric matrix of one-hot characters whose unobserved
#'   entries are `NA`. Dense because `NA` is not a sparse value: a sparse
#'   matrix stores absence as zero, which is the very conflation this exists to
#'   prevent.
origin_palincode_observed_characters <- function(state_matrix,
                                                 model,
                                                 observed){
  characters <- physicell_palincode_character_matrix(state_matrix, model)
  if(!identical(dim(observed), dim(state_matrix))){
    stop('observed must have the same dimensions as state_matrix.')
  }
  dense <- as.matrix(characters)
  num_cbits <- model$palincode$num_cbits_per_integration
  positions_per_integration <- length(model$output_positions)
  cbit_columns <- match(model$palincode$cbit_positions, model$output_positions)
  for(integration in seq_len(model$num_integrations)){
    offset <- (integration - 1L) * positions_per_integration
    for(cbit_index in seq_len(num_cbits)){
      state_column <- offset + cbit_columns[cbit_index]
      character_block <- (
        (integration - 1L) * num_cbits + cbit_index - 1L
      ) * 3L + seq_len(3L)
      missing_cells <- !observed[, state_column]
      if(any(missing_cells)){
        dense[missing_cells, character_block] <- NA_real_
      }
    }
  }
  dense
}
