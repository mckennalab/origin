# Observation dropout.
#
# The property these pin is the one the file was written for: dropout must
# produce *missing* data, not apparent wild type. The PALINCODE encoding stores
# the unedited state as 0 and the character matrix encodes it as the absence of
# any indicator, so an unobserved cBit zeroed out is indistinguishable from a
# cBit that was read and found unedited. A simulator that conflates the two
# reports more unedited recorders than the experiment saw, which biases
# reconstruction toward the root and makes a recorder look better calibrated
# than it is.

dropout_model <- function(num_cbits = 2L){
  prepare_palincode_recording_model(list(
    cell_type_dict = list(
      founder_cell_type = 'founder',
      cell_type_params = list(founder = list(cell_cycle_length = 24))
    ),
    max_bc_ints_per_cell = list(3L),
    palincode_adapter = list(num_cbits_per_integration = num_cbits)
  ))
}

dropout_states <- function(model, num_cells = 50L){
  positions <- length(model$output_positions) * model$num_integrations
  states <- matrix(
    0L,
    num_cells,
    positions,
    dimnames = list(paste0('cell_', seq_len(num_cells)), NULL)
  )
  # Put every cell in the `left` state everywhere, so any zero appearing later
  # can only have come from the observation layer.
  states[] <- 1L
  states
}

test_that("a recovery probability of one observes everything", {
  model <- dropout_model()
  states <- dropout_states(model)
  result <- origin_apply_recorder_dropout(
    states,
    model,
    origin_recorder_dropout_config(),
    seed = 1L
  )
  expect_true(all(result$observed))
  expect_equal(result$cell_recovery, rep(1, nrow(states)))
})

test_that("a recovery probability of zero observes nothing but keeps the states", {
  model <- dropout_model()
  states <- dropout_states(model)
  result <- origin_apply_recorder_dropout(
    states,
    model,
    origin_recorder_dropout_config(integration_recovery = 0),
    seed = 1L
  )
  expect_false(any(result$observed))
  # The states are the simulation's truth and must survive untouched; only the
  # mask records what an experiment managed to see.
  expect_identical(result$states, states)
})

test_that("unobserved cBits become NA rather than apparent wild type", {
  # This is the whole point. With half the integrations lost, the character
  # matrix must carry NA for them -- not zeros, which would read as "observed
  # and unedited".
  model <- dropout_model()
  states <- dropout_states(model)
  result <- origin_apply_recorder_dropout(
    states,
    model,
    origin_recorder_dropout_config(integration_recovery = 0.5),
    seed = 42L
  )
  characters <- origin_palincode_observed_characters(
    states,
    model,
    result$observed
  )
  expect_true(anyNA(characters))
  expect_equal(sum(is.na(characters)), sum(!result$observed) * 3L)

  # Every cell is genuinely edited, so any non-missing entry must be a mark.
  # A zero that is not NA would be exactly the conflation being guarded.
  observed_entries <- characters[!is.na(characters)]
  expect_equal(sum(observed_entries), sum(result$observed))
})

test_that("per-cell dispersion spreads recovery across cells", {
  model <- dropout_model()
  states <- dropout_states(model, num_cells = 400L)
  uniform <- origin_apply_recorder_dropout(
    states,
    model,
    origin_recorder_dropout_config(integration_recovery = 0.6),
    seed = 7L
  )
  dispersed <- origin_apply_recorder_dropout(
    states,
    model,
    origin_recorder_dropout_config(
      integration_recovery = 0.6,
      cell_recovery_concentration = 1.5
    ),
    seed = 7L
  )
  expect_gt(
    stats::sd(dispersed$cell_recovery),
    stats::sd(uniform$cell_recovery)
  )
  # Both should still land near the configured mean.
  expect_lt(abs(mean(dispersed$cell_recovery) - 0.6), 0.12)
})

test_that("configuration rejects values that are not probabilities", {
  expect_error(
    origin_recorder_dropout_config(integration_recovery = 1.5),
    regexp = 'probabilit'
  )
  expect_error(
    origin_recorder_dropout_config(cbit_recovery = -0.1),
    regexp = 'probabilit'
  )
  expect_error(
    origin_recorder_dropout_config(cell_recovery_concentration = 0),
    regexp = 'positive'
  )
})

test_that("a per-cBit recovery vector of the wrong length is rejected", {
  model <- dropout_model(num_cbits = 2L)
  states <- dropout_states(model)
  expect_error(
    origin_apply_recorder_dropout(
      states,
      model,
      origin_recorder_dropout_config(cbit_recovery = c(0.9, 0.8, 0.7))
    ),
    regexp = 'one per'
  )
})

test_that("dropout is reproducible from its seed", {
  model <- dropout_model()
  states <- dropout_states(model)
  config <- origin_recorder_dropout_config(integration_recovery = 0.5)
  first <- origin_apply_recorder_dropout(states, model, config, seed = 99L)
  second <- origin_apply_recorder_dropout(states, model, config, seed = 99L)
  expect_identical(first$observed, second$observed)
})
