# PALINCODE recorder configuration and encoding.
#
# PALINCODE is named in the package description as a supported recorder but had
# no tests. These pin the two things a PALINCODE run can get silently wrong.
#
# The first is the outcome fractions. Left, right and both are a partition of
# what happens when a cBit is edited, so they have to sum to one; a set that
# does not is a specification error, and if it is accepted the simulator runs
# anyway and quietly reports a left/right balance nobody asked for -- the very
# quantity the PALINCODE experiments are measuring.
#
# The second is the four-state encoding. A palindromic cBit has three edited
# states, not two, and the `both` state is the one most easily lost: collapsing
# it into "edited" loses the distinction between a cBit that was hit twice and
# one that was hit once, and with it the evidence about whether dual editing is
# simultaneous or sequential.

palincode_params <- function(adapter = list()){
  list(
    cell_type_dict = list(
      founder_cell_type = 'founder',
      cell_type_params = list(founder = list(cell_cycle_length = 24))
    ),
    max_bc_ints_per_cell = list(2L),
    palincode_adapter = adapter
  )
}

test_that("the outcome fractions must be a partition", {
  expect_error(
    prepare_palincode_recording_model(palincode_params(list(
      left_edit_fraction = 0.5,
      right_edit_fraction = 0.5,
      both_edit_fraction = 0.5
    ))),
    regexp = 'fraction|sum|1'
  )

  model <- prepare_palincode_recording_model(palincode_params(list(
    left_edit_fraction = 0.6,
    right_edit_fraction = 0.3,
    both_edit_fraction = 0.1
  )))
  # One row per cBit, columns left/right/both: each row is the partition.
  fractions <- model$palincode$outcome_fractions
  expect_equal(colnames(fractions), c('left', 'right', 'both'))
  expect_equal(unname(rowSums(fractions)), rep(1, nrow(fractions)))
})

test_that("an asymmetric balance survives into the model per cBit", {
  # The left/right asymmetry is the paper's central observation, so a
  # per-cBit vector has to arrive intact rather than being collapsed to a
  # scalar or silently averaged.
  model <- prepare_palincode_recording_model(palincode_params(list(
    num_cbits_per_integration = 2L,
    left_edit_fraction = c(0.8, 0.2),
    right_edit_fraction = c(0.15, 0.75),
    both_edit_fraction = c(0.05, 0.05)
  )))
  fractions <- model$palincode$outcome_fractions
  expect_equal(unname(fractions[, 'left']), c(0.8, 0.2))
  expect_equal(unname(fractions[, 'right']), c(0.15, 0.75))
  expect_equal(unname(rowSums(fractions)), c(1, 1))
})

test_that("the state encoding keeps all four states distinct", {
  model <- prepare_palincode_recording_model(palincode_params())
  encoding <- model$palincode$state_encoding
  expect_equal(
    encoding,
    c(wild_type = 0L, left = 1L, right = 2L, both = 3L)
  )
  expect_equal(length(unique(encoding)), 4L)
})

test_that("one-hot characters give each cBit three columns and wild type none", {
  skip_if_not_installed('Matrix')
  model <- prepare_palincode_recording_model(palincode_params(list(
    num_cbits_per_integration = 2L
  )))
  positions_per_integration <- length(model$output_positions)
  states <- matrix(
    0L,
    4L,
    positions_per_integration * model$num_integrations,
    dimnames = list(paste0('cell_', 1:4), NULL)
  )
  cbit_columns <- match(
    model$palincode$cbit_positions,
    model$output_positions
  )
  # One cell per state, all on the first cBit of the first integration.
  states[2L, cbit_columns[1L]] <- 1L
  states[3L, cbit_columns[1L]] <- 2L
  states[4L, cbit_columns[1L]] <- 3L

  characters <- physicell_palincode_character_matrix(states, model)
  expect_equal(ncol(characters), model$num_integrations * 2L * 3L)

  dense <- as.matrix(characters)
  # Wild type is the all-zero row: it is encoded by the absence of a mark, so
  # it must not set any indicator.
  expect_equal(sum(dense[1L, ]), 0)
  # The three edited states each set exactly one, and all three differ.
  expect_equal(unname(rowSums(dense[2:4, ])), c(1, 1, 1))
  marks <- apply(dense[2:4, ], 1L, function(row) which(row > 0))
  expect_equal(length(unique(marks)), 3L)
})

test_that("a state outside the encoding is rejected, not rounded", {
  skip_if_not_installed('Matrix')
  model <- prepare_palincode_recording_model(palincode_params())
  positions_per_integration <- length(model$output_positions)
  states <- matrix(
    0L,
    1L,
    positions_per_integration * model$num_integrations
  )
  cbit_column <- match(
    model$palincode$cbit_positions[1L],
    model$output_positions
  )
  states[1L, cbit_column] <- 4L
  expect_error(
    physicell_palincode_character_matrix(states, model),
    regexp = 'state|encoding'
  )
})

test_that("a non-PALINCODE model cannot be encoded as PALINCODE characters", {
  expect_error(
    physicell_palincode_character_matrix(matrix(0L, 1L, 1L), list()),
    regexp = 'PALINCODE'
  )
})
