# Quartet divergence.
#
# These check the metric against trees whose answer can be worked out by hand,
# because a tree-comparison statistic that is merely plausible is worse than
# none: it will happily rank reconstructions in the wrong order and nothing
# downstream will notice.
#
# The cases that matter are the two extremes (a tree against itself, and the
# two distinct resolutions of a four-tip tree), the handling of unresolved
# quartets, and whether sampling agrees with exhaustive scoring.

# A caterpillar on `n` tips: node 1 is the root, each internal node has one tip
# child and one internal child. Tips are named t1..tn, t1 nearest the root.
caterpillar_nodes <- function(num_tips){
  internal <- paste0('i', seq_len(num_tips - 1L))
  tips <- paste0('t', seq_len(num_tips))
  node_id <- c(internal, tips)
  parent <- c(
    NA_character_,
    internal[seq_len(num_tips - 2L)],
    internal,
    internal[num_tips - 1L]
  )
  data.frame(
    node_id = node_id,
    parent_node_id = parent,
    stringsAsFactors = FALSE
  )
}

# Two balanced four-tip trees that differ only in how they pair the tips.
pairing_nodes <- function(first_pair, second_pair){
  data.frame(
    node_id = c('root', 'a', 'b', first_pair, second_pair),
    parent_node_id = c(
      NA_character_, 'root', 'root',
      'a', 'a', 'b', 'b'
    ),
    stringsAsFactors = FALSE
  )
}

test_that("a tree scored against itself diverges by zero", {
  nodes <- caterpillar_nodes(8L)
  tips <- paste0('t', 1:8)
  distances <- origin_tip_distances(nodes, tips)
  result <- origin_quartet_divergence(distances, distances)
  expect_equal(result$divergence, 0)
  expect_equal(result$disagree, 0L)
  expect_equal(result$quartets, choose(8L, 4L))
})

test_that("the two resolutions of a four-tip tree diverge completely", {
  # (t1,t2)(t3,t4) against (t1,t3)(t2,t4): one quartet, resolved both ways,
  # and they disagree. Divergence must be exactly 1.
  first <- pairing_nodes(c('t1', 't2'), c('t3', 't4'))
  second <- pairing_nodes(c('t1', 't3'), c('t2', 't4'))
  tips <- paste0('t', 1:4)
  result <- origin_quartet_divergence(
    origin_tip_distances(first, tips),
    origin_tip_distances(second, tips)
  )
  expect_equal(result$quartets, 1L)
  expect_equal(result$compared, 1L)
  expect_equal(result$divergence, 1)
})

test_that("a star tree resolves nothing and is reported, not scored as agreement", {
  # Every tip hangs off the root, so all three pairings of any quartet tie.
  star <- data.frame(
    node_id = c('root', paste0('t', 1:5)),
    parent_node_id = c(NA_character_, rep('root', 5L)),
    stringsAsFactors = FALSE
  )
  tips <- paste0('t', 1:5)
  star_distances <- origin_tip_distances(star, tips)
  caterpillar <- origin_tip_distances(caterpillar_nodes(5L), tips)

  result <- origin_quartet_divergence(star_distances, caterpillar)
  expect_equal(result$unresolved_a, choose(5L, 4L))
  expect_equal(result$unresolved_b, 0L)
  # Nothing is comparable, so divergence is undefined rather than a flattering
  # zero.
  expect_equal(result$compared, 0L)
  expect_true(is.na(result$divergence))
})

test_that("divergence rises as a reconstruction is degraded", {
  nodes <- caterpillar_nodes(10L)
  tips <- paste0('t', 1:10)
  truth <- origin_tip_distances(nodes, tips)

  # Swapping one adjacent tip pair perturbs fewer quartets than interleaving
  # the halves, so the metric has to order them.
  mild_tips <- tips
  mild_tips[c(4L, 5L)] <- tips[c(5L, 4L)]
  mild <- truth[mild_tips, mild_tips]
  dimnames(mild) <- list(tips, tips)

  # Interleaving the two halves breaks the nesting everywhere, rather than in
  # one place.
  severe_tips <- tips[c(1L, 6L, 2L, 7L, 3L, 8L, 4L, 9L, 5L, 10L)]
  severe <- truth[severe_tips, severe_tips]
  dimnames(severe) <- list(tips, tips)

  mild_divergence <- origin_quartet_divergence(truth, mild)$divergence
  severe_divergence <- origin_quartet_divergence(truth, severe)$divergence
  expect_gt(mild_divergence, 0)
  expect_gt(severe_divergence, mild_divergence)
})

test_that("sampling approximates exhaustive scoring", {
  nodes <- caterpillar_nodes(14L)
  tips <- paste0('t', 1:14)
  truth <- origin_tip_distances(nodes, tips)
  shuffled_tips <- tips[c(3:14, 1:2)]
  shuffled <- truth[shuffled_tips, shuffled_tips]
  dimnames(shuffled) <- list(tips, tips)

  exhaustive <- origin_quartet_divergence(truth, shuffled)
  expect_false(exhaustive$sampled)

  sampled <- origin_quartet_divergence(
    truth,
    shuffled,
    max_quartets = 400L,
    seed = 3L
  )
  expect_true(sampled$sampled)
  expect_equal(sampled$quartets, 400L)
  # Unbiased, so within a few standard errors of the exhaustive value.
  standard_error <- sqrt(0.25 / 400)
  expect_lt(
    abs(sampled$divergence - exhaustive$divergence),
    5 * standard_error
  )
})

test_that("mismatched or unlabelled tip sets are refused", {
  nodes <- caterpillar_nodes(6L)
  tips <- paste0('t', 1:6)
  distances <- origin_tip_distances(nodes, tips)
  subset <- distances[1:5, 1:5]
  expect_error(
    origin_quartet_divergence(distances, subset),
    regexp = 'same set of tips'
  )

  unlabelled <- distances
  dimnames(unlabelled) <- NULL
  expect_error(
    origin_quartet_divergence(unlabelled, distances),
    regexp = 'tip labels'
  )

  too_few <- distances[1:3, 1:3]
  expect_error(
    origin_quartet_divergence(too_few, too_few),
    regexp = 'four'
  )
})

test_that("reversing a caterpillar's labels leaves every quartet unchanged", {
  # Not a degenerate case but a real invariance, and a useful check on the
  # four-point implementation: for tips i<j<k<l a caterpillar resolves the
  # quartet as (ij|kl), and reversing the order maps that to (lk|ji), which is
  # the same split. A metric that reported a difference here would be reading
  # tip order rather than topology.
  nodes <- caterpillar_nodes(9L)
  tips <- paste0('t', 1:9)
  truth <- origin_tip_distances(nodes, tips)
  reversed_tips <- rev(tips)
  reversed <- truth[reversed_tips, reversed_tips]
  dimnames(reversed) <- list(tips, tips)
  expect_equal(origin_quartet_divergence(truth, reversed)$divergence, 0)
})
