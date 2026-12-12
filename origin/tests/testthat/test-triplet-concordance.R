# Rooted triplet concordance.
#
# Checked against trees whose answer can be worked out by hand. The case that
# matters most is the chance floor: three resolutions means two unrelated trees
# agree about a third of the time, so a concordance near 0.33 is no signal at
# all. A metric that reported that as "33% correct" would make an uninformative
# reconstruction look partly right, which is the specific way this number
# invites being misread.

# A rooted caterpillar: i1 is the root, each internal node carries one tip and
# one deeper internal node. t1 is nearest the root, tn deepest.
caterpillar_nodes <- function(num_tips){
  internal <- paste0('i', seq_len(num_tips - 1L))
  tips <- paste0('t', seq_len(num_tips))
  data.frame(
    node_id = c(internal, tips),
    parent_node_id = c(
      NA_character_,
      internal[seq_len(num_tips - 2L)],
      internal,
      internal[num_tips - 1L]
    ),
    stringsAsFactors = FALSE
  )
}

test_that("a tree against itself is perfectly concordant", {
  nodes <- caterpillar_nodes(9L)
  tips <- paste0('t', 1:9)
  depths <- origin_mrca_depths(nodes, tips)
  result <- origin_triplet_concordance(depths, depths)
  expect_equal(result$concordance, 1)
  expect_equal(result$disagree, 0L)
  expect_equal(result$triplets, choose(9L, 3L))
  expect_equal(result$chance, 1 / 3)
})

test_that("the cherry is the pair whose MRCA is deepest", {
  # In a caterpillar the two tips furthest from the root are always the cherry,
  # so every triplet resolves as ((t_j, t_k), t_i) for i < j < k.
  nodes <- caterpillar_nodes(5L)
  tips <- paste0('t', 1:5)
  depths <- origin_mrca_depths(nodes, tips)
  # Of t1, t2, t3: t2 and t3 part later than either parts from t1.
  expect_gt(depths['t2', 't3'], depths['t1', 't2'])
  expect_equal(depths['t1', 't2'], depths['t1', 't3'])
  status <- origin_triplet_resolution(depths, matrix(c(1L, 2L, 3L), nrow = 3L))
  expect_equal(status, 3L)  # ((t2,t3),t1)
})

test_that("a star tree resolves nothing and is not scored as agreement", {
  star <- data.frame(
    node_id = c('root', paste0('t', 1:5)),
    parent_node_id = c(NA_character_, rep('root', 5L)),
    stringsAsFactors = FALSE
  )
  tips <- paste0('t', 1:5)
  star_depths <- origin_mrca_depths(star, tips)
  caterpillar <- origin_mrca_depths(caterpillar_nodes(5L), tips)
  result <- origin_triplet_concordance(star_depths, caterpillar)
  expect_equal(result$unresolved_a, choose(5L, 3L))
  expect_equal(result$unresolved_b, 0L)
  expect_equal(result$compared, 0L)
  expect_true(is.na(result$concordance))
})

test_that("two independent random trees land near the chance floor", {
  # The guard against reading concordance as if zero were the floor. Shuffling
  # tip labels destroys the relationship, and the answer must come out near
  # 1/3, not near 0.
  nodes <- caterpillar_nodes(40L)
  tips <- paste0('t', 1:40)
  truth <- origin_mrca_depths(nodes, tips)
  set.seed(17)
  shuffled_tips <- sample(tips)
  shuffled <- truth[shuffled_tips, shuffled_tips]
  dimnames(shuffled) <- list(tips, tips)
  result <- origin_triplet_concordance(truth, shuffled)
  expect_lt(abs(result$concordance - 1 / 3), 0.12)
})

test_that("concordance falls as a reconstruction is degraded", {
  nodes <- caterpillar_nodes(12L)
  tips <- paste0('t', 1:12)
  truth <- origin_mrca_depths(nodes, tips)

  mild_tips <- tips
  mild_tips[c(5L, 6L)] <- tips[c(6L, 5L)]
  mild <- truth[mild_tips, mild_tips]
  dimnames(mild) <- list(tips, tips)

  severe_tips <- tips[c(1L, 7L, 2L, 8L, 3L, 9L, 4L, 10L, 5L, 11L, 6L, 12L)]
  severe <- truth[severe_tips, severe_tips]
  dimnames(severe) <- list(tips, tips)

  mild_concordance <- origin_triplet_concordance(truth, mild)$concordance
  severe_concordance <- origin_triplet_concordance(truth, severe)$concordance
  expect_lt(mild_concordance, 1)
  expect_lt(severe_concordance, mild_concordance)
})

test_that("triplets read the root, quartets do not", {
  # The real distinction, and the reason triplets suit an irreversible recorder
  # whose ancestral state is known. Reversing a caterpillar's tip order leaves
  # the unrooted topology untouched -- quartet divergence is exactly zero -- but
  # it moves the root, so every triplet's cherry changes. Evidence of the form
  # "a and b share a derived mark that c lacks" is a rooted statement, and this
  # is the metric that registers it.
  nodes <- caterpillar_nodes(9L)
  tips <- paste0('t', 1:9)
  reversed_tips <- rev(tips)

  distances <- origin_tip_distances(nodes, tips)
  reversed_distances <- distances[reversed_tips, reversed_tips]
  dimnames(reversed_distances) <- list(tips, tips)
  expect_equal(
    origin_quartet_divergence(distances, reversed_distances)$divergence,
    0
  )

  depths <- origin_mrca_depths(nodes, tips)
  reversed_depths <- depths[reversed_tips, reversed_tips]
  dimnames(reversed_depths) <- list(tips, tips)
  concordance <- origin_triplet_concordance(depths, reversed_depths)$concordance
  expect_lt(concordance, 0.5)
})

test_that("sampling approximates exhaustive scoring", {
  nodes <- caterpillar_nodes(30L)
  tips <- paste0('t', 1:30)
  truth <- origin_mrca_depths(nodes, tips)
  set.seed(5)
  shuffled_tips <- sample(tips)
  shuffled <- truth[shuffled_tips, shuffled_tips]
  dimnames(shuffled) <- list(tips, tips)

  exhaustive <- origin_triplet_concordance(truth, shuffled)
  sampled <- origin_triplet_concordance(
    truth, shuffled, max_triplets = 600L, seed = 2L
  )
  expect_true(sampled$sampled)
  expect_equal(sampled$triplets, 600L)
  expect_lt(
    abs(sampled$concordance - exhaustive$concordance),
    5 * sqrt(0.25 / 600)
  )
})
