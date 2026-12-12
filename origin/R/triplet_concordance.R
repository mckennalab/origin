# Rooted triplet concordance between two trees.
#
# A triplet is the atomic unit of evidence for an irreversible recorder. What a
# shared edit actually licenses is the statement "a and b share a derived mark
# that c lacks" -- a rooted triplet ((a,b),c).
#
# The distinction from a quartet is that a triplet reads the root and a quartet
# does not. Reverse a caterpillar's tip order and the quartets are untouched
# while every triplet's cherry changes; the test file pins this. So when the
# ancestral state is known, triplets use information quartets discard. It is
# tempting to add that triplets must therefore resolve more often than quartets
# on a sparse recorder -- that is not true in general, and which resolves more
# depends on the tree.
#
# Triplets need a root, and these trees have a principled one: edits are
# irreversible, so the ancestral state is the all-unedited barcode. Rooting on an
# all-zero outgroup makes every triplet well defined rather than dependent on an
# arbitrary midpoint.
#
# Concordance is reported rather than divergence because the intended use is
# comparing two independent reconstructions of the same cells -- split the
# characters in half, rebuild each, and ask how often they agree. That is a
# stronger claim than a bootstrap, which resamples the same characters and so
# cannot see systematic error. Note the chance level: three resolutions, so
# unrelated trees agree about one time in three, and 0.33 is the floor to read
# against, not zero.

#' Most recent common ancestor depth for sampled cells
#'
#' Depth of each pair's most recent common ancestor, counted in nodes from the
#' root. This is the rooted quantity rooted triplets are read from: of the three
#' pairs in a triplet, the one whose MRCA is deepest is the cherry.
#'
#' @export
#' @param nodes Lineage node table carrying `node_id` and `parent_node_id`.
#' @param tip_node_ids Node ids of the cells to compare.
#' @return A symmetric integer matrix labelled with `tip_node_ids`.
origin_mrca_depths <- function(nodes, tip_node_ids){
  ancestry <- origin_shared_ancestry_depth(nodes, tip_node_ids)
  depth <- ancestry$depth
  labels <- as.character(tip_node_ids)
  dimnames(depth) <- list(labels, labels)
  depth
}

#' Rooted triplet concordance between two trees
#'
#' Scores every three-tip subset, or a random sample of them. A triplet resolves
#' to the pair whose most recent common ancestor is strictly deepest; a tie for
#' deepest is unresolved. Concordance is the fraction of triplets resolved in
#' both trees on which the two agree.
#'
#' @export
#' @details
#' Exhaustive scoring costs `choose(n, 3)`, which is 17 million at 469 tips. Pass
#' `max_triplets` to sample uniformly without replacement instead; the estimate
#' is unbiased with a standard error near `sqrt(c * (1 - c) / max_triplets)`.
#'
#' Unresolved triplets are reported separately rather than counted as agreement,
#' for the same reason as in `origin_quartet_divergence()`: a reconstruction that
#' fails to resolve a triplet has not recovered it.
#'
#' @param depths_a MRCA depth matrix for the first tree, labelled with tip names;
#'   `origin_mrca_depths()` produces one.
#' @param depths_b The same for the second tree, over the same tips.
#' @param max_triplets Optional cap; sample this many instead of scoring all.
#' @param seed Optional seed set before sampling.
#' @return A list with `concordance`, the counts behind it (`compared`, `agree`,
#'   `disagree`), `unresolved_a`, `unresolved_b`, the `triplets` examined,
#'   `sampled`, and `chance`, the 1/3 agreement expected between unrelated trees.
#' @section Side effects: Calls `set.seed()` when `seed` is supplied.
origin_triplet_concordance <- function(depths_a,
                                       depths_b,
                                       max_triplets = NULL,
                                       seed = NULL){
  labels <- origin_quartet_shared_labels(depths_a, depths_b)
  num_tips <- length(labels)
  if(num_tips < 3L){
    stop('Triplet concordance needs at least three shared tips.')
  }
  first <- depths_a[labels, labels, drop = FALSE]
  second <- depths_b[labels, labels, drop = FALSE]
  if(!is.null(seed)){
    set.seed(seed)
  }

  total <- choose(num_tips, 3)
  sampled <- !is.null(max_triplets) && max_triplets < total
  if(sampled){
    max_triplets <- as.integer(max_triplets)
    if(is.na(max_triplets) || max_triplets < 1L){
      stop('max_triplets must be a positive whole number.')
    }
    combinations <- origin_sample_subsets(num_tips, 3L, max_triplets)
  } else{
    combinations <- utils::combn(num_tips, 3L)
  }

  status_a <- origin_triplet_resolution(first, combinations)
  status_b <- origin_triplet_resolution(second, combinations)
  resolved_both <- status_a > 0L & status_b > 0L
  agree <- sum(resolved_both & status_a == status_b)
  disagree <- sum(resolved_both & status_a != status_b)
  compared <- agree + disagree

  list(
    concordance = if(compared == 0L) NA_real_ else agree / compared,
    compared = compared,
    agree = agree,
    disagree = disagree,
    unresolved_a = sum(status_a == 0L),
    unresolved_b = sum(status_b == 0L),
    triplets = ncol(combinations),
    sampled = sampled,
    chance = 1 / 3
  )
}

#' @keywords internal
#' Which pair is the cherry: 0 unresolved, 1 for ((1,2),3), 2 for ((1,3),2),
#' 3 for ((2,3),1).
origin_triplet_resolution <- function(depths, combinations){
  index <- function(rows, columns){
    depths[cbind(rows, columns)]
  }
  one <- combinations[1L, ]
  two <- combinations[2L, ]
  three <- combinations[3L, ]
  pair_one <- index(one, two)
  pair_two <- index(one, three)
  pair_three <- index(two, three)
  deepest <- pmax(pair_one, pair_two, pair_three)
  # The cherry is the strictly deepest pair. Two pairs at the same depth mean
  # the triplet is a star at that node and must not be scored either way.
  ties <- (pair_one == deepest) + (pair_two == deepest) + (pair_three == deepest)
  status <- integer(length(deepest))
  resolved <- ties == 1L
  status[resolved & pair_one == deepest] <- 1L
  status[resolved & pair_two == deepest] <- 2L
  status[resolved & pair_three == deepest] <- 3L
  status
}

#' @keywords internal
#' Distinct subsets of a given size, drawn uniformly without replacement.
origin_sample_subsets <- function(num_tips, size, how_many){
  drawn <- new.env(parent = emptyenv())
  kept <- vector('list', how_many)
  found <- 0L
  attempts <- 0L
  limit <- 100L * how_many + 1000L
  while(found < how_many && attempts < limit){
    attempts <- attempts + 1L
    subset <- sort(sample.int(num_tips, size))
    key <- paste(subset, collapse = '_')
    if(!is.null(drawn[[key]])){
      next
    }
    assign(key, TRUE, envir = drawn)
    found <- found + 1L
    kept[[found]] <- subset
  }
  if(found < how_many){
    kept <- kept[seq_len(found)]
  }
  matrix(unlist(kept, use.names = FALSE), nrow = size)
}
