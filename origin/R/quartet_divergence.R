# Quartet divergence between a true tree and a reconstruction.
#
# Quartet divergence is the fraction of four-tip subsets on which two trees
# disagree. It is the metric the PALINCODE simulations were scored with, and it
# is preferable to Robinson-Foulds here because it degrades smoothly: moving one
# tip changes a few quartets rather than destroying every split above it.
#
# This is deliberately built on topological tip-to-tip distances rather than on
# the Quartet or TreeDist packages. Distances are what ORIGIN already computes
# from its own node tables, they are equally available from any reconstructed
# tree, and keeping the metric dependency-free means the sweep driver can score
# runs without an optional package being installed.

#' Topological distances between sampled cells
#'
#' Number of divisions separating each pair of cells, counted as nodes along the
#' path through their most recent common ancestor. Derived from
#' `origin_shared_ancestry_depth()`, so it needs no branch lengths and is
#' unaffected by how time is scaled.
#'
#' @export
#' @param nodes Lineage node table carrying `node_id` and `parent_node_id`.
#' @param tip_node_ids Node ids of the cells to compare.
#' @return A symmetric numeric matrix with zero on the diagonal, labelled with
#'   `tip_node_ids`.
origin_tip_distances <- function(nodes, tip_node_ids){
  ancestry <- origin_shared_ancestry_depth(nodes, tip_node_ids)
  depth <- ancestry$depth
  own <- ancestry$tip_depth
  distances <- (own[row(depth)] - depth) + (own[col(depth)] - depth)
  dim(distances) <- dim(depth)
  labels <- as.character(tip_node_ids)
  dimnames(distances) <- list(labels, labels)
  distances
}

#' Quartet divergence between two trees
#'
#' Scores every four-tip subset, or a random sample of them, by the four-point
#' condition: a quartet is resolved as the pairing whose summed distance is
#' strictly smallest, and is unresolved when two pairings tie. Divergence is the
#' fraction of quartets resolved in both trees on which the two disagree.
#'
#' @export
#' @details
#' Exhaustive scoring costs `choose(n, 4)` quartets, which is 3.9 million at 100
#' tips and 10 billion at 1000. Pass `max_quartets` to sample instead: quartets
#' are drawn uniformly without replacement, so the result is an unbiased
#' estimate of the exhaustive value, with a standard error near
#' `sqrt(d * (1 - d) / max_quartets)`. For a sweep that is the right trade, and
#' it is why this function samples rather than refusing large trees.
#'
#' Unresolved quartets are reported rather than silently counted as agreement.
#' A reconstruction that collapses a split has not got it right, and the
#' PALINCODE trees collapse a great deal -- treating that as a match would
#' flatter a reconstruction that is merely uninformative.
#'
#' @param distances_a Tip-to-tip distance matrix for the first tree, with tip
#'   labels on its dimnames; `origin_tip_distances()` produces one.
#' @param distances_b The same for the second tree. Must carry the same tip
#'   labels, in any order.
#' @param max_quartets Optional cap; sample this many quartets instead of
#'   scoring all of them.
#' @param seed Optional seed set before sampling.
#' @return A list with `divergence`, the counts it came from (`compared`,
#'   `agree`, `disagree`), `unresolved_a` and `unresolved_b`, the total
#'   `quartets` examined, and `sampled`, whether sampling was used.
#' @section Side effects: Calls `set.seed()` when `seed` is supplied.
origin_quartet_divergence <- function(distances_a,
                                      distances_b,
                                      max_quartets = NULL,
                                      seed = NULL){
  labels <- origin_quartet_shared_labels(distances_a, distances_b)
  num_tips <- length(labels)
  if(num_tips < 4L){
    stop('Quartet divergence needs at least four shared tips.')
  }
  first <- distances_a[labels, labels, drop = FALSE]
  second <- distances_b[labels, labels, drop = FALSE]
  if(!is.null(seed)){
    set.seed(seed)
  }

  total_quartets <- choose(num_tips, 4)
  sampled <- !is.null(max_quartets) && max_quartets < total_quartets
  if(sampled){
    max_quartets <- as.integer(max_quartets)
    if(is.na(max_quartets) || max_quartets < 1L){
      stop('max_quartets must be a positive whole number.')
    }
    combinations <- origin_sample_quartets(num_tips, max_quartets)
  } else{
    combinations <- utils::combn(num_tips, 4L)
  }

  status_a <- origin_quartet_resolution(first, combinations)
  status_b <- origin_quartet_resolution(second, combinations)
  resolved_both <- status_a > 0L & status_b > 0L
  agree <- sum(resolved_both & status_a == status_b)
  disagree <- sum(resolved_both & status_a != status_b)
  compared <- agree + disagree

  list(
    divergence = if(compared == 0L) NA_real_ else disagree / compared,
    compared = compared,
    agree = agree,
    disagree = disagree,
    unresolved_a = sum(status_a == 0L),
    unresolved_b = sum(status_b == 0L),
    quartets = ncol(combinations),
    sampled = sampled
  )
}

#' @keywords internal
origin_quartet_shared_labels <- function(distances_a, distances_b){
  labels_a <- rownames(distances_a)
  labels_b <- rownames(distances_b)
  if(is.null(labels_a) || is.null(labels_b)){
    stop('Both distance matrices must carry tip labels on their dimnames.')
  }
  if(!identical(labels_a, colnames(distances_a)) ||
     !identical(labels_b, colnames(distances_b))){
    stop('Distance matrices must be labelled identically on rows and columns.')
  }
  shared <- intersect(labels_a, labels_b)
  if(length(shared) != length(labels_a) ||
     length(shared) != length(labels_b)){
    stop('Both trees must describe the same set of tips.')
  }
  shared
}

#' @keywords internal
#' Which pairing each quartet resolves to: 0 unresolved, 1 for (12|34),
#' 2 for (13|24), 3 for (14|23).
origin_quartet_resolution <- function(distances, combinations){
  index <- function(rows, columns){
    distances[cbind(rows, columns)]
  }
  one <- combinations[1L, ]
  two <- combinations[2L, ]
  three <- combinations[3L, ]
  four <- combinations[4L, ]
  pairing_one <- index(one, two) + index(three, four)
  pairing_two <- index(one, three) + index(two, four)
  pairing_three <- index(one, four) + index(two, three)
  smallest <- pmin(pairing_one, pairing_two, pairing_three)
  # The four-point condition resolves a quartet only when one pairing is
  # strictly smallest; a tie is a star and must not be scored as either.
  ties <- (pairing_one == smallest) + (pairing_two == smallest) +
    (pairing_three == smallest)
  status <- integer(length(smallest))
  resolved <- ties == 1L
  status[resolved & pairing_one == smallest] <- 1L
  status[resolved & pairing_two == smallest] <- 2L
  status[resolved & pairing_three == smallest] <- 3L
  status
}

#' @keywords internal
#' Distinct quartets drawn uniformly without replacement. Rejection sampling is
#' used rather than enumerating and subsetting, because enumeration is the cost
#' being avoided.
origin_sample_quartets <- function(num_tips, how_many){
  drawn <- new.env(parent = emptyenv())
  kept <- vector('list', how_many)
  found <- 0L
  attempts <- 0L
  limit <- 100L * how_many + 1000L
  while(found < how_many && attempts < limit){
    attempts <- attempts + 1L
    quartet <- sort(sample.int(num_tips, 4L))
    key <- paste(quartet, collapse = '_')
    if(!is.null(drawn[[key]])){
      next
    }
    assign(key, TRUE, envir = drawn)
    found <- found + 1L
    kept[[found]] <- quartet
  }
  if(found < how_many){
    kept <- kept[seq_len(found)]
  }
  matrix(unlist(kept, use.names = FALSE), nrow = 4L)
}
