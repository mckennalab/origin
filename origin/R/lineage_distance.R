# Ground-truth relatedness read off a recorded lineage.
#
# Anything that scores a measurement against "how related are these two cells
# really" needs the answer from the lineage the simulator wrote down, not from
# a reconstruction of it. That is what lives here.

#' Shared ancestry depth between sampled cells
#'
#' For every pair of sampled cells, the number of ancestral nodes they have in
#' common, counted from the root. Two cells that split at the last division
#' share everything but their own node; two cells whose lineages parted at the
#' root share only it. The count is a monotone measure of relatedness and
#' needs no branch lengths, so it is unaffected by how time is scaled.
#'
#' @export
#' @details
#' Ancestor paths are written root-first into one matrix, one row per cell.
#' A row shorter than the deepest is padded with the negative of its own tip
#' index, a value no other row can hold and no node index can collide with.
#' Two paths in a tree agree on a prefix and never agree again once they have
#' parted, so the number of positions at which two rows match is exactly the
#' length of their shared prefix, and the whole matrix is one pass per depth
#' rather than one pass per pair.
#'
#' @param nodes Lineage node table carrying `node_id` and `parent_node_id`,
#'   with `NA` parents at the roots, as `simulate_gillespie_population()`
#'   returns.
#' @param tip_node_ids Node ids of the cells to compare; they need not be
#'   leaves, but each must appear in `nodes`.
#' @return A list with `depth`, the integer matrix of shared ancestor counts
#'   with one row and column per entry of `tip_node_ids`, and `tip_depth`, the
#'   number of nodes on each cell's own path from the root.
#' @note Costs one `n`-by-`n` pass per level of the deepest path, so memory
#'   grows with the square of the number of cells compared.
origin_shared_ancestry_depth <- function(nodes, tip_node_ids){
  if(!is.data.frame(nodes) ||
     !all(c('node_id', 'parent_node_id') %in% names(nodes))){
    stop('nodes must be a lineage table with node_id and parent_node_id.')
  }
  tip_indices <- match(as.character(tip_node_ids), nodes$node_id)
  if(anyNA(tip_indices)){
    stop('Every tip_node_ids entry must name a row of nodes.')
  }
  parent_index <- match(nodes$parent_node_id, nodes$node_id)
  paths <- lapply(tip_indices, function(index){
    path <- integer()
    while(!is.na(index)){
      path <- c(index, path)
      index <- parent_index[index]
    }
    path
  })
  tip_depth <- vapply(paths, length, integer(1))
  deepest <- max(tip_depth)
  layout <- matrix(0L, length(paths), deepest)
  for(row in seq_along(paths)){
    layout[row, seq_len(tip_depth[row])] <- paths[[row]]
    if(tip_depth[row] < deepest){
      layout[row, seq.int(tip_depth[row] + 1L, deepest)] <- -tip_indices[row]
    }
  }
  depth <- matrix(0L, length(paths), length(paths))
  for(level in seq_len(deepest)){
    depth <- depth + outer(layout[, level], layout[, level], '==')
  }
  # A row matches its own padding, which would count a shallow cell as sharing
  # the deepest path with itself. Off-diagonal pairs are unaffected, since no
  # two rows pad with the same value, but the diagonal has to be set back to
  # what each cell actually has.
  diag(depth) <- tip_depth
  list(depth = depth, tip_depth = tip_depth)
}

#' Divisions separating each pair of sampled cells
#'
#' Converts `origin_shared_ancestry_depth()` into the quantity that reads more
#' naturally on a plot: how many divisions ago a pair parted, averaged over the
#' two cells, so a pair of siblings scores near zero and a pair that split at
#' the root scores the depth of the tree.
#'
#' @export
#' @param ancestry Result of `origin_shared_ancestry_depth()`.
#' @return A numeric matrix of mean divisions since the split, with zero on the
#'   diagonal.
origin_divisions_since_split <- function(ancestry){
  depth <- ancestry$depth
  own <- ancestry$tip_depth
  ((own[row(depth)] - depth) + (own[col(depth)] - depth)) / 2
}
