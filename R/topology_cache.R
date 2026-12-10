# GPL (>= 3). Preparation adapted from ape::prop.part, ape 5.8-1
# (ape authors; original algorithm and preparation preserved).
# Hash backend from frozen 4B.8A; no alteration of another namespace.
.hash_supported <- function() {
  if (!isTRUE(utils::packageVersion("ape") == package_version("5.8-1"))) return(FALSE)
  if (!identical(Sys.getlocale("LC_COLLATE"), "C")) return(FALSE)
  expected <- quote({
    obj <- .getTreesFromDotdotdot(...)
    ntree <- length(obj)
    if (ntree == 1) check.labels <- FALSE
    if (check.labels) obj <- .compressTipLabel(obj)
    class(obj) <- NULL
    for (i in 1:ntree) storage.mode(obj[[i]]$Nnode) <- "integer"
    class(obj) <- "multiPhylo"
    obj <- reorder(obj, "postorder")
    nTips <- length(obj[[1]]$tip.label)
    clades <- prop_part2(obj, nTips)
    attr(clades, "labels") <- obj[[1]]$tip.label
    clades
  })
  identical(body(ape::prop.part), expected) &&
    identical(formals(ape::prop.part), formals(function(..., check.labels=TRUE) NULL))
}

.prop_part_hash <- function(x) {
  obj <- utils::getFromNamespace(".getTreesFromDotdotdot", "ape")(x)
  ntree <- length(obj)
  if (ntree != 1L) obj <- utils::getFromNamespace(".compressTipLabel", "ape")(obj)
  class(obj) <- NULL
  for (i in 1:ntree) storage.mode(obj[[i]]$Nnode) <- "integer"
  class(obj) <- "multiPhylo"
  obj <- stats::reorder(obj, "postorder")
  nTips <- length(obj[[1]]$tip.label)
  clades <- cpp_4b8a_prop_part(obj, nTips)
  attr(clades, "labels") <- obj[[1]]$tip.label
  clades
}

.new_topology_cache <- function() {
  e <- new.env(parent=emptyenv())
  e$entries <- list()
  e$hash <- .hash_supported()
  e$hits <- 0L
  e$misses <- 0L
  e
}

.prop_part_cached <- function(x, cache) {
  # No cache for individual trees; preserve the original backend outside the contract.
  if (!cache$hash || !inherits(x, "multiPhylo") || !length(x)) return(ape::prop.part(x))
  for (k in seq_along(cache$entries)) {
    if (identical(x, cache$entries[[k]]$forest)) {
      cache$hits <- cache$hits + 1L
      entry <- cache$entries[[k]]
      cache$entries[[k]] <- NULL
      cache$entries[[length(cache$entries)+1L]] <- entry
      return(entry$parts)
    }
  }
  parts <- .prop_part_hash(x)
  cache$misses <- cache$misses + 1L
  cache$entries[[length(cache$entries)+1L]] <- list(forest=x, parts=parts)
  if (length(cache$entries)>2L) cache$entries[[1L]] <- NULL
  parts
}
