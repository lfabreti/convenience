# Selected refactored R scan, frozen 4B.11-B; discarded native scan omitted.
.scan_indexed <- function(forest, labels, eligible, cap, idx, cpp_hits, check_pos) {
  n <- length(forest); k <- length(cap); ntip <- length(labels)
  stopifnot(length(eligible)==k)
  key <- function(v) paste0("s:",paste(sort.int(as.integer(v)),collapse=","))
  cand_keys <- if(length(check_pos)) vapply(eligible,key,character(1L)) else character()
  verify <- function(tree, map_ref, hits, i) {
    ref <- ape::prop.part(tree)
    ref_keys <- vapply(ref,function(part) key(map_ref[part]),character(1L))
    ref_hits <- match(ref_keys,cand_keys,nomatch=0L)
    ref_hits <- sort.int(unique(ref_hits[ref_hits!=0L]))
    if(!identical(as.integer(hits),as.integer(ref_hits))) stop("4B11A2: ape mismatch tree ",i)
  }
  labels_ref <- NULL; map_ref <- NULL; checks <- 0L
  occurrences <- lapply(cap,integer); used <- integer(k)
  for(i in seq_len(n)) {
    tree <- forest[[i]]
    if(!identical(tree$tip.label,labels_ref)) {
      map_ref <- match(tree$tip.label,labels); labels_ref <- tree$tip.label
      if(length(map_ref)!=ntip || anyNA(map_ref) || anyDuplicated(map_ref))
        stop("4B11A2: incompatible taxa")
    }
      hits <- cpp_hits(idx,tree$edge,map_ref)
      if(i %in% check_pos) {verify(tree,map_ref,hits,i); checks <- checks+1L}
      for(j in hits) {
        pos <- used[j]+1L
        if(pos>length(occurrences[[j]])) stop("4B11A2: capacity exceeded")
        occurrences[[j]][pos] <- i; used[j] <- pos
      }
  }
  if(!identical(as.integer(used),as.integer(cap)) || checks!=length(check_pos))
    stop("4B11A2: counts/checks mismatch")
  list(occurrences=occurrences,used=used)
}
