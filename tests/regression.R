# Small deterministic regression tests; no external datasets or downloads.
(function() {
  ns <- asNamespace("convenience")
  strict <- function(a,b) identical(a,b,num.eq=FALSE,single.NA=FALSE,attrib.as.set=FALSE) &&
    isTRUE(all.equal(a,b,tolerance=0,check.attributes=TRUE))
  internal <- function(n) get(n,envir=ns,inherits=FALSE)
  previous <- options(convenience.load_workers=1L,convenience.run_workers=1L,convenience.ess_workers=1L)
  old_locale <- Sys.getlocale("LC_COLLATE")
  on.exit({options(previous); Sys.setlocale("LC_COLLATE",old_locale)},add=TRUE)
  Sys.setlocale("LC_COLLATE","C")
  effective <- internal(".effective_workers")
  stopifnot(identical(effective(2L,2L,"test","windows",FALSE),1L),
            identical(effective(2L,2L,"test","unix",TRUE),1L),
            identical(effective(2L,2L,"test","unix",FALSE),2L),
            inherits(tryCatch(effective(3L,2L,"test"),error=identity),"error"))
  forest <- structure(lapply(rep(c("((A,B),(C,(D,E)));","((A,C),(B,(D,E)));","((A,B),C,D,E);"),20L),
                             function(s) ape::read.tree(text=s)),class="multiPhylo")
  cache <- internal(".new_topology_cache")()
  part <- internal(".prop_part_cached")
  stopifnot(strict(part(forest,cache),ape::prop.part(forest)),strict(part(forest,cache),ape::prop.part(forest)))
  if(cache$hash) stopifnot(cache$hits==1L,cache$misses==1L)
  fallback <- internal(".new_topology_cache")(); fallback$hash <- FALSE
  stopifnot(strict(part(forest,fallback),ape::prop.part(forest)),fallback$misses==0L)
  runs <- list(structure(list(trees=forest,ptable=NULL,gens.per.tree=1),class="rwty.chain"))
  for(tracer in c(TRUE,FALSE)) stopifnot(strict(convenience::essSplitFreq(runs,tracer),internal(".ess_split_original")(runs,tracer)))
  f <- tempfile(fileext=".nex"); on.exit(unlink(f),add=TRUE)
  ape::write.nexus(forest[1:3],file=f)
  reader <- internal(".literal_nexus_reader")()
  stopifnot(strict(reader(f,force.multi=TRUE),ape::read.nexus(f,force.multi=TRUE)))
  clean <- internal(".clean_parallel_load")
  stopifnot(identical(clean(function() 42L),42L),
            inherits(tryCatch(clean(function() warning("fixture")),error=identity),"error"),
            inherits(tryCatch(clean(function() message("fixture")),error=identity),"error"))
  cat("PASS: portable deterministic configuration, cache, ESS, parser and condition fixtures\n")
})()
