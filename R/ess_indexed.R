# Selected indexed ESS and dual-run fork architecture from 4B.11-B/4B.6B.
# Original essTracerC and coda::effectiveSize unchanged.
.ess_worker_count <- function(option, max) {
  n <- getOption(option, 1L)
  if (!is.numeric(n) || length(n)!=1L || is.na(n) || !is.finite(n) ||
      n<1 || n>max || n!=floor(n)) stop("Invalid option: ", option)
  if (.Platform$OS.type != "unix") return(1L)
  as.integer(n)
}

.ess_split_cached <- function(runs, tracer, cache) {
  if (!cache$hash || !is.logical(tracer) || length(tracer)!=1L || is.na(tracer) || !length(runs))
    return(.ess_split_original(runs, tracer))
  inner <- .ess_worker_count("convenience.ess_workers", 8L)
  outer <- .ess_worker_count("convenience.run_workers", 2L)
  ids <- seq_along(runs)
  one <- function(z) .ess_one_indexed(runs, z, tracer, cache, inner)
  if (outer==2L && length(runs)==2L) {
    pieces <- parallel::mclapply(ids, function(z) {
      list(run=as.integer(z), pid=as.integer(Sys.getpid()), value=one(z))
    }, mc.cores=2L, mc.preschedule=FALSE, mc.set.seed=FALSE,
       mc.silent=TRUE, mc.cleanup=TRUE)
    if (length(pieces)!=2L || any(vapply(pieces,function(x)
      inherits(x,"try-error") || !is.list(x) || !identical(names(x),c("run","pid","value")) ||
      !(is.numeric(x$value) || is.logical(x$value)), logical(1L))))
      stop("ESS: failure in run worker; no automatic retry")
    pids <- vapply(pieces,`[[`,integer(1L),"pid")
    if (anyDuplicated(pids) || any(pids==Sys.getpid()) ||
        !identical(vapply(pieces,`[[`,integer(1L),"run"),as.integer(ids)))
      stop("ESS: independent run workers/order not confirmed")
    ans <- lapply(pieces,`[[`,"value")
  } else ans <- lapply(ids, one)
  names(ans) <- paste0("Run_",ids)
  ans
}

.ess_one_indexed <- function(runs, z, tracer, cache, workers) {
  fallback <- function() .ess_split_original(runs[z], tracer)[[1L]]
  forest <- getInfo(runs,z,trees=TRUE)
  if (!inherits(forest,"multiPhylo") || !length(forest)) return(fallback())
  n_tree <- length(forest)
  all_parts <- .prop_part_cached(forest,cache)
  freq_count <- as.integer(attr(all_parts,"number"))
  if (length(freq_count)!=length(all_parts)) stop("Inconsistent split frequencies")
  keep <- which(freq_count/n_tree>=0.025 & freq_count/n_tree<=0.975)
  labels <- attr(all_parts,"labels")
  if (is.null(labels) || anyDuplicated(labels)) return(fallback())
  # The original tests membership using concatenated names, not binary keys.
  # Preserve the old path for ambiguous names (taxon names containing spaces).
  if (any(grepl(" ", labels, fixed=TRUE))) return(fallback())
  ntip <- length(labels)
  eligible <- all_parts[keep]
  final_names <- vapply(eligible,function(part) paste(sort(labels[part]),collapse=" "),character(1L))
  n_split <- length(eligible)
  if (!n_split) return(fallback())
  idx <- cpp_4b3_create_index(eligible,as.integer(ntip))
  cap <- pmin(freq_count[keep],n_tree)
  check_pos <- unique(as.integer(round(seq.int(1,n_tree,length.out=min(24L,n_tree)))))
  got <- .scan_indexed(forest,labels,eligible,cap,idx,cpp_4b3_tree_hits,check_pos)
  occurrences <- got$occurrences
  used <- got$used
  rm(got)
  ess_tracer <- essTracerC
      ess <- numeric(n_split)
      worker_effective <- min(workers, n_split)
      if (worker_effective <= 1L) {
        # Caminho sequencial: mantem literalmente o laco de 4B.3.
        series <- integer(n_tree)
        for (j in seq_len(n_split)) {
          series[] <- 0L
          if (used[j]) series[occurrences[[j]]] <- 1L
          values <- as.numeric(series)
          ess[j] <- if (isTRUE(tracer)) {
            ess_tracer(values)
          } else {
            unname(coda::effectiveSize(values))
          }
        }
      } else {
        # Cada tarefa recebe indices intercalados, reduzindo o desequilibrio
        # entre splits com autocorrelacoes e frequencias distintas.
        n_chunks <- min(n_split, as.integer(worker_effective * 4L))
        chunks <- split(seq_len(n_split),
                        rep(seq_len(n_chunks), length.out=n_split))
        pieces <- parallel::mclapply(
          chunks,
          function(idx) {
            local_ess <- numeric(length(idx))
            series <- integer(n_tree)
            for (k in seq_along(idx)) {
              j <- idx[[k]]
              series[] <- 0L
              if (used[j]) series[occurrences[[j]]] <- 1L
              values <- as.numeric(series)
              local_ess[k] <- if (isTRUE(tracer)) {
                ess_tracer(values)
              } else {
                unname(coda::effectiveSize(values))
              }
            }
            list(indices = idx, values = local_ess)
          },
          mc.cores=worker_effective,
          mc.preschedule=TRUE,
          mc.set.seed=FALSE,
          mc.silent=TRUE
        )
        falhas <- vapply(pieces, function(p) {
          inherits(p, "try-error") || !is.list(p) ||
            !identical(names(p), c("indices", "values")) ||
            length(p$indices) != length(p$values)
        }, logical(1L))
        if (any(falhas)) {
          stop("4B.5B: falha em processo filho do ESS (run ", z, ")")
        }
        assigned <- logical(n_split)
        for (piece in pieces) {
          if (any(assigned[piece$indices]))
            stop("4B.5B: indices duplicados na recombinacao")
          ess[piece$indices] <- piece$values
          assigned[piece$indices] <- TRUE
        }
        if (!all(assigned)) stop("4B.5B: indices faltantes na recombinacao")
      }
  names(ess) <- final_names
  ess
}
