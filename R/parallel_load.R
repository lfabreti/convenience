# 4B.12-B: clean-load-only pilot, not a general replacement for conditions.
# Even when loadFiles sets warn=-1, a calling handler detects signalled warnings.
.clean_parallel_load <- function(f) {
  reject <- function(cnd) stop(sprintf('convenience: condicao no carregamento [%s]: %s',
    paste(class(cnd),collapse=','),conditionMessage(cnd)),call.=FALSE)
  withCallingHandlers(f(),warning=reject,message=reject)
}
.collect_parallel_load <- function(task, validate=function(x) inherits(x,'rwty.chain')) {
  parent <- Sys.getpid()
  ans <- parallel::mclapply(seq_len(2L),function(i) {
    tryCatch({
      lines <- utils::capture.output(value <- .clean_parallel_load(function() task(i)))
      list(ok=TRUE,value=value,lines=lines,pid=Sys.getpid())
    },error=function(e) list(ok=FALSE,error=conditionMessage(e),pid=Sys.getpid()))
  },mc.cores=2L,mc.preschedule=FALSE,mc.set.seed=FALSE,mc.silent=TRUE)
  if(length(ans)!=2L) stop('convenience: retorno de forks incompleto')
  for(i in seq_along(ans)) {
    x <- ans[[i]]
    if(!is.list(x)||!isTRUE(x$ok)) {
      detail <- if(is.list(x)&&is.character(x$error)) paste(x$error,collapse='; ') else 'retorno ausente ou invalido'
      stop(sprintf('convenience: run %d falhou: %s. Sem fallback automatico.',i,detail),call.=FALSE)
    }
    if(!isTRUE(validate(x$value))||!is.character(x$lines)||length(x$pid)!=1L||is.na(x$pid))
      stop('convenience: retorno de filho invalido')
  }
  ids <- vapply(ans,function(x) as.integer(x$pid),integer(1))
  if(anyDuplicated(ids)||any(ids==parent)) stop('convenience: forks nao confirmados')
  for(x in ans) if(length(x$lines)) cat(paste(x$lines,collapse='\n'),'\n',sep='')
  lapply(ans,`[[`,'value')
}

# Only the homologated contract: two MrBayes tree/log pairs on Unix.
# Outside this contract use the unchanged original loop, not a retry.
.can_parallel_load <- function(tfiles,pfiles,format) {
  workers <- .ess_worker_count("convenience.load_workers", 2L)
  workers == 2L && identical(format,"mb") &&
    length(tfiles)==2L && length(pfiles)==2L &&
    all(file.exists(tfiles)) && all(file.exists(pfiles)) &&
    !anyDuplicated(tfiles) && !anyDuplicated(pfiles) &&
    identical(unname(sub("[.]t$",".p",tfiles)),unname(pfiles))
}
