# Execution settings only; no changes to scientific estimators.
# Forks are opt-in and restricted to noninteractive Unix sessions.
.effective_workers <- function(n, max, option, os_type=.Platform$OS.type,
                               interactive_session=interactive()) {
  if (!is.numeric(n) || length(n)!=1L || is.na(n) || !is.finite(n) ||
      n<1 || n>max || n!=floor(n)) stop("Invalid option: ", option, call.=FALSE)
  if (!identical(os_type,"unix") || isTRUE(interactive_session)) return(1L)
  as.integer(n)
}
.ess_worker_count <- function(option, max) {
  .effective_workers(getOption(option, 1L), max, option)
}
