# Convenience

R package for convergence assessment for phylogenetic inference.

## Installation

The original upstream release can be installed using devtools:
  
  > `install.packages("devtools")` <br />
  > `library(devtools)` <br />
  > `install_github("lfabreti/convenience")` <br />
  > `library(convenience)` <br />
  
  
---------------------------------------------------------

## Tutorial

A tutorial can be found in [Convergence Tutorial](https://revbayes.github.io/tutorials/convergence/) 


## Development version: execution configuration

This development candidate preserves the original public API and ESS estimator.
Default worker counts are one. Explicit opt-in for noninteractive Unix Rscript:

```r
options(convenience.load_workers = 2L,
        convenience.run_workers = 2L,
        convenience.ess_workers = 8L)
```

Allowed values: load and run workers 1–2; ESS workers 1–8 per run.
Interactive sessions (including RStudio console) and non-Unix systems use one worker
regardless of the requested counts. This avoids unsupported or potentially unsafe
forking; the platform branches have not yet been validated on Windows/macOS.
Parallel loading is restricted to two matching MrBayes tree/log pairs.
If a warning, message or error is signalled in a load worker, the parallel
operation fails with a diagnostic; no automatic retry or warning replay occurs.
Use `convenience.load_workers = 1L` explicitly if the sequential condition
semantics are required. `loadFiles()` and `checkConvergence()` preserve the
upstream warning suppression internally but restore the caller's warning option.
The log-only path restores the caller's working directory on exit.

The hash/indexed ESS path requires the audited ape 5.8-1 implementation and
`LC_COLLATE=C`. The literal NEXUS reader also checks the audited ape body and
formals. Outside those contracts the original ape/ESS paths are retained and
can be considerably slower. Locale is not changed by the package. Set and
restore it explicitly if the validated ordering is appropriate.
Parallel loading increases transient memory use: the 350,001-tree/run
experimental homologation reached a sampled PSS of 51.85 GiB. Use sequential
loading when memory is constrained. No guarantee of a fixed memory ceiling.

## Install this development candidate from source

The optimized candidate requires R >= 4.0.0, the package dependencies in
DESCRIPTION and a working R C++ build toolchain. The homologated environment
is R 4.4.3 on Linux, with ape 5.8-1. Other R versions and platforms have not
yet been homologated. Install from the validated source tarball in a separate
library, rather than replacing the upstream installation:

```r
lib <- path.expand("~/R/convenience-optimized")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
install.packages("convenience_1.0.0.9007.tar.gz", repos = NULL,
                 type = "source", lib = lib)
```

Run a fresh Rscript session with this library first. Example script for two
MrBayes runs (replace the paths with your own):

```r
.libPaths(c(path.expand("~/R/convenience-optimized"), .libPaths()))
library(convenience)
stopifnot(as.character(packageVersion("convenience")) == "1.0.0.9007")
files <- c("analysis.nex.run1.p", "analysis.nex.run2.p",
           "analysis.nex.run1.t", "analysis.nex.run2.t")
# For the audited ordering and accelerated topology/ESS path:
old_locale <- Sys.getlocale("LC_COLLATE")
result <- (function() {
  on.exit(Sys.setlocale("LC_COLLATE", old_locale))
  stopifnot(Sys.setlocale("LC_COLLATE", "C") == "C")
  checkConvergence(list_files = files, format = "mb",
                   control = makeControl(burnin = 0.1))
})()
saveRDS(result, "resultado_convenience.rds")
```

`makeControl(burnin = 0)` (or the default control) requests the original
automatic burn-in procedure, not a mandatory zero burn-in. The returned
`converged` flag is a diagnostic result, not a guarantee of convergence.
For parallel execution, set the worker options above before the call and use
noninteractive Rscript on Unix; budget CPUs and RAM for all simultaneous jobs.
The package does not enforce a memory ceiling. For HTCondor, request resources
for the chosen workers and dataset, rather than relying on a fixed memory value.

## Validation and limitations

The experimental frozen architecture was compared with the unmodified
Convenience 1.0.0 at 2,000 and 10,000 trees/run and an independent converged
dataset (100,001 trees/run). The installed 1.0.0.9006 candidate was subsequently
validated by strict R object equality against existing references at 2,000
trees/run (serial and parallel) and on the independent dataset (automatic
burn-in). The frozen experimental architecture also matched a historical
optimized 4B.5B result for Thelephora (350,001 trees loaded/run, 40 percent
burn-in, 210,000 retained/run); this is not a direct comparison with upstream
or a full-scale test of the installed package. These are dataset-specific
results, not performance guarantees. Version 1.0.0.9007 is a check-cleanup
candidate pending the server verification of its build and tests.

Original upstream: https://github.com/lfabreti/convenience, commit
`3f003fcb3050a1e36ffaa119322858e86dc38ea2`. Preserve original authorship
and GPL (>= 3) licensing; adapted ape routines retain their source
attribution. This candidate has not been submitted to upstream or CRAN.
