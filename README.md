# Convenience

R package for convergence assessment for phylogenetic inference.

## Installation

You can install the package using devtools:
  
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
