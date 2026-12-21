# rsvast

[![R-CMD-check](https://github.com/KamolDas/rsvast/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/KamolDas/rsvast/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

Breakpoint-normalised antimicrobial susceptibility testing (AST) analysis.
Author: Kamol Das (RSV LAB / University of Chittagong), ORCID 0009-0004-2253-7527.

## Install

```r
# from a CRAN-style source tarball
install.packages("rsvast_0.1.0.tar.gz", repos = NULL, type = "source")
# or from GitHub (after you push the package there)
# remotes::install_github("KamolDas/rsvast")
```

## Use

```r
library(rsvast)
bp  <- rsvast_example("Breakpoint_Table_EXAMPLE.xlsx")
ast <- rsvast_example("Synthetic_AST_Benchmark.xlsx")
res <- run_ast_analysis(bp, ast, out_dir = file.path(tempdir(), "ast_out"))
head(res$discovery)
```

Use your own files by changing the first two arguments. If your column
headers differ, pass them with `config = list(ast_cols = c(MIC_ug = "MIC"))`.

## Important

The breakpoints shipped with the package are **illustrative only**. For real
work use your own licensed CLSI or EUCAST tables. Results are screening
hints, not clinical interpretation.

## Cite

See `CITATION.cff` or run `citation("rsvast")`. After the first GitHub release is
archived by Zenodo, add the DOI that Zenodo assigns to this section.

## Platforms

Pure R, no compiled code: Windows, macOS and Linux (R >= 4.1.0). Continuous
integration runs on all three.
