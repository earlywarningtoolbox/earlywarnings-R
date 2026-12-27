## Resubmission

This is a resubmission of earlywarnings, which was archived on CRAN on 2025-06-17 because the
check problems reported in May 2025 were not corrected in time. Version 1.1.30 corrects them:

* `inst/CITATION` rewritten with `bibentry()` and `c(person())`, replacing `citEntry()`,
  `personList()` and the `last` argument.
* Lost braces in `man/surrogates_ews.Rd` fixed (`\link[stats]{loess}`).
* `knitr` moved from Imports to Suggests, with `rmarkdown` added; both are used only to build
  the vignette.
* URLs in DESCRIPTION and README changed to https; the Nature Communications reference is
  linked by DOI.
* `Depends: R (>= 4.2.0)`, the highest R version required by the current CRAN dependencies.

## Test environments

* local macOS Sequoia 15.7 (aarch64), R 4.6.2
* win-builder, R-devel (R 4.7.0, Windows)

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission; package was archived on CRAN. This is the resubmission described above.

## Reverse dependencies

The package is not on CRAN at present, so no CRAN package depends on it.
