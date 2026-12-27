# earlywarnings 1.1.30

Resubmission after the package was archived on CRAN on 2025-06-17.

* `inst/CITATION` rewritten with `bibentry()` and `c(person())`; the package is cited as an R
  manual and the PLoS ONE paper by its DOI.
* Documentation of `surrogates_ews()`: links to `stats::loess()` fixed.
* `knitr` moved from Imports to Suggests, `rmarkdown` added to Suggests; both are needed only
  to build the vignette.
* Requires R >= 4.2.0, the highest R version required by the current CRAN dependencies
  (previously R >= 3.0.2).
* URLs in DESCRIPTION and README changed to https; the Nature Communications reference is linked
  by DOI.

# earlywarnings 1.1.29

* Last version on CRAN (2022-10-10).
