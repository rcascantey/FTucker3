## Resubmission

This is a resubmission of FTucker3, version 0.1.0,
following the CRAN manual review of December 12, 2026.

Thank you for the helpful feedback.

## Changes made

The unconditional cat() call in rank_cv_ftucker()
in R/05_cross_validation.R has been replaced with
message(), allowing users to suppress progress
messages using suppressMessages().

The numerical implementation, function arguments,
and returned objects remain unchanged.

## R CMD check results

Windows 10 x64, R 4.6.2, December 27, 2026.

R CMD check --as-cran was performed with remote
and incoming checks enabled, including PDF manual
generation.

* 0 errors
* 0 warnings
* 1 NOTE

The only NOTE is 'New submission', as this package
has not previously been published on CRAN.
