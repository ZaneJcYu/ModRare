This is a resubmission. In this version, I have addressed all reviewer comments:
* Added the methodological DOI reference (Delignette-Muller and Dutang, 2015) to the DESCRIPTION file.
* Added the missing \value tag to `plot_threshold_diagnostic.Rd` indicating it returns no value and is called for side effects.
* Replaced all unconditional `cat()` calls with `message()` in `ModRare.R`.

## Test environments
* local OS (Rocky Linux 9.6), R 4.4.0
* win-builder (devel and release)

## R CMD check results
0 errors | 0 warnings | 0 notes
