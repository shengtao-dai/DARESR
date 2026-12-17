## Resubmission

This is a resubmission. In this version I have:

* Removed `set.seed()` with a fixed number from inside functions. The
  cross-validation folds now use the current random number generator state; users
  can pass the new optional `seed` argument of series_eq_estimate() (default `NULL`) or call
  `set.seed()` themselves for reproducible results.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* local macOS (aarch64), R 4.6.2
* GitHub Actions: macOS, Windows and Ubuntu (R release), Ubuntu (R devel and oldrel-1)
