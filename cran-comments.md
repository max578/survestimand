## Test environments

* local macOS Tahoe 26.7.1 (aarch64-apple-darwin23), R 4.6.1 (2026-06-24):
  `R CMD check --as-cran` on the submitted tarball.
* local macOS, R 4.6.1, with a library holding only the hard dependencies and
  the test tooling (none of the suggested packages):
  `R CMD check --as-cran --ignore-vignettes` on the same tarball.
* r-universe (https://max578.r-universe.dev): Linux R-devel (4.7.0) and
  R-release, macOS release and oldrel, Windows devel, release and oldrel.
* win-builder: Windows Server 2022 x64, R-devel (2026-11-17 r90926 ucrt),
  on the submitted tarball: 1 note (the incoming-feasibility note below).

## R CMD check results

0 errors | 0 warnings | 1 note

| NOTE | Category | Justification |
| --- | --- | --- |
| checking CRAN incoming feasibility ... NOTE: New submission | intrinsic | First submission of survestimand. |
| checking CRAN incoming feasibility ... NOTE: Possibly misspelled words in DESCRIPTION: Estimands, Grambsch, Kaplan, RMST, Therneau | false positive | "Estimands" is the statistical term in the title; Grambsch, Kaplan and Therneau are author surnames; RMST is spelled out where it first appears. |
| checking CRAN incoming feasibility ... NOTE: Suggests or Enhances not in mainstream repositories: orchestraManifest | intrinsic | orchestraManifest is optional. It is listed in Additional_repositories (https://max578.r-universe.dev), every use is behind `requireNamespace()`, and the check passes without it. |

The check without the suggested packages gave the same result plus one note
from the reduced library: "checking HTML version of manual ... Skipping
checking math rendering: package 'V8' unavailable".

## Note for the reviewer

The print methods for the package's S3 classes are registered on `baseenv()`
in `.onLoad()` (`R/zzz.R`). The S7 print method for `sest_fit` creates a local
`print` generic inside the namespace, so a plain `S3method(print, ...)` entry
would bind to that generic and never dispatch for callers outside the package.

## Reverse dependencies

This is a first submission, so there are no reverse dependencies.
