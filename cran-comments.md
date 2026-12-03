## Test environments

* local macOS Tahoe 26.7.1 (aarch64-apple-darwin23), R 4.6.1 (2026-06-24):
  `R CMD check --as-cran` on the built tarball.
* local macOS, R 4.6.1, with user profiles disabled and a library holding
  only the hard dependencies and the test tooling (no optional backends):
  `R CMD check --as-cran --ignore-vignettes` on the same tarball.

## R CMD check results

0 errors | 0 warnings | 1 note

| NOTE | Category | Justification |
| --- | --- | --- |
| checking CRAN incoming feasibility ... NOTE: New submission | intrinsic | First submission of survestimand. |
| checking CRAN incoming feasibility ... NOTE: Unknown, possibly misspelled, fields in DESCRIPTION: 'Remotes' | deferred with reason | The field lets GitHub-based installers find orchestraManifest; it is removed from the submitted tarball. |
| checking CRAN incoming feasibility ... NOTE: Suggests or Enhances not in mainstream repositories: orchestraManifest | intrinsic | orchestraManifest is optional. It is listed in Additional_repositories (https://max578.r-universe.dev), every use is behind `requireNamespace()`, and the check passes without it. |
| checking CRAN incoming feasibility ... NOTE: Found the following (possibly) invalid URLs: https://max578.github.io/survestimand/ (Status: 404) | deferred with reason | The package website is built to the gh-pages branch and will be served once GitHub Pages is enabled for the repository, before submission. |

The check without optional backends gave the same result plus one
environmental note, "checking HTML version of manual ... Skipping checking
math rendering: package 'V8' unavailable", from the reduced library.

## Reverse dependencies

This is a first submission; there are no reverse dependencies.
