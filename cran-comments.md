## R CMD check results

0 errors | 0 warnings | 0 notes on every environment listed below.

## Submission

This is a minor release.

* It adds the sample size and power calculation for two co-primary survival
  endpoints, with one vignette.

* It adds two further methods to calculate the sample size for two co-primary
  continuous endpoints, two related functions and one vignette. The default
  method is unchanged, and so are its results.

* It corrects the power shown in the label of one type of `plot()`, and the
  position of the labels.

* It addresses the NOTE "Please ensure forceSymbols = TRUE", which the check
  page of version 1.1.1 reports under "native routine registration" for the two
  r-devel Fedora flavors. The package now calls `R_forceSymbols` when its library
  is loaded.

The interfaces of the existing functions are compatible with version 1.1.1, and
there are no new dependencies.

## Reverse dependencies

There are currently no downstream dependencies for this package.

## Test environments

* local Windows 11 x64 install, R 4.6.1
* win-builder: R-devel, R-release, R-oldrelease
* GitHub Actions: ubuntu-latest (R-devel, R-release, R-oldrel-1),
  windows-latest (R-release), macos-latest (R-release)
