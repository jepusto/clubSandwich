## Resubmission

This is a maintenance release, which makes updates to S3 methods for lm_robust() and iv_robust() models for compatibility with the latest release of the estimatr package (v2.1.0), along with miscellaneous bug fixes.

Please note that the DESCRIPTION file includes a citation to Bell and McCaffrey (2002), but unfortunately that article does not have a DOI; I have included a URL instead.

## Test environments

* local Windows 11 Pro, R 4.5.3
* ubuntu 20.04.3 LTS (on Github), R devel, release, oldrelease
* macOS-latest (on Github), R release
* windows-latest (on Github), R release
* win-builder (devel, release, oldrelease)

## R CMD check results

There were no ERRORs or WARNINGs. There was one NOTE:

Found the following (possibly) invalid URLs:
  URL: https://www150.statcan.gc.ca/n1/pub/12-001-x/2002002/article/9058-eng.pdf
    From: DESCRIPTION
    Status: 403
    Message: Forbidden
    
    The flagged URL is correct. Unfortunately, the document does not have a DOI.
    
## recheck results

We checked 29 reverse dependencies, comparing R CMD check results across CRAN and dev versions of clubSandwich.

 * We saw no changes between old and new version
