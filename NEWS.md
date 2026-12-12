# phylosem 2.0.0
* Adding error check for factors in `data` (which are not supported)
* Switching to a sparseMatrix construction and GMRF for the conditional distribution,
  to allow estimation with larger number (J>>10) of variables
* Fit error in `as_fitted_DAG` occurring when `getsd=FALSE`, resulting in an
  uniformative error message ... now adding branching logic for output (h/t Jack Oyston)
* Adding option for moderator variables for one-headed path coefficients, including
  latent variables representing varying slopes
* Adding argument `estimate_xbar` to allow user specification of whether to estimate mean
  xbar for each column of `data`, i.e., for use when estimating the mean for a latent variable
  representing a varying path
* Add `within_tips` argument to allow user-specified experiment-level data that then estimates
  species-specific trait values, using either `linear` or `beverton_holt` options
* Change family argument to allow fixed(), gaussian(), etc as named list (BREAKS BACKWARDS
  COMPATIBILITY)
* Add `categorical(group = [string])` family option, using a multivariate logit-link
  across levels of `[string]` for categorical traits
* start model-description vignette, add phylosem_citations.bib, and scratch/citations/readme.md
* add `predict.phylosem` S3 method
* add `plot.predict_phylosem` S3 method
* removing package `sem` and adding a minimal set of functions in R/sem_imports.R
* Add `total_effect` as replacement for `sem::effects`
* Move many plotting options to SUGGESTS to simplify install
* Add Gislason et al. 2010 data set to demonstrate `within_tips`
* Eliminate previous default behavior of fixing the root for a latent variable at zero
* Adding use_REML option, which is TRUE by default to match previous use of REML for BM models,
  but was previously FALSE for OU models (so no perfect match for backwards compatibility).
* Add nested.Rmd vignette, and continue to expand test-within_tips.R tests  
* add test-natural-mortality.R test, which replicates the Thorson et al. 2023 F&F paper
* Add leaf_traits dataset, and add test-leaf-traits.R tests
* add stock_recruit dataset, and add "within_tips (beverton_holt) using stock_recruit" test

# phylosem 1.1.4
* removing `checkDepPackageVersion(dep_pkg="Matrix", this_pkg="TMB")` from `.onLoad()`
  as requested by K. Kristensen

# phylosem 1.1.3
* Removing fit_tmb to simplify code and remove unnecessary warnings
* Adding codecov and extra tests
* Fixing R-CMD-check to force build Matrix/TMB from source

# phylosem 1.1.2
* Adding new functions to provide warning if Matrix version doesn't match
  what's expected by TMB

# phylosem 1.1.1
* Re-adding `phylosignal` as SUGGESTS
* Re-adding `phylosignal` to Fisheries vignette
* adding arguemnt `what` to `as_phylo4d` to allow easy extraction of standard errors

# phylosem 1.1.0

* Adding new S3 generic functions: logLik and vcov
* Adding vignette "fisheries" associated with paper
  "Trees for fishes: The neglected role for phylogenetic comparative
  methods in fisheries science" accepted at Fish and Fisheries

# phylosem 1.0.2

* Fixed bug arising when data are missing for observations in the earliest tips and for the first inputted variable
* Updating vignette to show confidence intervals on alpha/kappa/lambda as well as lnalppha/lnkappa/logitlambda

# phylosem 1.0.1

* Address request from CRAN to use Suggests packages conditionally in examples
* Continuing to use Suggests packages unconditionally in vignettes based on Wickham guidance online

# phylosem 1.0.0

* Attempting to fix warnings
