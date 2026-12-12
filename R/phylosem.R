#' @title Fit phylogenetic structural equation model
#'
#' @description Fits a phylogenetic structural equation model
#'
#' @param sem Specification for structural equation model structure for
#'        constructing an interaction among traits along a tree, and then parsed to control
#'        the set of path coefficients and variance-covariance parameters
#' @param tree phylogenetic structure, using class \code{\link[ape]{as.phylo}}
#' @param data data-frame providing numeric values for variables being modeled.  Missing values are inputted
#'        as NA.  If an SEM includes a latent variable (i.e., variable with no available measurements)
#'        then it still must be inputted as a column of \code{data} with entirely NA values.
#'        Bernoulli variables must be coded as 0s or 1s, and factors are not allowed.
#' @param family A named list of families, each returning a class \code{family},
#'        including [fixed()], [gaussian()], [binomial()], [Gamma()],
#'        and [poisson()], with names that match levels of
#'        \code{colnames(data)} to allow different
#'        families by variable.  Family [fixed()] specifies that states
#'        are known (i.e., measurements for that variable have no error).
#'        Other families allow users to supply a link function including `identity`,
#'        `log`, `logit`, or `cloglog`.  For example
#'        \code{family = list(y = binomial("logit"), x = fixed())}
#'        would specify logit-linked Bernoulli distribution for variable `data$y`
#'        and a fixed (no measurement error) distribution for `data$x`.
#'        For many variables, it is convenient to do e.g.,
#'        \code{family = Map(function(.) gaussian(), colnames(tsdata))} rather than writing
#'        them all manually.
#' @param covs optional: a character vector of one or more elements, with each element giving a string of variable
#'        names, separated by commas. Variances and covariances among all variables in each such string are
#'        added to the model. Warning: covs="x1, x2" and covs=c("x1", "x2") are not equivalent:
#'        covs="x1, x2" specifies the variance of x1, the variance of x2, and their covariance,
#'        while covs=c("x1", "x2") specifies the variance of x1 and the variance of x2 but not their covariance.
#'        These same covariances can be added manually via argument `sem`, but using argument `covs` might
#'        save time for models with many variables.
#' @param estimate_ou Boolean indicating whether to estimate an autoregressive (Ornstein-Uhlenbeck)
#'        process using additional parameter \code{lnalpha},
#'        corresponding to the \code{model="OUrandomRoot"} parameterization from \pkg{phylolm}
#'        as listed in \doi{10.1093/sysbio/syu005}
#' @param estimate_lambda Boolean indicating whether to estimate additional branch lengths for
#'        phylogenetic tips (a.k.a. the Pagel-lambda term) using additional parameter \code{logitlambda}
#' @param estimate_xbar character-vector listing columns of \code{data} for which to estimate the mean,
#'        which is subtracted off of \code{data} prior to evaluating relationships among traits.
#'        The default \code{estimate_xbar = colnames(data)} estimates the mean for every column.
#'        If you want to have no \code{xbar} parameters, use \code{estimate_xbar = character()}.
#'        Specifying \code{estimate_xbar = NULL} estimates the mean for every column
#'        with at least one non-NA observation, and is appropriate for phylogenetic factor analysis.
#' @param estimate_kappa Boolean indicating whether to estimate a nonlinear scaling of branch
#'        lengths (a.k.a. the Pagel-kappa term) using additional parameter \code{lnkappa}
#' @param data_labels For each row of \code{data}, listing the corresponding name from
#'        \code{tree$tip.label}.  Default pulls \code{data_labels} from \code{rownames(data)}
#' @param within_tips Optional list containing output from \code{\link{beverton_holt}}, or other future options,
#'        representing experimental measurements that are used to estimate trait-cLUWA.
#'        Default \code{within_tip=NULL} ignores this input.
#' @param control Output from \code{\link{phylosem_control}}, used to define user
#'        settings, and see documentation for that function for details.
#'
#' @details
#' Note that parameters \code{logitlambda}, \code{lnkappa}, and \code{lnalpha} if estimated are each estimated as having a single value
#'      that applies to all modeled variables.
#'      This differs from default behavior in \pkg{phylolm}, where these parameters only apply to the "response" and not "predictor" variables.
#'      This also differs from default behavior in \pkg{phylopath}, where a different value is estimated
#'      in each call to \pkg{phylolm} during the d-separation estimate of path coefficients. However, it is
#'      consistent with default behavior in \pkg{Rphylopars}, and estimates should be comparable in that case.
#'      These additional parameters are estimated with unbounded support, which differs somewhat from default
#'      bounded estimates in \pkg{phylolm}, although parameters should match if overriding \pkg{phylolm} defaults
#'      to use unbounded support.  Finally, \code{phylosem} allows these three parameters to be estimated in any
#'      combination, which is expanded functionality relative to the single-option functionality in \pkg{phylolm}.
#'
#' Also note that \pkg{phylopath} by default uses standardized coefficients.  To achieve matching parameter estimates between
#'      \pkg{phylosem} and \pkg{phylopath}, standardize each variable to have a standard deviation of 1.0 prior to fitting with \pkg{phylosem}.
#'
#' @importFrom stats AIC na.omit nlminb optimHess plogis pnorm rnorm
#' @importFrom stats rpois gaussian poisson binomial Gamma coef dnorm pchisq
#' @importFrom stats model.frame model.matrix model.response
#' @importFrom checkmate assertNumeric assertCharacter assertSubset assert_class
#' @importFrom checkmate assertDataFrame assertList assertLogical assertClass
#' @importFrom ape Ntip node.depth.edgelength rtree reorder.phylo rTraitCont
#' @importFrom TMB compile dynlib MakeADFun sdreport
#' @importFrom methods is
#' @importFrom Matrix sparseMatrix solve Cholesky crossprod
#' @importFrom viridisLite viridis
#' @importFrom graphics abline legend lines matplot points
#'
#' @return
#' An object (list) of class `phylosem`. Elements include:
#' \describe{
#' \item{data}{Copy of argument \code{data}}
#' \item{SEM_model}{SEM model parsed from \code{sem} using \code{\link[sem]{specifyModel}} or \code{\link[sem]{specifyEquations}}}
#' \item{obj}{TMB object from \code{\link[TMB]{MakeADFun}}}
#' \item{tree}{Copy of argument \code{tree}}
#' \item{tmb_inputs}{The list of inputs passed to \code{\link[TMB]{MakeADFun}}}
#' \item{opt}{The output from \code{\link[stats]{nlminb}}}
#' \item{sdrep}{The output from \code{\link[TMB]{sdreport}}}
#' \item{report}{The output from \code{obj$report()}}
#' \item{parhat}{The output from \code{obj$env$parList()} containing maximum likelihood estimates and empirical Bayes predictions}
#' }
#'
#' @references
#' **Introducing the package, its features, and comparison with other software
#' (to cite when using phylosem):**
#'
#' Thorson, J. T., & van der Bijl, W. (In press). phylosem: A fast and simple
#' R package for phylogenetic inference and trait imputation using phylogenetic
#' structural equation models. Journal of Evolutionary Biology.
#' \doi{10.1111/jeb.14234}
#'
#' *Statistical methods for phylogenetic structural equation models*
#'
#' Thorson, J. T., Maureaud, A. A., Frelat, R., Merigot, B., Bigman, J. S., Friedman,
#' S. T., Palomares, M. L. D., Pinsky, M. L., Price, S. A., & Wainwright, P. (2023).
#' Identifying direct and indirect associations among traits by merging phylogenetic
#' comparative methods and structural equation models. Methods in Ecology and Evolution,
#' 14(5), 1259-1275. \doi{10.1111/2041-210X.14076}
#'
#' *Earlier development of computational methods, originally used for phlogenetic factor analysis:*
#'
#' Thorson, J. T. (2020). Predicting recruitment density dependence and intrinsic growth rate for all fishes
#' worldwide using a data-integrated life-history model. Fish and Fisheries, 21(2),
#' 237-251. \doi{10.1111/faf.12427}
#'
#' Thorson, J. T., Munch, S. B., Cope, J. M., & Gao, J. (2017). Predicting life
#' history parameters for all fishes worldwide. Ecological Applications, 27(8),
#' 2262-2276. \doi{10.1002/eap.1606}
#'
#' *Earlier development of phylogenetic path analysis:*
#'
#' van der Bijl, W. (2018). phylopath: Easy phylogenetic path analysis in
#' R. PeerJ, 6, e4718. \doi{10.7717/peerj.4718}
#'
#' von Hardenberg, A., & Gonzalez-Voyer, A. (2013). Disentangling
#' evolutionary cause-effect relationships with phylogenetic confirmatory
#' path analysis. Evolution; International Journal of Organic Evolution,
#' 67(2), 378-387. \doi{10.1111/j.1558-5646.2012.01790.x}
#'
#' *Interface involving SEM `arrow notation` is repurposed from:*
#'
#' Fox, J., Nie, Z., & Byrnes, J. (2020). Sem: Structural equation models.
#' R package version 3.1-11. \url{https://CRAN.R-project.org/package=sem}
#'
#' *Coercing output to phylo4d depends upon:*
#'
#' Bolker, B., Butler, M., Cowan, P., de Vienne, D., Eddelbuettel, D., Holder, M.,
#' Jombart, T., Kembel, S., Michonneau, F., & Orme, B. (2015). phylobase:
#' Base package for phylogenetic structures and comparative data. R Package Version 0.8.0.
#' \url{https://CRAN.R-project.org/package=phylobase}
#'
#' *Laplace approximation for parameter estimation depends upon:*
#'
#' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M. (2016).
#' TMB: Automatic differentiation and Laplace approximation. Journal of Statistical Software,
#' 70(5), 1-21. \doi{10.18637/jss.v070.i05}
#'
#' @examples
#' # Simulate a tree and traits
#' set.seed(123)
#' tree = ape::rtree(100)
#' tree$tip.label = paste0("tip_", seq_len(100))
#' BM = ape::rTraitCont(tree, sigma = 1)
#' NL = 0.5 * BM + ape::rTraitCont(tree, sigma = 1)
#' LS = 0.5 * BM + ape::rTraitCont(tree, sigma = 1)
#' DD = 0.5 * NL + ape::rTraitCont(tree, sigma = 1)
#' RS = 0.5 * DD + ape::rTraitCont(tree, sigma = 1)
#' dat = data.frame(BM = BM, NL = NL, LS = LS, DD = DD, RS = RS)
#'
#' model = "
#'   DD -> RS, p1
#'   BM -> LS, p2
#'   BM -> NL, p3
#'   NL -> DD, p4
#' "
#' psem = phylosem( sem = model, data = dat, tree = tree )
#' summary(psem)
#'
#' \dontrun{
#' # Convert and plot using phylopath
#' library(phylopath)
#' my_fitted_DAG = as_fitted_DAG(psem)
#' coef_plot( my_fitted_DAG )
#' plot( my_fitted_DAG )
#'
#' # Convert to phylo4d to extract estimated traits and Standard errors
#' # for all ancestors and tips in the tree.
#' # In this example, note that ancestral nodes are not named.
#' (traits_est = as_phylo4d(psem))
#' (traits_SE = as_phylo4d(psem, what="Std. Error"))
#' }
#'
#' @useDynLib phylosem, .registration = TRUE
#' @export
phylosem <-
function( sem,
          tree,
          data,
          family = Map(function(.) fixed(), colnames(data)),
          covs = colnames(data),
          estimate_ou = FALSE,
          estimate_lambda = FALSE,
          estimate_kappa = FALSE,
          data_labels = rownames(data),
          estimate_xbar = colnames(data),
          within_tips = NULL,
          control = phylosem_control() ){

  # MOVING TO SUGGESTS
  # @importFrom phylopath average_DAGs coef_plot
  # @importFrom phylobase phylo4d
  # @importFrom igraph plot.igraph graph_from_data_frame with_sugiyama layout_ graph.adjacency clusters
  # @importFrom ggraph ggraph geom_edge_arc create_layout rectangle geom_node_text theme_graph
  # @importFrom ggplot2 aes

  start_time = Sys.time()
  # Function that converts SEM model to a RAM, see `?sem` for more context
  build_ram = function( model, vars ){
    vars = sapply( vars, FUN=function(char){gsub("-", "", gsub(" ", "", char))} )
    n.paths = nrow(model)
    par.names = model[, 2]
    startvalues = model[,3]

    # EXCERPT FROM `getAnywhere("sem.semmod")`
    heads = from = to = rep(0, n.paths)
    moderator = rep( -1, n.paths )
    for (p in 1:n.paths) {
      #path = sem:::parse.path(model[p, 1])
      path = parse_path(model[p, 1])
      heads[p] = abs(path$direction)
      to[p] = path$second
      from[p] = path$first
      if (path$direction == -1) {
        to[p] = path$first
        from[p] = path$second
      }
    }
    missing_vars = setdiff( c(from,to), vars )
    if( length(missing_vars) > 0 ) stop( "Check `build_ram`:", paste0(missing_vars,sep=", ") )
    ram = data.frame(matrix(0, nrow=p, ncol=5))

    # ADD LOGIC FOR MODERATOR VARIABLES
    which_rows = par.names %in% vars
    if( any(which_rows) ){
      heads[which_rows] = ifelse( heads[which_rows] == 1, 3, heads[which_rows] )
      moderator[which_rows] = match( par.names[which_rows], vars )
      par.names[which_rows] = NA
    }

    pars = na.omit(unique(par.names))
    ram[, 1] = heads
    ram[, 2] = apply(outer(vars, to, "=="), 2, which)
    ram[, 3] = apply(outer(vars, from, "=="), 2, which)
    par.nos = apply(outer(pars, par.names, "=="), 2, which)
    if(length(par.nos) > 0){
      ram[, 4] = unlist(lapply(par.nos, function(x) if (length(x)==0){0}else{x}))
    }
    ram[, 5] = startvalues
    ram[, 6] = moderator
    colnames(ram) = c("heads", "to", "from", "parameter", "start", "moderator")
    return(ram)
  }

  # Process `estimate_xbar`
  if( is.null(estimate_xbar) ){ # is TRUE for estimate_xbar = c()
    estimate_xbar = na.omit( ifelse(colSums(!is.na(data))==0, NA, colnames(data)) )
  }

  # Check for errors
  assertDataFrame( data, types = "numeric" )
  assertClass( tree, classes = "phylo" )
  assertClass( control, classes = "phylosem_control" )
  assertList( family, types = "family" )
  assertLogical( estimate_ou, len = 1 )
  assertLogical( estimate_lambda, len = 1 )
  assertLogical( estimate_kappa, len = 1 )
  assertSubset( estimate_xbar, choices = colnames(data), empty.ok = TRUE )
  assertCharacter( data_labels, len = nrow(data) )
  assertSubset( data_labels, choices = c(tree$tip.label,tree$node.label) )

  # Check within_tips
  if(is.null(within_tips)) within_tips = list()
  assertList( within_tips, types = "phylosem_within_tips" )
  #n_p = length(within_tips)
  within_tips_type = sapply( within_tips, FUN = function(x) x$type )
  if( any(within_tips_type == "BH") ){
    if( isFALSE( "phi" %in% colnames(data)) ){
      stop("`data` must include `phi` if any `within_tips` has type = `BH`")
    }
  }
  assertSubset( within_tips_type, choices = c("BH","linear"), empty.ok = TRUE )

  if( !("edge.length" %in% names(tree)) ){
    stop("`tree` must include `edge.length` slot")
  }
  if( any(is.nan(as.matrix(data))) ) stop("Please remove `NaN` values from data, presumably switching to `NA` values")
  if( any(sapply(data, is.factor)) ) stop("Please remove factors from `data`")
  if( length(tree$tip.label) != Ntip(tree) ) stop("'tree$tip.label' must have same lnegth as the number of tips")
  if( length(tree$tip.label) != length(unique(tree$tip.label)) ) stop("'tree$tip.label' cannot be contain duplicate values")

  #
  SEM_model = tryCatch(
    specifyModel( text=sem, exog.variances=TRUE, endog.variances=TRUE, covs=covs, quiet=control$quiet ),
    error = function(e) e
  )
  if( isFALSE(is(SEM_model,"semmod")) ){
    SEM_model = tryCatch(
      specifyEquations( text=sem, exog.variances=TRUE, endog.variances=TRUE, covs=covs ),
      error = function(e) e
    )
  }
  if( isFALSE(is(SEM_model,"semmod")) ){
    stop("Must supply either input for `sem::specifyModel` or `sem::specifyEquations`")
  }
  RAM = build_ram( SEM_model, colnames(data) )

  # Check for errors in RAM
  if( any(is.na(as.numeric(RAM[,5])) & (RAM[,4]==0) & (RAM[,1] %in% c(1,2))) ){
    stop("Some starting value for a fixed parameter is NA.  Please fix")
  }

  #
  n_tip = Ntip(tree)
  vroot = n_tip + 1
  edge_ez = tree$edge  # parent, child
  length_e = tree$edge.length
  height_v = node.depth.edgelength(tree)
  # seems like length_e + height_v should be equal in an ultrametric tree
  if(vroot %in% edge_ez[,2]) stop("Check for problems")
  if( estimate_lambda==FALSE ){
    if(any( length_e==0)) stop("if `estimate_lambda==FALSE`, `tree` cannot contains any edge with length of zero")
  }
  if( estimate_lambda==TRUE ){
    if(any( (length_e==0) & (edge_ez[,2]>n_tip) )) stop("if `estimate_lambda==TRUE`, `tree` cannot contains any interior edge with length of zero")
  }

  # associate each datum with tree
  v_i = match( data_labels, c(tree$tip.label,tree$node.label) )

  # distribution/link
  build_distributions <-
  function( variables ){

    # Construct log_sigma based on family
    remove_last = function(x) x[-length(x)]

    # Fixed values
    sigma_j = lapply(
      family,
      FUN = function(x){
        switch(
          x$family[length(x$family)],
          "fixed" = c(),
          "gaussian" = NA,
          "poisson" = c(),
          "binomial" = c(),
          "Gamma" = NA,
          "categorical" = c()
        )
      }
    )
    Nsigma_j = sapply(sigma_j, length)
    sigmastart_j = remove_last(cumsum(c(0,Nsigma_j)))
    names(sigmastart_j) = variables

    #
    family_code = sapply(
      family,
      FUN = function(x){
        c(
          "fixed" = 0,
          "gaussian" = 1,
          "binomial" = 2,
          "bernoulli" = 2,
          "poisson" = 3,
          "Gamma" = 4,
          "categorical" = 5
        )[x$family]
      }
    )
    link_code = sapply(
      family,
      FUN = function(x){
        c(
          "identity" = 0,
          "log" = 1,
          "logit" = 2,
          "cloglog" = 3,
          "mlogit" = 4
        )[x$link]
      }
    )
    group = sapply(
      family,
      FUN = function(x){
        ifelse(is.null(x$group),NA,x$group)
      }
    )
    group = as.numeric(factor(group))
    group = ifelse( is.na(group), 0, group )
    out = list(
      family_code = family_code,
      link_code = link_code,
      group = group,
      Nsigma_j = Nsigma_j,
      sigmastart_j = sigmastart_j,
      sigma_j = sigma_j
    )
    return(out)
  }
  family = family[match(colnames(data), names(family))]
  distributions = build_distributions( colnames(data) )
  if( any(is.na(distributions$familycode_j)) ) stop("Check `family`")

  # Build data_list (not called data collision with function argument)
  data_list = list(
    n_tip = n_tip,
    edge_ez = edge_ez - 1,
    length_e = length_e,
    RAM = as.matrix(RAM[,c(1:4,6)]),
    RAMstart = as.numeric( RAM[,5] ),
    estimate_ou = estimate_ou,
    estimate_lambda = estimate_lambda,
    estimate_kappa = estimate_kappa,
    height_v = height_v,
    y_ij = as.matrix(data),
    v_i = v_i - 1,
    familycode_j = distributions$family_code,
    linkcode_j = distributions$link_code,
    sigmastart_j = distributions$sigmastart_j,
    group_j = distributions$group
  )

  # Build parameters
  rmatrix = function(nrow, ncol) matrix(rnorm(nrow*ncol),nrow=nrow,ncol=ncol)
  parameters = list(
    beta_z = rep(0.1, max(RAM[,4])),
    lnsigma_z = rep(0, sum(distributions$Nsigma_j)),
    lnalpha = log(1),
    logitlambda = plogis(2),
    lnkappa = log(1),
    x_vj = 0.1 * rmatrix( nrow=nrow(edge_ez)+1, ncol=ncol(data) ),
    xbar_j = rep(0,ncol(data))
  )
  # Build map
  map = list()
  # Start off map$x_vj, which has multiple constraints
  map$x_vj = array( 1:prod(dim(parameters$x_vj)), dim=dim(parameters$x_vj) )

  # Turn off root for any variable with no measurements (i.e., latent-variables are defined with fixed mean)
  # Removing this in 2.0.0
  #map$x_vj[data$n_tip+1,] = ifelse( colSums(!is.na(data))==0, NA, map$x_vj[data$n_tip+1,] )

  # Settings
  for( j in 1:ncol(data)){
    if( data_list$familycode_j[j] == 0 ){
      # Fix random-effects for tips at their observed values
      parameters$x_vj[v_i,j] = ifelse( is.na(data_list$y_ij[,j]), parameters$x_vj[v_i,j], data_list$y_ij[,j] )
      map$x_vj[v_i,j] = ifelse( is.na(data_list$y_ij[,j]), map$x_vj[v_i,j], NA )
    }
  }
  if( estimate_ou==FALSE ){
    map$lnalpha = factor(NA)
  }
  if( estimate_ou==FALSE ){
    # Turn off xbar for any BM variable
    # Removing this in 2.0.0
    #map$xbar_j = factor(rep( NA, length(parameters$xbar_j) ))

    # Fixing root for any BM variable
    # Adding this in 2.0.0
    map$x_vj[data_list$n_tip+1,] = NA
    parameters$x_vj[data_list$n_tip+1,] = 0      # in CPP, root value is redefined as xbar_j
  }#else{
  #  #map$xbar_j = factor( ifelse(colSums(!is.na(data))==0, NA, 1:ncol(data)) )
  #  map$xbar_j = factor( ifelse(colnames(data) %in% estimate_xbar, seq_len(ncol(data)), NA) )
  #}
  if( estimate_lambda==FALSE ){
    map$logitlambda = factor(NA)
  }
  if( estimate_kappa==FALSE ){
    map$lnkappa = factor(NA)
  }

  map$xbar_j = factor( ifelse(colnames(data) %in% estimate_xbar, seq_len(ncol(data)), NA) )

  # wrap up map$x_vj
  map$x_vj = factor(map$x_vj)
  #map$lnsigma_j = factor(map$lnsigma_j)

  # Build random
  if( isTRUE(control$use_REML) ){
    random = c("x_vj", "xbar_j")
  }else{
    random = c("x_vj")
  }

  # Deal with within_tip = "BH"
  if( any(within_tips_type == "BH") ){
    bh_list = lapply(
      which(within_tips_type == "BH"),
      FUN = function(i){
        cbind(
          experiment = i,
          #form = ifelse( within_tips[[i]]$form == "MLER", 1, 2 ),
          within_tips[[i]]$data[,c("R","S","SPRF0","M")]
        )
      }
    )
    v_p = match(
      sapply(within_tips[within_tips_type=="BH"], function(x) x$taxon),
      c(tree$tip.label,tree$node.label)
    )
    bh_data = do.call( rbind, bh_list )
    options_pz = cbind( SD_logb = sapply(within_tips, FUN = function(x) x$SD_logb) )

    # Augment data
    data_list = c(
      data_list,
      list(
        j_phi = which( colnames(data) == "phi" ) - 1,
        v_p = v_p - 1,
        p_k = bh_data$experiment - 1,
        beverton_holt_form = control$beverton_holt_form,
        W_kz = as.matrix(bh_data[,c('R','S','SPRF0','M')]),
        #variation_in_compensation = within_tips$variation_in_compensation,
        options_pz = options_pz
      )
    )

    # Augment parameters
    parameters$logsigmaR_p = rep(0, sum(within_tips_type == "BH"))
    parameters$logb_p = rep(0, sum(within_tips_type == "BH"))

    # OPTIONAL:  Add variation in phi for populations within species
    if( isTRUE(control$beverton_holt_variation) ){
      parameters$phi_p = rep(0, sum(within_tips_type == "BH"))
      parameters$logsigma_phi = 1
      random = c(random, "phi_p")
    }else{
      parameters$phi_p = numeric(0)
      parameters$logsigma_phi = numeric(0)
    }
  }else{
    parameters$logsigmaR_p = numeric(0)
    parameters$logb_p = numeric(0)
  }

  # Deal with within_tip = "linear"
  if( any(within_tips_type == "linear") ){
    # Unpack
    within_tips_linear = within_tips[within_tips_type == "linear"]
    X_list = lapply(within_tips_linear, function(x) x$X )
    cols <- unique(unlist(lapply(X_list, function(x) colnames(x) )))
    X_lm <- do.call(
      rbind,
      lapply( X_list, function(x) expand_matrix(x,cols) )
    )
    y_l = do.call(
      c,
      lapply( within_tips_linear, function(x) x$y )
    )
    linear_taxon = rep(
      sapply( within_tips_linear, function(x) x$taxon ),
      times = sapply(X_list,nrow)
    )
    v_l = match( linear_taxon, c(tree$tip.label,tree$node.label) )
    if( any(is.na(v_l)) ) stop("some taxon in within_tips does not match tree")
    linear_sigma = factor(do.call(
      c,
      lapply( within_tips_linear, function(x) x$sigma_name )
    ))
    q_l = rep( as.numeric(linear_sigma), times = sapply(X_list,nrow) )
    j_m = match( colnames(X_lm), colnames(data) )
    varies_m = !is.na(j_m)
    j_m = ifelse( is.na(j_m), 0, j_m )

    # Augment data
    data_list = c(
      data_list,
      list(
        varies_m = varies_m,
        j_m = j_m - 1,          # only uses values where varies_m = 1
        v_l = v_l - 1,
        X_lm = X_lm,
        y_l = y_l,
        q_l = q_l - 1
      )
    )

    # Augment parameters
    parameters$logsigmaY_q = rep(0, max(q_l))
    parameters$gamma_m = rep(0, ncol(X_lm))
    map$gamma_m = factor(ifelse( varies_m, NA, seq_len(ncol(X_lm)) ))
  }else{
    parameters$logsigmaY_q = numeric(0)
    parameters$gamma_m = numeric(0)
  }

  # Bundle
  tmb_inputs = list(
    map = map,
    parameters = parameters,
    data = data_list,
    random = random
  )

  if(!is.null(control$map)) tmb_inputs$map = control$map
  if(!is.null(control$parameters)) tmb_inputs$parameters = control$parameters
  if(!is.null(control$data)) tmb_inputs$data = control$data
  if(!is.null(control$random)) tmb_inputs$random = control$random

  # During development
  #setwd(R'(C:\Users\jtuth\Documents\GitHub\phylosem\src)')
  #dyn.unload( dynlib("phylosem") )
  #TMB::compile("phylosem.cpp", framework = "TMBad")
  #dyn.load( dynlib("phylosem") )

  # Necessary when using variables as paths
  TMB::config(tmbad.atomic_sparse_log_determinant = FALSE, DLL = "phylosem")

  # Build TMB object
  obj = MakeADFun(
    data = tmb_inputs$data,
    parameters = tmb_inputs$parameters,
    map = tmb_inputs$map,
    random = tmb_inputs$random,
    profile = control$profile,
    DLL = "phylosem"
  )
  if(control$quiet==FALSE) list_parameters(obj)
  results = list(
    data = data,
    within_tips = within_tips,
    data_labels = data_labels,
    SEM_model = SEM_model,
    obj = obj,
    call = match.call(),
    tree = tree,
    tmb_inputs = tmb_inputs
  )

  # Export stuff
  if( control$run_model==FALSE ){
    return( results )
  }

  #
  obj$env$beSilent()       # if(!is.null(Random))
  #results$opt = fit_tmb( obj,
  #                        quiet = quiet,
  #                        control = list(eval.max=10000, iter.max=10000, trace=ifelse(quiet==TRUE,0,1) ),
  #                        newtonsteps = newtonsteps,
  #                       ... )

  # Optimize
  results$opt = list( "par"=obj$par )
  for( i in seq_len(max(0,control$nlminb_loops)) ){
    if( isFALSE(control$quiet) ) message("Running nlminb_loop #", i)
    results$opt = nlminb(
      start = results$opt$par,
      objective = obj$fn,
      gradient = obj$gr,
      control = list(
        eval.max = control$eval.max,
        iter.max = control$iter.max,
        trace = control$trace
      )
    )
  }

  # Newtonsteps
  for( i in seq_len(max(0,control$newton_loops)) ){
    if( isFALSE(control$quiet) ) message("Running newton_loop #", i)
    g = as.numeric( obj$gr(results$opt$par) )
    h = optimHess(results$opt$par, fn=obj$fn, gr=obj$gr)
    results$opt$par = results$opt$par - solve(h, g)
    results$opt$objective = obj$fn(results$opt$par)
  }

  # Run sdreport
  if( isTRUE(control$getsd) ){
    if( isFALSE(control$quiet) ) message("Running sdreport")
    Hess_fixed = optimHess( par=results$opt$par, fn=obj$fn, gr=obj$gr )
    results$sdrep = sdreport(
      obj,
      hessian.fixed = Hess_fixed,
      getJointPrecision = control$getJointPrecision
    )
    if( isTRUE(control$getJointPrecision) ){
      results$L_jointPrecision = Matrix::Cholesky( results$sdrep$jointPrecision, LDL = FALSE )
    }
  }else{
    results$sdrep = NULL
  }

  results$report = obj$report()
  results$parhat = obj$env$parList()
  results$run_time = Sys.time() - start_time
  class(results) = "phylosem"
  return( results )
}

#' @title Detailed control for phylosem structure
#'
#' @description Define a list of control parameters.  Note that
#' the format of this input is likely to change more rapidly than that of
#' \code{\link{phylosem}}
#'
#' @param nlminb_loops Integer number of times to call \code{\link[stats]{nlminb}}.
#' @param newton_loops Integer number of Newton steps to do after running
#'        \code{\link[stats]{nlminb}}.
#' @param trace Parameter values are printed every `trace` iteration
#'        for the outer optimizer. Passed to
#'        `control` in \code{\link[stats]{nlminb}}.
#' @param eval.max Maximum number of evaluations of the objective function
#'        allowed. Passed to `control` in \code{\link[stats]{nlminb}}.
#' @param iter.max Maximum number of iterations allowed. Passed to `control` in
#'        \code{\link[stats]{nlminb}}.
#' @param getsd Boolean indicating whether to call \code{\link[TMB]{sdreport}}
#' @param run_model Boolean indicating whether to estimate parameters (the default), or
#'        instead to return the model inputs and compiled TMB object without running;
#' @param quiet Boolean indicating whether to run model printing messages to terminal or not;
#' @param use_REML Boolean indicating whether to use Restricted Maximum Likelihood (REML)
#'        estimation, i.e., treate xbar_j as a random effect.  phylosem prior to release
#'        2.0.0 always used REML, so the default is TRUE to maintain backwards
#'        consistency.  Using REML will mitigate one (small) source of bias in
#'        estimated variance parameters.
#' @param getJointPrecision whether to get the joint precision matrix.  Passed
#'        to \code{\link[TMB]{sdreport}}.
#' @param profile Parameters to profile out of the likelihood (this subset will be
#'        appended to random with Laplace approximation disabled).
#' @param beverton_holt_variation when supplying \code{\link{beverton_holt}} to \code{within_tips},
#'        whether to include variation among stocks within species in phi
#' @param beverton_holt_form when supplying \code{\link{beverton_holt}} to \code{within_tips},
#'        whether phi represents maximum lifetime or maximum annual excess replacement
#' @param data optional \code{data} that replaces \code{tmb_list$data}
#' @param parameters optional \code{parameters} that replaces \code{tmb_list$parameters}
#' @param random optional \code{random} that replaces \code{tmb_list$random}
#' @param map optional \code{map} that replaces \code{tmb_list$map}
#'
#' @return
#' An S3 object of class "phylosem_control" that specifies detailed model settings,
#' allowing user specification while also specifying default values
#'
#' @export
phylosem_control <-
function( nlminb_loops = 1,
          newton_loops = 1,
          trace = 0,
          eval.max = 1000,
          iter.max = 1000,
          getsd = TRUE,
          quiet = FALSE,
          run_model = TRUE,
          use_REML = TRUE,
          getJointPrecision = FALSE,
          profile = c(),
          beverton_holt_variation = FALSE,
          beverton_holt_form = c("MLER", "MAER"),
          data = NULL,
          parameters = NULL,
          random = NULL,
          map = NULL ){

  # Checks
  beverton_holt_form = match.arg(beverton_holt_form)

  # Return
  structure( list(
    nlminb_loops = nlminb_loops,
    newton_loops = newton_loops,
    trace = trace,
    eval.max = eval.max,
    iter.max = iter.max,
    getsd = getsd,
    quiet = quiet,
    run_model = run_model,
    use_REML = use_REML,
    getJointPrecision = getJointPrecision,
    profile = profile,
    beverton_holt_variation = beverton_holt_variation,
    beverton_holt_form = beverton_holt_form,
    data = data,
    parameters = parameters,
    random = random,
    map = map
  ), class = "phylosem_control" )
}

#' @title Print parameter estimates and standard errors.
#'
#' @description Print parameter estimates
#' @param x Output from \code{\link{phylosem}}
#' @param ... Not used
#' @return prints (and invisibly returns) output from \code{\link[stats]{nlminb}}
#' @method print phylosem
#' @export
print.phylosem <- function(x, ...)
{
  cat("phylosem(.) result\n")
  if( "opt" %in% names(x) ){
    print( x$opt )
  }else{
    cat("`opt` not available in `phylosem`\n")
  }
  invisible(x$opt)
}

#' Extract path coefficients.
#'
#' @title Extract path coefficients
#' @param object Output from \code{\link{phylosem}}
#' @param standardized Whether to standardize regression coefficients
#' @param ... Not used
#' @return Data-frame listing all path coefficients, their parameter index and estimated values
#' @method coef phylosem
#' @export
coef.phylosem = function( object, standardized=FALSE, ... ){

  beta_z = object$opt$par[names(object$opt$par)=="beta_z"]
  if( is.null(object$sdrep) | isTRUE(standardized) ){
    se_z = NA * beta_z
  }else{
    se_z = sqrt(diag(object$sdrep$cov.fixed))[names(object$sdrep$par.fixed)=="beta_z"]
  }

  # RAM has different length than beta_z
  RAM_i = object$obj$env$data$RAM
  if(nrow(RAM_i) != nrow(object$SEM_model)) stop("Check assumptions")

  # Get betas and SEs for length of RAM_i
  beta_i = beta_z[ifelse(RAM_i[,4]==0, NA, RAM_i[,4])]
    beta_i = ifelse( is.na(beta_i), as.numeric(object$SEM_model[,3]), beta_i )
  se_i = se_z[ifelse(RAM_i[,4]==0, NA, RAM_i[,4])]

  # change for standardized values
  for( i in which(RAM_i[,1]==1) ){
    if( isTRUE(standardized) ){
      beta_i[i] = beta_i[i] * abs(beta_i[which( RAM_i[,'from']==RAM_i[i,'from'] & RAM_i[,'to']==RAM_i[i,'from'] )])
      beta_i[i] = beta_i[i] / abs(beta_i[which( RAM_i[,'from']==RAM_i[i,'to'] & RAM_i[,'to']==RAM_i[i,'to'] )])
    }
  }

  # Report variances
  for( i in which(RAM_i[,1]==2) ){
    if( RAM_i[i,'from'] == RAM_i[i,'to'] ){
      beta_i[i] = beta_i[i]^2
      se_i[i] = NA
    }
  }

  # Compile
  out = data.frame(
    Path = object$SEM_model[,1],
    from = names(object$data)[RAM_i[,'from']],
    to = names(object$data)[RAM_i[,'to']],
    Parameter = object$SEM_model[,2],
    Estimate = beta_i,
    SE = se_i
  )
  return( out )
}

#' @title Extract Variance-Covariance Matrix
#'
#' @description extract the covariance of fixed effects, or both fixed and random effects.
#'
#' @param object output from \code{phylosem}
#' @param which whether to extract the covariance among fixed effects, random effects, or both
#' @param ... ignored, for method compatibility
#' @importFrom stats vcov
#' @method vcov phylosem
#' @export
vcov.phylosem <-
function( object,
          which = c("fixed", "random", "both"),
          ...) {

  which = match.arg(which)

  if( which=="fixed" ){
    V = object$sdrep$cov.fixed
    if(is.null(V)){
      warning("Please re-run `phylosem` with `getsd=TRUE`, or confirm that the model is converged")
    }
  }
  if( which=="random" ){
    V = solve(object$obj$env$spHess(random=TRUE))
  }
  if( which=="both" ){
    H = object$sdrep$jointPrecision
    if(is.null(H)){
      warning("Please re-run `phylosem` with `getsd=TRUE` and `getJointPrecision=TRUE`, or confirm that the model is converged")
      V = NULL
    }else{
      V = solve(H)
    }
  }

  return( V )
}

#' @title Extract the (marginal) log-likelihood of a phylosem model
#'
#' @param object Output from \code{phylosem}
#' @param ... Not used
#'
#' @return object of class \code{logLik} with attributes
#'   \item{val}{log-likelihood}
#'   \item{df}{number of parameters}
#' @importFrom stats logLik
#' @export
logLik.phylosem <- function(object, ...) {
  val = -1 * object$opt$objective
  df = length( object$opt$par )
  out = structure( val,
             df = df,
             class = "logLik")
  return(out)
}

#' @title summarize phylosem
#'
#' @description Summarize phylosem output from phylosem, including calculating intercepts at the tree root
#'
#' @param object Output from \code{\link{phylosem}}
#' @param ... Not used
#' @return Data-frame containing all estimated intercepts, path coefficients, and variance-covariance parameters
#'         as well as their standard errors
#' @method summary phylosem
#' @export
summary.phylosem = function( object, ... ){

  # Easy of use
  RAM = object$obj$env$data$RAM

  # Intercepts
  Intercepts = data.frame(
    Path = NA,
    VarName = paste0("Intercept_", colnames(object$data) ),
    Estimate = object$report$intercept_j
  )
  if(!is.null(object$sdrep)) Intercepts$StdErr = as.list(object$sdrep, "Std. Error", report=TRUE)$intercept_j
  #rownames(Intercepts) = paste0("Intercept_", colnames(object$data) )

  # Slopes
  Slopes = data.frame(
    Path = object$SEM_model[which(RAM[,1]==1),1],
    VarName = object$SEM_model[which(RAM[,1]==1),2],
    Estimate = c(NA,object$parhat$beta_z)[RAM[which(RAM[,1]==1),4]+1]
  )
  if(!is.null(object$sdrep)) Slopes$StdErr = c(NA,as.list(object$sdrep, "Std. Error")$beta_z)[RAM[which(RAM[,1]==1),4]+1]
  # Plug in if fixed
  #Slopes$Estimate = ifelse( is.na(object$SEM_model[which(RAM[,1]==1),3]), Slopes$Estimate, as.numeric(object$SEM_model[which(RAM[,1]==1),3]) )
  Slopes$Estimate = ifelse( is.na(Slopes$Estimate), as.numeric(object$SEM_model[which(RAM[,1]==1),3]), Slopes$Estimate )
  # Unknown junk
  #rownames = object$SEM_model[which(RAM[,1]==1),2]
  #rownames( Slopes ) = rownames # ifelse( is.na(rownames), "TURNED OFF", rownames )

  # Covariances
  Variances = data.frame(
    Path = object$SEM_model[which(RAM[,1]==2),1],
    VarName = object$SEM_model[which(RAM[,1]==2),2],
    Estimate = c(NA,object$parhat$beta_z)[RAM[which(RAM[,1]==2),4]+1]
  )
  if(!is.null(object$sdrep)) Variances$StdErr = c(NA,as.list(object$sdrep, "Std. Error")$beta_z)[RAM[which(RAM[,1]==2),4]+1]
  # Plug in if fixed
  #Variances$Estimate = ifelse( is.na(object$SEM_model[which(RAM[,1]==2),3]), Variances$Estimate, as.numeric(object$SEM_model[which(RAM[,1]==2),3]) )
  Variances$Estimate = ifelse( is.na(Variances$Estimate), as.numeric(object$SEM_model[which(RAM[,1]==2),3]), Variances$Estimate )
  # Unknown junk
  #rownames = object$SEM_model[which(RAM[,1]==2),1]
  #rownames( Variances ) = ifelse( is.na(rownames), "TURNED OFF", rownames )

  #
  Coefs = rbind( Intercepts, Slopes, Variances )
  if(!is.null(object$sdrep)){
    Coefs = cbind( Coefs, "t.value"=abs(Coefs$Estimate)/Coefs$StdErr )
    Coefs = cbind( Coefs, "p.value"=2*(1-pnorm(abs(Coefs$t.value))) )
  }

  out = list(
    call = object$call,
    coefficients = Coefs
  )

  # Return stuff
  class(out) = "summary.phylosem"
  return(out)
}

#' @title Plot phylosem
#'
#' @description Plot from a fitted \code{phylosem} model
#'
#' @param x Output from \code{\link{phylosem}}
#' @param y Not used
#' @param edge_label Whether to plot parameter names, estimated values,
#'        or estimated values along with stars indicating significance at
#'        0.05, 0.01, or 0.001 levels (based on two-sided Wald tests)
#' @param vertices optional charater vector, listing variables to plot
#'        and subsetting edges to only plot those connecting those vertices
#' @param keep_twoheaded whether to included two-headed arrows
#' @param digits integer indicating the number of decimal places to be used
#' @param style Whether to make a graph using \code{igraph} or \code{ggraph}
#' @param ... arguments passed to \code{igraph::plot.igraph}
#'
#' @details
#' This function coerces output from a graph and then plots the graph.
#'
#' @return
#' Invisibly returns the output from \code{igraph::graph_from_data_frame}
#' which was passed to \code{igraph::plot.igraph} for plotting.
#'
#' @method plot phylosem
#' @export
plot.phylosem <-
function( x,
          y,
          edge_label = c("name","value"),
          digits = 2,
          vertices = NULL,
          keep_twoheaded = FALSE,
          style = c("ggraph","igraph"),
          ... ){

  style = match.arg(style)
  edge_label = match.arg(edge_label)

  # Check Suggested packages at run time
  if( !requireNamespace("igraph", quietly = TRUE) ){
    stop("Please install package 'igraph' to use `plot.phylosem`", call. = FALSE)
  }
  if( style == "ggraph" ){
    if( !requireNamespace("ggraph", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE) ){
      stop("Please install packages 'ggraph' and 'ggplot2' to use `style = 'ggraph'`, or use `style = 'igraph'`", call. = FALSE)
    }
  }

  # Extract stuff
  out = coef(x)

  # Format inputs
  DF = data.frame(
    from = out$from,
    to = out$to,
    name = out$Parameter,
    estimate = out$Estimate,
    round_estimate = round(out$Estimate, digits=digits),
    SE = out$SE,
    wald_pvalue = (1 - pchisq( (out$Estimate / out$SE)^2, df = 1 ))
  )
  if( isFALSE(keep_twoheaded) ){
    DF = DF[ which(DF$from != DF$to), ]
  }

  if( edge_label=="value"){
    DF$label = DF$round_estimate
  }else if( edge_label=="name"){
    DF$label = DF$name
  }

  if( is.null(vertices) ){
    vertices = union( out$to, out$from )
  }else{
    DF = DF[ which((DF$from %in% vertices) & (DF$to %in% vertices)), ]
  }

  # Create and plotgraph
  pg <- igraph::graph_from_data_frame(
    d = DF,
    directed = TRUE,
    vertices = data.frame(vertices)
  )
  out = list( DF = DF, pg = pg )

  # Two plot styles
  if(style=="igraph"){
    coords = igraph::layout_(pg, igraph::with_sugiyama())
    plot( pg, layout = coords, ... )
  }
  if(style=="ggraph"){
    # Modified from phylopath::plot.DAG
    algorithm = 'sugiyama'
    manual_layout = NULL
    text_size = 6
    box_x = 12
    box_y = 8
    edge_width = 1
    curvature = 0
    rotation = 0
    flip_x = FALSE
    flip_y = FALSE
    label = DF$label
    l = ggraph::create_layout(pg, 'igraph', algorithm = algorithm)
    arrow = grid::arrow(type = 'closed', 18, grid::unit(15, 'points'))
    gplot = ggraph::ggraph(l) +
      ggraph::geom_edge_arc(
        ggplot2::aes(label = label),
        strength = curvature, arrow = arrow, edge_width = edge_width,
        end_cap = ggraph::rectangle(box_x, box_y, 'mm'),
        start_cap = ggraph::rectangle(box_x, box_y, 'mm')
      ) +
      ggraph::geom_node_text(ggplot2::aes_(label = ~name), size = text_size) +
      ggraph::theme_graph(base_family = 'sans')
    plot(gplot)
    out$gplot = gplot
  }
  return(invisible(out))
}

#' @title Calculate total effects
#'
#' @description
#' Calculate a data frame of total effects representing the
#' estimated effect of a change in any variable on every other variable.
#'
#' @param object Output from \code{\link{phylosem}}
#'
#' @details
#' Total effects are taken from the Leontief matrix \eqn{\mathbf{(I-P)^{-1}}},
#' where \eqn{\mathbf{P}} is the path matrix across variables.
#' \eqn{\mathbf{(I-P)}^{-1} \mathbf{\delta} }
#' calculates the effect of a perturbation represented by vector \eqn{\mathbf{\delta}}
#'
#' @return
#' A data frame listing the time-lag (lag), variable that is undergoing some
#' exogenous change (from), and the variable being impacted (to), along with the
#' total effect (total_effect) including direct and indirect pathways, and the
#' partial "direct" effect (direct_effect)
#'
#' @export
total_effect <-
function( object ){

  # Checks
  checkmate::assert_class( object, "phylosem" )

  # Extract path matrix
  P_kk = object$report$Rho_jj

  # Define innovations
  IminusRho_kk = diag(nrow(P_kk)) - P_kk

  # Calculate partial effect
  Partial_kj = P_kk

  # Calculate total effect using sparse matrices
  Total_kj = solve(IminusRho_kk)

  # Make into data frame
  out = expand.grid(
    "to" = colnames(object$data),
    "from" = colnames(object$data)
  )
  out$total_effect = as.vector(Total_kj)
  out$direct_effect = as.vector(Partial_kj)
  out$indirect_effect = out$total_effect - out$direct_effect
  return(out)
}
