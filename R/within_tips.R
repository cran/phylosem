
#' @title Organize stock-recruit time series
#'
#' @description Provide observed stock biomass and recruitment time-series data,
#'   as well as unfished spawning potential ratio and adult natural mortality rate,
#'   to allow estimating recruitment density dependence.
#'
#' @param taxon character string with taxonomy label matching tree
#' @param data data frame of data for fitting the stock-recruit curve including
#' @param R_column character matching a column of \code{data}, providing
#'   recruitment values
#' @param S_column character matching a column of \code{data}, providing
#'   spawning output values
#' @param SPRF0_column character matching a column of \code{data}, providing
#'   spawners per recruit without fishing with units matching \code{recruits}
#'   and \code{spawners} (typically constant for all rows)
#' @param M_column character matching a column of \code{data}, providing
#'   annual adult natural mortality rate (typically constant for all rows)
#' @param SD_logb the SD for a normally distributed penalty on curvature parameter
#'   for the Beverton-Holt function (NA ignores such a penalty)
#'
#' @export
beverton_holt =
function( taxon,
          data,
          R_column = "R",
          S_column = "S",
          SPRF0_column = "SPRF0",
          M_column = "M",
          SD_logb = NA ){

  assertCharacter( taxon, len = 1 )
  assertDataFrame( data )
  assertNumeric( data[,R_column], finite = TRUE )
  assertNumeric( data[,S_column], finite = TRUE )
  assertNumeric( data[,SPRF0_column], finite = TRUE )
  assertNumeric( data[,M_column], finite = TRUE )

  bh_data = data.frame(
    R = data[,R_column],
    S = data[,S_column],
    SPRF0 = data[,SPRF0_column],
    M = data[,M_column]
  )

  out = list(
    type = "BH",
    taxon = taxon,
    data = bh_data,
    #form = form,
    SD_logb = SD_logb
  )
  class(out) = "phylosem_within_tips"
  return(out)
}

#' @title Linear model experiments
#'
#' @description Provide observed stock biomass and recruitment time-series data,
#'   as well as unfished spawning potential ratio and adult natural mortality rate,
#'   to allow estimating recruitment density dependence.
#'
#' @param taxon character string with taxonomy label matching tree
#' @param data data frame of data for fitting linear models, where any column
#'    that matches \code{data} provided to \code{phylosem} then uses phylogenetic
#'    variation in that estimated slope parameter
#' @param formula tilde-notation formula
#' @param sigma_name a name for the SD of residual variance, where a single
#'    \code{sigma_name} across \code{linear} calls makes them share a value
#'
#' @export
linear =
function( taxon,
          data,
          formula,
          sigma_name = "shared" ){

  if(sigma_name != "shared") stop("separate sigma_name is not implemented yet")
  assertCharacter( taxon, len = 1 )
  assertDataFrame( data )
  assertClass( formula, classes = "formula" )

  #
  model_frame = model.frame(formula, data = data)
  y  <- model.response(model_frame)
  X  <- model.matrix(formula, data = model_frame)
  X <- matrix(X, nrow = nrow(X), dimnames = list(NULL, colnames(X)))

  out = list(
    type = "linear",
    y = unname(y),
    X = as.matrix(X),
    taxon = taxon,
    sigma_name = sigma_name
  )
  class(out) = "phylosem_within_tips"
  return(out)
}
