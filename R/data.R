
#' Fisheries natural mortality example
#'
#' Data used to demonstrate phylogenetic comparative methods for fisheries science. 
#' Specifically a copy of the Then et al. database \doi{10.1093/icesjms/fsu136} 
#' using file "Mlifehist_ver1.0.csv" accessed from 
#' \code{https://www.vims.edu/research/departments/fisheries/programs/mort_db/}
#'
#' @source Then, A.Y., Hoenig, J.M., Hall, N.G., and Hewitt, D.A. (2015).
#'   Evaluating the predictive performance of empirical estimators of natural
#'   mortality rate using information on over 200 fish species.
#'   ICES Journal of Marine Science 72(1): 82-92. \doi{10.1093/icesjms/fsu136}
#'
#' @name Mlifehist_ver1_0
#' @docType data
#' @usage data(Mlifehist_ver1_0)
#' @keywords data
NULL

#' Fisheries natural mortality at length example
#'
#' Data used to demonstrate nested regressions in phylogenetic comparative methods.
#' Specifically a copy of the Gislason et al. 2010
#' database \doi{10.1111/j.1467-2979.2009.00350.x}
#' digitizing Table S1.
#'
#' @name gislason_2010
#' @docType data
#' @usage data(gislason_2010)
#' @keywords data
NULL

#' Phylogenetic tree for fishes
#'
#' Fish phylogeny extracted from package \code{fishtree} using
#' \code{fishtree::fishtree_complete_phylogeny()[[1]]}, which
#' we save to future-proof our integrated test
#'
#' @name fishtree_phylo
#' @docType data
#' @usage data(fishtree_phylo)
#' @keywords data
NULL

#' Leaf traits
#'
#' Leaf trait data used to demonstrate phylosem in
#' \doi{10.1111/jeb.14234}, which includes an angiosperm
#' phylogeny and GLOBNET leaf-trait measurements from
#' \doi{10.1111/ele.12542}
#'
#' @name leaf_traits
#' @docType data
#' @usage data(leaf_traits)
#' @keywords data
NULL

#' Stock recruit data
#'
#' Records of stock and recruitment from sequential population models
#' for fishes compiled by Myers et al. 1995
#' \url{https://publications.gc.ca/site/eng/9.573857/publication.html}
#' and a taxonomic tree that includes all fishes in
#' \code{rfishbase::load_taxa()} using release 5.0.3
#'
#' @name stock_recruit
#' @docType data
#' @usage data(stock_recruit)
#' @keywords data
NULL

