
context("Testing Thorson F&F analysis")

# rhinogrades
test_that("phylosem example is working ", {

  # Load data object
  data( Mlifehist_ver1_0 )
  data( fishtree_phylo )
  #fishtree_phylo = fishtree::fishtree_complete_phylogeny()[[1]]

  # log-transform to simplify later syuntax
  Data = data.frame(
    logM = log(Mlifehist_ver1_0[,'M']),
    logK = log(Mlifehist_ver1_0[,'K']),
    logtmax = log(Mlifehist_ver1_0[,'tmax']),
    logLinf = log(Mlifehist_ver1_0[,'Linf'])
  )
  data_labels = paste0(Mlifehist_ver1_0$Genus, "_", Mlifehist_ver1_0$Species)

  # Identify species in both datasets
  species_to_use = intersect( fishtree_phylo$tip.label, data_labels )
  species_to_drop = setdiff( data_labels, fishtree_phylo$tip.label )

  # Drop tips not present in trait-data
  tree = ape::keep.tip( fishtree_phylo, tip = species_to_use )

  # Drop trait-data not in phylogeny
  rows_to_use = which( data_labels %in% species_to_use )
  Data = Data[rows_to_use,]
  data_labels = data_labels[rows_to_use]

  # Specify SEM structure
  sem_structure = "
    logK -> logtmax, b1
    logLinf -> logtmax, b2
    logtmax -> logM, a
  "

  # Grid-search model selection using AIC for transformations
  Grid = expand.grid(
    OU = c(FALSE,TRUE),
    lambda = c(FALSE,TRUE),
    kappa = c(FALSE,TRUE)
  )
  psem_grid = NULL
  for( i in 1:nrow(Grid)){
    psem_grid[[i]] = phylosem(
      data = Data,
      tree = tree,
      sem = sem_structure,
      data_labels = data_labels,
      estimate_ou = Grid[i,'OU'],
      estimate_lambda = Grid[i,'lambda'],
      estimate_kappa = Grid[i,'kappa'],
      control = phylosem_control(
        quiet = TRUE,
        getsd = FALSE
      )
    )
  }

  # Extract AIC for each model and rank-order by parsimony
  AIC = sapply( psem_grid, \(m) AIC(m) )
  expect_equal(
    AIC,
    c( 2358.721, 1726.042, 1556.724, 1558.234, 1645.744, 1565.192, 1556.249, 1557.625 ),
    tol = 1e-2
  )
})

