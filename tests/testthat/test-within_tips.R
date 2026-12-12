

context("Testing within_tips functionality")

test_that("within_tips (linear) using gislason_2010 ", {
  skip_on_cran()

  # Load data
  data( gislason_2010 )
  tree = gislason_2010$tree
  experiments = gislason_2010$data

  # Format for phylosem
  within_tips = vector("list", length = length(unique(experiments$validName)))
  names(within_tips) = unique(experiments$validName)
  for( i in seq_along(within_tips) ){
    sub = subset( experiments, validName == names(within_tips)[i] )
    within_tips[[i]] = linear(
      taxon = names(within_tips)[i],
      data = sub,
      formula = log(M) ~ 1 + log(L) + log(Linf) + log(K)
    )
  }

  # User interface
  data = data.frame(
    "(Intercept)" = rep(NA_real_,ape::Ntip(tree)),
    check.names = FALSE
  )
  sem = "
    (Intercept) <-> (Intercept), sd_residual
  "
  fit = phylosem(
    data = data,
    data_labels = tree$tip.label,
    sem = sem,
    tree = tree,
    within_tips = within_tips,
  )

  #
  expect_equal(
    as.numeric(fit$opt$obj),
    167.6609,
    tol = 1e-2
  )
})

test_that("gislason-2010 collapses to linear model when expected ", {
  skip_on_cran()

  # Load data
  data( gislason_2010 )
  tree = gislason_2010$tree
  experiments = gislason_2010$data

  # Format for phylosem
  within_tips = vector("list", length = length(unique(experiments$validName)))
  names(within_tips) = unique(experiments$validName)
  for( i in seq_along(within_tips) ){
    sub = subset( experiments, validName == names(within_tips)[i] )
    within_tips[[i]] = linear(
      taxon = names(within_tips)[i],
      data = sub,
      formula = log(M) ~ 1 + log(L) + log(Linf) + log(K)
    )
  }

  # User interface
  data = data.frame(
    "dummy" = rep(NA_real_,ape::Ntip(tree)),
    check.names = FALSE
  )
  sem = "
    dummy <-> dummy, NA, 1
  "
  fit = phylosem(
    data = data,
    data_labels = tree$tip.label,
    sem = sem,
    tree = tree,
    estimate_xbar = character(),
    within_tips = within_tips
  )

  # Equivalent linear model
  Lm = lm(
    log(M) ~ 1 + log(L) + log(Linf) + log(K),
    data = experiments
  )

  #
  expect_equal(
    unname(fit$opt$par[names(fit$opt$par)=="gamma_m"]),
    unname(coef(Lm)),
    tol = 1e-3
  )
})


test_that("within_tips (beverton_holt) using stock_recruit  ", {
  skip_on_cran()

  # Load data
  data( stock_recruit )
  sr_data = stock_recruit$sr_data
  stocks = unique(sr_data[,c('scientific_name','stocklong','SPRF0','M')])
  tree = stock_recruit$taxonomic_tree
  tree = ape::keep.tip( tree, tip = sr_data$scientific_name )

  #
  within_tips = setNames( vector("list", length = nrow(stocks)), stocks$stocklong )
  for( i in seq_along(within_tips) ){
    sr_i = subset( sr_data, stocklong == names(within_tips)[i] )
    within_tips[[i]] = beverton_holt(
      taxon = sr_i$scientific_name[1],
      data = sr_i,
      M_column = "M",
      SPRF0_column = "SPRF0",
      R_column = "R",
      S_column = "SSB",
      SD_logb = 10
    )
  }

  # User interface
  data = data.frame(
    "phi" = rep(NA_real_, length(tree$tip.label)),
    check.names = FALSE
  )
  sem = "
    phi <-> phi, sd_phi
  "

  # fit
  fit = phylosem(
    data = data,
    data_labels = tree$tip.label,
    sem = sem,
    tree = tree,
    within_tips = within_tips,
    control = phylosem_control(
      getsd = FALSE,
      newton_loops = 0,
      #random = c("phi_p", "x_vj", "xbar_j", "logb_p"),
      beverton_holt_variation = TRUE
    )
  )

  #
  expect_equal(
    as.numeric(fit$opt$obj),
    5292.019,
    tol = 1e-2
  )
})
