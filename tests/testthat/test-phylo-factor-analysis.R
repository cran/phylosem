
context("Testing phylogenetic factor analysis")

# Eastern Bering Sea pollcok
test_that("phylosem PFA is working ", {
  set.seed(123)

  library(phytools)
  library(ape)

  n_tips <- 100
  tree <- pbtree(n = n_tips, scale = 1)  # phytools; scale=1 sets total tree depth to 1

  z <- rTraitCont( tree, sigma = 1)
  y1 <- 1 + rTraitCont( tree, sigma = 0.2 ) + 1 * z
  y2 <- 2 + rTraitCont( tree, sigma = 0.2 ) + 2 * z
  y3 <- 3 + rTraitCont( tree, sigma = 0.2 ) + 3 * z

  data = data.frame( y1 = y1, y2 = y2, y3 = y3, z = z )

  # Estimate random slope, but with extra mapping as well
  sem = "
    z -> y1, z_y1
    z -> y2, z_y2
    z -> y3, z_y3
    z <-> z, NA, 1
    y1 <-> y1, sigma_y
    y2 <-> y2, sigma_y
    y3 <-> y3, sigma_y
  "

  fit = phylosem(
    data = data,
    tree = tree,
    sem = sem,
    estimate_xbar = c("y1", "y2", "y3"),
    control = phylosem_control(
      trace = 1,
      use_REML = FALSE
    )
  )

  expect_equal(
    as.numeric(fit$opt$obj),
    -237.57458,
    tolerance = 1e-3
  )
})
