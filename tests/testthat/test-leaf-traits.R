
context("Testing leaf-traits analysis")

test_that("leaf-traits analysis is stable ", {
  skip_on_cran()

  library(ape)
  data( leaf_traits )
  # load( R'(C:\Users\jtuth\Documents\GitHub\phylosem\data\leaf_traits.rda)' )

  species_to_keep = intersect(
    leaf_traits$GLOPNET_species_data$species,
    leaf_traits$time_tree$tip.label
  )
  time_tree = keep.tip( leaf_traits$time_tree, species_to_keep )
  data = leaf_traits$GLOPNET_species_data[ match(species_to_keep,leaf_traits$GLOPNET_species_data$species), ]

  # phylosem
  model_1 = "
    Nmass -> Amass, Nmass->Amass
    Amass -> LL, Amass->LL
    LMA -> Amass, LMA->Amass
    LMA -> LL, LMA->LL

    Nmass <->  LMA, Nmass<->LMA
    Amass <->  Amass, Amass<->Amass
    Nmass <->  Nmass, Nmass<->Nmass
    LMA <->  LMA, LMA<->LMA
    LL <->  LL, LL<->LL
  "

  model_2 = "
    Nmass -> Amass, b21
    LMA -> Nmass, b32
    LMA -> Amass, b31
    LMA -> LL, b34

    Amass <->  Amass, V1
    Nmass <->  Nmass, V2
    LMA <->  LMA, V3
    LL <->  LL, V4
  "

  model_3 = "
    LV -> Amass, b01
    LV -> Nmass, b02
    LV -> LMA, b03
    LV -> LL, b04
    Amass -> LL, b14

    LV <-> LV, NA, 1
    Amass <->  Amass, V1
    Nmass <->  Nmass, V2
    LMA <->  LMA, V3
    LL <->  LL, V4
  "

  P1 = phylosem(
    data = data[,c("Amass","Nmass","LMA","LL")],
    data_labels = data$species,
    sem = model_1,
    tree = time_tree,
    control = phylosem_control(
      getsd = FALSE,
      newton_loops = 0
    )
  )

  P2 = phylosem(
    data = data[,c("Amass","Nmass","LMA","LL")],
    data_labels = data$species,
    sem = model_2,
    tree = time_tree,
    control = phylosem_control(
      getsd = FALSE,
      newton_loops = 0
    )
  )

  P3 = phylosem(
    data = cbind( "LV"=NA_real_, data[,c("Amass","Nmass","LMA","LL")]) ,
    data_labels = data$species,
    sem = model_3,
    estimate_xbar = c("Amass","Nmass","LMA","LL"),
    tree = time_tree,
    control = phylosem_control(
      getsd = FALSE,
      newton_loops = 0
    )
  )

  expect_equal(
    as.numeric(c(P1$opt$obj, P2$opt$obj, P3$opt$obj)),
    c( -939.6362, -888.8027, -944.8361 ),
    tol = 1e-2
  )
})
