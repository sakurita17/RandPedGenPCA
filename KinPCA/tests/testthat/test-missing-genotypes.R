test_that("missing genotypes are rejected", {
  M <- M26
  M[1, 1] <- NA
  Li <- pedigreeTools::getLInv(ped26)
  for (rule in c("0.5", "observed"))
    expect_error(rhpca(Li, M, centred = rule, rho = 2), "missing genotypes")
})
