test_that("allele frequencies and gamma must share a base population", {
  check <- load_pkg_env()$warnGenotypeBase
  gamma <- matrix(0.4)
  # Mismatched combinations warn.
  expect_warning(check("0.5", NULL, NULL), "without 'gamma'")
  expect_warning(check("alleleFreq", c(0.5, 0.5), NULL), "without 'gamma'")
  expect_warning(check("observed", NULL, gamma), "relative to allele frequencies of 0.5")
  expect_warning(check("alleleFreq", c(0.2, 0.5), gamma), "relative to allele frequencies of 0.5")
  # Matching (or approximate, for observed) combinations are silent.
  expect_silent(check("0.5", NULL, gamma))
  expect_silent(check("alleleFreq", c(0.5, 0.5), gamma))
  expect_silent(check("observed", NULL, NULL))
  expect_silent(check("alleleFreq", c(0.2, 0.5), NULL))
})

test_that("the warning depends on pedigree input and does not change results", {
  pkg <- load_pkg_env()
  Li <- pedigreeTools::getLInv(ped26)
  set.seed(1)
  expect_warning(from_ped <- pkg$rhpca.pedigree(ped26, M26, rho = 2), "without 'gamma'")
  set.seed(1)
  expect_silent(from_li <- pkg$rhpca.default(Li, M26, rho = 2))
  expect_equal(from_ped$d, from_li$d)
  expect_warning(pkg$hutchH(ped26, M26), "without 'gamma'")
  expect_silent(pkg$hutchH(Li, M26))
})
