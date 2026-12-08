test_that("rhpca methods are registered and run", {
  set.seed(1)
  fit <- rhpca(pedigreeTools::getLInv(ped26), M26, rho = 3, numVectorsTrace = 20)
  expect_output(print(fit), "26 individuals, 3 PCs")
  expect_equal(summary(fit)$importance["Proportion of Variance", ], fit$varProps)
  expect_output(print(summary(fit)), "Proportion of Variance")
  expect_s3_class(ggplot2::autoplot(fit), "ggplot")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_error(plot(fit), NA)
})

test_that("dspc() accepts rhpca and rppca objects", {
  x <- matrix(1:20, 10)
  for (cl in c("rhpca", "rppca")) {
    fit <- structure(list(x = x), class = cl)
    expect_length(suppressMessages(dspc(fit, to = 4))$ds, 4)
    expect_s3_class(dspc(fit, to = NA), cl)
  }
  expect_error(dspc(list(x = x)))
})
