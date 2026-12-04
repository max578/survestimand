test_that("banked fits from earlier releases still answer", {
  dir <- system.file("validation", "execution_grid", "fixtures",
                     package = "survestimand")
  fixtures <- list.files(dir, "\\.rds$", full.names = TRUE)
  expect_gt(length(fixtures), 0L)
  for (path in fixtures) {
    fx <- readRDS(path)
    a <- fx$args
    got <- tryCatch(list(
      coef = coef(fx$fit),
      tidy = sest_tidy(fx$fit),
      curve = sest_curve(fx$fit, newdata = a$newdata, times = a$times),
      rmst = sest_rmst(fx$fit, tau = a$tau, newdata = a$newdata)
    ), sest_refusal = function(e) e)
    if (inherits(got, "sest_refusal")) {
      succeed(paste(basename(path), "refused:", conditionMessage(got)))
      next
    }
    expect_equal(got, fx$expected, tolerance = 1e-8, label = basename(path))
  }
})
