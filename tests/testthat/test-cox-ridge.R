# cox_ridge: factors expand to treatment-contrast columns whose levels are fixed
# at fit time, so prediction on new data keeps the coding. The oracle is
# survival::coxph on the same formula, which the ridge fit must reach as the
# penalty goes to zero.

test_that("a factor expands to one column per non-reference level", {
  v <- survival::veteran
  fo <- survival::Surv(time, status) ~ factor(trt) + celltype + karno
  r <- survestimand(fo, v, method = "cox_ridge", theta = 1e-8,
                    warn_underpowered = FALSE)
  cx <- survival::coxph(fo, v)
  expect_length(coef(r), 5L)
  expect_equal(unname(coef(r)), unname(coef(cx)), tolerance = 1e-5)
  expect_identical(names(coef(r)), names(coef(cx)))
  expect_identical(dimnames(vcov(r))[[1L]], names(coef(cx)))
})

test_that("the penalty shrinks towards zero", {
  v <- survival::veteran
  fo <- survival::Surv(time, status) ~ factor(trt) + celltype + karno
  weak <- survestimand(fo, v, method = "cox_ridge", theta = 1e-8,
                       warn_underpowered = FALSE)
  strong <- survestimand(fo, v, method = "cox_ridge", theta = 100,
                         warn_underpowered = FALSE)
  expect_lt(sum(coef(strong)^2), sum(coef(weak)^2))
})

test_that("an arm written as factor() gives a non-zero contrast", {
  v <- survival::veteran
  f <- survestimand(survival::Surv(time, status) ~ factor(trt) + karno, v,
                    method = "cox_ridge", warn_underpowered = FALSE)
  ct <- sest_contrast(f, data = v, arm = "trt", tau = 300, n_boot = 20,
                      seed = 1)
  est <- ct$arms$estimate
  expect_false(isTRUE(all.equal(est[1L], est[2L])))
  # With the penalty near zero the contrast matches an unpenalised Cox fit.
  r0 <- survestimand(survival::Surv(time, status) ~ factor(trt) + karno, v,
                     method = "cox_ridge", theta = 1e-8,
                     warn_underpowered = FALSE)
  c0 <- survestimand(survival::Surv(time, status) ~ factor(trt) + karno, v,
                     method = "cox", warn_underpowered = FALSE)
  a <- sest_contrast(r0, data = v, arm = "trt", tau = 300, n_boot = 20,
                     seed = 1)
  b <- sest_contrast(c0, data = v, arm = "trt", tau = 300, n_boot = 20,
                     seed = 1)
  expect_equal(a$arms$estimate, b$arms$estimate, tolerance = 1e-3)
})

test_that("strata stay outside the penalty", {
  v <- survival::veteran
  r <- survestimand(survival::Surv(time, status) ~ factor(trt) + karno +
                      survival::strata(celltype), v, method = "cox_ridge",
                    theta = 1e-8, warn_underpowered = FALSE)
  cx <- survival::coxph(survival::Surv(time, status) ~ factor(trt) + karno +
                          survival::strata(celltype), v)
  expect_length(coef(r), 2L)
  expect_equal(unname(coef(r)), unname(coef(cx)), tolerance = 1e-5)
})

test_that("interactions and unseen levels are refused", {
  v <- survival::veteran
  expect_error(
    survestimand(survival::Surv(time, status) ~ factor(trt) * karno, v,
                 method = "cox_ridge", warn_underpowered = FALSE),
    class = "sest_refusal_not_supported")
  r <- survestimand(survival::Surv(time, status) ~ celltype + karno,
                    droplevels(v[v$celltype != "large", ]),
                    method = "cox_ridge",
                    warn_underpowered = FALSE)
  expect_length(coef(r), 3L)
  nd <- v[v$celltype == "large", ][1:2, ]
  expect_error(predict(r@fit, newdata = nd), "not seen")
})
