# Log-rank test. Oracles: survival::survdiff (an independent implementation)
# and a five-subject example worked by hand.

test_that("the log-rank statistic matches survdiff on veteran", {
  lr <- survkit_logrank(survival::Surv(time, status) ~ trt, survival::veteran)
  sd <- survival::survdiff(survival::Surv(time, status) ~ trt, survival::veteran)
  expect_equal(lr$statistic, sd$chisq, tolerance = 1e-10)
  expect_identical(lr$df, 1L)
  expect_equal(lr$table$observed, as.numeric(sd$obs), tolerance = 1e-12)
  expect_equal(lr$table$expected, as.numeric(sd$exp), tolerance = 1e-10)
  expect_equal(unname(lr$variance), unname(sd$var), tolerance = 1e-10)
})

test_that("the stratified log-rank matches survdiff with strata()", {
  lr <- survkit_logrank(survival::Surv(time, status) ~ trt, survival::veteran,
                        strata = "celltype")
  sd <- survival::survdiff(survival::Surv(time, status) ~ trt +
                             survival::strata(celltype), survival::veteran)
  expect_equal(lr$statistic, sd$chisq, tolerance = 1e-10)
  expect_equal(lr$table$expected,
               as.numeric(rowSums(matrix(sd$exp, nrow = 2L))), tolerance = 1e-10)
  expect_length(lr$strata, 4L)
})

test_that("a three-group test matches survdiff on lung, with missing rows", {
  d <- survival::lung
  d$ecog <- pmin(d$ph.ecog, 2)            # one NA row is dropped by both
  lr <- survkit_logrank(survival::Surv(time, status) ~ ecog, d)
  sd <- survival::survdiff(survival::Surv(time, status) ~ ecog, d)
  expect_identical(lr$df, 2L)
  expect_equal(lr$statistic, sd$chisq, tolerance = 1e-10)
  expect_equal(lr$p_value, stats::pchisq(sd$chisq, 2, lower.tail = FALSE),
               tolerance = 1e-10)
})

test_that("a five-subject example matches the hand calculation", {
  # Group A: 1, 3+, 4; group B: 2, 5. Event times 1, 2, 4, 5:
  #   t = 1: n = 5, n_A = 3, d = 1 (A): E_A = 3/5, V = 1 * 4/4 * 3/5 * 2/5 = 0.24
  #   t = 2: n = 4, n_A = 2, d = 1 (B): E_A = 2/4, V = 3/3 * 2/4 * 2/4 = 0.25
  #   t = 4: n = 2, n_A = 1, d = 1 (A): E_A = 1/2, V = 1 * 1/2 * 1/2 = 0.25
  #   t = 5: n = 1, n_A = 0, d = 1 (B): E_A = 0,   V = 0
  # O_A = 2, E_A = 1.6, V = 0.74, chi-squared = 0.4^2 / 0.74.
  d <- data.frame(time = c(1, 3, 4, 2, 5), status = c(1, 0, 1, 1, 1),
                  g = c("A", "A", "A", "B", "B"))
  lr <- survkit_logrank(survival::Surv(time, status) ~ g, d)
  expect_equal(lr$table$observed, c(2, 2))
  expect_equal(lr$table$expected, c(1.6, 2.4), tolerance = 1e-12)
  expect_equal(lr$variance[1, 1], 0.74, tolerance = 1e-12)
  expect_equal(lr$statistic, 0.16 / 0.74, tolerance = 1e-12)
})

test_that("bad input is refused with a typed condition", {
  d <- survival::veteran
  e <- tryCatch(survkit_logrank(survival::Surv(time, status) ~ 1, d),
                error = function(e) e)
  expect_true(is_survkit_refusal(e))
  d$one <- 1
  expect_error(survkit_logrank(survival::Surv(time, status) ~ one, d),
               class = "survkit_refusal_one_group")
  expect_error(survkit_logrank(survival::Surv(time, status) ~ trt, d,
                               strata = "nope"),
               class = "survkit_refusal")
  expect_output(print(survkit_logrank(survival::Surv(time, status) ~ trt, d)),
                "chi-squared")
})
