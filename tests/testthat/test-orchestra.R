# Orchestra manifests. Oracle: orchestraManifest's own validator, hash check
# and consumer (a package survkit does not control), plus the conformance
# suite's emitter checks.

.om_checks <- function(m, target) {
  expect_true(orchestraManifest::is_orchestra_manifest(m))
  for (s in c("manifest_version", "emitter_package", "emitter_version",
              "inferential_target", "run_id", "method", "data_hash")) {
    v <- S7::prop(m, s)
    expect_true(length(v) == 1L && nzchar(as.character(v)), label = s)
  }
  expect_identical(m@emitter_package, "survkit")
  expect_identical(m@inferential_target, target)
  expect_true(orchestraManifest::verify_manifest(m)$ok)
  rt <- unserialize(serialize(m, NULL))
  expect_true(orchestraManifest::verify_manifest(rt)$ok)
  expect_false(is.null(orchestraManifest::consume_manifest(m)))
}

test_that("a fit emits a verified parameters manifest", {
  skip_if_not_installed("orchestraManifest")
  fit <- survkit(survival::Surv(time, status) ~ trt + karno, survival::veteran,
                 method = "cox")
  m <- orchestraManifest::as_orchestra_manifest(fit)
  .om_checks(m, "parameters")
  expect_equal(m@params$estimate, unname(stats::coef(fit@fit)))
  expect_false(m@summary$abstained)
  # Tampering with a number breaks the hash.
  m2 <- m
  m2@params$estimate[1L] <- m2@params$estimate[1L] + 0.01
  expect_false(orchestraManifest::verify_manifest(m2)$ok)
  km <- survkit(survival::Surv(time, status) ~ 1, survival::veteran,
                method = "km")
  mk <- orchestraManifest::as_orchestra_manifest(km)
  expect_true(mk@summary$abstained)
  expect_identical(mk@summary$abstain_reason, "no_coefficients")
})

test_that("contrasts emit treatment_effects, with draws when they have them", {
  skip_if_not_installed("orchestraManifest")
  v <- survival::veteran
  km <- survkit(survival::Surv(time, status) ~ trt, v, method = "km")
  con <- survkit_contrast(km, v, arm = "trt", times = 90, tau = 365)
  m <- orchestraManifest::as_orchestra_manifest(con, run_id = "veteran-km")
  .om_checks(m, "treatment_effects")
  expect_identical(m@run_id, "veteran-km")
  expect_equal(m@params$estimate, con$contrasts$estimate)
  expect_equal(m@summary$metrics$arms, con$arms)
  ps <- survkit_pseudo(survival::Surv(time, status) ~ trt + karno, v,
                       arm = "trt", time = 365)
  .om_checks(orchestraManifest::as_orchestra_manifest(ps), "treatment_effects")
  dr <- matrix(c(log(0.01), 0.1), 50L, 2L, byrow = TRUE,
               dimnames = list(NULL, c("interval(0,Inf]", "trt")))
  dr[, 2L] <- dr[, 2L] + seq(-0.1, 0.1, length.out = 50L)
  hd <- survkit_from_hazard_draws(dr, numeric(0), ~ trt, v, arm = "trt",
                                  tau = 365)
  mh <- orchestraManifest::as_orchestra_manifest(hd)
  .om_checks(mh, "treatment_effects")
  expect_identical(nrow(mh@outputs), 50L)
})

test_that("a triangulation emits consensus and refusals emit abstentions", {
  skip_if_not_installed("orchestraManifest")
  skip_if_not_installed("flexsurv")
  tri <- survkit_triangulate(survival::Surv(time, status) ~ age + sex,
                             .fx_lung(), tau = 500)
  mt <- orchestraManifest::as_orchestra_manifest(tri)
  .om_checks(mt, "consensus")
  expect_true(all(mt@params$estimand == "marginal"))
  d <- data.frame(time = stats::rexp(20), status = rep(0:1, 10),
                  x1 = stats::rnorm(20), x2 = stats::rnorm(20))
  r <- survkit(survival::Surv(time, status) ~ x1 + x2, d, method = "cox",
               on_underpowered = "abstain")
  mr <- orchestraManifest::as_orchestra_manifest(r)
  .om_checks(mr, "parameters")
  expect_true(mr@summary$abstained)
  expect_identical(nrow(mr@params), 0L)
  e <- tryCatch(survkit_logrank(survival::Surv(time, status) ~ 1,
                                survival::veteran), error = function(e) e)
  me <- orchestraManifest::as_orchestra_manifest(e)
  expect_true(me@summary$abstained)
  expect_match(me@summary$abstain_reason, "bad_argument")
})

test_that("the legacy survkit_manifest is wrapped", {
  skip_if_not_installed("orchestraManifest")
  skip_if_not_installed("flexsurv")
  fit <- survkit(survival::Surv(time, status) ~ age, .fx_lung(),
                 method = "weibull")
  sm <- as_survkit_manifest(fit, n_draws = 20L, seed = 1L)
  m <- orchestraManifest::as_orchestra_manifest(sm)
  .om_checks(m, "parameters")
  expect_identical(m@seed, 1L)
})
