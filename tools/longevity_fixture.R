# Bank one fitted object for the next release to load (recipe 62, GR7).
#
# Run from the package root against the INSTALLED release build, never
# load_all(), so the object is exactly what a user of this version saves:
#
#   SEST_LIB=<library holding the release build> Rscript tools/longevity_fixture.R
#
# Writes inst/validation/execution_grid/fixtures/fit_cox_<version>.rds: the fit,
# the values its accessors gave when it was written, and the version, commit and
# R version that wrote it. tests/testthat/test-longevity.R loads every banked
# fixture and checks the accessors still give those values.

lib <- Sys.getenv("SEST_LIB")
if (!nzchar(lib)) stop("set SEST_LIB to the library holding the release build")
library(survestimand, lib.loc = lib)

version <- as.character(utils::packageVersion("survestimand", lib.loc = lib))
sha <- system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE)

vet <- survival::veteran
fit <- survestimand(survival::Surv(time, status) ~ trt + karno, vet,
                    method = "cox")
args <- list(newdata = vet[1:2, ], times = c(30, 90, 180), tau = 180)
expected <- list(
  coef = coef(fit),
  tidy = sest_tidy(fit),
  curve = sest_curve(fit, newdata = args$newdata, times = args$times),
  rmst = sest_rmst(fit, tau = args$tau, newdata = args$newdata)
)

out <- list(fit = fit, expected = expected, args = args,
            written_by = list(version = version, commit = sha,
                              r = R.version.string))
dir <- file.path("inst", "validation", "execution_grid", "fixtures")
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
path <- file.path(dir, paste0("fit_cox_", version, ".rds"))
saveRDS(out, path, version = 3L)
print(paste0(path, ": ", file.size(path), " bytes, from ", sha))
