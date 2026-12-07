# Fixes of work package F1: forecasts of ensembles with a component that fails to forecast, inner
# backtests on several cores and kept in the fit, mt_compare() with a shared
# preprocessing and with a model that fails at every origin, StanMoMo fits
# that must converge, and the 1D PCLM with an empty youngest age group

# classes of the warnings of expr (all of them muffled)
warning_classes <- function(expr) {
  cls <- character()
  withCallingHandlers(expr, warning = function(w) {
    cls <<- c(cls, class(w))
    invokeRestart("muffleWarning")
  })
  unique(cls)
}

test_that("an ensemble forecast leaves out a component that fails to forecast", {
  x <- mt_example(deaths = "single", years = 1990:2010)
  fit <- mt_fit(ensemble(lc = lee_carter(), rw = rwd()), x)
  registerS3method("mt_forecast", "mt_fit_broken", function(fit, ...) stop("system is exactly singular"),
                   envir = asNamespace("mortensor"))
  broken <- fit
  class(broken$components$lc) <- c("mt_fit_broken", class(broken$components$lc))
  expect_warning(fc <- mt_forecast(broken, h = 5, n_draws = 50, seed = 1), class = "mt_warning_ensemble_forecast")
  expect_false(anyNA(fc$rates))
  # every draw comes from the remaining component: the draws of rwd() alone with the same seed (the
  # failed component used no random numbers)
  rw <- mt_forecast(fit$components$rw, h = 5, n_draws = 50, seed = 1)
  expect_equal(unclass(fc$rates), unclass(rw$rates), ignore_attr = TRUE)
  class(broken$components$rw) <- c("mt_fit_broken", class(broken$components$rw))
  expect_error(suppressWarnings(mt_forecast(broken, h = 5, n_draws = 50, seed = 1)), class = "mt_error_model_fit")
  # without failures the forecast is unchanged by the fallback
  expect_no_warning(mt_forecast(fit, h = 5, n_draws = 50, seed = 1), class = "mt_warning_ensemble_forecast")
})

test_that("the ensemble keeps the scores of its inner backtests, with the same results on several cores", {
  x <- mt_example(deaths = "single", years = 1990:2010)
  ens <- ensemble(lc = lee_carter(), rw = rwd(), weights = "crps_stack", inner_origins = 2, inner_h = 3)
  fit1 <- mt_fit(ens, x)
  ib <- fit1$inner_backtest
  expect_s3_class(ib, "mt_backtest")
  expect_setequal(unique(ib$component), c("lc", "rw"))
  expect_false(any(c("draws", "plugin") %in% names(ib)))
  # origins 2006 and 2007: horizon 3 ends in the last training year 2010
  expect_setequal(unique(ib$origin), 2006:2007)
  bt <- mt_backtest(rwd(), x, origins = 2006:2007, h = 3, n_draws = 100)
  expect_equal(ib[component == "rw"]$crps, bt$crps)
  expect_null(mt_fit(ensemble(lc = lee_carter(), rw = rwd()), x)$inner_backtest)
  skip_on_cran()
  skip_on_os("windows")
  fit2 <- mt_fit(ens, x, cores = 2)
  expect_equal(fit2$weights, fit1$weights)
  expect_equal(fit2$inner_backtest, fit1$inner_backtest)
})

test_that("mt_compare() takes a shared preprocessing and leaves out a model that fails everywhere", {
  x <- mt_example(years = 1990:2010)
  prep <- mt_prep(step_ungroup())
  bt <- mt_compare(list(rw = rwd(), lc = lee_carter()), x, origins = 2005, h = 3, n_draws = 50, prep = prep)
  ref <- mt_backtest(rwd(), x, origins = 2005, h = 3, n_draws = 50, prep = prep)
  expect_equal(bt[model == "rw"]$crps, ref$crps)
  # an element with its own preprocessing keeps it
  own <- mt_prep(step_ungroup(lambda = 10))
  bt2 <- mt_compare(list(rw = list(spec = rwd(), prep = own)), x, origins = 2005, h = 3, n_draws = 50, prep = prep)
  expect_equal(bt2$crps, mt_backtest(rwd(), x, origins = 2005, h = 3, n_draws = 50, prep = own)$crps)
  # nordpred_apc() needs 5-year groups and fails on single years at every origin
  cls <- warning_classes(bt3 <- mt_compare(list(rw = rwd(), np = nordpred_apc()), x, origins = 2005, h = 3,
                                            n_draws = 50, prep = prep))
  expect_true("mt_warning_compare" %in% cls)
  expect_identical(levels(bt3$model), "rw")
  expect_error(suppressWarnings(mt_compare(list(np = nordpred_apc()), x, origins = 2005, h = 3, prep = prep)),
               class = "mt_error_backtest")
})

test_that("stanmomo(require_convergence = TRUE) fails where the chains have not converged", {
  skip_on_cran()
  skip_if_not_installed("StanMoMo")
  skip_if_not_installed("rstan")
  x <- mt_subset(mt_example(deaths = "single", years = 2000:2015), sex == "female")
  short <- function(req) stanmomo("lc", chains = 2, iter = 40, h_max = 5, seed = 1, require_convergence = req)
  expect_warning(fit <- mt_fit(short(FALSE), x), "have not converged")
  expect_identical(fit$diagnostics$status, "ok")
  res <- tryCatch(suppressWarnings(mt_fit(short(TRUE), x)), error = function(e) e)
  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), "have not converged")
  } else {
    expect_identical(res$diagnostics$status, "failed")
  }
  expect_error(stanmomo(require_convergence = NA), class = "mt_error_argument")
})

test_that("the 1D PCLM warns when the youngest age group has no deaths", {
  x <- mt_example(years = 1990:1995)
  expect_false("mt_warning_ungroup_zero_edge" %in% warning_classes(mt_ungroup(x)))
  y <- mt_example(years = 1990:1995)
  y$obs$deaths[stratum == 1 & age_lo == 30 & period_lo == 1993, value := 0]
  expect_true("mt_warning_ungroup_zero_edge" %in% warning_classes(u <- mt_ungroup(y)))
  # single years of age (mt_smooth()) are not concerned
  z <- mt_example(deaths = "single", years = 1990:1995)
  z$obs$deaths[stratum == 1 & age_lo == 30, value := 0]
  expect_false("mt_warning_ungroup_zero_edge" %in% warning_classes(mt_smooth(z)))
  # the warning names the cause of the near-zero rates it reports
  r <- as.data.table(u)[measure == "deaths" & stratum == 1 & age_lo == 30]
  expect_lt(r[period_lo == 1993]$value, 0.1 * mean(r[period_lo != 1993]$value))
})

test_that("the equal-width error of apc_bayes() names resolution = \"grid\"", {
  skip_if_not_installed("bamp")
  x <- mt_example(years = 1990:2005)
  x$obs$deaths[age_lo < 40, `:=`(age_lo = 30, age_hi = 40)]
  x$obs$deaths <- x$obs$deaths[, .(value = sum(value)), by = setdiff(names(x$obs$deaths), "value")]
  res <- tryCatch(suppressWarnings(mt_fit(apc_bayes(mcmc = mcmc_control("test"), max_refits = 0), x,
                                          prep = mt_prep(step_ungroup()))), error = function(e) e)
  msg <- if (inherits(res, "error")) conditionMessage(res) else paste(res$diagnostics$message, collapse = " ")
  expect_match(msg, "resolution = \"grid\"", fixed = TRUE)
})
