# Multi-laboratory data strategy: known-truth checks. With balanced 1:1
# randomization within L laboratories of m per arm, unit within-lab SD,
# and between-laboratory effect SD tau, the pooled contrast has variance
# tau^2 / L + 2 / (m L) while the pooled OLS standard error only sees
# 2 / (m L). The laboratory-level t-test is exact.

ml_design <- function(n_labs, m, tau, estimator = "linear_model", ...) {
  declare_recovery(
    target = target_estimand("mean effect over laboratories", "SMD",
                             sesoi = 1),
    data_strategy = multilab_trial(n_labs, m, effect_sd = tau,
                                   baseline_outcome_cor = 0, ...),
    answer_strategy = planned_analysis(estimator, y_observed ~ treatment)
  )
}

ml_run <- function(d, sims, seed, effect = 1) {
  set.seed(seed)
  recoverlite:::run_scenario(
    d, recoverlite:::scenario_params(d, list(effect = effect)), sims)
}

pooled_coverage <- function(L, m, tau) {
  se2 <- 2 / (m * L)
  crit <- stats::qt(0.975, 2 * m * L - 2)
  2 * stats::pnorm(crit * sqrt(se2 / (tau^2 / L + se2))) - 1
}

test_that("multilab_trial validates input and records omissions", {
  expect_error(multilab_trial(0, 5, 0.3), "n_labs")
  expect_error(multilab_trial(2, 5, 0.3, effect_sd_pessimistic = 0.1),
               "effect_sd_pessimistic")
  expect_error(ml_design(1, 10, 0.3, "lab_effect_ttest"), "n_labs >= 2")
  expect_error(
    declare_recovery(
      target = target_estimand("x", "SMD", sesoi = 0.4),
      data_strategy = two_arm_trial(20),
      answer_strategy = planned_analysis("lab_effect_ttest",
                                         y_observed ~ treatment)),
    "multilab_trial")
  d <- ml_design(1, 10, 0.3)
  expect_true(any(grepl("pooled estimator", d$omissions)))
  two_arm <- declare_recovery(
    target = target_estimand("x", "SMD", sesoi = 0.4),
    data_strategy = two_arm_trial(20),
    answer_strategy = planned_analysis("linear_model",
                                       y_observed ~ treatment))
  expect_true(any(grepl("Between-laboratory variation", two_arm$omissions)))
})

test_that("pessimistic rows perturb the between-laboratory SD only", {
  d <- ml_design(4, 6, 0.3, "lab_effect_ttest", effect_sd_pessimistic = 0.6)
  scs <- recoverlite:::build_scenarios(d)
  expect_equal(scs$target_declared$params$effect_sd, 0.3)
  expect_equal(scs$target_pessimistic$params$effect_sd, 0.6)
  expect_equal(scs$target_pessimistic$params$effect, 1)
  dflt <- recoverlite:::build_scenarios(ml_design(4, 6, 0.3,
                                                  "lab_effect_ttest"))
  expect_equal(dflt$null_pessimistic$params$effect_sd, 0.4)
})

test_that("pooled estimator matches the closed-form variance and coverage", {
  skip_if_not_installed("DeclareDesign")
  for (cfg in list(c(1, 12, 0.5), c(4, 6, 0.5), c(1, 12, 0))) {
    L <- cfg[1]; m <- cfg[2]; tau <- cfg[3]
    S <- 1500
    sim <- ml_run(ml_design(L, m, tau), S, 7)
    var_true <- tau^2 / L + 2 / (m * L)
    expect_lt(abs(mean(sim$estimate) - 1), 4 * sqrt(var_true / S))
    expect_lt(abs(stats::var(sim$estimate) / var_true - 1), 0.2)
    expect_cov <- pooled_coverage(L, m, tau)
    expect_lt(abs(mean(sim$covered) - expect_cov),
              4 * sqrt(expect_cov * (1 - expect_cov) / S) + 0.01)
  }
})

test_that("more units in one laboratory lower coverage of the target", {
  skip_if_not_installed("DeclareDesign")
  small <- mean(ml_run(ml_design(1, 12, 0.5), 800, 1)$covered)
  large <- mean(ml_run(ml_design(1, 96, 0.5), 800, 2)$covered)
  expect_lt(large, small - 0.15)
})

test_that("laboratory-level t-test is calibrated", {
  skip_if_not_installed("DeclareDesign")
  S <- 1500
  d <- ml_design(6, 4, 0.8, "lab_effect_ttest", lab_sd = 1)
  sim <- ml_run(d, S, 11)
  expect_lt(abs(mean(sim$covered) - 0.95), 4 * sqrt(0.95 * 0.05 / S))
  null <- ml_run(d, S, 12, effect = 0)
  expect_lt(abs(mean(null$sig) - 0.05), 4 * sqrt(0.05 * 0.95 / S))
  expect_false(any(sim$fatal))
})

test_that("single-laboratory design fails where the multi-lab one recovers", {
  skip_if_not_installed("DeclareDesign")
  one <- recovery_test(ml_design(1, 24, 0.5), sims = 300, seed = 3)
  expect_equal(verdict(one)$verdict, "FAIL")
  d1 <- one$runs$target_declared$diagnosands
  expect_lt(d1$value[d1$diagnosand == "coverage"], 0.80)
  multi <- recovery_test(ml_design(6, 4, 0.5, "lab_effect_ttest"),
                         sims = 300, seed = 3)
  d6 <- multi$runs$target_declared$diagnosands
  expect_gt(d6$value[d6$diagnosand == "coverage"], 0.90)
  expect_true(any(grepl("laborator", utils::capture.output(report(multi)))))
})

test_that("effect_sd fragility curve runs and requires a multilab design", {
  skip_if_not_installed("DeclareDesign")
  fr <- nuisance_fragility(ml_design(1, 12, 0.2), "effect_sd",
                           values = c(0, 1), sims = 300, seed = 5)
  expect_gt(fr$coverage[1], fr$coverage[2])
  expect_error(
    nuisance_fragility(
      declare_recovery(
        target = target_estimand("x", "SMD", sesoi = 0.4),
        data_strategy = two_arm_trial(20),
        answer_strategy = planned_analysis("linear_model",
                                           y_observed ~ treatment)),
      "effect_sd", values = 0.1, sims = 20),
    "multilab_trial")
})
