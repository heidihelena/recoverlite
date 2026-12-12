# Replication yield: exact pair counting, agreement with the closed-form
# value for a normal estimator, and a calibrated influence-function MCSE.
# Pure base R, so these run without DeclareDesign.

brute <- function(est, sig, retain = 0.5) {
  n <- length(est); num <- 0
  for (i in which(sig)) for (j in which(sig)) {
    if (i != j && sign(est[i]) == sign(est[j]) &&
        abs(est[j]) >= retain * abs(est[i])) num <- num + 1
  }
  num / ((n - 1) * sum(sig))
}

# est ~ N(theta, 1), two-sided z-test at alpha = .05
truth <- function(theta, retain = 0.5) {
  cr <- stats::qnorm(0.975)
  inner <- function(x) ifelse(
    x > 0, stats::pnorm(pmax(cr, retain * x) - theta, lower.tail = FALSE),
    stats::pnorm(pmin(-cr, retain * x) - theta))
  f <- function(x) stats::dnorm(x - theta) * inner(x)
  num <- stats::integrate(f, cr, Inf)$value +
    stats::integrate(f, -Inf, -cr)$value
  num / (stats::pnorm(cr - theta, lower.tail = FALSE) +
           stats::pnorm(-cr - theta))
}

test_that("replication_yield equals brute-force pair counting", {
  set.seed(11)
  est <- rnorm(250, 1.5, 1)
  sig <- abs(est) > 1.96
  ry <- recoverlite:::replication_yield(est, sig)
  expect_equal(ry$value, brute(est, sig), tolerance = 1e-12)
  expect_gte(ry$sig_only, ry$value)
  ry8 <- recoverlite:::replication_yield(est, sig, retain = 0.8)
  expect_equal(ry8$value, brute(est, sig, 0.8), tolerance = 1e-12)
})

test_that("replication_yield recovers the closed-form value with a calibrated MCSE", {
  set.seed(12)
  for (theta in c(0.5, 2.8)) {
    reps <- t(vapply(seq_len(200), function(b) {
      est <- rnorm(2000, theta, 1)
      ry <- recoverlite:::replication_yield(est, abs(est) > stats::qnorm(0.975))
      c(ry$value, ry$mcse)
    }, numeric(2)))
    se_mean <- stats::sd(reps[, 1]) / sqrt(nrow(reps))
    expect_lt(abs(mean(reps[, 1]) - truth(theta)), 4 * se_mean + 2e-3)
    expect_lt(abs(mean(reps[, 2]) / stats::sd(reps[, 1]) - 1), 0.2)
  }
})

test_that("replication_yield handles empty and degenerate input", {
  ry <- recoverlite:::replication_yield(c(0.1, 0.2, -0.1), rep(FALSE, 3))
  expect_true(is.na(ry$value))
  expect_equal(ry$n_sig, 0)
  one <- recoverlite:::replication_yield(c(3, 0.1, 0.2), c(TRUE, FALSE, FALSE))
  expect_equal(one$value, 0)
})
