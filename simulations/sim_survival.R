## sim_survival.R  --  simulated survival data with known structure, for comparing split geometries
##
##   d = sim_data(design, n, seed)       training-type data: time, censor, x1..x5, b1, b2
##   t = sim_data(design, n, seed, censor = FALSE)   uncensored (test sets: exact evaluation)
##   S_true(design, X, grid)             true survival curves S(t | x) on a time grid
##
## Covariates: x1..x5 ~ N(0, 1) with exchangeable correlation rho (rho = 0 for the designs
## whose structure must have no marginal effect), b1 ~ Bernoulli(0.5), b2 ~ Bernoulli(0.3).
## Survival: proportional hazards, Weibull baseline, h(t | x) = lam k t^(k-1) exp(eta(x)),
## eta(x) = a * g(x). The scale a is calibrated once per design (fixed seed) so that the
## concordance of the true eta with uncensored event times is TARGET_C (0.70), so every design
## is equally hard in principle and differences between methods reflect geometry, not signal
## strength. Censoring: independent exponential, rate calibrated so that CENS_FRAC (0.20) of
## observations are censored.
##
## Designs (g(x)); covariates not named are noise:
##   axis      1(x1 > 0) + 0.7 * 1(x2 > 0.5)                 axis-aligned steps (favours RSF)
##   oblique2  1((x1 + x2) / sqrt 2 > 0)                      oblique boundary in 2 variables
##   oblique3  1((x1 + x2 + x3) / sqrt 3 > 0)                 ... in 3
##   oblique5  1((x1 + ... + x5) / sqrt 5 > 0)                ... in 5 (no noise continuous covariate)
##   curved    1(x1^2 + x2^2 < median)                        disc (favours the Gaussian kernel)
##   linear    x1 + x2 - x3                                   smooth linear (Cox is correct)
##   xor       1(x1 * x2 > 0), rho = 0                        pure interaction, no marginal effect
##   binint    (2 b1 - 1)(x1 + x2), rho = 0                   crossover: x1 + x2 raises risk if b1 = 1 and
##                                                            lowers it if b1 = 0; no marginal effects

SIM_VERSION = 1L
TARGET_C  = 0.70
CENS_FRAC = 0.20
WEIB_K    = 1.5
WEIB_LAM  = 0.01

SIM_DESIGNS = list(
  axis     = list(rho = 0.3, g = function(X) (X[, "x1"] > 0) + 0.7 * (X[, "x2"] > 0.5)),
  oblique2 = list(rho = 0.3, g = function(X) as.numeric((X[, "x1"] + X[, "x2"]) / sqrt(2) > 0)),
  oblique3 = list(rho = 0.3, g = function(X) as.numeric((X[, "x1"] + X[, "x2"] + X[, "x3"]) / sqrt(3) > 0)),
  oblique5 = list(rho = 0.3, g = function(X) as.numeric(rowSums(X[, paste0("x", 1:5)]) / sqrt(5) > 0)),
  curved   = list(rho = 0.3, g = NULL),            # threshold set from the calibration sample below
  linear   = list(rho = 0.3, g = function(X) X[, "x1"] + X[, "x2"] - X[, "x3"]),
  xor      = list(rho = 0,   g = function(X) as.numeric(X[, "x1"] * X[, "x2"] > 0)),
  binint   = list(rho = 0,   g = function(X) (2 * X[, "b1"] - 1) * (X[, "x1"] + X[, "x2"]))
)

sim_covariates = function(n, rho) {
  Z = matrix(rnorm(n * 5), n, 5)
  if (rho > 0) Z = sqrt(1 - rho) * Z + sqrt(rho) * rnorm(n)        # exchangeable correlation rho
  X = cbind(Z, rbinom(n, 1, 0.5), rbinom(n, 1, 0.3))
  colnames(X) = c(paste0("x", 1:5), "b1", "b2")
  X
}

.sim_cal = new.env()
## calibrate (once per design and session): curved threshold, scale a, censoring rate
sim_calibrate = function(design) {
  if (!is.null(.sim_cal[[design]])) return(.sim_cal[[design]])
  des = SIM_DESIGNS[[design]]; if (is.null(des)) stop("unknown design: ", design)
  old = if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(20261128L + match(design, names(SIM_DESIGNS)))
  X = sim_covariates(20000L, des$rho)
  g = des$g
  if (design == "curved") { r2 = median(X[, "x1"]^2 + X[, "x2"]^2); g = function(X) as.numeric(X[, "x1"]^2 + X[, "x2"]^2 < r2) }
  gx = g(X); U = runif(nrow(X)); E = rexp(nrow(X))
  tt = function(a) (-log(U) / (WEIB_LAM * exp(a * gx)))^(1 / WEIB_K)
  idx = 1:4000
  ## (Surv built outside the formula: survival::Surv inside a formula is not recognised as the response)
  cfun = function(a) { y = survival::Surv(tt(a)[idx], rep(1, length(idx))); z = gx[idx]
                       survival::concordance(y ~ z, reverse = TRUE, influence = 0)$concordance - TARGET_C }
  hi = 6; a = if (cfun(hi) < 0) hi else uniroot(cfun, c(0.01, hi), tol = 1e-4)$root
  T = tt(a)
  rate = uniroot(function(r) mean(E / r < T) - CENS_FRAC, c(1e-6, 100), tol = 1e-8)$root   # C = E / r ~ Exp(r)
  if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv)
  .sim_cal[[design]] = list(g = g, a = a, rate = rate, rho = des$rho,
                            true_c = cfun(a) + TARGET_C, cens = mean(E / rate < T))
  .sim_cal[[design]]
}

sim_data = function(design, n, seed, censor = TRUE) {
  cal = sim_calibrate(design)
  set.seed(seed)
  X = sim_covariates(n, cal$rho)
  eta = cal$a * cal$g(X)
  T = (-log(runif(n)) / (WEIB_LAM * exp(eta)))^(1 / WEIB_K)
  if (censor) { C = rexp(n, cal$rate); time = pmin(T, C); status = as.integer(T <= C) } else { time = T; status = rep(1L, n) }
  data.frame(time = time, censor = status, X, eta = eta)
}

S_true = function(eta, grid) exp(-WEIB_LAM * outer(exp(eta), grid^WEIB_K))
