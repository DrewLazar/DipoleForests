## sim_ellipsoid.R -- smooth quadratic-type designs, including the product design
##
## Covariates x1..xp ~ N(0, 1), independent. Confirmation version: every design has its d signal covariates
## plus exactly 5 noise covariates (p = 7, 8, 10, 7), so dimension is not confounded with noise.
## Proportional hazards, Weibull baseline: h(t | x) = lam k t^(k-1) exp(a g(x)).
##   ell2, ell3, ell5   g = sqrt( sum_k s_k (h_k . x)^2 ) over the first d = 2, 3, 5 covariates:
##                      distance from a centre with tilted ellipsoidal contours. h_k are orthonormal
##                      (Helmert) directions, none along a covariate axis when d = 2; s_k runs from 4 to 1.
##   xorprod            g = x1 * x2: smooth version of the XOR design, no marginal linear effect
## g is smooth because a two-level step risk with equal groups cannot have C above 0.75.
## a is calibrated so that the true risk has C = TARGET_C; exponential censoring gives CENS_FRAC censored.
ELL_NOISE = 5L; TARGET_C = as.numeric(Sys.getenv("TARGET_C", "0.80")); CENS_FRAC = 0.20; WEIB_K = 1.5; WEIB_LAM = 0.01
ELL_DESIGNS = c("ell2", "ell3", "ell5", "xorprod")

ell_d = function(design) if (design == "xorprod") 2L else as.integer(sub("ell", "", design))
ell_p = function(design) ell_d(design) + ELL_NOISE
ell_g = function(design) {
  if (design == "xorprod") return(function(X) X[, 1] * X[, 2])
  d = as.integer(sub("ell", "", design))
  H = cbind(rep(1, d), contr.helmert(d)); H = sweep(H, 2, sqrt(colSums(H^2)), "/")
  s = seq(4, 1, length.out = d)
  function(X) sqrt(as.numeric((as.matrix(X[, 1:d]) %*% H)^2 %*% s))
}
.ell = new.env()
ell_cal = function(design) {
  if (!is.null(.ell[[design]])) return(.ell[[design]])
  stopifnot(design %in% ELL_DESIGNS)
  set.seed(20261224L + match(design, ELL_DESIGNS))
  p = ell_p(design); X = matrix(rnorm(20000 * p), ncol = p); g = ell_g(design); gx = g(X); U = runif(20000); E = rexp(20000)
  tt = function(a) (-log(U) / (WEIB_LAM * exp(a * gx)))^(1 / WEIB_K)
  cf = function(a) { y = survival::Surv(tt(a), rep(1, 20000)); survival::concordance(y ~ gx, reverse = TRUE, influence = 0)$concordance - TARGET_C }
  a = uniroot(cf, c(0.01, 20), tol = 1e-3)$root; T = tt(a)
  rate = exp(uniroot(function(lr) mean(E / exp(lr) < T) - CENS_FRAC, c(-25, 10), tol = 1e-6)$root)
  .ell[[design]] = list(g = g, a = a, rate = rate, true_c = cf(a) + TARGET_C, tau = as.numeric(quantile(T, 0.9)))
  .ell[[design]]
}
ell_data = function(design, n, seed, censor = TRUE) {
  cal = ell_cal(design); set.seed(seed)
  p = ell_p(design); X = matrix(rnorm(n * p), ncol = p, dimnames = list(NULL, paste0("x", 1:p)))
  eta = cal$a * cal$g(X); T = (-log(runif(n)) / (WEIB_LAM * exp(eta)))^(1 / WEIB_K)
  if (censor) { C = rexp(n, cal$rate); time = pmin(T, C); st = as.integer(T <= C) } else { time = T; st = rep(1L, n) }
  data.frame(time = time, censor = st, X, eta = eta)
}
ell_S = function(eta, grid) exp(-WEIB_LAM * outer(exp(eta), grid^WEIB_K))
