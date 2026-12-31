## sim_gene.R -- clinical covariates + a block of weak, correlated genes (modelled on METABRIC)
##
## Clinical (6): z1, z2 ~ N(0, 1) with correlation 0.3; b1..b4 binary, prevalence .5, .3, .2, .4.
##   eta_clin = 0.6 z1 + 0.35 z2 + 0.5 b1 + 0.6 b2 + 0.7 b3 + 0 b4
## Genes: modules of 10 with exchangeable correlation 0.5 inside a module, independent between modules.
##   Signal: a weighted sum of 25 genes, the first 5 in each of 5 modules, signs differing between modules.
##   The other genes in those modules are noise given the signal genes but correlated with them, and with 200
##   genes there are 15 more modules of pure noise. The signal is therefore identical in g50 and g200.
## log-hazard = a (eta_clin + r eta_gene): r fixes the genes' share of the log-hazard variance (GENE_SHARE),
## a gives the true risk C = TARGET. Weibull baseline, exponential censoring at rate cens.
GENE_CLIN = c("z1", "z2", "b1", "b2", "b3", "b4"); GENE_CONT = c("z1", "z2")
GENE_VARIANTS = list(
  g50      = list(p = 50L,  cens = .20, share = .35),   # few noise genes, light censoring
  g200     = list(p = 200L, cens = .20, share = .35),   # same signal, 150 more noise genes
  g200cens = list(p = 200L, cens = .60, share = .35),   # as g200, censoring at the level of the real data
  g200int  = list(p = 200L, cens = .20, share = .35))   # as g200, clinical part with a curved z1 effect and a z1 x b1 interaction
GENE_K = 1.5; GENE_LAM = 0.01; GENE_TARGET = 0.72
gene_names = function(v) paste0("g", seq_len(GENE_VARIANTS[[v]]$p))
gene_X = function(v, n) {
  p = GENE_VARIANTS[[v]]$p; q = p / 10L
  z1 = rnorm(n); z2 = .3 * z1 + sqrt(1 - .09) * rnorm(n)
  B = sapply(c(.5, .3, .2, .4), function(pr) as.numeric(runif(n) < pr))
  F = matrix(rnorm(n * q), n); E = matrix(rnorm(n * p), n)
  G = sqrt(.5) * F[, rep(seq_len(q), each = 10L), drop = FALSE] + sqrt(.5) * E
  X = cbind(z1, z2, B, G); colnames(X) = c(GENE_CLIN, gene_names(v)); X
}
gene_parts = function(v, X) {
  nm = 5L                                                # 5 signal modules in every variant
  idx = as.vector(sapply(seq_len(nm) - 1L, function(m) 10L * m + 1:5)); sg = rep(c(1, -1, 1, 1, -1), each = 5L)
  cl = as.numeric(X[, GENE_CLIN] %*% c(.6, .35, .5, .6, .7, 0))
  if (v == "g200int") cl = as.numeric(X[, GENE_CLIN] %*% c(.2, .35, .5, .6, .7, 0)) + .4 * (X[, "z1"]^2 - 1) + .8 * X[, "z1"] * X[, "b1"]
  list(clin = cl, gene = as.numeric(X[, paste0("g", idx)] %*% sg))
}
.gn = new.env()
gene_cal = function(v) {
  if (!is.null(.gn[[v]])) return(.gn[[v]])
  g = GENE_VARIANTS[[v]]; set.seed(20261230L); N = 20000L
  e = gene_parts(v, gene_X(v, N)); r = sqrt(g$share / (1 - g$share) * var(e$clin) / var(e$gene))
  eta0 = e$clin - mean(e$clin) + r * e$gene; U = runif(N); E = rexp(N)
  tt = function(a) (-log(U) / (GENE_LAM * exp(a * eta0)))^(1 / GENE_K)
  C = function(t, x) concordance(Surv(t, rep(1, N)) ~ x, reverse = TRUE, influence = 0)$concordance
  a = uniroot(function(a) C(tt(a), eta0) - GENE_TARGET, c(.05, 10), tol = 1e-3)$root; T = tt(a)
  rate = exp(uniroot(function(lr) mean(E / exp(lr) < T) - g$cens, c(-25, 10), tol = 1e-6)$root)
  .gn[[v]] = list(a = a, r = r, m = mean(e$clin), rate = rate, true_c = C(T, eta0), c_clin = C(T, e$clin),
                  c_gene = if (r > 0) C(T, e$gene) else .5, tau = as.numeric(quantile(pmin(T, E / rate), .9)))
  .gn[[v]]
}
gene_data = function(v, n, seed, censor = TRUE) {
  cal = gene_cal(v); set.seed(seed); X = gene_X(v, n); e = gene_parts(v, X)
  eta = cal$a * (e$clin - cal$m + cal$r * e$gene); T = (-log(runif(n)) / (GENE_LAM * exp(eta)))^(1 / GENE_K)
  if (censor) { C = rexp(n, cal$rate); time = pmin(T, C); st = as.integer(T <= C) } else { time = T; st = rep(1L, n) }
  data.frame(time = time, censor = st, X, eta = eta)
}
gene_S = function(eta, grid) exp(-GENE_LAM * outer(exp(eta), grid^GENE_K))
## kernel: 0.65 linear (clinical) + 0.35 Gaussian (continuous clinical) + w linear (genes), with w chosen so the
## gene block and the clinical linear block have the same expected diagonal (Section 2.3). The gene block uses the
## polynomial slot with order 1 and constant 0, which is the linear kernel.
gene_kernel = function(v, d) {
  B = as.matrix(d[, setdiff(GENE_CLIN, GENE_CONT)]); dg = length(GENE_CONT) + sum(colMeans(B^2)); p = GENE_VARIANTS[[v]]$p
  list(linear = GENE_CLIN, gauss = GENE_CONT, poly = gene_names(v), linearweight = .65, gaussweight = .35, polyweight = .65 * dg / p, Kconstant = 0, Kpoly_order = 1)
}
clin_kernel = list(linear = GENE_CLIN, gauss = GENE_CONT, poly = character(0), linearweight = .65, gaussweight = .35, polyweight = 1, Kconstant = 1, Kpoly_order = 2)
