## engine.R -- shared by the three parts: fit a forest, get pooled Nelson-Aalen curves, score out of bag and on test data
env = function(n, d) { v = Sys.getenv(n); if (nzchar(v)) as.numeric(v) else d }
suppressPackageStartupMessages({ source("../R/dipole_tree_svm.R"); source("../R/dipole_forest.R"); source("../R/univariate_tree.R") })
if (DIPOLE_TREE_SVM_VERSION < 7L) stop("needs dipole_tree_svm.R version 7 or later")
Cidx = function(t, d, risk, wt = "n") concordance(Surv(t, d) ~ risk, reverse = TRUE, timewt = wt, influence = 0)$concordance
## how often each training row is a leafmate of each row of X (nrow(X) x n)
leafmates = function(f, X, oob = FALSE, MC = 1L) {
  n = nrow(f$traindata); cv = f$covariates
  nd = if (inherits(f, "DipoleForest")) as.matrix(X[, cv]) else X[, cv]
  one = function(m) {
    t = f$trees[[m]]
    if (!is.null(t$flat)) {
      W = do.call(rbind, lapply(t$flat$members, function(r) if (is.null(r)) integer(n) else tabulate(r, n)))[route_flat(t$flat, nd), , drop = FALSE]
      if (oob) W[seq_len(n) %in% t$idx, ] = 0
      return(W)
    }
    lf = Traverse(t$tree, filterFun = isLeaf)
    mem = lapply(lf, function(l) tabulate(t$idx[strtoi(rownames(l$data))], n)); names(mem) = sapply(lf, function(l) l$name)
    W = do.call(rbind, mem[t$obj$route_leaves(t$tree, nd)]); if (oob) W[seq_len(n) %in% t$idx, ] = 0; W
  }
  R = mclapply(split(seq_len(f$M), rep(seq_len(min(f$M, MC)), length.out = f$M)), function(b) { S = 0; for (m in b) S = S + one(m); S }, mc.cores = MC)
  if (any(!sapply(R, is.matrix))) stop("a prediction worker failed")
  unname(Reduce(`+`, R))
}
pooled_curves = function(W, time, status, grid) {
  o = order(time); W = W[, o, drop = FALSE]; ts = time[o]; n = ncol(W); D = sweep(W, 2, status[o], "*")
  cs = function(A) { for (j in seq_len(ncol(A))[-1]) A[, j] = A[, j] + A[, j - 1L]; A }
  Y = rowSums(W) - cbind(0, cs(W)[, -n, drop = FALSE])          # at risk just before each time (ties: first of the tied block)
  fst = match(ts, ts); Y = Y[, fst, drop = FALSE]
  H = cs(D / pmax(Y, 1)); j = findInterval(grid, ts)
  out = matrix(1, nrow(W), length(grid)); out[, j > 0] = exp(-H[, j[j > 0], drop = FALSE]); out[rowSums(W) == 0, ] = NA; out
}
## IPCW Brier score integrated over a grid, censoring distribution from (t0, d0)
ibs = function(S, grid, t, d, t0, d0) {
  G = survfit(Surv(t0, 1 - d0) ~ 1); Gl = stepfun(G$time, c(1, G$surv), right = TRUE); Gr = stepfun(G$time, c(1, G$surv))
  mean(sapply(seq_along(grid), function(j) mean(S[, j]^2 * (t <= grid[j] & d == 1) / pmax(Gl(t), 1e-8) + (1 - S[, j])^2 * (t > grid[j]) / max(Gr(grid[j]), 1e-8))))
}
oob_score = function(f, MC) {
  t = f$traindata[[f$time]]; d = f$traindata[[f$censor]]; g = seq(0, as.numeric(quantile(t, .9)), length.out = 101)[-1]
  S = pooled_curves(leafmates(f, f$traindata, TRUE, MC), t, d, g); ok = complete.cases(S); r = -rowMeans(S)
  list(S = S, grid = g, m = c(oob_ibs = ibs(S[ok, ], g, t[ok], d[ok], t, d), oob_c = Cidx(t[ok], d[ok], r[ok]), oob_uno = Cidx(t[ok], d[ok], r[ok], "n/G2")))
}
info = function(f) c(leaves = mean(sapply(f$trees, `[[`, "leaves")), fit_min = f$fit_time / 60)
TA = function(kappa, qs = FALSE) list(solver = "libsvm", init = "logrank", ninit = 1L, adaptive = TRUE, metric = "kernel", kappa = kappa, svmtol = 1e-4, quantiles = c(.35, .65), quad_starts = qs)
## fit one setting. type: axis, cox, dip (m = NULL: bagged; otherwise node subspace of size m)
fit_one = function(type, tr, cv, M, nsize, seed, MC, m = NULL, kappa = NULL, kernel = NULL, qs = FALSE) {
  f = if (type %in% c("axis", "cox")) UnivariateForest$new(tr, "time", "censor", cv, M = M, mtry = m, nsize = nsize, split = type)
      else do.call(DipoleForest$new, c(list(tr, "time", "censor", cv, M = M, nsize = nsize, kernel = kernel, tree_args = TA(kappa, qs), standardize = TRUE),
                                       if (is.null(m)) NULL else list(variant = "random", subspace = "node", mtry = m, dipole_weights = "unit")))
  f$fit(seed, MC, FALSE); f
}
