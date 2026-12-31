## ridge and lasso Cox on the GBSG-2 splits of run_real.R
suppressMessages({library(survival); library(glmnet)}); source("prep_survset.R"); SEED0 = 20261221L; dir.create("cox_gbsg2_clin_rfs", showWarnings = FALSE)
e = prep_survset("../data/gbsg2.csv", log_skewed = TRUE, verbose = FALSE); dd = e$data; X = as.matrix(dd[, e$covariates]); n = nrow(dd)
for (k in 1:50) { set.seed(SEED0 + 500L + k); te = sort(unlist(lapply(c(0, 1), function(g) { i = which(dd$censor == g); sample(i, round(0.3 * length(i))) }))); tr = setdiff(seq_len(n), te)
  T = dd$time[tr]; D = dd$censor[tr]; tt = dd$time[te]; ds = dd$censor[te]; tau = min(as.numeric(quantile(tt, .9)), max(T)); gr = sort(unique(c(0, T[D == 1]))); gr = c(gr[gr < tau], tau)
  G = survfit(Surv(T, 1 - D) ~ 1); Gt = pmax(stepfun(G$time, c(1, G$surv))(gr), 1e-8); Gi = pmax(stepfun(G$time, c(1, G$surv), right = TRUE)(tt), 1e-8); y = Surv(tt, ds)
  set.seed(SEED0 + 900L + k); fold = sample(rep(1:10, length.out = length(tr)))
  met = sapply(c(ridge = 0, lasso = 1), function(al) { cv = cv.glmnet(X[tr, ], Surv(T, D), family = "cox", alpha = al, foldid = fold); a = as.numeric(predict(cv, X[tr, ], s = "lambda.min")); b = as.numeric(predict(cv, X[te, ], s = "lambda.min"))
    ev = sort(unique(T[D == 1])); dH = sapply(ev, function(s) sum(D[T == s]) / sum(exp(a[T >= s]))); S = exp(-outer(exp(b), c(0, cumsum(dH))[findInterval(gr, ev) + 1])); r = -as.numeric(S[, -ncol(S)] %*% diff(gr))
    bs = sapply(seq_along(gr), function(j) mean(S[, j]^2 * (tt <= gr[j] & ds == 1) / Gi + (1 - S[, j])^2 * (tt > gr[j]) / Gt[j]))
    c(harrell_c = concordance(y ~ r, reverse = TRUE)$concordance, uno_c = concordance(y ~ r, reverse = TRUE, timewt = "n/G2")$concordance, ibs = sum(diff(gr) * (bs[-1] + bs[-length(bs)]) / 2) / max(gr)) })
  saveRDS(list(split = k, metrics = met, test_idx = te), sprintf("cox_gbsg2_clin_rfs/split_%03d.rds", k)) }
r = simplify2array(lapply(1:50, function(k) readRDS(sprintf("cox_gbsg2_clin_rfs/split_%03d.rds", k))$metrics)); print(round(apply(r, 1:2, mean), 4))
