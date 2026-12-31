## run_cox_pen.R -- Cox baselines on the same METABRIC splits as run_metabric_genes.R
##   Rscript run_cox_pen.R <data.rds> <os|dss> <out_dir> [splits, default 10]
## Models (glmnet, lambda.min from 10-fold CV on the training 70%; Breslow baseline from the training fit):
##   cox_clin           unpenalized Cox, clinical only (survival::coxph)
##   ridge_clin, lasso_clin       clinical only
##   cox_genes          unpenalized Cox, clinical + genes
##   ridge_genes, lasso_genes     clinical + genes, all penalized
##   ridgecu_genes      clinical unpenalized, ridge penalty on the genes only
## Splits, time grid and metrics (Harrell C, Uno C, IBS) are identical to run_metabric_genes.R, so the output
## folder can be merged by its collect step (GPAT).
suppressPackageStartupMessages({ library(survival); library(glmnet); library(parallel) })
source("metabric_prep.R")
a = commandArgs(trailingOnly = TRUE); PATH = a[1]; EP = a[2]; OUT = a[3]; J = if (length(a) > 3) as.integer(a[4]) else 10L
MC = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2")); SEED0 = 20261221L
dir.create(OUT, showWarnings = FALSE)
clin = metabric_genes_data(PATH, EP, genes = FALSE, verbose = FALSE); gen = metabric_genes_data(PATH, EP, genes = TRUE, verbose = FALSE)
stopifnot(identical(clin$data$time, gen$data$time))
mm = function(fr) { x = model.matrix(~ ., fr[, setdiff(names(fr), c("time", "censor")), drop = FALSE])[, -1, drop = FALSE]; x }
Xc = mm(clin$frame); Xg = mm(gen$frame); gcols = grep("^g_", colnames(Xg)); stopifnot(length(gcols) == length(gen$genes))
time = clin$data$time; status = clin$data$censor; n = length(time)

breslow_curves = function(lp_tr, t_tr, d_tr, lp_te, grid) {
  ev = sort(unique(t_tr[d_tr == 1])); r = exp(lp_tr - max(lp_tr))
  dH = sapply(ev, function(s) sum(d_tr[t_tr == s]) / sum(r[t_tr >= s]))
  H = c(0, cumsum(dH))[findInterval(grid, ev) + 1]
  exp(-outer(exp(lp_te - max(lp_tr)), H))
}
one = function(k) {
  out_file = file.path(OUT, sprintf("split_%03d.rds", k)); if (file.exists(out_file)) return(readRDS(out_file))
  set.seed(SEED0 + 500L + k)
  test_idx = sort(unlist(lapply(c(0, 1), function(g) { i = which(status == g); sample(i, round(0.3 * length(i))) })))
  tr = setdiff(seq_len(n), test_idx)
  tt = time[test_idx]; dd = status[test_idx]; ytr = Surv(time[tr], status[tr])
  tau = min(as.numeric(quantile(tt, 0.9)), max(time[tr]))
  gc = sort(unique(c(0, time[tr][status[tr] == 1]))); gc = c(gc[gc < tau], tau)
  set.seed(SEED0 + 900L + k); fold = sample(rep(1:10, length.out = length(tr)))
  fits = list(); fit_min = c()
  glm_lp = function(X, alpha, pf = rep(1, ncol(X))) {
    cv = cv.glmnet(X[tr, ], ytr, family = "cox", alpha = alpha, foldid = fold, penalty.factor = pf)
    list(tr = as.numeric(predict(cv, X[tr, ], s = "lambda.min")), te = as.numeric(predict(cv, X[test_idx, ], s = "lambda.min")),
         nz = sum(coef(cv, s = "lambda.min") != 0))
  }
  cox_lp = function(X) {
    f = suppressWarnings(coxph(ytr ~ X[tr, ], ties = "breslow")); b = coef(f); b[is.na(b)] = 0
    list(tr = as.numeric(X[tr, ] %*% b), te = as.numeric(X[test_idx, ] %*% b), nz = sum(b != 0))
  }
  spec = list(cox_clin = function() cox_lp(Xc), ridge_clin = function() glm_lp(Xc, 0), lasso_clin = function() glm_lp(Xc, 1),
              cox_genes = function() cox_lp(Xg), ridge_genes = function() glm_lp(Xg, 0), lasso_genes = function() glm_lp(Xg, 1),
              ridgecu_genes = function() glm_lp(Xg, 0, ifelse(seq_len(ncol(Xg)) %in% gcols, 1, 0)))
  S = list(); nz = c()
  for (m in names(spec)) { t0 = proc.time()[[3]]; r = spec[[m]]()
    S[[m]] = breslow_curves(r$tr, time[tr], status[tr], r$te, gc); fit_min[m] = (proc.time()[[3]] - t0) / 60; nz[m] = r$nz }
  G = survfit(Surv(time[tr], 1 - status[tr]) ~ 1)
  G_right = stepfun(G$time, c(1, G$surv), right = FALSE); G_left = stepfun(G$time, c(1, G$surv), right = TRUE)
  Gt = pmax(G_right(gc), 1e-8); Gi = pmax(G_left(tt), 1e-8); y = Surv(tt, dd)
  score = function(Sa) {
    risk = -as.numeric(Sa[, -ncol(Sa), drop = FALSE] %*% diff(gc))
    bs = sapply(seq_along(gc), function(j) mean((Sa[, j]^2) * (tt <= gc[j] & dd == 1) / Gi + ((1 - Sa[, j])^2) * (tt > gc[j]) / Gt[j]))
    c(harrell_c = concordance(y ~ risk, reverse = TRUE, influence = 0)$concordance,
      uno_c = concordance(y ~ risk, reverse = TRUE, timewt = "n/G2", influence = 0)$concordance,
      ibs = sum(diff(gc) * (bs[-1] + bs[-length(bs)]) / 2) / (max(gc) - min(gc)))
  }
  res = list(split = k, metrics = sapply(S, score), n_train = length(tr), n_test = length(test_idx), M = NA,
             info = paste0(basename(PATH), ": Cox baselines, endpoint ", EP), fit_min = fit_min, nonzero = nz,
             test_idx = test_idx)
  saveRDS(res, out_file); res
}
res = mclapply(seq_len(J), one, mc.cores = MC)
bad = sapply(res, inherits, "try-error"); if (any(bad)) { print(res[bad]); stop("failed splits") }
M = simplify2array(lapply(res, `[[`, "metrics"))
cat(sprintf("%s, %s, %d splits\n", basename(PATH), EP, J)); print(round(apply(M, c(1, 2), mean), 4))
cat("mean non-zero coefficients:\n"); print(round(rowMeans(sapply(res, `[[`, "nonzero")), 1))
