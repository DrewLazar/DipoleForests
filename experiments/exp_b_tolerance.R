## exp_b_tolerance.R  --  Experiment B: libsvm tolerance inside a forest (Section 3, Proposition 1)
##   Rscript exp_b_tolerance.R <k>      k = 1..SPLITS: one stratified 70/30 split of GBSG-2
##   Rscript exp_b_tolerance.R collect  prints the table and writes exp_b_summary.csv
##
## On each split, the same bagged dipole forest (same bootstrap samples and seeds) is fitted at
## libsvm tolerance 1e-2, 1e-3 and 1e-4, and scored on the 30% (Harrell C, Uno C, IBS).
## Recorded per forest: fit time, solver calls per node split, rejected reorientation steps,
## mean leaves. Settings: log(1 + x) on skewed covariates, nsize 30, kappa 0.05, quantiles .35/.65,
## kernel 0.35 Gaussian / 0.65 linear, standardized, adaptive margin on kernel distances.

suppressPackageStartupMessages(library(survival))
options(width = 200)
env_num = function(k, d) as.numeric(Sys.getenv(k, unset = as.character(d)))
SPLITS = as.integer(env_num("SPLITS", 10)); M = as.integer(env_num("MB_M", 200)); MC = as.integer(env_num("SLURM_CPUS_PER_TASK", 1))
TOLS = c(1e-2, 1e-3, 1e-4)
what = commandArgs(trailingOnly = TRUE)[1]
if (is.na(what)) stop("usage: Rscript exp_b_tolerance.R <k> | collect")

if (what == "collect") {
  f = list.files("exp_b_out", pattern = "\\.rds$", full.names = TRUE); r = do.call(rbind, lapply(f, readRDS)); R = length(unique(r$split))
  num = c("harrell_c", "uno_c", "ibs", "fit_min", "solves_per_split", "rejected", "leaves")
  agg = aggregate(r[num], list(tol = r$tol), mean); agg = agg[order(-agg$tol), ]
  ref = r[r$tol == 1e-4, ]; ratio = 1 / 2.333            # n_test / n_train for 70/30, Nadeau-Bengio
  dif = do.call(rbind, lapply(c(1e-2, 1e-3), function(t) do.call(rbind, lapply(c("harrell_c", "uno_c", "ibs"), function(m) {
    a = r[r$tol == t, ]; a = a[order(a$split), ]; b = ref[order(ref$split), ]; x = a[[m]] - b[[m]]
    se = sqrt((1 / R + ratio) * var(x))
    data.frame(tol = t, vs = 1e-4, metric = m, mean_diff = signif(mean(x), 3), corrected_se = signif(se, 3), p = signif(2 * pt(-abs(mean(x) / se), R - 1), 2))
  }))))
  tm = tapply(r$fit_min, list(r$split, r$tol), mean); speed = colMeans(tm[, "1e-04"] / tm)
  cat(sprintf("Experiment B, GBSG-2, %d splits, %d trees per forest\n", R, M)); print(format(agg, digits = 4), row.names = FALSE)
  cat("\nspeed-up over 1e-4 (mean over splits):\n"); print(round(speed, 2))
  cat("\npaired differences against 1e-4 (Nadeau-Bengio corrected SE)\n"); print(dif, row.names = FALSE)
  write.csv(agg, "exp_b_summary.csv", row.names = FALSE); write.csv(dif, "exp_b_differences.csv", row.names = FALSE)
  quit(save = "no")
}

source("../R/dipole_tree_svm.R"); source("../R/dipole_forest.R"); source("../real_data/prep_survset.R")
k = as.integer(what); stopifnot(k >= 1, k <= SPLITS)
dir.create("exp_b_out", showWarnings = FALSE)
ds = prep_survset("../data/gbsg2.csv", log_skewed = TRUE, verbose = FALSE)
d = ds$data; n = nrow(d)
set.seed(20261223L + k)
test_idx = sort(unlist(lapply(c(0, 1), function(g) { i = which(d$censor == g); sample(i, round(0.3 * length(i))) })))
tr = d[-test_idx, ]; te = d[test_idx, ]; rownames(tr) = NULL; rownames(te) = NULL
tt = te$time; dd = te$censor
cat(sprintf("split %d: %d training, %d validation | M = %d, %d cores\n", k, nrow(tr), nrow(te), M, MC))

G = survfit(Surv(tr$time, 1 - tr$censor) ~ 1)
G_right = stepfun(G$time, c(1, G$surv), right = FALSE); G_left = stepfun(G$time, c(1, G$surv), right = TRUE)
score = function(S, grid) {
  tau = min(as.numeric(quantile(tt, 0.9)), max(grid))
  gc = sort(unique(c(0, tr$time[tr$censor == 1]))); gc = c(gc[gc < tau], tau)
  kk = findInterval(gc, grid); Sa = matrix(1, nrow(S), length(gc)); Sa[, kk > 0] = S[, kk[kk > 0], drop = FALSE]
  Gt = pmax(G_right(gc), 1e-8); Gi = pmax(G_left(tt), 1e-8); y = Surv(tt, dd)
  risk = -as.numeric(Sa[, -ncol(Sa), drop = FALSE] %*% diff(gc))
  bs = sapply(seq_along(gc), function(j) mean((Sa[, j]^2) * (tt <= gc[j] & dd == 1) / Gi + ((1 - Sa[, j])^2) * (tt > gc[j]) / Gt[j]))
  c(harrell_c = concordance(y ~ risk, reverse = TRUE, influence = 0)$concordance,
    uno_c = concordance(y ~ risk, reverse = TRUE, timewt = "n/G2", influence = 0)$concordance,
    ibs = sum(diff(gc) * (bs[-1] + bs[-length(bs)]) / 2) / (max(gc) - min(gc)))
}
out = NULL
for (tol in TOLS) {
  ta = list(solver = "libsvm", init = "logrank", ninit = 1L, adaptive = TRUE, metric = "kernel", kappa = 0.05, svmtol = tol, quantiles = c(.35, .65))
  f = DipoleForest$new(tr, "time", "censor", ds$covariates, M = M, nsize = 30L, kernel = ds$kernel, tree_args = ta, standardize = TRUE)
  f$fit(seed = 7000L + k, mc.cores = MC, verbose = FALSE)
  S = f$predict(te[, ds$covariates], type = "curve"); m = score(S, f$grid)
  cnt = function(field) sum(sapply(f$trees, function(t) { v = t$obj[[field]]; if (is.null(v)) 0L else v }))
  row = data.frame(split = k, tol = tol, t(m), fit_min = f$fit_time / 60, solves_per_split = cnt("n_solves") / cnt("n_splits"),
                   rejected = cnt("n_rejected"), leaves = mean(sapply(f$trees, `[[`, "leaves")))
  print(row, row.names = FALSE)
  out = rbind(out, row); rm(f); invisible(gc())
}
saveRDS(out, file.path("exp_b_out", sprintf("split_%03d.rds", k)))
cat("saved\n")
