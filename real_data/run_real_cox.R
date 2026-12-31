## run_real_cox.R -- adds the oblique Cox forest (Jaeger et al.) to the finished real-data study: same splits, tuning steps,
## grids (those of RSF), seeds, 500-tree final forests and scores as run_real.R
##   Rscript run_real_cox.R <task> | list | collect        finished tasks are skipped
## Stratified 70/30 splits. Everything is tuned inside the training part by out-of-bag IBS with 100-tree forests, in two
## steps: (1) kappa and m (mtry for RSF) at node size 20, (2) node size at the best of step 1. The chosen setting is
## refitted with 500 new trees and scored once on the 30%. Penalized Cox (glmnet) on the same splits: cox_*/ folders.
arg = commandArgs(TRUE)[1]; if (is.na(arg)) stop("usage: run_real.R <task>|list|collect")
source("../R/engine.R"); source("metabric_prep.R"); source("prep_survset.R")
MC = env("SLURM_CPUS_PER_TASK", 1); MT = env("MT", 100); MF = env("MF", 500); OUT = Sys.getenv("GOUT", "real_out_cox"); SEED0 = 20261221L
TASKS = rbind(data.frame(data = "gbsg2", set = "clin", ep = "rfs", split = 1:50),
              expand.grid(data = "metabric", set = c("g177", "g55", "clin"), ep = c("dss", "os"), split = 1:20, stringsAsFactors = FALSE))
tag = function(z) sprintf("%s_%s_%s", z$data, z$set, z$ep)
if (arg == "list") { print(TASKS); quit(save = "no") }
if (arg == "collect") { source("collect_real_cox.R"); quit(save = "no") }
k = as.integer(arg); stopifnot(k >= 1, k <= nrow(TASKS)); z = TASKS[k, ]; dir.create(OUT, showWarnings = FALSE)
file = file.path(OUT, sprintf("%s_%03d.rds", tag(z), z$split)); if (file.exists(file)) { cat("already done:", file, "\n"); quit(save = "no") }

indicators = function(fr) { X = do.call(cbind, lapply(setdiff(names(fr), c("time", "censor")), function(v) {
  x = fr[[v]]; if (!is.factor(x)) return(setNames(data.frame(x), v)); lev = levels(x); if (length(lev) == 2) lev = lev[2]
  setNames(as.data.frame(sapply(lev, function(l) as.numeric(x == l))), make.names(paste0(v, "_", lev), unique = TRUE)) })); data.frame(time = fr$time, censor = fr$censor, X) }
if (z$data == "gbsg2") { e = prep_survset("../data/gbsg2.csv", log_skewed = TRUE, verbose = FALSE); dd = e$data; rd = dd; rcv = e$covariates; KAP = c(.003, .01, .05, .2)
} else { e = metabric_genes_data(if (z$set == "g177") "../data/all_dataset_fixed.rds" else "../data/signature_dataset.rds", z$ep, genes = z$set != "clin", verbose = FALSE)
  dd = e$data; rd = indicators(e$frame); rcv = setdiff(names(rd), c("time", "censor")); KAP = c(.003, .01, .05) }
n = nrow(dd); set.seed(SEED0 + 500L + z$split)
te = sort(unlist(lapply(c(0, 1), function(g) { i = which(dd$censor == g); sample(i, round(0.3 * length(i))) }))); tr = setdiff(seq_len(n), te)
old = file.path("real_out", sprintf("%s_%03d.rds", tag(z), z$split))
if (file.exists(old)) { if (!identical(as.integer(readRDS(old)$test_idx), as.integer(te))) stop("test set differs from the finished run"); cat("test set identical to the finished run\n") } else cat("NOTE: real_out/ not found, split not checked\n")
cut_ = function(d, i) { d = d[i, ]; rownames(d) = NULL; d }
Dtr = cut_(dd, tr); Dte = cut_(dd, te); Rtr = cut_(rd, tr); Rte = cut_(rd, te); p = length(e$covariates); q = length(rcv)
cat(sprintf("task %d: %s split %d | train %d, test %d, events %d | p %d (RSF columns %d) | cores %d | %s\n", k, tag(z), z$split, length(tr), length(te), sum(dd$censor), p, q, MC, format(Sys.time())))
ms = unique(ceiling(p * c(1/3, 2/3, .85)))
ARMS = strsplit(Sys.getenv("ARMS", "cox_oblique"), ",")[[1]]
MODELS = list(
  rsf         = list(type = "axis", g = data.frame(m = unique(ceiling(c(sqrt(q), q / 3, 2 * q / 3))), kappa = NA), ns = c(5, 10, 40, 80)),
  cox_oblique = list(type = "cox",  g = data.frame(m = unique(ceiling(c(sqrt(q), q / 3, 2 * q / 3))), kappa = NA), ns = c(5, 10, 40, 80)))[ARMS]
if (env("QUICK", 0)) MODELS = lapply(MODELS, function(M) { M$g = M$g[1:min(2, nrow(M$g)), , drop = FALSE]; M$ns = 40; M })
fs = SEED0 + 7000L + z$split
fit1 = function(M, m, kap, ns, B, seed) fit_one(M$type, Rtr, rcv, B, ns, seed, MC, m)
## test grid and metrics as in the penalized Cox script
tt = Dte$time; ds = Dte$censor; tau = min(as.numeric(quantile(tt, .9)), max(Dtr$time)); gr = sort(unique(c(0, Dtr$time[Dtr$censor == 1]))); gr = c(gr[gr < tau], tau)
G = survfit(Surv(Dtr$time, 1 - Dtr$censor) ~ 1); Gt = pmax(stepfun(G$time, c(1, G$surv))(gr), 1e-8); Gi = pmax(stepfun(G$time, c(1, G$surv), right = TRUE)(tt), 1e-8)
score = function(S) { r = -as.numeric(S[, -ncol(S), drop = FALSE] %*% diff(gr))
  bs = sapply(seq_along(gr), function(j) mean(S[, j]^2 * (tt <= gr[j] & ds == 1) / Gi + (1 - S[, j])^2 * (tt > gr[j]) / Gt[j]))
  c(harrell_c = Cidx(tt, ds, r), uno_c = Cidx(tt, ds, r, "n/G2"), ibs = sum(diff(gr) * (bs[-1] + bs[-length(bs)]) / 2) / max(gr)) }
S = list(); tune = NULL; mins = c()
for (a in names(MODELS)) {
  M = MODELS[[a]]; t0 = proc.time()[[3]]; b = NULL
  try1 = function(m, kap, ns, step) { f = fit1(M, m, kap, ns, MT, fs); r = data.frame(arm = a, step = step, m = m, kappa = kap, nsize = ns, t(oob_score(f, MC)$m), t(info(f))); rm(f); invisible(gc()); r }
  for (i in seq_len(nrow(M$g))) b = rbind(b, try1(M$g$m[i], M$g$kappa[i], 20, 1))
  w = b[which.min(b$oob_ibs), ]; for (ns in M$ns) b = rbind(b, try1(w$m, w$kappa, ns, 2))
  w = which.min(b$oob_ibs); b$chosen = seq_len(nrow(b)) == w; tune = rbind(tune, b); w = b[w, ]
  W = 0; left = MF; j = 0L
  while (left > 0) { B = min(100, left); j = j + 1L; f = fit1(M, w$m, w$kappa, w$nsize, B, fs + 100000L * j); W = W + leafmates(f, Rte, MC = MC); rm(f); invisible(gc()); left = left - B }
  S[[a]] = pooled_curves(W, Dtr$time, Dtr$censor, gr); mins[a] = (proc.time()[[3]] - t0) / 60
  cat(sprintf("%-11s chosen m %g, kappa %g, nsize %g | %.1f min | %s\n", a, w$m, w$kappa, w$nsize, mins[a], paste(names(score(S[[a]])), round(score(S[[a]]), 4), collapse = "  ")))
}
met = sapply(S, score); print(round(met, 4)); keep = unique(round(seq(1, length(gr), length.out = 60)))
saveRDS(list(task = z, metrics = met, tune = tune, minutes = mins, n_train = length(tr), n_test = length(te), test_idx = te, grid = gr[keep], curves = lapply(S, function(s) round(s[, keep], 4))), file)
cat("saved", file, format(Sys.time()), "\n")
