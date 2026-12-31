## run_sims.R -- final simulation study: 5 designs x 40 replicates, n = 500
##   Rscript run_sims.R <task 1..200> | collect        finished tasks are skipped
## Tuning as in run_real.R: training data only, out-of-bag IBS, 100 trees, two steps ((1) kappa and m, or mtry, at node
## size 20; (2) node size). Final forests 200 new trees, scored on 1000 uncensored test cases. In the three designs with 7
## covariates the kernel (mixed or quadratic) is also chosen out of bag, so the design is never told which kernel to use.
arg = commandArgs(TRUE)[1]; if (is.na(arg)) stop("usage: run_sims.R <task>|collect"); source("../R/engine.R"); source("designs.R")
MC = env("SLURM_CPUS_PER_TASK", 1); MT = env("MT", 100); MF = env("MF", 200); OUT = Sys.getenv("GOUT", "sims_out"); QUICK = env("QUICK", 0)
TASKS = expand.grid(design = DESIGNS, rep = 1:40, stringsAsFactors = FALSE)
if (arg == "collect") { source("collect_sims.R"); quit(save = "no") }
k = as.integer(arg); stopifnot(k >= 1, k <= nrow(TASKS)); ds = TASKS$design[k]; rp = TASKS$rep[k]; dir.create(OUT, showWarnings = FALSE)
file = file.path(OUT, sprintf("%s_%02d.rds", ds, rp)); if (file.exists(file)) { cat("already done:", file, "\n"); quit(save = "no") }
D = get_design(ds, rp); tr = D$tr; te = D$te; p = length(D$cv); gene = !is.null(D$clin); Strue = D$S(te$eta, D$tg)
cat(sprintf("task %d: %s replicate %d | n %d, censored %.2f, p %d | cores %d | %s\n", k, ds, rp, nrow(tr), mean(1 - tr$censor), p, MC, format(Sys.time())))
cc = function(a, q) unique(ceiling(q * a)); m3 = cc(c(1/3, 2/3, .85), p); mt = if (gene) c(ceiling(sqrt(p)), cc(c(1/3, 2/3), p)) else unique(c(cc(c(1/3, 2/3), p), p))
nsF = if (gene) c(5, 10, 40, 80) else c(2, 5, 10, 40); nsD = c(10, 30, 40); KAP = list(mix = if (gene) c(.003, .01, .05) else c(.01, .05, .2, 1), quad = c(.01, .05, .2))
A = list(rsf = list(type = "axis", cv = D$cv, g = data.frame(m = mt, kappa = NA), ns = nsF), cox_oblique = list(type = "cox", cv = D$cv, g = data.frame(m = mt, kappa = NA), ns = nsF))
for (kn in names(D$K)) { A[[paste0("bagged_", kn)]] = list(type = "dip", cv = D$cv, K = D$K[[kn]], qs = kn == "quad", g = data.frame(m = 0, kappa = KAP[[kn]]), ns = nsD)
                         A[[paste0("random_", kn)]] = list(type = "dip", cv = D$cv, K = D$K[[kn]], qs = kn == "quad", g = expand.grid(m = m3, kappa = KAP[[kn]]), ns = nsD) }
if (gene) { A$rsf_clin = list(type = "axis", cv = D$clin, g = data.frame(m = c(2, 4, 6), kappa = NA), ns = nsF); A$bagged_clin = list(type = "dip", cv = D$clin, K = clin_kernel, g = data.frame(m = 0, kappa = c(.01, .05, .2, 1)), ns = nsD) }
if (QUICK) A = lapply(A, function(a) { a$g = a$g[1, , drop = FALSE]; a$ns = a$ns[length(a$ns)]; a })
test = data.frame(design = ds, rep = rp, arm = "oracle", C = Cidx(te$time, te$censor, te$eta), ise = 0); put = function(arm, S) test <<- rbind(test, data.frame(design = ds, rep = rp, arm = arm, C = Cidx(te$time, te$censor, -rowMeans(S)), ise = 100 * mean((S - Strue)^2)))
tune = NULL; TS = list()
for (a in names(A)) {
  z = A[[a]]; t0 = proc.time()[[3]]; b = NULL
  fit = function(m, kap, ns, M, seed) fit_one(z$type, tr, z$cv, M, ns, seed, MC, if (m > 0) m, kap, z$K, isTRUE(z$qs))
  try1 = function(m, kap, ns, step) { f = fit(m, kap, ns, MT, 7000L + rp); r = data.frame(design = ds, rep = rp, arm = a, step = step, m = m, kappa = kap, nsize = ns, t(oob_score(f, MC)$m), t(info(f))); rm(f); invisible(gc()); r }
  for (i in seq_len(nrow(z$g))) b = rbind(b, try1(z$g$m[i], z$g$kappa[i], 20, 1)); w = b[which.min(b$oob_ibs), ]; for (ns in z$ns) b = rbind(b, try1(w$m, w$kappa, ns, 2))
  w = which.min(b$oob_ibs); b$chosen = seq_len(nrow(b)) == w; tune = rbind(tune, b); w = b[w, ]; W = 0; left = MF; j = 0L
  while (left > 0) { B = min(100, left); j = j + 1L; f = fit(w$m, w$kappa, w$nsize, B, 9000L + rp + 100000L * j); W = W + leafmates(f, te, MC = MC); rm(f); invisible(gc()); left = left - B }
  TS[[a]] = pooled_curves(W, tr$time, tr$censor, D$tg); put(a, TS[[a]])
  cat(sprintf("%-12s C %.4f  ISE100 %.3f | m %g, kappa %g, nsize %g | %.1f min\n", a, tail(test$C, 1), tail(test$ise, 1), w$m, w$kappa, w$nsize, (proc.time()[[3]] - t0) / 60))
}
best = sapply(names(A), function(a) min(tune$oob_ibs[tune$arm == a])); choose = function(s) names(which.min(best[paste0(s, "_", names(D$K))])); pick = c(bagged = choose("bagged"), random = choose("random")); auto = names(which.min(best[pick]))
put("dip_bagged", TS[[pick[["bagged"]]]]); put("dip_random", TS[[pick[["random"]]]]); put("average", (TS[[auto]] + TS$rsf) / 2)
saveRDS(list(test = test, tune = tune, pick = pick, auto = auto), file); cat("bagged:", pick[["bagged"]], "| random:", pick[["random"]], "| average uses", auto, "| saved", format(Sys.time()), "\n")
