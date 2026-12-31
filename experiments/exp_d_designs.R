## exp_d_designs.R -- first step of the 400-tree experiment (Section 5): GBSG-2 tuning (part k), clinical + gene block (part g), ellipsoid confirmation (part e)
##   Rscript exp_d_designs.R <task>     one task; finished tasks are skipped, so a relaunch only fills gaps
##   Rscript exp_d_designs.R list       task table
##   Rscript exp_d_designs.R collect    summary of whatever has finished
## Simulations: each model is tuned on the training data by out-of-bag IBS with MT trees, then the chosen setting is
## refitted with MF trees (new seed) and scored on 1000 uncensored test cases. Test data never enter the tuning.
Sys.setenv(OMP_NUM_THREADS = 1); arg = commandArgs(TRUE)[1]; if (is.na(arg)) stop("usage: exp_d_designs.R <task>|list|collect")
source("../R/engine.R"); source("../simulations/sim_gene.R"); source("../simulations/sim_ellipsoid.R")
MC = env("SLURM_CPUS_PER_TASK", 1); MT = env("MT", 100); MF = env("MF", 200); MK = env("MK", 200); QUICK = env("QUICK", 0); OUT = Sys.getenv("GOUT", "exp_d_out")
KP = rbind(expand.grid(kern = c("mix", "lin", "quad"), kap = 1:4, m = 0, type = "dip", stringsAsFactors = FALSE),
           expand.grid(kern = c("mix", "quad"), kap = 2:4, m = c(5, 7), type = "dip", stringsAsFactors = FALSE),
           data.frame(kern = "none", kap = 0, m = c(0, 0), type = c("axis", "cox")))
KAP = list(mix = c(.01, .05, .2, 1), lin = c(.01, .05, .2, 1), quad = c(.003, .01, .05, .2))
TASKS = rbind(data.frame(part = "k", design = paste(KP$type, KP$kern, KP$kap, KP$m, sep = "_"), rep = seq_len(nrow(KP))),
              expand.grid(part = "g", design = names(GENE_VARIANTS), rep = 1:10, stringsAsFactors = FALSE),
              expand.grid(part = "e", design = ELL_DESIGNS, rep = 1:20, stringsAsFactors = FALSE))
if (arg == "list") { print(TASKS); quit(save = "no") }
if (arg == "collect") { source("exp_d_collect.R"); quit(save = "no") }

k = as.integer(arg); stopifnot(k >= 1, k <= nrow(TASKS)); dir.create(OUT, showWarnings = FALSE)
part = TASKS$part[k]; ds = TASKS$design[k]; rp = TASKS$rep[k]; file = file.path(OUT, sprintf("%s_%s_%02d.rds", part, ds, rp))
if (file.exists(file)) { cat("already done:", file, "\n"); quit(save = "no") }
cat(sprintf("task %d: part %s, %s, %d | cores %d | %s\n", k, part, ds, rp, MC, format(Sys.time())))

if (part == "k") {
  source("../real_data/prep_survset.R"); z = prep_survset("../data/gbsg2.csv", log_skewed = TRUE, verbose = FALSE); d = z$data; cv = z$covariates; p = KP[rp, ]
  kern = switch(p$kern, mix = z$kernel, lin = list(linear = cv, linearweight = 1, gaussweight = 1, polyweight = 1, Kconstant = 1, Kpoly_order = 2),
                quad = list(poly = cv, linearweight = 1, gaussweight = 1, polyweight = 1, Kconstant = 1, Kpoly_order = 2), none = NULL)
  g = if (p$type == "dip") expand.grid(nsize = c(10, 20, 30, 50), m = p$m, kappa = KAP[[p$kern]][p$kap]) else expand.grid(nsize = c(2, 5, 10, 20, 40), m = c(2, 4, 6, 10), kappa = NA)
  if (QUICK) g = g[nrow(g) - 1, ]
  res = NULL
  for (i in seq_len(nrow(g))) for (sd in 1:2) {
    f = fit_one(p$type, d, cv, MK, g$nsize[i], 8100L + sd, MC, if (g$m[i] > 0) g$m[i], g$kappa[i], kern, qs = p$kern == "quad"); o = oob_score(f, MC)
    r = data.frame(type = p$type, kern = p$kern, m = g$m[i], kappa = g$kappa[i], nsize = g$nsize[i], seed = sd, t(o$m), t(info(f)))
    print(r, row.names = FALSE); res = rbind(res, r); rm(f); invisible(gc())
  }
  saveRDS(list(res = res), file); cat("saved", format(Sys.time()), "\n"); quit(save = "no")
}

if (part == "g") {
  n = 500L; cal = gene_cal(ds); s0 = 10000L * match(ds, names(GENE_VARIANTS)) + rp; tr = gene_data(ds, n, s0); te = gene_data(ds, 1000L, s0 + 500000L, FALSE); Sfun = gene_S
  g_ = c(GENE_CLIN, gene_names(ds)); p = length(g_); kg = gene_kernel(ds, tr); th = function(a) ceiling(a * p)
  ARMS = list(
    rsf_clin   = list(type = "axis", cv = GENE_CLIN, grid = expand.grid(nsize = c(5, 10, 20), m = c(2, 4, 6), kappa = NA)),
    dip_clin   = list(type = "dip", cv = GENE_CLIN, kern = clin_kernel, grid = expand.grid(nsize = c(10, 20, 40), m = 0, kappa = c(.01, .1, 1))),
    rsf        = list(type = "axis", cv = g_, grid = expand.grid(nsize = c(2, 5, 10, 20), m = c(ceiling(sqrt(p)), th(1/3), th(2/3)), kappa = NA)),
    cox_obl    = list(type = "cox", cv = g_, grid = expand.grid(nsize = c(2, 5, 10, 20), m = c(ceiling(sqrt(p)), th(1/5), th(1/3)), kappa = NA)),
    dip_bagged = list(type = "dip", cv = g_, kern = kg, grid = expand.grid(nsize = c(10, 20, 40), m = 0, kappa = c(.003, .01, .03, .1))),
    dip_random = list(type = "dip", cv = g_, kern = kg, grid = expand.grid(nsize = c(10, 20, 40), m = c(th(1/3), th(2/3)), kappa = c(.01, .1))))
} else {
  n = 300L; cal = ell_cal(ds); s0 = 10000L * match(ds, ELL_DESIGNS) + 100L + rp; tr = ell_data(ds, n, s0); te = ell_data(ds, 1000L, s0 + 500000L, FALSE); Sfun = ell_S
  p = ell_p(ds); cv = paste0("x", 1:p); base = list(linearweight = 1, gaussweight = 1, polyweight = 1, Kconstant = 1, Kpoly_order = 2)
  kl = c(list(linear = cv), base); kq = c(list(poly = cv), base); mt = c(ceiling(p / 3), ceiling(2 * p / 3), p); ns = c(1, 2, 5, 10)
  ARMS = list(
    rsf             = list(type = "axis", cv = cv, grid = expand.grid(nsize = ns, m = mt, kappa = NA)),
    cox_obl         = list(type = "cox", cv = cv, grid = expand.grid(nsize = ns, m = mt, kappa = NA)),
    dip_linear      = list(type = "dip", cv = cv, kern = kl, grid = expand.grid(nsize = c(2, 5, 10, 20), m = 0, kappa = c(.1, 1, 3))),
    dip_quad        = list(type = "dip", cv = cv, kern = kq, qs = TRUE, grid = expand.grid(nsize = c(10, 20, 30, 40), m = 0, kappa = c(.03, .1, .3))),
    dip_random_quad = list(type = "dip", cv = cv, kern = kq, qs = TRUE, grid = expand.grid(nsize = c(10, 20, 40), m = mt[1:2] + c(1, 0), kappa = c(.05, .2))))
}
if (QUICK) for (a in names(ARMS)) ARMS[[a]]$grid = ARMS[[a]]$grid[nrow(ARMS[[a]]$grid) - 1:0, ]
tg = seq(0, cal$tau, length.out = 101)[-1]; Strue = Sfun(te$eta, tg); grid_res = NULL; test = NULL; TS = list()
put = function(arm, S) { r = data.frame(part = part, design = ds, rep = rp, arm = arm, C = Cidx(te$time, te$censor, -rowMeans(S)), ise = 100 * mean((S - Strue)^2)); test <<- rbind(test, r); r }
test = data.frame(part = part, design = ds, rep = rp, arm = "oracle", C = Cidx(te$time, te$censor, te$eta), ise = 0)
for (a in names(ARMS)) {
  A = ARMS[[a]]; t0 = proc.time()[[3]]; b = NULL
  FT = function(i, M, seed) fit_one(A$type, tr, A$cv, M, A$grid$nsize[i], seed, MC, if (A$grid$m[i] > 0) A$grid$m[i], A$grid$kappa[i], A$kern, isTRUE(A$qs))
  for (i in seq_len(nrow(A$grid))) { f = FT(i, MT, 7000L + rp); b = rbind(b, data.frame(part = part, design = ds, rep = rp, arm = a, A$grid[i, ], t(oob_score(f, MC)$m), t(info(f)))); rm(f); invisible(gc()) }
  i = which.min(b$oob_ibs); b$chosen = seq_len(nrow(b)) == i; grid_res = rbind(grid_res, b)
  f = FT(i, MF, 9000L + rp); TS[[a]] = pooled_curves(leafmates(f, te, MC = MC), tr$time, tr$censor, tg); r = put(a, TS[[a]]); rm(f); invisible(gc())
  cat(sprintf("%-16s C %.4f  ISE100 %.3f | chosen nsize %g, m %g, kappa %g | %.1f min\n", a, r$C, r$ise, A$grid$nsize[i], A$grid$m[i], A$grid$kappa[i], (proc.time()[[3]] - t0) / 60))
}
## dipole forest that picks its own version by out-of-bag IBS, and the 50/50 average of that forest with RSF
own = if (part == "g") c("dip_bagged", "dip_random") else c("dip_linear", "dip_quad", "dip_random_quad")
pick = own[which.min(sapply(own, function(a) min(grid_res$oob_ibs[grid_res$arm == a])))]
put("dip_auto", TS[[pick]]); put("average", (TS[[pick]] + TS$rsf) / 2)
saveRDS(list(test = test, grid = grid_res, pick = pick), file); cat("dip_auto =", pick, "| saved", format(Sys.time()), "\n")
