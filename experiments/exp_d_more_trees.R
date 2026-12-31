## exp_d_more_trees.R -- RSF and oblique Cox with a wider node-size grid, refitted with 200 and 400 trees, on the same
## training and test data as parts g and e.   Rscript exp_d_more_trees.R <1..120> | collect   (needs exp_d_out for collect)
arg = commandArgs(TRUE)[1]; source("../R/engine.R"); source("../simulations/sim_gene.R"); source("../simulations/sim_ellipsoid.R")
MC = env("SLURM_CPUS_PER_TASK", 1); MT = env("MT", 100); OUT = "exp_d_trees_out"; PO = Sys.getenv("GOUT", "exp_d_out")
TASKS = rbind(expand.grid(part = "g", design = names(GENE_VARIANTS), rep = 1:10, stringsAsFactors = FALSE), expand.grid(part = "e", design = ELL_DESIGNS, rep = 1:20, stringsAsFactors = FALSE))
if (arg == "collect") {
  options(width = 170); W = do.call(rbind, lapply(list.files(OUT, "rds$", full.names = TRUE), readRDS))
  P = do.call(rbind, lapply(list.files(PO, "^[ge]_.*rds$", full.names = TRUE), function(f) readRDS(f)$test))
  own = unique(P$design); P$arm = as.character(P$arm); A = rbind(P[P$arm %in% c("rsf", "dip_bagged", "dip_quad", "dip_random", "dip_random_quad", "average", "oracle"), ], W[, names(P)])
  A$arm = sub("^dip_random_quad$", "dip_random", sub("^dip_quad$", "dip_bagged", A$arm))
  ok = intersect(paste(W$design, W$rep), paste(P$design, P$rep)); A = A[paste(A$design, A$rep) %in% ok, ]
  A$design = factor(A$design, c(names(GENE_VARIANTS), ELL_DESIGNS)); lv = c("rsf", "rsf_wide200", "rsf_wide400", "cox_wide200", "cox_wide400", "dip_bagged", "dip_random", "average", "oracle"); A$arm = factor(A$arm, lv)
  cat("Replicates:", paste(levels(A$design), table(A$design[A$arm == "oracle"]), collapse = ", "), "\n(rsf = original grid; dip_bagged and dip_random use the quadratic kernel in the ellipsoid and product designs)\n\nTest C\n")
  print(round(t(tapply(A$C, list(A$design, A$arm), mean)), 4)); cat("\nTest ISE x 100\n"); print(round(t(tapply(A$ise, list(A$design, A$arm), mean)), 3)); o = NULL
  for (d in levels(A$design)) for (q in list(c("dip_random", "rsf_wide400"), c("average", "rsf_wide400"), c("dip_bagged", "rsf_wide400"), c("dip_random", "cox_wide400"))) {
    m = merge(A[A$design == d & A$arm == q[1], c("rep", "C", "ise")], A[A$design == d & A$arm == q[2], c("rep", "C", "ise")], by = "rep"); if (nrow(m) < 3) next; a = m$C.x - m$C.y; b = m$ise.x - m$ise.y
    o = rbind(o, data.frame(design = d, first = q[1], second = q[2], dC = round(mean(a), 4), p_C = signif(t.test(a)$p.value, 2), C_wins = sprintf("%d/%d", sum(a > 0), nrow(m)), dISE = round(mean(b), 3), p_ISE = signif(t.test(b)$p.value, 2), ISE_wins = sprintf("%d/%d", sum(b < 0), nrow(m)))) }
  cat("\nPaired differences, first - second\n"); print(o, row.names = FALSE); W$model = sub("200|400", "", W$arm); cat("\nChosen node size\n"); print(table(paste(W$design, W$model)[grepl("200", W$arm)], W$nsize[grepl("200", W$arm)])); quit(save = "no")
}
k = as.integer(arg); dir.create(OUT, showWarnings = FALSE); part = TASKS$part[k]; ds = TASKS$design[k]; rp = TASKS$rep[k]; file = file.path(OUT, sprintf("%s_%s_%02d.rds", part, ds, rp)); if (file.exists(file)) quit(save = "no")
if (part == "g") { cal = gene_cal(ds); s0 = 10000L * match(ds, names(GENE_VARIANTS)) + rp; tr = gene_data(ds, 500L, s0); te = gene_data(ds, 1000L, s0 + 500000L, FALSE); Sf = gene_S; cv = c(GENE_CLIN, gene_names(ds)); p = length(cv); ns = c(5, 10, 20, 40, 60, 80); mt = unique(ceiling(c(sqrt(p), p / 3, 2 * p / 3)))
} else { cal = ell_cal(ds); s0 = 10000L * match(ds, ELL_DESIGNS) + 100L + rp; tr = ell_data(ds, 300L, s0); te = ell_data(ds, 1000L, s0 + 500000L, FALSE); Sf = ell_S; p = ell_p(ds); cv = paste0("x", 1:p); ns = c(1, 2, 5, 10, 20, 40); mt = c(ceiling(p / 3), ceiling(2 * p / 3), p) }
tg = seq(0, cal$tau, length.out = 101)[-1]; St = Sf(te$eta, tg); g = expand.grid(nsize = ns, m = mt); res = NULL
for (ty in c("axis", "cox")) {
  s = sapply(seq_len(nrow(g)), function(i) oob_score(fit_one(ty, tr, cv, MT, g$nsize[i], 7000L + rp, MC, g$m[i]), MC)$m[["oob_ibs"]]); i = which.min(s)
  for (M in c(200, 400)) { S = pooled_curves(leafmates(fit_one(ty, tr, cv, M, g$nsize[i], 9000L + rp, MC, g$m[i]), te, MC = MC), tr$time, tr$censor, tg)
    res = rbind(res, data.frame(part = part, design = ds, rep = rp, arm = paste0(if (ty == "axis") "rsf" else "cox", "_wide", M), C = Cidx(te$time, te$censor, -rowMeans(S)), ise = 100 * mean((S - St)^2), nsize = g$nsize[i], m = g$m[i])) }
}
print(res); saveRDS(res, file)
