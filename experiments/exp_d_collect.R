options(width = 170); fl = list.files(OUT, "rds$", full.names = TRUE); if (!length(fl)) stop("nothing finished yet in ", OUT)
pt = substr(basename(fl), 1, 1); X = lapply(fl, readRDS); tot = table(factor(TASKS$part, c("k", "g", "e")))
cat(sprintf("Kit 1: finished %d/%d GBSG-2, %d/%d gene block, %d/%d ellipsoid tasks\n", sum(pt == "k"), tot["k"], sum(pt == "g"), tot["g"], sum(pt == "e"), tot["e"]))
pv = function(d) if (length(d) > 2 && sd(d) > 0) signif(t.test(d)$p.value, 2) else NA
sims = function(p, title, designs, arms, pairs, cox = NULL) {
  if (!any(pt == p)) return(invisible())
  T = do.call(rbind, lapply(X[pt == p], `[[`, "test")); G = do.call(rbind, lapply(X[pt == p], `[[`, "grid"))
  if (!is.null(cox) && file.exists(cox)) { cx = readRDS(cox); T = rbind(T, cx[paste(cx$design, cx$rep) %in% paste(T$design, T$rep), names(T)]) }
  T$design = factor(T$design, designs); T$arm = factor(T$arm, arms); cat("\n==========", title, "==========\nReplicates finished:", paste(designs, table(T$design[T$arm == "oracle"]), collapse = ", "), "\n")
  cat("\nTest C (higher is better)\n"); print(round(t(tapply(T$C, list(T$design, T$arm), mean)), 4)); cat("\nTest ISE x 100 against the true curves (lower is better)\n"); print(round(t(tapply(T$ise, list(T$design, T$arm), mean)), 3))
  o = NULL; for (d in designs) for (q in pairs) { m = merge(T[T$design == d & T$arm == q[1], c("rep", "C", "ise")], T[T$design == d & T$arm == q[2], c("rep", "C", "ise")], by = "rep"); if (!nrow(m)) next
    a = m$C.x - m$C.y; b = m$ise.x - m$ise.y; o = rbind(o, data.frame(design = d, first = q[1], second = q[2], dC = round(mean(a), 4), p_C = pv(a), C_wins = sprintf("%d/%d", sum(a > 0), nrow(m)), dISE = round(mean(b), 3), p_ISE = pv(b), ISE_wins = sprintf("%d/%d", sum(b < 0), nrow(m)))) }
  cat("\nPaired differences, first - second\n"); print(o, row.names = FALSE)
  cat("\nVersion picked by the automatic dipole forest\n"); print(table(design = factor(sapply(X[pt == p], function(x) x$test$design[1]), designs), pick = sapply(X[pt == p], `[[`, "pick")))
  G$design = factor(G$design, designs); cat("\nChosen settings, times chosen (* = at the edge of a grid)\n")
  for (a in unique(G$arm)) { g = G[G$arm == a, ]; for (v in c("nsize", "m", "kappa")) { if (all(is.na(g[[v]])) || all(g[[v]] == 0)) next
    cat(sprintf("  %-16s %-6s", a, v), paste(sapply(designs, function(d) { h = g[g$design == d, ]; if (!nrow(h)) return(""); u = sort(unique(h[[v]])); n = sapply(u, function(z) sum(h$chosen & h[[v]] == z)); paste0(d, ": ", paste0(u, ifelse(u %in% range(u), "*", ""), "=", n, collapse = " ")) }), collapse = " | "), "\n") } }
  cat("\nMean minutes per tuning forest\n"); print(round(t(tapply(G$fit_min, list(G$design, G$arm), mean)), 2)); write.csv(T, paste0("test_", p, ".csv"), row.names = FALSE); write.csv(G, paste0("grid_", p, ".csv"), row.names = FALSE)
}
if (any(pt == "k")) {
  r = do.call(rbind, lapply(X[pt == "k"], `[[`, "res")); r$model = ifelse(r$type == "axis", "rsf", ifelse(r$type == "cox", "cox_obl", paste0("dip_", ifelse(r$m > 0, "random_", "bagged_"), r$kern)))
  a = aggregate(cbind(oob_ibs, oob_c, oob_uno, leaves, fit_min) ~ model + m + kappa + nsize, transform(r, kappa = ifelse(is.na(kappa), 0, kappa)), mean)
  cat("\n========== GBSG-2 out-of-bag tuning, mean of 2 seeds ==========\nTypical difference between the two seeds: IBS", signif(mean(abs(tapply(r$oob_ibs, list(paste(r$model, r$m, r$kappa, r$nsize), r$seed), mean) %*% c(1, -1))), 2),
      " C", signif(mean(abs(tapply(r$oob_c, list(paste(r$model, r$m, r$kappa, r$nsize), r$seed), mean) %*% c(1, -1))), 2), "\n\nBest 3 settings per model (kappa 0 = not used, m 0 = all covariates)\n")
  a[5:9] = lapply(a[5:9], round, 4); for (m in sort(unique(a$model))) { b = a[a$model == m, ]; print(head(b[order(b$oob_ibs), ], 3), row.names = FALSE) }
  write.csv(a, "tune_gbsg2.csv", row.names = FALSE); cat("full grid in tune_gbsg2.csv\n")
}
sims("g", "Clinical + gene block, n = 500", names(GENE_VARIANTS), c("rsf_clin", "dip_clin", "ridge_clin", "rsf", "cox_obl", "dip_bagged", "dip_random", "dip_auto", "average", "ridge", "lasso", "oracle"),
     list(c("dip_random", "rsf"), c("dip_random", "dip_bagged"), c("dip_bagged", "rsf"), c("dip_random", "cox_obl"), c("dip_random", "ridge"), c("dip_random", "lasso"), c("rsf", "rsf_clin"), c("dip_random", "dip_clin"), c("average", "rsf")), "cox_gene.rds")
sims("e", "Ellipsoid and product confirmation, n = 300, 5 noise covariates", ELL_DESIGNS, c("rsf", "cox_obl", "dip_linear", "dip_quad", "dip_random_quad", "dip_auto", "average", "oracle"),
     list(c("dip_quad", "rsf"), c("dip_auto", "rsf"), c("dip_quad", "cox_obl"), c("dip_quad", "dip_linear"), c("dip_random_quad", "dip_quad"), c("average", "rsf")))
