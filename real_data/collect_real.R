options(width = 170); fl = list.files(OUT, "rds$", full.names = TRUE); if (!length(fl)) stop("nothing finished yet in ", OUT)
R = lapply(fl, readRDS); g = sapply(R, function(r) tag(r$task)); cat("Real data runs. Tuning inside each training set, 500-tree final forests. Corrected SE: Nadeau-Bengio.\n\nFinished splits:\n"); print(table(g))
LONG = NULL
for (t in intersect(c("gbsg2_clin_rfs", as.vector(outer(c("clin", "g55", "g177"), c("os", "dss"), function(a, b) paste("metabric", a, b, sep = "_")))), g)) {
  X = R[g == t]; X = X[order(sapply(X, function(x) x$task$split))]; sp = sapply(X, function(x) x$task$split); A = lapply(X, `[[`, "metrics")
  cd = if (grepl("gbsg2", t)) "cox_gbsg2_clin_rfs" else sub("metabric_clin", "metabric_g55", paste0("cox_", t)); suf = if (grepl("gbsg2", t)) "" else if (grepl("clin", t)) "_clin" else "_genes"
  if (dir.exists(cd)) A = Map(function(m, s, x) { h = readRDS(file.path(cd, sprintf("split_%03d.rds", s))); if (!identical(as.integer(h$test_idx), as.integer(x$test_idx))) stop("Cox split mismatch in ", t); C = h$metrics[, paste0(c("ridge", "lasso"), suf)]; colnames(C) = c("ridge", "lasso"); cbind(m, C) }, A, sp, X)
  arr = simplify2array(A); if (length(A) == 1) arr = array(A[[1]], c(dim(A[[1]]), 1), c(dimnames(A[[1]]), list(NULL))); J = dim(arr)[3]; ratio = X[[1]]$n_test / X[[1]]$n_train
  cat(sprintf("\n================ %s: %d splits ================\n", t, J)); print(round(t(apply(arr, 1:2, mean)), 4))
  prs = list(c("dip_random", "rsf"), c("dip_bagged", "rsf"), c("dip_random", "dip_bagged"), c("average", "rsf"), c("dip_random", "ridge"), c("dip_random", "lasso"), c("average", "ridge"), c("average", "lasso"), c("rsf", "lasso"))
  if (J > 2) { o = do.call(rbind, lapply(prs[sapply(prs, function(p) all(p %in% dimnames(arr)[[2]]))], function(p) { r = data.frame(first = p[1], second = p[2])
    for (m in c("harrell_c", "ibs")) { x = arr[m, p[1], ] - arr[m, p[2], ]; se = sqrt((1 / J + ratio) * var(x)); r[[paste0("d_", m)]] = round(mean(x), 4); r[[paste0("p_", m)]] = signif(2 * pt(-abs(mean(x) / se), J - 1), 2); r[[paste0("wins_", m)]] = sprintf("%d/%d", sum(if (m == "ibs") x < 0 else x > 0), J) }; r })); cat("\nPaired differences, first - second\n"); print(o, row.names = FALSE) }
  T = do.call(rbind, lapply(X, `[[`, "tune")); T = T[T$chosen, ]; cat("\nChosen settings\n"); for (a in unique(T$arm)) { h = T[T$arm == a, ]; f = function(v) { u = table(h[[v]]); paste0(names(u), "=", u, collapse = " ") }; cat(sprintf("  %-11s nsize: %s | m: %s | kappa: %s\n", a, f("nsize"), f("m"), if (a == "rsf") "-" else f("kappa"))) }
  cat("Average uses:", paste(names(table(sapply(X, `[[`, "pick"))), table(sapply(X, `[[`, "pick")), collapse = ", "), "| mean minutes:", paste(names(X[[1]]$minutes), round(rowMeans(sapply(X, `[[`, "minutes"))), collapse = ", "), "\n")
  LONG = rbind(LONG, do.call(rbind, lapply(seq_len(J), function(j) data.frame(data = t, split = sp[j], arm = dimnames(arr)[[2]], t(arr[, , j]), row.names = NULL))))
}
## does adding genes help? same splits, genes minus clinical only
cat("\n================ Adding genes: with genes - clinical only ================\n"); o = NULL
for (ep in c("os", "dss")) for (s in c("g55", "g177")) for (a in unique(LONG$arm)) { x = LONG[LONG$data == paste("metabric", s, ep, sep = "_") & LONG$arm == a, ]; y = LONG[LONG$data == paste0("metabric_clin_", ep) & LONG$arm == a, ]; m = merge(x, y, by = "split"); if (nrow(m) < 3) next
  J = nrow(m); d = m$ibs.x - m$ibs.y; h = m$harrell_c.x - m$harrell_c.y; pv = function(v) signif(2 * pt(-abs(mean(v) / sqrt((1 / J + .3 / .7) * var(v))), J - 1), 2)
  o = rbind(o, data.frame(endpoint = ep, genes = s, model = a, dC = round(mean(h), 4), p_C = pv(h), C_better = sprintf("%d/%d", sum(h > 0), J), dIBS = round(mean(d), 4), p_IBS = pv(d), IBS_better = sprintf("%d/%d", sum(d < 0), J))) }
if (!is.null(o)) print(o, row.names = FALSE); write.csv(LONG, "real_metrics.csv", row.names = FALSE)
