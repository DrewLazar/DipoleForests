## collect_real_cox.R -- sourced by run_real_cox.R collect. Joins the oblique Cox forest to real_metrics.csv of the finished
## run, prints means and paired differences (Nadeau-Bengio corrected), writes real_metrics_cox.csv
options(width = 170); fl = list.files(OUT, "rds$", full.names = TRUE); if (!length(fl)) stop("nothing finished yet in ", OUT)
if (!file.exists("real_metrics.csv")) stop("real_metrics.csv of the finished run not found: Rscript run_real.R collect makes it")
R = lapply(fl, readRDS); OLD = read.csv("real_metrics.csv"); OLD = OLD[OLD$arm != "cox_oblique", ]
NEW = do.call(rbind, lapply(R, function(r) data.frame(data = tag(r$task), split = r$task$split, arm = "cox_oblique", t(r$metrics[, "cox_oblique"]))))
ALL = rbind(OLD, NEW); write.csv(ALL, "real_metrics_cox.csv", row.names = FALSE)
TUNE = do.call(rbind, lapply(R, function(r) cbind(data = tag(r$task), split = r$task$split, r$tune))); write.csv(TUNE, "real_tuning_cox.csv", row.names = FALSE)
cat("Oblique Cox forest added to the real data study. Finished splits:\n"); print(table(NEW$data))
for (t in unique(OLD$data)) { sp = NEW$split[NEW$data == t]; if (!length(sp)) next
  X = ALL[ALL$data == t & ALL$split %in% sp, ]; J = length(sp); r1 = R[[which(NEW$data == t)[1]]]; ratio = r1$n_test / r1$n_train
  cat(sprintf("\n================ %s: %d splits ================\n", t, J)); print(round(as.matrix(aggregate(X[, c("harrell_c", "uno_c", "ibs")], list(X$arm), mean)[, -1] |> `rownames<-`(sort(unique(X$arm)))), 4))
  if (J > 2) { o = NULL; for (a in c("dip_random", "dip_bagged", "average", "rsf", "ridge", "lasso")) { d = data.frame(first = a, second = "cox_oblique")
    for (m in c("harrell_c", "uno_c", "ibs")) { g = function(b) { z = X[X$arm == b, ]; z[[m]][match(sort(sp), z$split)] }; x = g(a) - g("cox_oblique"); stopifnot(!anyNA(x)); se = sqrt((1 / J + ratio) * var(x))
      d[[paste0("d_", m)]] = round(mean(x), 4); d[[paste0("p_", m)]] = signif(2 * pt(-abs(mean(x) / se), J - 1), 2); d[[paste0("wins_", m)]] = sprintf("%d/%d", sum(if (m == "ibs") x < 0 else x > 0), J) }
    o = rbind(o, d) }; cat("\nPaired differences, first - oblique Cox forest\n"); print(o, row.names = FALSE) }
  h = TUNE[TUNE$data == t & TUNE$chosen, ]; f = function(v) { u = table(h[[v]]); paste0(names(u), "=", u, collapse = " ") }
  cat(sprintf("\nChosen  nsize: %s | m: %s | mean leaves %.1f | mean minutes %.1f\n", f("nsize"), f("m"), mean(h$leaves), mean(sapply(R[NEW$data == t], function(r) r$minutes[["cox_oblique"]])))) }
cat("\n================ Adding genes, oblique Cox forest: with genes - clinical only ================\n"); o = NULL
for (ep in c("os", "dss")) for (s in c("g55", "g177")) { m = merge(NEW[NEW$data == paste("metabric", s, ep, sep = "_"), ], NEW[NEW$data == paste0("metabric_clin_", ep), ], by = "split"); if (nrow(m) < 3) next
  J = nrow(m); d = m$ibs.x - m$ibs.y; h = m$harrell_c.x - m$harrell_c.y; pv = function(v) signif(2 * pt(-abs(mean(v) / sqrt((1 / J + .3 / .7) * var(v))), J - 1), 2)
  o = rbind(o, data.frame(endpoint = ep, genes = s, dC = round(mean(h), 4), p_C = pv(h), C_better = sprintf("%d/%d", sum(h > 0), J), dIBS = round(mean(d), 4), p_IBS = pv(d), IBS_better = sprintf("%d/%d", sum(d < 0), J))) }
if (!is.null(o)) print(o, row.names = FALSE)
