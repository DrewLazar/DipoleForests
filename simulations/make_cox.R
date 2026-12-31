## ridge and lasso Cox (glmnet, lambda.min, 10-fold CV) on the data sets of run_sims.R
suppressMessages({library(survival); library(glmnet); library(parallel)}); source("designs.R")
one = function(ds, rp) { D = get_design(ds, rp); tr = D$tr; te = D$te; St = D$S(te$eta, D$tg); X = as.matrix(tr[, D$cv]); set.seed(rp); fold = sample(rep(1:10, length.out = nrow(tr)))
  do.call(rbind, lapply(c("ridge", "lasso"), function(a) { f = cv.glmnet(X, Surv(tr$time, tr$censor), family = "cox", alpha = as.numeric(a == "lasso"), foldid = fold); lp = as.numeric(predict(f, X, s = "lambda.min")); ln = as.numeric(predict(f, as.matrix(te[, D$cv]), s = "lambda.min"))
    ev = which(tr$censor == 1); h = vapply(ev, function(j) 1 / sum(exp(lp[tr$time >= tr$time[j]])), 0); H = vapply(D$tg, function(u) sum(h[tr$time[ev] <= u]), 0); S = exp(-outer(exp(ln), H))
    data.frame(design = ds, rep = rp, arm = a, C = if (sd(ln) > 0) concordance(Surv(te$time, te$censor) ~ ln, reverse = TRUE)$concordance else .5, ise = 100 * mean((S - St)^2)) })) }
g = expand.grid(ds = DESIGNS, rp = 1:40, stringsAsFactors = FALSE); T = do.call(rbind, mclapply(seq_len(nrow(g)), function(i) one(g$ds[i], g$rp[i]), mc.cores = 2)); saveRDS(T, "cox_sims.rds"); print(aggregate(cbind(C, ise) ~ arm + design, T, function(x) round(mean(x), 4)))
