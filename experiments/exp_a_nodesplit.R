## exp_a_nodesplit.R  --  Experiment A: cost of a node split and of a tree (Section 3)
##   Rscript exp_a_nodesplit.R <task>      task = 1..length(TASKS) (data set x kappa)
##   Rscript exp_a_nodesplit.R collect     writes exp_a_summary.csv and prints the tables
##
## Three configurations on the same data, kernel and margin:
##   osqp_all     OSQP, all 3p single-covariate start candidates (Maung et al. 2025 as published)
##   osqp_lr      OSQP, log-rank start selection (best candidate only)
##   libsvm_lr    libsvm (weighted soft-margin SVM, Theorem 1), log-rank start selection
## Measures, each repeated REPS times, single-threaded:
##   root split: elapsed seconds, solver calls, reorientations, criterion value at the returned split,
##               agreement of the partition with osqp_all (fraction of observations on the same side,
##               up to swapping the children)
##   full tree:  elapsed seconds, leaves, solver calls, rejected steps
## Kernel 0.35 Gaussian (continuous) + 0.65 linear (all), standardized covariates, adaptive margin on
## kernel distances (as in the forests), quantiles (.35, .65).

suppressPackageStartupMessages(library(survival))
options(width = 200)
source("../R/dipole_tree_svm.R"); source("../R/dipole_forest.R"); source("../real_data/prep_survset.R")
REPS = as.integer(Sys.getenv("REPS", "3"))

load_data = function(name) {
  if (name == "mgus") {
    raw = read.csv("../data/mgus.csv")
    d = data.frame(age = raw$num_age, sex = as.numeric(raw$fac_sex == "male"), hgb = raw$num_hgb,
                   mspike = raw$num_mspike, time = raw$time, censor = raw$event)
    d = d[complete.cases(d), ]; rownames(d) = NULL
    list(data = d, covariates = c("age", "sex", "hgb", "mspike"),
         kernel = list(gauss = c("age", "hgb", "mspike"), linear = c("age", "sex", "hgb", "mspike"), poly = character(0),
                       gaussweight = 0.35, linearweight = 0.65, polyweight = 0, Kconstant = 1, Kpoly_order = 2), nsize = 10L)
  } else {
    ds = prep_survset("../data/gbsg2.csv", log_skewed = TRUE, verbose = FALSE)
    c(ds[c("data", "covariates", "kernel")], list(nsize = 30L))
  }
}
TASKS = expand.grid(data = c("mgus", "gbsg2"), kappa = c(0.05, 1), stringsAsFactors = FALSE)
CONFIGS = list(osqp_all  = list(solver = "osqp",   init = "all"),
               osqp_lr   = list(solver = "osqp",   init = "logrank", ninit = 1L),
               libsvm_lr = list(solver = "libsvm", init = "logrank", ninit = 1L, svmtol = 1e-4))

what = commandArgs(trailingOnly = TRUE)[1]
if (is.na(what)) stop("usage: Rscript exp_a_nodesplit.R <task> | collect")

if (what == "collect") {
  f = list.files("exp_a_out", pattern = "\\.rds$", full.names = TRUE)
  r = do.call(rbind, lapply(f, readRDS))
  agg = aggregate(cbind(root_sec, root_solves, root_reorient, root_crit, root_agree, tree_sec, tree_leaves, tree_solves, tree_rejected, osqp_unsolved) ~
                    data + kappa + config, r, median)
  agg = agg[order(agg$data, agg$kappa, match(agg$config, names(CONFIGS))), ]
  base = with(agg[agg$config == "osqp_all", ], setNames(root_sec, paste(data, kappa)))
  baset = with(agg[agg$config == "osqp_all", ], setNames(tree_sec, paste(data, kappa)))
  agg$root_speedup = base[paste(agg$data, agg$kappa)] / agg$root_sec
  agg$tree_speedup = baset[paste(agg$data, agg$kappa)] / agg$tree_sec
  cat(sprintf("Experiment A: medians over %d repeats, n = %s\n", REPS, paste(unique(paste(r$data, r$n)), collapse = ", ")))
  print(format(agg, digits = 3), row.names = FALSE)
  write.csv(agg, "exp_a_summary.csv", row.names = FALSE)
  quit(save = "no")
}

k = as.integer(what); stopifnot(k >= 1, k <= nrow(TASKS))
ds = load_data(TASKS$data[k]); kappa = TASKS$kappa[k]
d = ds$data; n = nrow(d)
dir.create("exp_a_out", showWarnings = FALSE)
cat(sprintf("task %d: %s, n = %d, kappa = %g | osqp %s, WeightSVM %s\n", k, TASKS$data[k], n, kappa,
            as.character(packageVersion("osqp")), as.character(packageVersion("WeightSVM"))))

## one forest object only to get the shared standardization, bandwidth and kernel bookkeeping
f0 = DipoleForest$new(d, "time", "censor", ds$covariates, M = 1L, nsize = ds$nsize, kernel = ds$kernel,
                      tree_args = list(kappa = kappa, adaptive = TRUE, quantiles = c(.35, .65)), standardize = TRUE)
make = function(cfg) {
  f0$tree_args = modifyList(list(kappa = kappa, adaptive = TRUE, quantiles = c(.35, .65), metric = "kernel"), cfg)
  f0$.__enclos_env__$private$make_tree(d, ds$covariates)
}
root_split = function(tr) {            # the prelude of createtreenode() for the root, then the optimizer
  p = tr$.__enclos_env__$private
  p$X = tr$traindata[, tr$covariates, drop = FALSE]; p$subsetX = seq_len(n); p$sel = NULL
  p$K.XX = tr$K.bicovariates; p$D = ncol(p$X); p$N = n; p$N2 = 2L * n
  p$smallestweightpure = tr$pureweight; p$smallestweightmixed = tr$mixedweight   # as createtree() does
  tr$n_solves = 0L
  t0 = proc.time()[["elapsed"]]; sol = tr$optimal_w0_mupmdiff(); sec = proc.time()[["elapsed"]] - t0
  fx = as.numeric(p$K.XX %*% sol$mupmdiff + sol$w0)
  betapm = p$betapm(fx)[[2]]
  list(sec = sec, solves = tr$n_solves, reorient = tr$last_reorient,
       crit = tr$ridgedipolarcriterion(betapm, p$K.XX, sol$mupmdiff, sol$w0), side = fx >= 0)
}
out = NULL
for (rep in seq_len(REPS)) for (cf in names(CONFIGS)) {
  set.seed(rep)
  tr = make(CONFIGS[[cf]]); rs = root_split(tr)
  if (cf == "osqp_all") ref_side = rs$side
  agree = max(mean(rs$side == ref_side), mean(rs$side != ref_side))
  tr2 = make(CONFIGS[[cf]]); t0 = proc.time()[["elapsed"]]; tree = tr2$createtree(seq_len(n)); tsec = proc.time()[["elapsed"]] - t0
  out = rbind(out, data.frame(data = TASKS$data[k], n = n, kappa = kappa, config = cf, rep = rep,
                              root_sec = rs$sec, root_solves = rs$solves, root_reorient = rs$reorient, root_crit = rs$crit, root_agree = agree,
                              tree_sec = tsec, tree_leaves = tree$leafCount, tree_solves = tr2$n_solves, tree_rejected = tr2$n_rejected,
                              osqp_unsolved = tr$n_osqp_unsolved + tr2$n_osqp_unsolved))
  cat(sprintf("  rep %d %-10s root %.2fs (%d solves, %d reorient, crit %.4g, agree %.3f) | tree %.1fs, %d leaves, %d solves, %d rejected, %d osqp unsolved\n",
              rep, cf, rs$sec, rs$solves, rs$reorient, rs$crit, agree, tsec, tree$leafCount, tr2$n_solves, tr2$n_rejected, tr$n_osqp_unsolved + tr2$n_osqp_unsolved))
}
saveRDS(out, file.path("exp_a_out", sprintf("task_%02d.rds", k)))
cat("saved\n")
