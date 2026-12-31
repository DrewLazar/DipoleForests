## gbsg2_example.R -- a random dipole forest, a random survival forest and their average on one split of GBSG-2
##   cd data && Rscript get_data.R && cd ../examples && Rscript gbsg2_example.R        a few minutes
source("../R/engine.R"); source("../real_data/prep_survset.R")
MC = env("CORES", 1); M = env("TREES", 50)
e = prep_survset("../data/gbsg2.csv", log_skewed = TRUE); d = e$data; cv = e$covariates
set.seed(1)
te = sort(unlist(lapply(0:1, function(g) { i = which(d$censor == g); sample(i, round(0.3 * length(i))) })))
train = d[-te, ]; test = d[te, ]; rownames(train) = rownames(test) = NULL
grid = seq(0, as.numeric(quantile(test$time, .9)), length.out = 101)[-1]
curves = function(f) pooled_curves(leafmates(f, test, MC = MC), train$time, train$censor, grid)      # test patients x grid
## fit_one(type, data, covariates, trees, node size, seed, cores, covariates per node, kappa, kernel)
S = list(dipole = curves(fit_one("dip", train, cv, M, 20, 1, MC, 7, 0.05, e$kernel)),
         rsf    = curves(fit_one("axis", train, cv, M, 20, 1, MC, 4)))
S$average = (S$dipole + S$rsf) / 2
print(round(t(sapply(S, function(s) c(harrell_c = Cidx(test$time, test$censor, -rowMeans(s)),
                                      ibs = ibs(s, grid, test$time, test$censor, train$time, train$censor)))), 4))
