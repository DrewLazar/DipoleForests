## designs.R -- the five designs of the final simulation study behind one interface. n = 500 throughout.
##   oblique   1((x1 + x2 + x3)/sqrt 3 > 0); 5 continuous (correlation 0.3) + 2 binary; true C 0.70, 20% censored
##   product   x1 * x2; 7 independent continuous; true C 0.80, 20% censored
##   genes     6 clinical + 200 genes, log-linear; 60% censored       (sim_gene.R, g200cens)
##   genes_nl  as genes with a curved z1 effect and a z1 x b1 interaction; 20% censored   (g200int)
##   axis      1(x1 > 0) + 0.7 * 1(x2 > 0.5); covariates as in oblique; true C 0.70, 20% censored
source("sim_survival.R"); source("sim_ellipsoid.R"); TARGET_ELL = 0.80; source("sim_gene.R")
TARGET_C = 0.70                                    # used by sim_survival.R; sim_ellipsoid.R is calibrated below at 0.80
local({ TARGET_C <<- 0.80; ell_cal("xorprod"); TARGET_C <<- 0.70 })
DESIGNS = c("oblique", "product", "genes", "genes_nl", "axis"); NTRAIN = 500L; NTEST = 1000L
mixk = function(cont, all) list(linear = all, gauss = cont, poly = character(0), linearweight = .65, gaussweight = .35, polyweight = 1, Kconstant = 1, Kpoly_order = 2)
quadk = function(all) list(poly = all, linear = character(0), gauss = character(0), linearweight = 1, gaussweight = 1, polyweight = 1, Kconstant = 1, Kpoly_order = 2)
get_design = function(ds, rep) {
  s0 = 1000000L + 10000L * match(ds, DESIGNS) + rep; s1 = s0 + 500000L          # no data set is shared with experiments/
  if (ds %in% c("oblique", "axis")) { d = c(oblique = "oblique3", axis = "axis")[[ds]]; cal = sim_calibrate(d); tr = sim_data(d, NTRAIN, s0); te = sim_data(d, NTEST, s1, FALSE); S = S_true
    x = paste0("x", 1:5); cv = c(x, "b1", "b2"); K = list(mix = mixk(x, cv), quad = quadk(cv)); g = NULL
    set.seed(1); X = sim_covariates(20000L, cal$rho); tau = as.numeric(quantile((-log(runif(20000)) / (WEIB_LAM * exp(cal$a * cal$g(X))))^(1 / WEIB_K), .9))
  } else if (ds == "product") { cal = ell_cal("xorprod"); tr = ell_data("xorprod", NTRAIN, s0); te = ell_data("xorprod", NTEST, s1, FALSE); S = ell_S; cv = paste0("x", 1:7); K = list(mix = mixk(cv, cv), quad = quadk(cv)); g = NULL; tau = cal$tau
  } else { v = c(genes = "g200cens", genes_nl = "g200int")[[ds]]; cal = gene_cal(v); tr = gene_data(v, NTRAIN, s0); te = gene_data(v, NTEST, s1, FALSE); S = gene_S; cv = c(GENE_CLIN, gene_names(v)); K = list(mix = gene_kernel(v, tr)); g = GENE_CLIN; tau = cal$tau }
  list(tr = tr, te = te, cv = cv, K = K, clin = g, tg = seq(0, tau, length.out = 101)[-1], S = S)
}
