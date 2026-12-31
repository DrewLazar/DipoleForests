## dipole_forest.R
##
## Forests of kernel dipole-splitting SVM survival trees (DipolarSurvivalTree_svm).
##
## variant = "bagged"   resampled training sets, deep unpruned trees, all covariates,
##                      all dipoles.
## variant = "random"   as "bagged" plus two decorrelation mechanisms: a covariate
##                      subspace of size mtry, drawn once per tree (subspace = "tree",
##                      Ho's random subspace method) or afresh at every node
##                      (subspace = "node", Breiman's mtry; needs dipole_tree_svm.R >= v3),
##                      and random pair weights alpha_jk entering the splitting
##                      criterion through the coefficients beta (METRON eq. 6):
##   dipole_weights = "unit"     alpha_jk = 1 (no pair randomization)
##                    "mask"     alpha_jk ~ Bernoulli(dipole_frac); mean dipole_frac, so kappa
##                               is rescaled to kappa/dipole_frac inside the trees to keep the
##                               regularization comparable (the ridge term is not thinned)
##                    "poisson"  alpha_jk ~ Poisson(1): the bootstrap applied to pairs; about
##                               37% of pairs get weight 0 in a given tree
##                    "gamma"    alpha_jk ~ Gamma(shape = dipole_shape, rate = dipole_shape),
##                               mean 1, variance 1/dipole_shape; shape 1 is Exponential(1),
##                               the Bayesian bootstrap of pairs; no pair is ever dropped
##   The weight matrix is symmetric, drawn once per tree over the tree's rows, and
##   used at every node (each node takes its submatrix).
## resample = "bootstrap" (n with replacement), "subsample" (floor(0.632 n) without), or
##            "none" (every tree sees all n patients; diversity then comes only from the
##            subspace and the pair weights, so it is meant for variant = "random" with
##            dipole_weights != "unit"; there is no out-of-bag sample and predict_oob() stops).
##
## Prediction: the training observations sharing a leaf with x in each tree are
## pooled across trees (bootstrap multiplicity kept) and one Nelson-Aalen estimator
## is computed on the pool; the prediction is the survival curve S(t) = exp(-Lambda(t))
## on a common time grid, summarized by restricted mean survival time on [0, tau].
## OOB prediction pools only the trees whose resample excluded the observation.
##
## standardize = TRUE (default): covariates with more than two distinct values are centred
##            and scaled on the full training set, once, and every tree uses that scaling
##            (and the kernel's Ksigma is computed on the scaled data). FALSE reproduces the
##            published behaviour, in which eq. (19) is dominated by the widest-ranged covariate.
##            standardize = "all": binary (0/1) columns are centred and scaled as well, so a
##            dummy carries the same weight in the linear kernel as a continuous covariate
##            (with TRUE a dummy of prevalence p has variance p(1-p) <= 0.25 against 1).
##
## All randomness (resample indices, subspaces, dipole masks, per-tree seeds) is
## drawn before the parallel loop from the forest seed, so mc.cores = 1 and
## mc.cores = k give identical forests.
##
## Requires dipole_tree_svm.R (version >= 2) in the working directory.

library(survival)
library(parallel)
if (!exists("DIPOLE_TREE_SVM_VERSION") || DIPOLE_TREE_SVM_VERSION < 5L) source("../R/dipole_tree_svm.R")
if (DIPOLE_TREE_SVM_VERSION < 5L) stop("dipole_forest.R needs dipole_tree_svm.R version 5 or later")

DIPOLE_FOREST_VERSION = 8L   # 8: adaptive margin on kernel distances by default (metric = "kernel"), 2026-12-23; 5: standardize (default TRUE): one global centring/scaling shared by all trees; 6: standardize = "all" (dummies scaled too); 7: discrete kernels (kernel$overlap, $aa, $ord)

DipoleForest = R6Class(
  classname = "DipoleForest",
  
  public = list(
    traindata = NULL, time = NULL, censor = NULL, covariates = NULL,
    M = NA_integer_, variant = NA_character_, resample = NA_character_, subspace = NA_character_,
    mtry = NA_integer_, dipole_weights = NA_character_, dipole_frac = NA_real_, dipole_shape = NA_real_, nsize = NA_integer_,
    kernel = NULL,        # list(gauss, linear, poly, overlap, aa, ord = <names>, weights and parameters)
    tree_args = NULL,     # further arguments passed to DipolarSurvivalTree_svm$new
    standardize = NULL,   # list(center, scale) over `covariates`, shared by all trees; NULL = raw covariates
    tau = NA_real_,       # RMST horizon
    grid = NULL,          # common time grid for curves
    trees = NULL,         # list of list(obj, tree, idx, cov)
    seeds = NULL, fit_time = NA_real_,
    
    initialize = function(traindata, time, censor, covariates,
                          M = 100L, variant = c("bagged", "random"), resample = c("bootstrap", "subsample", "none"),
                          subspace = c("tree", "node"),
                          mtry = NULL, dipole_weights = c("unit", "mask", "poisson", "gamma"),
                          dipole_frac = 0.5, dipole_shape = 1, nsize = 10L,
                          kernel = list(gauss = covariates, linear = character(0), poly = character(0),
                                        gaussweight = 1, linearweight = 1, polyweight = 1,
                                        Ksigma = NULL, Kconstant = 1, Kpoly_order = 2),
                          tree_args = list(solver = "libsvm", init = "logrank", ninit = 1L, adaptive = TRUE, kappa = 1),
                          standardize = TRUE, tau = NULL) {
      stopifnot(is.data.frame(traindata))
      rownames(traindata) = seq_len(nrow(traindata))
      self$traindata = traindata; self$time = time; self$censor = censor; self$covariates = covariates
      self$M = as.integer(M)
      self$variant = match.arg(variant); self$resample = match.arg(resample); self$subspace = match.arg(subspace)
      self$mtry = if (is.null(mtry)) max(1L, floor(sqrt(length(covariates)))) else as.integer(mtry)
      self$dipole_weights = match.arg(dipole_weights)
      if (self$dipole_weights == "mask" && (dipole_frac <= 0 || dipole_frac > 1)) stop("dipole_frac must be in (0, 1]")
      if (self$dipole_weights == "gamma" && dipole_shape <= 0) stop("dipole_shape must be positive")
      self$dipole_frac = dipole_frac
      self$dipole_shape = dipole_shape
      if (self$resample == "none" && (self$variant != "random" || self$dipole_weights == "unit"))
        warning("resample = \"none\" with no pair randomization grows M identical trees (up to the start and subspace draws)")
      self$nsize = as.integer(nsize)
      # standardization is computed once on the full training set and imposed on every tree,
      # so all trees share one coordinate system; Ksigma (eq. 19) is computed on the same scale
      # discrete-kernel covariates (integer codes) are never standardized
      ## [[ ]] not $: $ partially matches, so kernel$aa would return kernel$aaweight when no aa set is given
      disc = unique(c(kernel[["overlap"]], kernel[["aa"]], kernel[["ord"]]))
      if (isTRUE(standardize) || identical(standardize, "all"))
        standardize = standardize_params(traindata[, covariates, drop = FALSE], binary = identical(standardize, "all"),
                                         exclude = match(intersect(disc, covariates), covariates))
      # Aitchison-Aitken levels from the full training set, so a bootstrap sample that
      # misses a level still uses the same c_j
      if (length(kernel[["aa"]]) && is.null(kernel[["aa_levels"]]))
        kernel$aa_levels = setNames(sapply(kernel[["aa"]], function(v) length(unique(traindata[[v]]))), kernel[["aa"]])
      self$standardize = if (is.list(standardize)) standardize else NULL
      if (is.null(kernel[["Ksigma"]])) {   # eq. (19) of METRON on the (scaled) Gaussian covariates
        Xg = traindata[, kernel[["gauss"]], drop = FALSE]
        if (!is.null(self$standardize)) {
          par_g = list(center = self$standardize$center[match(kernel[["gauss"]], covariates)], scale = self$standardize$scale[match(kernel[["gauss"]], covariates)])
          Xg = standardize_apply(Xg, par_g)
        }
        Xg = as.matrix(Xg)
        kernel$Ksigma = if (ncol(Xg) > 0) mean(rowSums(sweep(Xg, 2, colMeans(Xg))^2)) else 1
        ## Ksigma_mult (optional) rescales the eq. (19) bandwidth: 0.5 = a narrower Gaussian kernel
        if (!is.null(kernel[["Ksigma_mult"]])) kernel$Ksigma = kernel$Ksigma * kernel[["Ksigma_mult"]]
      }
      self$kernel = kernel
      ## v8: the adaptive margin uses kernel-induced distances by default (metric = "kernel");
      ## pass tree_args = list(metric = "euclidean", ...) to reproduce runs before v8.
      if (is.null(tree_args[["metric"]])) tree_args$metric = "kernel"
      self$tree_args = tree_args
      self$tau = if (is.null(tau)) max(traindata[[time]]) else tau
      self$grid = sort(unique(c(0, traindata[[time]][traindata[[censor]] == 1], self$tau)))
      self$grid = self$grid[self$grid <= self$tau]
    },
    
    # ------------------------------------------------------------------ fitting
    fit = function(seed = 1L, mc.cores = 1L, verbose = TRUE) {
      n = nrow(self$traindata)
      set.seed(seed)
      draws = lapply(seq_len(self$M), function(m) {
        idx = switch(self$resample,
                     bootstrap = sample.int(n, n, replace = TRUE),
                     subsample = sort(sample.int(n, floor(0.632 * n))),
                     none      = seq_len(n))
        cov = if (self$variant == "random" && self$subspace == "tree") sort(sample(self$covariates, min(self$mtry, length(self$covariates)))) else self$covariates
        list(idx = idx, cov = cov, seed = sample.int(.Machine$integer.max, 1L))
      })
      self$seeds = sapply(draws, `[[`, "seed")
      t0 = proc.time()[["elapsed"]]
      worker = function(m) {
        d = draws[[m]]
        set.seed(d$seed)
        obj = private$make_tree(self$traindata[d$idx, , drop = FALSE], d$cov)
        if (self$variant == "random" && self$dipole_weights != "unit") {
          nb = length(d$idx)
          npairs = nb * (nb - 1) / 2
          w = switch(self$dipole_weights,
                     mask    = as.numeric(runif(npairs) < self$dipole_frac),
                     poisson = rpois(npairs, 1),
                     gamma   = rgamma(npairs, shape = self$dipole_shape, rate = self$dipole_shape))
          alpha = matrix(0, nb, nb)
          alpha[upper.tri(alpha)] = w
          alpha = alpha + t(alpha)
          obj$set_pair_weights(alpha)
          if (self$dipole_weights == "mask") obj$kappa = obj$kappa / self$dipole_frac   # keep effective regularization comparable
        }
        tree = obj$createtree(seq_along(d$idx))
        obj$pair_weights = NULL; obj$K.bicovariates = matrix(NA_real_); obj$poms = matrix(NA_real_)   # free memory
        mem_mb = sum(gc()[, 6])   # peak memory of this fork (Ncells + Vcells max used, MB)
        list(obj = obj, tree = tree, idx = d$idx, cov = d$cov, nodes = tree$totalCount, leaves = tree$leafCount, mem_mb = mem_mb)
      }
      # mc.preschedule = FALSE: one fork per tree, released as soon as the tree is
      # built, so memory per fork is bounded by one tree rather than a batch.
      # gc() first so the forks start from a compact parent heap (copy-on-write).
      invisible(gc())
      self$trees = if (mc.cores > 1) mclapply(seq_len(self$M), worker, mc.cores = mc.cores, mc.set.seed = FALSE, mc.preschedule = FALSE)
                   else lapply(seq_len(self$M), worker)
      bad = which(!sapply(self$trees, function(x) is.list(x) && !is.null(x$obj)))
      if (length(bad)) stop(sprintf("DipoleForest: %d of %d tree workers failed (e.g. out of memory or an error in a fork): trees %s",
                                    length(bad), self$M, paste(head(bad, 10), collapse = " ")))
      self$fit_time = proc.time()[["elapsed"]] - t0
      mem = sapply(self$trees, `[[`, "mem_mb")
      if (verbose) cat(sprintf("DipoleForest %s: M = %d trees, mean %.1f leaves, %.1f s (%.2f s/tree at mc.cores = %d); peak memory per tree fork: mean %.0f MB, max %.0f MB\n",
                               self$variant, self$M, mean(sapply(self$trees, `[[`, "leaves")), self$fit_time, self$fit_time / self$M, mc.cores, mean(mem), max(mem)))
      invisible(self)
    },
    
    # ------------------------------------------------------------------ prediction
    # leaf membership of newdata in every tree: list over trees of character vectors
    leaves_of = function(newdata) {
      lapply(self$trees, function(tr) tr$obj$route_leaves(tr$tree, as.matrix(newdata[, tr$cov, drop = FALSE])))
    },
    
    # pooled (time, status) for each new observation over the given trees
    pool = function(newdata, tree_ids = seq_len(self$M), exclude_self = NULL) {
      n_new = nrow(newdata)
      leaf_lists = lapply(tree_ids, function(m) {
        tr = self$trees[[m]]
        leaves = tr$obj$route_leaves(tr$tree, as.matrix(newdata[, tr$cov, drop = FALSE]))
        members = lapply(Traverse(tr$tree, filterFun = isLeaf), function(lf) tr$idx[strtoi(rownames(lf$data))])
        names(members) = sapply(Traverse(tr$tree, filterFun = isLeaf), function(lf) lf$name)
        list(leaves = leaves, members = members, idx = tr$idx)
      })
      lapply(seq_len(n_new), function(j) {
        rows = integer(0)
        for (k in seq_along(tree_ids)) {
          L = leaf_lists[[k]]
          if (!is.null(exclude_self) && exclude_self[j] %in% L$idx) next   # OOB: skip trees containing observation j
          rows = c(rows, L$members[[L$leaves[j]]])
        }
        rows
      })
    },
    
    # survival curves on self$grid (matrix n_new x length(grid)) and RMST
    curves_from_pools = function(pools) {
      t = self$traindata[[self$time]]; d = self$traindata[[self$censor]]
      S = matrix(NA_real_, length(pools), length(self$grid))
      for (j in seq_along(pools)) {
        rows = pools[[j]]
        if (length(rows) == 0) next
        fit = survfit(Surv(t[rows], d[rows] == 1) ~ 1, stype = 2, ctype = 1)   # Nelson-Aalen
        S[j, ] = summary(fit, times = self$grid, extend = TRUE)$surv
      }
      S
    },
    rmst = function(S) {
      dt = diff(self$grid)
      as.numeric(S[, -ncol(S), drop = FALSE] %*% dt)   # right-continuous step function integrated on [0, tau]
    },
    
    predict = function(newdata, type = c("rmst", "curve")) {
      type = match.arg(type)
      S = self$curves_from_pools(self$pool(newdata))
      if (type == "curve") S else self$rmst(S)
    },
    
    predict_oob = function(type = c("rmst", "curve")) {
      type = match.arg(type)
      if (self$resample == "none") stop("predict_oob: no out-of-bag sample when resample = \"none\"; use held-out data")
      S = self$curves_from_pools(self$pool(self$traindata, exclude_self = seq_len(nrow(self$traindata))))
      if (type == "curve") S else self$rmst(S)
    }
  ),
  
  private = list(
    make_tree = function(data, cov) {
      k = self$kernel
      idx_of = function(names) match(intersect(names, cov), cov)
      gi = idx_of(k[["gauss"]]); li = idx_of(k[["linear"]]); pi_ = idx_of(k[["poly"]])
      oi = idx_of(k[["overlap"]]); ai = idx_of(k[["aa"]]); ri = idx_of(k[["ord"]])
      if (length(gi) + length(li) + length(pi_) + length(oi) + length(ai) + length(ri) == 0) gi = seq_along(cov)   # subspace missed every kernel term: Gaussian on what is left
      aa_lev = rep(NA_real_, length(cov)); if (length(ai)) aa_lev[ai] = k[["aa_levels"]][cov[ai]]
      kv = function(nm, d) if (is.null(k[[nm]])) d else k[[nm]]
      dk = list(overlapweight = kv("overlapweight", 1), overlapcovariates_index = oi,
                aaweight = kv("aaweight", 1), aacovariates_index = ai,
                aa_lambda = kv("aa_lambda", 0.1), aa_levels = if (length(ai)) aa_lev else NULL,
                ordweight = kv("ordweight", 1), ordcovariates_index = ri,
                ord_lambda = kv("ord_lambda", 0.5))
      args = c(list(traindata = data, time = self$time, censor = self$censor, covariates = cov, nsize = self$nsize,
                    ncovariatestosearch = length(cov),
                    gaussweight = k$gaussweight, gausscovariates_index = gi,
                    linearweight = k$linearweight, linearcovariates_index = li,
                    polyweight = k$polyweight, polycovariates_index = pi_,
                    Ksigma = k[["Ksigma"]], Kconstant = k$Kconstant, Kpoly_order = k$Kpoly_order,
                    mtry = if (self$variant == "random" && self$subspace == "node") min(self$mtry, length(cov)) else length(cov),
                    standardize = if (is.null(self$standardize)) FALSE else
                      list(center = self$standardize$center[match(cov, self$covariates)], scale = self$standardize$scale[match(cov, self$covariates)])),
               dk, self$tree_args)
      do.call(DipolarSurvivalTree_svm$new, args)
    }
  )
)
