## univariate_tree.R
##
## Classical survival trees (LeBlanc and Crowley 1993) and random survival forests
## (Ishwaran et al. 2008) built on them, written to the same conventions as
## dipole_tree_svm.R / dipole_forest.R so the same pruning (bootstrap_pruning.R),
## routing and pooled-Nelson-Aalen prediction code applies to both base learners.
##
## UnivariateSurvivalTree
##   Axis-parallel splits chosen by the log-rank statistic. Replaces the original
##   UnivariateSurvivalTree.R (METRON paper): same tree, but the log-rank statistic
##   for every candidate cut point of a covariate is computed in one vectorized pass
##   (hypergeometric variance with ties, identical to survdiff with rho = 0) instead
##   of one survdiff() call per cut point, which makes it fast enough for forests.
##   Differences from the original class, deliberately:
##     * node$lrstat stores the full chi-square statistic, as dipole_tree_svm.R does
##       (the original stored chi-square / 2), so the split-complexity penalty alpha
##       is on the same scale for both trees
##     * node size rule as in the dipole tree: a node splits only if n > 2 nsize and
##       the best admissible cut leaves both children with more than nsize rows
##       (candidate cuts violating this are not considered)
##     * optional per-node random covariate subset `mtry` (Breiman / RSF); mtry = p
##       (the default) is the deterministic classical tree
##     * nodes with no event, or a constant covariate set, are leaves
##
## Oblique Cox splits (split = "cox"), after aorsf (Jaeger et al. 2019, 2023)
##   At each node: draw mtry covariates, drop those constant in the node, standardize them
##   within the node, take Newton-Raphson steps of the Cox partial likelihood from beta = 0
##   (cox_iter, default 1 = aorsf's "fast" control; Efron ties), project the node onto the
##   linear predictor and cut it by the log-rank statistic over all admissible cut points
##   (aorsf evaluates 5 random cut points; we use the exhaustive search of the axis tree).
##   If the fit gives no usable direction (all coefficients 0 or NA), the covariates are
##   redrawn, up to 3 tries. Everything else (bootstrap, nsize rule, pooled Nelson-Aalen
##   prediction) is shared with the axis tree, so axis vs cox vs dipole isolates the split.
##   Node stores split_vars, split_w, split_b0 with lp = x[split_vars] %*% split_w - split_b0.
##
## UnivariateForest
##   Bootstrap forest of UnivariateSurvivalTree with per-node mtry:
##     mtry = p                 bagged log-rank trees (Hothorn et al. 2004)
##     mtry = ceiling(sqrt(p))  random survival forest (Ishwaran et al. 2008 default)
##   Prediction: aggregate = "pooled" pools leafmates across trees and fits one
##   Nelson-Aalen curve (same as DipoleForest, so the comparison with the dipole forest
##   isolates the base learner); aggregate = "average" averages the leaf Nelson-Aalen
##   cumulative hazards over trees (Ishwaran's ensemble CHF). RMST on [0, tau] as the
##   scalar summary; OOB prediction over the trees that excluded the observation.
##
## Requires R6, data.tree, survival, parallel.

library(R6)
library(data.tree)
library(survival)
library(parallel)

UNIVARIATE_TREE_VERSION = 3L   # 3: forests store each tree as plain vectors (flat_tree); same predictions, far less memory

## ---------------------------------------------------------------------------
## log-rank statistic for every candidate cut point of one covariate
##
## x, t, d: covariate, time, status (1 = event) for the rows of a node
## minsize: both children must have more than minsize rows
## returns NULL if no admissible cut, else list(cut, chisq, k) for the best cut and
## the vector of all admissible (cut, chisq)
## Group 1 = rows with x <= cut. chisq = (O1 - E1)^2 / V with
##   E1 = sum_j d_j Y1_j / Y_j,  V = sum_j d_j (Y1_j / Y_j)(1 - Y1_j / Y_j)(Y_j - d_j)/(Y_j - 1)
## over distinct event times j; this is survdiff()'s statistic with rho = 0.
logrank_all_cuts = function(x, t, d, minsize = 0L) {
  n = length(x)
  ord = order(x, method = "radix")
  xs = x[ord]; ts = t[ord]; ds = d[ord]
  # admissible cut positions: after position k, with x[k] < x[k+1], k > minsize, n - k > minsize
  k_all = which(diff(xs) > 0)
  k_all = k_all[k_all > minsize & (n - k_all) > minsize]
  if (!length(k_all)) return(NULL)
  tau = sort(unique(ts[ds == 1]))
  if (!length(tau)) return(NULL)
  m = length(tau)
  # risk set and deaths at each distinct event time, overall
  Y  = vapply(tau, function(u) sum(ts >= u), numeric(1))
  dj = vapply(tau, function(u) sum(ts == u & ds == 1), numeric(1))
  # cumulative (over x order) risk set and deaths in group 1: m x n, column k = first k rows
  A = outer(tau, ts, FUN = function(u, v) as.numeric(v >= u))          # at risk at tau_j
  B = outer(tau, ts, FUN = function(u, v) as.numeric(v == u)) * rep(ds, each = m)   # events at tau_j
  Y1 = t(apply(A, 1, cumsum)); D1 = t(apply(B, 1, cumsum))
  Y1 = Y1[, k_all, drop = FALSE]; D1 = D1[, k_all, drop = FALSE]
  p1 = Y1 / Y
  OmE = colSums(D1 - dj * p1)
  vfac = ifelse(Y > 1, dj * (Y - dj) / (Y - 1), 0)
  V = colSums(vfac * p1 * (1 - p1))
  chisq = ifelse(V > 0, OmE^2 / V, 0)
  best = which.max(chisq)
  list(cut = xs[k_all[best]], chisq = chisq[best], k = k_all[best],
       all_cuts = xs[k_all], all_chisq = chisq)
}

## ---------------------------------------------------------------------------
## Cox direction for the rows of a node: X (n x k, raw), t, d. Returns NULL or
## list(vars index, w, b0) with linear predictor X %*% w - b0 (standardized-scale beta folded in).
cox_direction = function(X, t, d, iter = 1L) {
  sdv = apply(X, 2, sd); keep = which(is.finite(sdv) & sdv > 0)
  if (!length(keep)) return(NULL)
  X = X[, keep, drop = FALSE]; mu = colMeans(X); Z = sweep(sweep(X, 2, mu), 2, sdv[keep], "/")
  fit = tryCatch(suppressWarnings(survival::coxph.fit(Z, Surv(t, d), strata = NULL, offset = NULL, init = rep(0, ncol(Z)),
                   control = survival::coxph.control(iter.max = iter), weights = NULL, method = "efron", rownames = NULL)),
                 error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  b = fit$coefficients; b[!is.finite(b)] = 0
  if (all(b == 0)) return(NULL)
  w = b / sdv[keep]
  list(keep = keep, w = as.numeric(w), b0 = sum(w * mu))
}

## ---------------------------------------------------------------------------
UnivariateSurvivalTree = R6Class(
  classname = "UnivariateSurvivalTree",

  public = list(
    traindata = NULL, originalrownames = NULL, covariates = NULL, time = NULL, censor = NULL,
    nsize = NULL, mtry = NULL, split = "axis", cox_iter = 1L,

    initialize = function(traindata, time, censor, covariates = c(), nsize = 10L, mtry = NULL,
                          split = c("axis", "cox"), cox_iter = 1L) {
      if (!is.data.frame(traindata) || nrow(traindata) == 0) stop("traindata must be a nonempty data frame")
      for (nm in c(time, censor, covariates)) if (!(nm %in% names(traindata))) stop(nm, " is not a variable in the data")
      self$originalrownames = rownames(traindata)
      rownames(traindata) = seq_len(nrow(traindata))
      self$traindata = traindata; self$covariates = covariates; self$time = time; self$censor = censor
      self$nsize = as.integer(nsize)
      self$mtry = if (is.null(mtry)) length(covariates) else as.integer(min(mtry, length(covariates)))
      self$split = match.arg(split); self$cox_iter = as.integer(cox_iter)
    },

    # best oblique Cox split of the rows `rows`; covariates drawn inside (up to 3 tries)
    bestsplit_cox = function(rows) {
      dat = self$traindata[rows, , drop = FALSE]
      t = dat[[self$time]]; d = as.numeric(dat[[self$censor]] == 1)
      for (try in 1:3) {
        cov = if (self$mtry < length(self$covariates)) sample(self$covariates, self$mtry) else self$covariates
        X = as.matrix(dat[, cov, drop = FALSE])
        dir = cox_direction(X, t, d, self$cox_iter)
        if (is.null(dir)) next
        lp = as.numeric(X[, dir$keep, drop = FALSE] %*% dir$w) - dir$b0
        r = logrank_all_cuts(lp, t, d, minsize = self$nsize)
        if (is.null(r)) next
        return(list(vars = cov[dir$keep], w = dir$w, b0 = dir$b0, cut = r$cut, chisq = r$chisq))
      }
      NULL
    },

    # TRUE for rows of X going left at a split node
    goes_left = function(node, X, rows = seq_len(nrow(X))) {
      if (is.null(node$split_vars)) return(X[[node$split_covariate]][rows] <= node$split_cut)
      as.numeric(as.matrix(X[rows, node$split_vars, drop = FALSE]) %*% node$split_w) - node$split_b0 <= node$split_cut
    },

    # best axis-parallel split of the rows `rows` (indices into traindata) among the
    # covariates `cov`; returns NULL if no admissible split
    bestsplit = function(rows, cov = self$covariates) {
      dat = self$traindata[rows, , drop = FALSE]
      t = dat[[self$time]]; d = as.numeric(dat[[self$censor]] == 1)
      best = NULL
      for (cv in cov) {
        r = logrank_all_cuts(dat[[cv]], t, d, minsize = self$nsize)
        if (!is.null(r) && (is.null(best) || r$chisq > best$chisq)) best = list(covariate = cv, cut = r$cut, chisq = r$chisq)
      }
      best
    },

    createtree = function(subset) {
      subX = self$traindata[subset, self$covariates, drop = FALSE]
      tree = Node$new("Node0", data = subX)
      self$createtreenode(tree)
      tree$Do(function(node) node$KMest <- self$KMcompute(node), filterFun = isLeaf)
      tree
    },

    createtreenode = function(node) {
      n = nrow(node$data)
      if (n <= 2 * self$nsize) return(invisible(NULL))
      rows = strtoi(rownames(node$data))
      if (sum(self$traindata[[self$censor]][rows] == 1) == 0) return(invisible(NULL))   # no event: leaf
      if (self$split == "cox") {
        bs = self$bestsplit_cox(rows)
        if (is.null(bs) || bs$chisq <= 0) return(invisible(NULL))
        node$split_vars = bs$vars; node$split_w = bs$w; node$split_b0 = bs$b0
      } else {
        cov = if (self$mtry < length(self$covariates)) sample(self$covariates, self$mtry) else self$covariates
        bs = self$bestsplit(rows, cov)
        if (is.null(bs) || bs$chisq <= 0) return(invisible(NULL))
        node$split_covariate = bs$covariate
      }
      node$split_cut = bs$cut; node$lrstat = bs$chisq
      left = self$goes_left(node, node$data)
      node$AddChild(paste0(node$name, "l"), data = node$data[left, , drop = FALSE])
      node$AddChild(paste0(node$name, "r"), data = node$data[!left, , drop = FALSE])
      self$createtreenode(node$children[[1]])
      self$createtreenode(node$children[[2]])
    },

    KMcompute = function(node) {
      dat = self$traindata[strtoi(rownames(node$data)), ]
      survfit(Surv(dat[[self$time]], dat[[self$censor]] == 1) ~ 1)
    },

    # leaf reached by each row of Xnew (data frame or matrix with the covariate columns)
    route_leaves = function(tree, Xnew) {
      Xnew = as.data.frame(Xnew)
      leaf = rep(NA_character_, nrow(Xnew))
      recur = function(node, rows) {
        if (!length(rows)) return(invisible(NULL))
        if (isLeaf(node)) { leaf[rows] <<- node$name; return(invisible(NULL)) }
        left = self$goes_left(node, Xnew, rows)
        recur(node$children[[1]], rows[left]); recur(node$children[[2]], rows[!left])
      }
      recur(tree, seq_len(nrow(Xnew)))
      leaf
    },

    # leaf KM median (fallback: mean observed time in the leaf), as in the original class
    predicttime = function(testdata, tree) {
      leaves = self$route_leaves(tree, testdata[, self$covariates, drop = FALSE])
      lf = Traverse(tree, filterFun = isLeaf)
      med = sapply(lf, function(node) {
        m = summary(node$KMest)$table[["median"]]
        if (is.na(m)) mean(self$traindata[[self$time]][strtoi(rownames(node$data))]) else m
      })
      names(med) = sapply(lf, function(node) node$name)
      as.numeric(med[leaves])
    }
  )
)

## ---------------------------------------------------------------------------
## Compact form of a grown tree: children L/R (0 = leaf), split rule, and for each leaf the training rows it holds
## (idx maps tree rows to forest rows). route_flat() gives the node number of the leaf reached by each row of X.
flat_tree = function(tree, idx) {
  L = integer(0); R = integer(0); rule = list(); members = list()
  add = function(node) {
    i = length(L) + 1L; L[i] <<- 0L; R[i] <<- 0L; rule[i] <<- list(NULL); members[i] <<- list(NULL)
    if (isLeaf(node)) members[[i]] <<- idx[strtoi(rownames(node$data))]
    else {
      rule[[i]] <<- if (is.null(node$split_vars)) list(v = node$split_covariate, cut = node$split_cut)
                    else list(v = node$split_vars, w = node$split_w, b0 = node$split_b0, cut = node$split_cut)
      l = add(node$children[[1]]); L[i] <<- l; r = add(node$children[[2]]); R[i] <<- r
    }
    i
  }
  add(tree); list(L = L, R = R, rule = rule, members = members)
}
route_flat = function(ft, X) {
  leaf = integer(nrow(X)); todo = list(list(1L, seq_len(nrow(X))))
  while (length(todo)) {
    i = todo[[1]][[1]]; rows = todo[[1]][[2]]; todo[[1]] = NULL
    if (!length(rows)) next
    if (ft$L[i] == 0L) { leaf[rows] = i; next }
    z = ft$rule[[i]]
    left = if (is.null(z$w)) X[[z$v]][rows] <= z$cut else as.numeric(as.matrix(X[rows, z$v, drop = FALSE]) %*% z$w) - z$b0 <= z$cut
    todo = c(todo, list(list(ft$L[i], rows[left]), list(ft$R[i], rows[!left])))
  }
  leaf
}

UnivariateForest = R6Class(
  classname = "UnivariateForest",

  public = list(
    traindata = NULL, time = NULL, censor = NULL, covariates = NULL,
    M = NA_integer_, mtry = NA_integer_, nsize = NA_integer_, resample = NA_character_, aggregate = NA_character_,
    split = "axis", cox_iter = 1L,
    tau = NA_real_, grid = NULL, trees = NULL, seeds = NULL, fit_time = NA_real_,

    initialize = function(traindata, time, censor, covariates, M = 100L, mtry = NULL, nsize = 5L,
                          resample = c("bootstrap", "subsample"), aggregate = c("pooled", "average"), tau = NULL,
                          split = c("axis", "cox"), cox_iter = 1L) {
      rownames(traindata) = seq_len(nrow(traindata))
      self$traindata = traindata; self$time = time; self$censor = censor; self$covariates = covariates
      self$M = as.integer(M); self$nsize = as.integer(nsize)
      self$mtry = if (is.null(mtry)) length(covariates) else as.integer(min(mtry, length(covariates)))
      self$resample = match.arg(resample); self$aggregate = match.arg(aggregate)
      self$split = match.arg(split); self$cox_iter = as.integer(cox_iter)
      self$tau = if (is.null(tau)) max(traindata[[time]]) else tau
      g = sort(unique(c(0, traindata[[time]][traindata[[censor]] == 1], self$tau)))
      self$grid = g[g <= self$tau]
    },

    fit = function(seed = 1L, mc.cores = 1L, verbose = TRUE) {
      n = nrow(self$traindata)
      set.seed(seed)
      draws = lapply(seq_len(self$M), function(m) list(
        idx = if (self$resample == "bootstrap") sample.int(n, n, replace = TRUE) else sort(sample.int(n, floor(0.632 * n))),
        seed = sample.int(.Machine$integer.max, 1L)))
      self$seeds = sapply(draws, `[[`, "seed")
      t0 = proc.time()[["elapsed"]]
      worker = function(m) {
        d = draws[[m]]; set.seed(d$seed)
        obj = UnivariateSurvivalTree$new(self$traindata[d$idx, , drop = FALSE], self$time, self$censor, self$covariates,
                                         nsize = self$nsize, mtry = self$mtry, split = self$split, cox_iter = self$cox_iter)
        tree = obj$createtree(seq_along(d$idx))
        list(flat = flat_tree(tree, d$idx), idx = d$idx, leaves = tree$leafCount)
      }
      invisible(gc())
      self$trees = if (mc.cores > 1) mclapply(seq_len(self$M), worker, mc.cores = mc.cores, mc.set.seed = FALSE, mc.preschedule = FALSE)
                   else lapply(seq_len(self$M), worker)
      bad = which(!sapply(self$trees, function(x) is.list(x) && !is.null(x$flat)))
      if (length(bad)) stop(sprintf("UnivariateForest: %d of %d tree workers failed", length(bad), self$M))
      self$fit_time = proc.time()[["elapsed"]] - t0
      if (verbose) cat(sprintf("UnivariateForest (%s) mtry = %d: M = %d trees, mean %.1f leaves, %.1f s (%.3f s/tree at mc.cores = %d)\n",
                               self$split, self$mtry, self$M, mean(sapply(self$trees, `[[`, "leaves")), self$fit_time, self$fit_time / self$M, mc.cores))
      invisible(self)
    },

    # leaf membership and leaf member lists for newdata in the given trees
    leaf_info = function(newdata, tree_ids) {
      lapply(tree_ids, function(m) {
        tr = self$trees[[m]]
        list(leaves = route_flat(tr$flat, newdata[, self$covariates, drop = FALSE]), members = tr$flat$members, idx = tr$idx)
      })
    },

    # survival curves on self$grid for newdata (matrix n_new x length(grid))
    curves = function(newdata, tree_ids = seq_len(self$M), exclude_self = NULL) {
      t = self$traindata[[self$time]]; d = self$traindata[[self$censor]]
      L = self$leaf_info(newdata, tree_ids)
      S = matrix(NA_real_, nrow(newdata), length(self$grid))
      for (j in seq_len(nrow(newdata))) {
        use = if (is.null(exclude_self)) seq_along(L) else which(!sapply(L, function(x) exclude_self[j] %in% x$idx))
        if (!length(use)) next
        if (self$aggregate == "pooled") {
          rows = unlist(lapply(use, function(k) L[[k]]$members[[L[[k]]$leaves[j]]]))
          sf = survfit(Surv(t[rows], d[rows] == 1) ~ 1, stype = 2, ctype = 1)
          S[j, ] = summary(sf, times = self$grid, extend = TRUE)$surv
        } else {   # average of leaf Nelson-Aalen cumulative hazards (Ishwaran et al. 2008)
          H = Reduce(`+`, lapply(use, function(k) {
            rows = L[[k]]$members[[L[[k]]$leaves[j]]]
            sf = survfit(Surv(t[rows], d[rows] == 1) ~ 1, stype = 2, ctype = 1)
            summary(sf, times = self$grid, extend = TRUE)$cumhaz
          })) / length(use)
          S[j, ] = exp(-H)
        }
      }
      S
    },
    rmst = function(S) as.numeric(S[, -ncol(S), drop = FALSE] %*% diff(self$grid)),
    predict = function(newdata, type = c("rmst", "curve")) {
      type = match.arg(type); S = self$curves(newdata); if (type == "curve") S else self$rmst(S)
    },
    predict_oob = function(type = c("rmst", "curve")) {
      type = match.arg(type); S = self$curves(self$traindata, exclude_self = seq_len(nrow(self$traindata)))
      if (type == "curve") S else self$rmst(S)
    }
  )
)
