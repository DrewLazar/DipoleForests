## dipole_tree_svm.R
##
## Kernel dipole-splitting SVM survival tree (Maung, Lazar and Zheng 2025) with
## the refinements of Lazar and Maung (2026): mixed linear + polynomial + Gaussian
## kernel on separate covariate index sets, per-node recomputation of the
## pure/mixed dipole matrix, and an adaptive hinge margin with a floor.
##
## Supersedes DipolarSurvivalTree_MixedGaussPolyLinearKernel_recpom (dipole_tree.R)
## and DipolarSurvivalTree_GaussKernel_svm.R. Changes relative to dipole_tree.R:
##
##   solver   "libsvm" (weighted C-SVC via WeightSVM, cold start; default) or
##            "osqp" (the published pipeline, warm-started ADMM by OSQP's default,
##            kept for exact reproducibility of the METRON and Spatial Statistics fits).
##   betapm   vectorized orientation step; optional pair-weight matrix alpha
##            (unit weights by default, so the criterion is unchanged).
##   poms     vectorized construction of the pure/mixed matrix (root and node).
##   K.bi     vectorized kernel matrix; a term with an empty covariate index is absent
##            (dipole_tree.R contributed a constant there; this changes no split).
##   init     start selection for the reorientation loop: "all" (published: three
##            quantile hyperplanes per covariate), "continuous" (skip covariates
##            with <= 2 distinct values), "logrank" (rank the 3p hyperplanes by the
##            univariate log-rank statistic of the induced split and solve the QP
##            for the top `ninit`), "random" (`ninit` hyperplanes drawn at random).
##   max_reorient  cap on reorientation iterations per node (default 250).
##   acceptance (v6)  with libsvm, a reorientation step is accepted only if it does not increase
##            the criterion it minimizes (Psi_{v_i}(v_{i+1}) <= Psi_{v_i}(v_i)); otherwise the
##            loop stops at the current split. n_rejected counts the rejections. OSQP unchanged.
##   standardize  FALSE (published behaviour), TRUE, or list(center, scale): covariates with
##            more than two distinct values are centred and scaled before the kernel, the
##            margin and the start candidates are computed; new data are scaled alike.
##            Without it, eq. (19)'s sigma^2 is dominated by the widest-ranged covariate
##            (on MGUS age carries 98% of it), and the Gaussian kernel sees little else.
##   mtry     per-node covariate subspace (Breiman): at every node `mtry` covariates are
##            drawn at random, the node's kernel, margin and start candidates use only
##            those, and the subset is stored on the node for routing. Default p (off).
##   pair_weights  optional n x n alpha_jk over the training rows (set_pair_weights).
##   route_leaves / K.cross  leaf membership of new observations, for ensembles.
##   discrete kernels (v5)  three further kernel terms for discrete covariates coded as
##            integers (one column per variable, not dummies), each on its own index set
##            and with its own weight, added to the linear + polynomial + Gaussian sum:
##              overlap   (1/q) sum_j 1(u_j = v_j)                        (additive, q columns)
##              aitchison prod_j [1 - lambda if u_j = v_j, lambda/(c_j - 1) otherwise]
##                        (Aitchison and Aitken 1976; c_j levels, 0 <= lambda <= (c_j - 1)/c_j)
##              ordered   prod_j lambda^|u_j - v_j|  (Li and Racine; ordinal codes, 0 <= lambda < 1)
##            All three are positive semidefinite. Columns in these index sets are never
##            centred or scaled by `standardize`, so the codes keep their meaning.
##   fixes    ridgedipolarcriterion typo; KMcompute used bare `time`/`censor`;
##            drop = FALSE where a single covariate collapsed a data frame to a vector.
##
## Class: DipolarSurvivalTree_svm.

library(R6)
library(data.tree)
library(survival)
if (requireNamespace("osqp", quietly = TRUE)) library(osqp)   # only for solver = "osqp"
library(WeightSVM)

DIPOLE_TREE_SVM_VERSION = 7L   # 7: optional quad_starts (square and product start cuts), default off 2026-12-24; 6: reorientation steps that increase the criterion are rejected (libsvm) 2026-12-23; 4: standardize option; standardize_params(binary =) 2026-11-19; 5: discrete kernels (overlap, Aitchison-Aitken, ordered) 2026-11-21

## Standardization helpers. Columns with more than two distinct values are centred and
## scaled to unit SD; binary (or constant) columns are left as they are, so a linear term
## on a 0/1 covariate keeps its meaning.
## binary = FALSE: columns with two distinct values (0/1 dummies) are left as they are;
## binary = TRUE: they are centred and scaled to unit variance like the rest.
## exclude: column indices never touched (integer codes for the discrete kernels).
standardize_params = function(X, binary = FALSE, exclude = integer(0)) {
  X = as.matrix(X)
  center = numeric(ncol(X)); scale = rep(1, ncol(X))
  for (k in setdiff(seq_len(ncol(X)), exclude)) {
    if (length(unique(X[, k])) > (if (binary) 1 else 2)) {
      center[k] = mean(X[, k]); s = sd(X[, k]); scale[k] = if (is.finite(s) && s > 0) s else 1
    }
  }
  list(center = center, scale = scale)
}
standardize_apply = function(X, par) {
  X = as.matrix(X)
  sweep(sweep(X, 2, par$center, "-"), 2, par$scale, "/")
}

DipolarSurvivalTree_svm = R6Class(
  classname = "DipolarSurvivalTree_svm",
  
  public = list(
    
    # MAIN DATA
    traindata = NULL,
    originalrownames = character(),
    covariates = character(),
    time = NA_character_,
    censor = NA_character_,
    poms = matrix(NA_real_),
    pureweight = NA_real_,
    mixedweight = NA_real_,
    Ksigma = NA_real_,
    Kconstant = NA_real_,
    Kpoly_order = NA_integer_,
    K.bicovariates = matrix(NA_real_),
    
    # ALGORITHM DATA
    quantiles = numeric(2L),
    tolerance = NA_real_,
    epsilon = NA_real_,          # active margin at the current node
    epsilon_root = NA_real_,
    probs = NA_real_,
    adaptive = FALSE,
    epsilon_floor_alpha = NA_real_,
    metric = "euclidean",
    kappa = NA_real_,
    ncovariatestosearch = NA_integer_,
    gausscovariates_index = NA_integer_,
    gaussweight = NA_real_,
    polycovariates_index = NA_integer_,
    polyweight = NA_real_,
    linearcovariates_index = NA_integer_,
    linearweight = NA_real_,
    overlapcovariates_index = integer(0),   # discrete kernels (v5): index sets into covariates
    overlapweight = 0,
    aacovariates_index = integer(0),
    aaweight = 0,
    aa_lambda = NA_real_,
    aa_levels = NULL,                       # number of levels c_j, length(covariates) (NA off the Aitchison-Aitken set)
    ordcovariates_index = integer(0),
    ordweight = 0,
    ord_lambda = NA_real_,
    
    # SOLVER AND START SELECTION
    solver = NA_character_,      # "libsvm" or "osqp"
    svmtol = NA_real_,           # libsvm KKT tolerance
    init = NA_character_,
    ninit = NA_integer_,         # init = "logrank" / "random": number of candidates solved
    quad_starts = FALSE,         # v7: add square and product cuts to the start candidates
    max_reorient = NA_integer_,  # cap on reorientation iterations per node
    n_rejected = 0L,             # v6: reorientation steps rejected because they increased the criterion
    n_solves = 0L,               # v6: calls to the inner solver (candidates + reorientations), cumulative
    n_osqp_unsolved = 0L,        # v6: OSQP solves that stopped before "solved" (e.g. max_iter)
    n_splits = 0L,               # v6: node-split optimizations run, cumulative
    last_reorient = NA_integer_, # v6: reorientations in the last optimizer() call
    mtry = NA_integer_,          # per-node covariate subspace size; = p for the deterministic tree
    standardize = NULL,          # NULL (raw covariates, as published) or list(center, scale) applied to the covariates
    ncandidates = NA_integer_,   # candidates solved in the last optimizer() call
    pair_weights = NULL,         # optional n x n matrix of pair weights alpha_jk over the training rows
    
    # TREE DATA
    nsize = NA_integer_,
    
    # INITIALIZER --------------------------------------------------------------
    initialize = function(
    traindata, time, censor, covariates = c(),
    quantiles = c(.35, .65), tolerance = 1e-3,
    epsilon = NULL, probs = 0.20, adaptive = FALSE, epsilon_floor_alpha = 0.2,
    metric = c("euclidean", "kernel"),
    kappa = 1, nsize = 10L,
    pureweight = 1, mixedweight = 1,
    Ksigma = 1, Kconstant = 1, Kpoly_order = 2,
    ncovariatestosearch = 10,
    gaussweight = 1, gausscovariates_index = integer(0),
    polyweight = 1, polycovariates_index = integer(0),
    linearweight = 1, linearcovariates_index = integer(0),
    overlapweight = 1, overlapcovariates_index = integer(0),
    aaweight = 1, aacovariates_index = integer(0), aa_lambda = 0.1, aa_levels = NULL,
    ordweight = 1, ordcovariates_index = integer(0), ord_lambda = 0.5,
    solver = c("libsvm", "osqp"),
    svmtol = 1e-4,
    init = c("all", "continuous", "logrank", "random"), ninit = 2L, max_reorient = 250L, quad_starts = FALSE,
    mtry = NULL,
    standardize = FALSE
    ) {
      if (!is.data.frame(traindata) || nrow(traindata) == 0) stop("\"traindata\" must be a nonempty data frame")
      self$originalrownames = rownames(traindata)
      rownames(traindata) = seq_len(nrow(traindata))
      for (name in c(time, censor, covariates)) {
        if (!(name %in% names(traindata))) stop(paste(name, "is not a variable in the data"))
      }
      # standardize: FALSE (raw covariates, as in the published fits), TRUE (centre and
      # scale on this training set), or list(center, scale) to impose a scaling, e.g. the
      # forest's global one so every tree shares one coordinate system and one Ksigma.
      # The scaled values replace the covariate columns of traindata; new data are scaled
      # the same way in predicttime() and route_leaves().
      disc_index = sort(unique(c(overlapcovariates_index, aacovariates_index, ordcovariates_index)))
      if (isTRUE(standardize)) standardize = standardize_params(traindata[, covariates, drop = FALSE], exclude = disc_index)
      if (is.list(standardize)) {
        self$standardize = standardize
        traindata[, covariates] = standardize_apply(traindata[, covariates, drop = FALSE], standardize)
      }
      self$traindata = traindata
      self$covariates = covariates
      self$time = time
      self$censor = censor
      self$quantiles = quantiles
      self$tolerance = tolerance
      self$metric = match.arg(metric)
      self$kappa = kappa
      self$nsize = nsize
      
      self$gausscovariates_index = gausscovariates_index;   self$gaussweight = gaussweight
      self$polycovariates_index = polycovariates_index;     self$polyweight = polyweight
      self$linearcovariates_index = linearcovariates_index; self$linearweight = linearweight
      if (linearweight < 0 || linearweight > 1) stop("linear kernel weight must be 0-1")
      # discrete kernels
      self$overlapcovariates_index = as.integer(overlapcovariates_index); self$overlapweight = overlapweight
      self$aacovariates_index = as.integer(aacovariates_index); self$aaweight = aaweight; self$aa_lambda = aa_lambda
      self$ordcovariates_index = as.integer(ordcovariates_index); self$ordweight = ordweight; self$ord_lambda = ord_lambda
      if (any(c(overlapweight, aaweight, ordweight) < 0)) stop("discrete kernel weights must be non-negative")
      if (length(disc_index)) {
        Xd = as.matrix(traindata[, covariates[disc_index], drop = FALSE])
        if (any(abs(Xd - round(Xd)) > 1e-8, na.rm = TRUE)) stop("discrete-kernel covariates must be integer codes (one column per variable)")
      }
      if (length(aacovariates_index)) {
        if (is.null(aa_levels)) {
          aa_levels = rep(NA_real_, length(covariates))
          for (j in aacovariates_index) aa_levels[j] = length(unique(traindata[[covariates[j]]]))
        }
        if (length(aa_levels) != length(covariates)) stop("aa_levels must have one entry per covariate (NA off the Aitchison-Aitken set)")
        cj = aa_levels[aacovariates_index]
        if (any(!is.finite(cj) | cj < 2)) stop("every Aitchison-Aitken covariate needs at least 2 levels (aa_levels)")
        if (aa_lambda < 0 || aa_lambda > min((cj - 1) / cj)) stop(sprintf("aa_lambda must be in [0, %.3f] for these covariates", min((cj - 1) / cj)))
        self$aa_levels = aa_levels
      }
      if (length(ordcovariates_index) && (ord_lambda < 0 || ord_lambda >= 1)) stop("ord_lambda must be in [0, 1)")
      
      self$ncovariatestosearch = min(ncovariatestosearch, length(covariates))
      if (pureweight <= 0 || mixedweight <= 0) stop("weights for dipoles must be positive")
      self$pureweight = pureweight
      self$mixedweight = mixedweight
      self$Ksigma = Ksigma; self$Kconstant = Kconstant; self$Kpoly_order = Kpoly_order
      
      self$solver = match.arg(solver)
      self$svmtol = svmtol
      self$init = match.arg(init)
      self$ninit = as.integer(ninit)
      self$max_reorient = as.integer(max_reorient)
      self$quad_starts = isTRUE(quad_starts)
      self$mtry = if (is.null(mtry)) length(covariates) else as.integer(min(max(1L, mtry), length(covariates)))
      
      # full-data Gram matrix and pure/mixed matrix
      self$K.bicovariates = self$K.bi(as.matrix(traindata[, covariates, drop = FALSE]))
      self$poms = self$poms_from(traindata[[time]], traindata[[censor]])
      
      # margin
      self$probs = probs; self$adaptive = adaptive; self$epsilon_floor_alpha = epsilon_floor_alpha
      if (!is.numeric(probs) || length(probs) != 1L || probs <= 0 || probs >= 1) stop("\"probs\" must be a single number strictly between 0 and 1")
      if (!is.logical(adaptive) || length(adaptive) != 1L || is.na(adaptive)) stop("\"adaptive\" must be TRUE or FALSE")
      if (!is.numeric(epsilon_floor_alpha) || length(epsilon_floor_alpha) != 1L || epsilon_floor_alpha < 0) stop("\"epsilon_floor_alpha\" must be a non-negative number")
      if (is.null(epsilon)) {
        if (length(covariates) == 0L) stop("Cannot compute data-driven epsilon when \"covariates\" is empty")
        distroot = if (self$metric == "euclidean") c(dist(as.matrix(traindata[, covariates, drop = FALSE]))) else self$gram_to_dist_vec(self$K.bicovariates)
        distroot = distroot[distroot != 0]
        if (length(distroot) == 0L) stop("All pairwise distances are zero; cannot compute epsilon from data")
        self$epsilon_root = as.numeric(quantile(distroot, probs = probs))
      } else {
        if (!is.numeric(epsilon) || length(epsilon) != 1L || epsilon <= 0) stop("\"epsilon\" override must be a single positive number, or NULL")
        self$epsilon_root = as.numeric(epsilon)
      }
      self$epsilon = self$epsilon_root
    },
    
    # KERNELS ------------------------------------------------------------------
    # K(u, v) = linearweight * u_l . v_l
    #         + polyweight * (u_p . v_p + Kconstant)^Kpoly_order
    #         + gaussweight * exp(-|u_g - v_g|^2 / (2 Ksigma))
    # A term whose covariate index set is empty is absent (contributes 0). This
    # differs from dipole_tree.R, where an empty polynomial index contributed the
    # constant Kconstant^Kpoly_order and an empty Gaussian index contributed 1.
    # The difference has no effect on splits: a constant added to every entry of
    # K enters the dual only through (sum theta)^2 and the discriminant only
    # through sum theta, both zero under the equality constraint, and it cancels
    # from the kernel distances used to calibrate epsilon.
    #         + overlapweight * (1/q) sum_j 1(u_j = v_j)
    #         + aaweight * prod_j [1 - aa_lambda if u_j = v_j, aa_lambda/(c_j - 1) otherwise]
    #         + ordweight * prod_j ord_lambda^|u_j - v_j|
    # (the three discrete terms on integer-coded columns; see disc_cross below)
    # Column subset: `sel` (indices into the covariate columns) restricts every kernel
    # term to the covariates in sel; NULL means all. Used by per-node subspaces (mtry).
    K.bi = function(X, sel = NULL) {
      N = nrow(X)
      out = matrix(0, N, N)
      li = private$sub_index(self$linearcovariates_index, sel); pi_ = private$sub_index(self$polycovariates_index, sel); gi = private$sub_index(self$gausscovariates_index, sel)
      if (length(li) > 0) {
        Xl = X[, li, drop = FALSE]
        out = out + self$linearweight * (Xl %*% t(Xl))
      }
      if (length(pi_) > 0) {
        Xp = X[, pi_, drop = FALSE]
        out = out + self$polyweight * (Xp %*% t(Xp) + self$Kconstant)^self$Kpoly_order
      }
      if (length(gi) > 0) {
        Xg = X[, gi, drop = FALSE]
        # squared distances accumulated column by column, the same arithmetic as
        # sum((xi - xj)^2) in dipole_tree.R, so K is bit-identical to the old class
        # (for two Gaussian covariates exactly; for more, R's long-double sum() in
        # the old loop can differ in the last bit)
        D2g = matrix(0, N, N)
        for (k in seq_len(ncol(Xg))) D2g = D2g + outer(Xg[, k], Xg[, k], "-")^2
        out = out + self$gaussweight * exp(-D2g / (2 * self$Ksigma))
      }
      out + private$disc_cross(X, X, sel)
    },
    
    K = function(X, x, sel = NULL) {
      X = as.matrix(X)
      out = numeric(nrow(X))
      li = private$sub_index(self$linearcovariates_index, sel); pi_ = private$sub_index(self$polycovariates_index, sel); gi = private$sub_index(self$gausscovariates_index, sel)
      if (length(li) > 0) {
        Xl = X[, li, drop = FALSE]
        out = out + self$linearweight * as.numeric(Xl %*% x[li])
      }
      if (length(pi_) > 0) {
        Xp = X[, pi_, drop = FALSE]
        out = out + self$polyweight * as.numeric(Xp %*% x[pi_] + self$Kconstant)^self$Kpoly_order
      }
      if (length(gi) > 0) {
        Xg = X[, gi, drop = FALSE]
        xg = x[gi]
        d2g = numeric(nrow(X))
        for (k in seq_len(ncol(Xg))) d2g = d2g + (Xg[, k] - xg[k])^2
        out = out + self$gaussweight * exp(-d2g / (2 * self$Ksigma))
      }
      out + as.numeric(private$disc_cross(X, matrix(x, nrow = 1), sel))
    },
    
    # cross kernel between the rows of X (training) and the rows of Xnew: N x Nnew
    K.cross = function(X, Xnew, sel = NULL) {
      X = as.matrix(X); Xnew = as.matrix(Xnew)
      out = matrix(0, nrow(X), nrow(Xnew))
      li = private$sub_index(self$linearcovariates_index, sel); pi_ = private$sub_index(self$polycovariates_index, sel); gi = private$sub_index(self$gausscovariates_index, sel)
      if (length(li) > 0) {
        Xl = X[, li, drop = FALSE]; Zl = Xnew[, li, drop = FALSE]
        out = out + self$linearweight * (Xl %*% t(Zl))
      }
      if (length(pi_) > 0) {
        Xp = X[, pi_, drop = FALSE]; Zp = Xnew[, pi_, drop = FALSE]
        out = out + self$polyweight * (Xp %*% t(Zp) + self$Kconstant)^self$Kpoly_order
      }
      if (length(gi) > 0) {
        Xg = X[, gi, drop = FALSE]; Zg = Xnew[, gi, drop = FALSE]
        D2 = matrix(0, nrow(X), nrow(Xnew))
        for (k in seq_len(ncol(Xg))) D2 = D2 + outer(Xg[, k], Zg[, k], "-")^2
        out = out + self$gaussweight * exp(-D2 / (2 * self$Ksigma))
      }
      out + private$disc_cross(X, Xnew, sel)
    },
    
    # PURE / MIXED MATRIX --------------------------------------------------------
    # Vectorized form of createpoms()/createsubpoms() in dipole_tree.R. Upper
    # triangle only; +1 pure, -1 mixed, 0 neither; pure takes precedence.
    poms_from = function(t, d) {
      N = length(t)
      Ti = matrix(t, N, N); Tj = t(Ti)
      Di = matrix(d, N, N); Dj = t(Di)
      ut = upper.tri(Ti)
      comparable = (Di == 1 & Dj == 1) | (Di == 0 & Dj == 1 & Ti > Tj) | (Di == 1 & Dj == 0 & Tj > Ti)
      DT = abs(Ti - Tj)[comparable & ut]
      QV = quantile(DT, c(self$quantiles[1], self$quantiles[2]), na.rm = TRUE)
      lQV = QV[[1]]; uQV = QV[[2]]
      pure  = Di == 1 & Dj == 1 & abs(Ti - Tj) <= lQV
      mixed = (Di == 1 & Dj == 1 & abs(Ti - Tj) >= uQV) |
              (Di == 0 & Dj == 1 & (Ti - Tj) >= uQV) |
              (Di == 1 & Dj == 0 & (Tj - Ti) >= uQV)
      poms = matrix(0, N, N)
      poms[pure & ut] = 1
      poms[mixed & !pure & ut] = -1
      poms
    },
    createpoms = function() self$poms_from(self$traindata[[self$time]], self$traindata[[self$censor]]),
    createsubpoms = function() {
      sub = self$traindata[private$subsetX, ]
      self$poms_from(sub[[self$time]], sub[[self$censor]])
    },
    
    # TREE GROWING ---------------------------------------------------------------
    createtree = function(subset) {
      subX = self$traindata[subset, self$covariates, drop = FALSE]
      subtree = Node$new("Node0", data = subX)
      private$smallestweightpure = self$pureweight
      private$smallestweightmixed = self$mixedweight
      self$createtreenode(subtree)
      subtree$Do(function(node) node$KMest <- self$KMcompute(node), filterFun = isLeaf)
      subtree$Do(function(node) node$pureprop <- self$pureprop.compute(node))
      subtree
    },
    
    createtreenode = function(node) {
      n = nrow(node$data)
      if (n > 2 * self$nsize) {
        private$X = node$data
        private$subsetX = strtoi(rownames(private$X))
        if (self$mtry < length(self$covariates)) {          # per-node covariate subspace (Breiman's mtry)
          private$sel = sort(sample(length(self$covariates), self$mtry))
          private$K.XX = self$K.bi(as.matrix(private$X), private$sel)
        } else {
          private$sel = NULL
          private$K.XX = self$K.bicovariates[private$subsetX, private$subsetX, drop = FALSE]
        }
        node$sel = private$sel
        private$D = ncol(private$X)
        private$N = nrow(private$X)
        private$N2 = 2L * private$N
        w0_mupmdiff = self$optimal_w0_mupmdiff()
        node$opt_w0_mupmdiff = w0_mupmdiff
        node$epsilon = self$epsilon
        lrnodes = self$lrnode.make(w0_mupmdiff)
        nl = nrow(lrnodes[[1]]); nr = nrow(lrnodes[[2]])
        if (nl > self$nsize && nr > self$nsize) {
          node$lrstat = self$lr.compute(lrnodes[[3]])
          node$AddChild(paste0(node$name, "l"), data = lrnodes[[1]])
          node$AddChild(paste0(node$name, "r"), data = lrnodes[[2]])
          self$createtreenode(node$children[[1]])
          self$createtreenode(node$children[[2]])
        }
      }
    },
    
    # Split of the node held in private$X: recompute the local pure/mixed matrix
    # and, if adaptive, the local margin, then run the reorientation algorithm.
    # Pair weights installed with set_pair_weights() before this call are used;
    # they are cleared afterwards.
    optimal_w0_mupmdiff = function() {
      private$subpoms = self$createsubpoms()
      private$alpha = if (is.null(self$pair_weights)) NULL else self$pair_weights[private$subsetX, private$subsetX, drop = FALSE]
      if (isTRUE(self$adaptive)) self$epsilon = self$compute_local_epsilon()
      private$optimizer()
    },
    
    compute_local_epsilon = function() {
      floor_eps = self$epsilon_floor_alpha * self$epsilon_root
      if (self$metric == "euclidean") {
        Xnode = as.matrix(private$X[, self$covariates, drop = FALSE])
        if (!is.null(private$sel)) Xnode = Xnode[, private$sel, drop = FALSE]
        if (nrow(Xnode) < 2L) return(floor_eps)
        d = c(dist(Xnode))
      } else {
        if (nrow(private$K.XX) < 2L) return(floor_eps)
        d = self$gram_to_dist_vec(private$K.XX)
      }
      d = d[d != 0]
      if (length(d) == 0L) return(floor_eps)
      max(as.numeric(quantile(d, probs = self$probs)), floor_eps)
    },
    
    gram_to_dist_vec = function(K) {
      diagK = diag(K)
      D2 = outer(diagK, diagK, "+") - 2 * K
      sqrt(pmax(D2[upper.tri(D2)], 0))
    },
    
    lrnode.make = function(w0_mupmdiff) {
      splits = as.numeric(private$K.XX %*% w0_mupmdiff$mupmdiff + w0_mupmdiff$w0)
      list(private$X[splits < 0, , drop = FALSE], private$X[splits >= 0, , drop = FALSE], splits)
    },
    
    lr.compute = function(splits) {
      subdata = self$traindata[private$subsetX, ]
      Y = Surv(subdata[[self$time]], subdata[[self$censor]] == 1)
      survdiff(Y ~ (splits < 0))[[5]]
    },
    
    KMcompute = function(node) {
      datasubset = self$traindata[strtoi(rownames(node$data)), ]
      Y = Surv(datasubset[[self$time]], datasubset[[self$censor]] == 1)
      survfit(Y ~ 1)
    },
    
    pureprop.compute = function(node) {
      subrows = strtoi(rownames(node$data))
      subtable = table(self$poms[subrows, subrows])
      if (is.na(subtable["1"]) && is.na(subtable["-1"])) NA
      else if (is.na(subtable["-1"])) 1
      else subtable["1"] / (subtable["1"] + subtable["-1"])
    },
    
    pruningstat = function(node) {
      GTh = sum(node$Get("lrstat", filterFun = isNotLeaf))
      Sh = node$totalCount - node$leafCount
      GTh / Sh
    },
    
    # PREDICTION -----------------------------------------------------------------
    predicttime = function(testdata, trainedtree) {
      testX = self$scale_new(testdata[, self$covariates, drop = FALSE])
      predicted = rep(NA_real_, nrow(testX))
      for (i in seq_len(nrow(testX))) {
        private$testx = testX[i, ]
        self$predrec(trainedtree)
        predicted[i] = private$predtesttime
      }
      predicted
    },
    
    predrec = function(node) {
      if (isLeaf(node)) {
        km = node$KMest
        kmmed = summary(km)$table["median"][[1]]
        private$predtesttime = if (is.na(kmmed)) mean(self$traindata[rownames(node$data), self$time]) else kmmed
      } else {
        split = sum(node$opt_w0_mupmdiff$mupmdiff * self$K(node$data, private$testx, node$sel)) + node$opt_w0_mupmdiff$w0
        if (split < 0) self$predrec(node$children[[1]]) else self$predrec(node$children[[2]])
      }
    },
    
    # concordance as in dipole_tree.R (pairs in different leaves only), vectorized
    cindex = function(actualtime, predictedtime, censor) {
      N = length(actualtime)
      al = outer(actualtime, actualtime, "<")
      pl = outer(predictedtime, predictedtime, "<")
      ns = outer(predictedtime, predictedtime, "!=")
      w = matrix(censor, N, N)
      sum(w * (al & pl & ns)) / sum(w * (al & ns))
    },
    
    # CRITERIA -------------------------------------------------------------------
    ridgedipolarcriterion = function(betapm, K.XX, mupmdiff, w0) {
      f = as.numeric(K.XX %*% mupmdiff + w0)
      ww = as.numeric(t(mupmdiff) %*% K.XX %*% mupmdiff)
      Psi = sum(betapm * c(pmax(0, self$epsilon - f), pmax(0, self$epsilon + f)))
      0.5 * ww + self$kappa * Psi
    },
    
    dipolarcriterion = function(betapm, X, w, w0) {
      f = as.numeric(X %*% w + w0)
      Psi = sum(betapm * c(pmax(0, self$epsilon - f), pmax(0, self$epsilon + f)))
      0.5 * sum(w * w) + self$kappa * Psi
    },
    
    # PAIR WEIGHTS ---------------------------------------------------------------
    # Install a symmetric n x n matrix of nonnegative pair weights alpha_jk over the
    # training rows (rows in the order of traindata); each node uses its submatrix
    # and only the upper triangle is read. NULL restores unit weights. Used by
    # dipole subsampling (ensemble paper) and by proximity weights (companion paper).
    set_pair_weights = function(alpha = NULL) {
      if (!is.null(alpha)) {
        n = nrow(self$traindata)
        if (!is.matrix(alpha) || nrow(alpha) != n || ncol(alpha) != n) stop("alpha must be an n x n matrix over the training rows")
        if (any(alpha < 0)) stop("pair weights must be nonnegative")
      }
      self$pair_weights = alpha
      invisible(self)
    },
    
    # LEAF ROUTING ----------------------------------------------------------------
    # Leaf reached by each row of Xnew (matrix with the tree's covariate columns) in
    # a fitted tree; returns a character vector of leaf names.
    # apply the tree's standardization (if any) to a matrix of new covariate values
    scale_new = function(Xnew) {
      Xnew = as.matrix(Xnew)
      if (is.null(self$standardize)) Xnew else standardize_apply(Xnew, self$standardize)
    },
    
    route_leaves = function(tree, Xnew) {
      Xnew = self$scale_new(Xnew)
      leaf = rep(NA_character_, nrow(Xnew))
      recur = function(node, rows) {
        if (length(rows) == 0) return(invisible(NULL))
        if (isLeaf(node)) { leaf[rows] <<- node$name; return(invisible(NULL)) }
        Kc = self$K.cross(node$data, Xnew[rows, , drop = FALSE], node$sel)
        split = as.numeric(t(Kc) %*% node$opt_w0_mupmdiff$mupmdiff + node$opt_w0_mupmdiff$w0)
        recur(node$children[[1]], rows[split < 0])
        recur(node$children[[2]], rows[split >= 0])
      }
      recur(tree, seq_len(nrow(Xnew)))
      leaf
    }
  ),
  
  private = list(
    sel = NULL,   # current node's covariate subset (column indices), NULL = all
    # restrict a kernel index set to the columns in sel (NULL = no restriction)
    sub_index = function(idx, sel) if (is.null(sel)) idx else intersect(idx, sel),
    # the discrete kernel terms between the rows of X and the rows of Z (nrow(X) x nrow(Z));
    # 0 when no discrete index set is in use
    disc_cross = function(X, Z, sel = NULL) {
      X = as.matrix(X); Z = as.matrix(Z)
      out = matrix(0, nrow(X), nrow(Z))
      oi = private$sub_index(self$overlapcovariates_index, sel)
      ai = private$sub_index(self$aacovariates_index, sel)
      ri = private$sub_index(self$ordcovariates_index, sel)
      if (length(oi) && self$overlapweight > 0) {
        S = matrix(0, nrow(X), nrow(Z))
        for (j in oi) S = S + outer(X[, j], Z[, j], "==")
        out = out + self$overlapweight * S / length(oi)
      }
      if (length(ai) && self$aaweight > 0) {
        P = matrix(1, nrow(X), nrow(Z)); lam = self$aa_lambda
        for (j in ai) { cj = self$aa_levels[j]; P = P * ifelse(outer(X[, j], Z[, j], "=="), 1 - lam, lam / (cj - 1)) }
        out = out + self$aaweight * P
      }
      if (length(ri) && self$ordweight > 0) {
        P = matrix(1, nrow(X), nrow(Z)); lam = self$ord_lambda
        for (j in ri) P = P * lam^abs(outer(X[, j], Z[, j], "-"))
        out = out + self$ordweight * P
      }
      out
    },
    
    X = NULL,
    subsetX = integer(),
    K.XX = matrix(NA_real_),
    KK = NULL,          # stacked kernel for libsvm's precomputed interface
    subpoms = matrix(NA_real_),
    alpha = NULL,
    D = NA_integer_, N = NA_integer_, N2 = NA_integer_,
    smallestweightpure = NA_real_,
    smallestweightmixed = NA_real_,
    testx = numeric(),
    predtesttime = NA_real_,
    osqp_model = NULL,  # OSQP model for the current node (factorization and iterate reused across solves)
    
    # ORIENTATION STEP -----------------------------------------------------------
    # Vectorized; identical to the double loop of dipole_tree.R for unit weights,
    # including the tie rule (> 0). With pair weights alpha, each dipole's
    # contribution is multiplied by alpha[j, k].
    betapm = function(Zv_kernelized) {
      N = private$N
      Zv = as.numeric(Zv_kernelized)
      phip = numeric(N); phim = numeric(N)
      ut = upper.tri(private$subpoms)
      accum = function(idx, w) {   # sum of w over equal indices, as a length-N vector
        out = numeric(N)
        if (length(idx)) { s = tapply(w, idx, sum); out[as.integer(names(s))] = s }
        out
      }
      pp = which(private$subpoms == 1 & ut, arr.ind = TRUE)
      if (nrow(pp) > 0) {
        i = pp[, 1]; j = pp[, 2]
        w = private$smallestweightpure * (if (is.null(private$alpha)) rep(1, nrow(pp)) else private$alpha[pp])
        pos = (Zv[i] + Zv[j]) > 0
        phip = phip + accum(i[pos], w[pos]) + accum(j[pos], w[pos])
        phim = phim + accum(i[!pos], w[!pos]) + accum(j[!pos], w[!pos])
      }
      mp = which(private$subpoms == -1 & ut, arr.ind = TRUE)
      if (nrow(mp) > 0) {
        i = mp[, 1]; j = mp[, 2]
        w = private$smallestweightmixed * (if (is.null(private$alpha)) rep(1, nrow(mp)) else private$alpha[mp])
        pos = (Zv[i] - Zv[j]) > 0
        phip = phip + accum(i[pos], w[pos]) + accum(j[!pos], w[!pos])
        phim = phim + accum(j[pos], w[pos]) + accum(i[!pos], w[!pos])
      }
      list(Zv_kernelized, c(phip, phim))
    },
    
    # QP SOLVE FOR A FIXED ORIENTATION ---------------------------------------------
    # Returns list(mupmdiff, w0, mupm, dual), all in the paper's scale (margin
    # epsilon, weight kappa).
    solvedual = function(betapm) {
      N = private$N; N2 = private$N2; eps = self$epsilon
      self$n_solves = self$n_solves + 1L
      
      if (self$solver == "osqp") {
        private$osqp_model$Update(u = c(0, self$kappa * betapm))
        res = private$osqp_model$Solve()
        mupm = res$x
        mupmdiff = mupm[1:N] - mupm[(N + 1):N2]
        dual = -res$info$obj_val
        if (!identical(res$info$status, "solved")) self$n_osqp_unsolved = self$n_osqp_unsolved + 1L
        ## v6: OSQP reports no objective when it stops at max_iter; evaluate the dual objective at its last iterate
        if (anyNA(mupm)) return(list(mupmdiff = rep(0, N), w0 = 0, mupm = rep(0, N2), dual = NA_real_, failed = TRUE))   # osqp >= 1.0 returns no iterate
        if (length(dual) != 1L || !is.finite(dual)) dual = eps * sum(mupm) - 0.5 * as.numeric(t(mupmdiff) %*% private$K.XX %*% mupmdiff)
        return(list(mupmdiff = mupmdiff, w0 = res$y[1], mupm = mupm, dual = dual))
      }
      
      # degenerate orientation: all beta+ or all beta- zero forces mu = 0
      if (all(betapm[1:N] <= 0) || all(betapm[(N + 1):N2] <= 0)) {
        return(list(mupmdiff = rep(0, N), w0 = 0, mupm = rep(0, N2), dual = 0))
      }
      
      # libsvm via WeightSVM: weighted C-SVC on the stacked data, margin 1,
      # cost kappa/eps; rescale back with mu = eps*alpha, w0 = -eps*rho.
      yy = c(rep(1, N), rep(-1, N))
      res = suppressWarnings(
        wsvm(x = private$KK, y = as.factor(yy), weight = betapm, type = "C-classification",
             kernel = "precomputed", cost = self$kappa / eps, tolerance = self$svmtol, scale = FALSE, fitted = FALSE)
      )
      nz = which(betapm > 0)                 # libsvm drops zero-weight rows; res$index is relative to the rest
      svmpm = rep(0, N2); svmpm[nz[res$index]] = res$coefs
      sgn = if (res$levels[res$labels[1]] == "1") 1 else -1
      mupm = sgn * eps * yy * svmpm
      mupmdiff = mupm[1:N] - mupm[(N + 1):N2]
      list(mupmdiff = mupmdiff, w0 = -sgn * eps * res$rho, mupm = mupm,
           dual = eps * sum(mupm) - 0.5 * as.numeric(t(mupmdiff) %*% private$K.XX %*% mupmdiff))
    },
    
    # START SELECTION --------------------------------------------------------------
    # Candidate univariate hyperplanes for the node, each returned as its Zv.
    candidates = function() {
      X = as.matrix(private$X)
      eligible = if (is.null(private$sel)) seq_len(private$D) else private$sel
      if (self$init == "continuous") {
        nlev = apply(X[, eligible, drop = FALSE], 2, function(col) length(unique(col)))
        if (any(nlev > 2)) eligible = eligible[nlev > 2]
      }
      nsearch = min(self$ncovariatestosearch, length(eligible))
      cov = if (length(eligible) == 1) eligible else sample(eligible, size = nsearch, replace = FALSE)
      Zvs = list()
      for (j in cov) {
        w0s = -quantile(X[, j], probs = c(.25, .5, .75))
        for (q in 1:3) Zvs[[length(Zvs) + 1]] = X[, j] + w0s[[q]]
      }
      ## v7: with quad_starts = TRUE, univariate quadratic (centred square) and product cuts are
      ## added to the pool; only their orientation is used, so any function of x is a valid start.
      if (isTRUE(self$quad_starts)) {
        Xs = scale(X[, cov, drop = FALSE]); Xs[!is.finite(Xs)] = 0; m = ncol(Xs)
        for (a in seq_len(m)) for (b in a:m) {
          z = Xs[, a] * Xs[, b]
          if (length(unique(z)) < 3L) next
          for (q0 in quantile(z, c(.25, .5, .75))) Zvs[[length(Zvs) + 1]] = z - q0
        }
      }
      if (self$init == "random" && length(Zvs) > self$ninit) {
        Zvs = Zvs[sample(length(Zvs), self$ninit)]
      }
      if (self$init == "logrank" && length(Zvs) > self$ninit) {
        sub = self$traindata[private$subsetX, ]
        Y = Surv(sub[[self$time]], sub[[self$censor]] == 1)
        score = sapply(Zvs, function(Zv) {
          g = Zv < 0
          if (all(g) || !any(g)) return(-Inf)
          tryCatch(survdiff(Y ~ g)[[5]], error = function(e) -Inf)
        })
        keep = order(score, decreasing = TRUE)[seq_len(self$ninit)]
        keep = keep[is.finite(score[keep])]
        if (length(keep) == 0) keep = seq_len(min(self$ninit, length(Zvs)))
        Zvs = Zvs[keep]
      }
      Zvs
    },
    
    # REORIENTATION ALGORITHM ------------------------------------------------------
    optimizer = function() {
      N = private$N; N2 = private$N2
      
      if (self$solver == "osqp") {
        settings = osqpSettings(verbose = FALSE, max_iter = 10000L, eps_abs = 1e-6, eps_rel = 1e-6, adaptive_rho_interval = 25)
        q = -rep(self$epsilon, N2)
        P = Matrix::Matrix(kronecker(matrix(c(1, -1, -1, 1), 2, 2), private$K.XX), sparse = TRUE)
        A = Matrix::Matrix(rbind(t(rep(c(1, -1), c(N, N))), diag(N2)), sparse = TRUE)
        private$osqp_model = osqp(P = P, q = q, A = A, l = c(0, rep(0, N2)), u = NULL, pars = settings)
      } else {
        KK = kronecker(matrix(1, 2, 2), private$K.XX)
        KK[KK == 0] = .Machine$double.xmin  # libsvm drops exact zeros from its sparse rows
        private$KK = KK
      }
      
      # Objective tracked by the loop: the published OSQP pipeline uses the dual
      # objective returned by the solver; the other solvers use the primal ridge
      # criterion at the returned point (the two agree to solver tolerance).
      objval = function(sol, betapm) if (self$solver == "osqp") sol$dual else self$ridgedipolarcriterion(betapm, private$K.XX, sol$mupmdiff, sol$w0)
      
      # initial candidates, cold start each; keep the best after one solve
      Zvs = private$candidates()
      self$ncandidates = length(Zvs)
      best = NULL; bestval = Inf
      for (Zv in Zvs) {
        betapm = private$betapm(Zv)[[2]]
        sol = private$solvedual(betapm)
        if (isTRUE(sol$failed)) next                       # v6: a failed OSQP solve is skipped
        val = objval(sol, betapm)
        if (val < bestval) { bestval = val; best = sol }
      }
      if (is.null(best)) { self$last_reorient = 0L; self$n_splits = self$n_splits + 1L; return(list(w0 = 0, mupmdiff = rep(0, N))) }   # every candidate failed: no split
      mupmdiff = best$mupmdiff; w0 = best$w0
      
      # reorientation loop
      dualsol = bestval
      dualsol.old = dualsol; dualsol.min = dualsol; mupmdiff.min = mupmdiff; w0.min = w0
      i = 0L
      repeat {
        Zv = private$K.XX %*% mupmdiff + w0
        betapm = private$betapm(Zv)[[2]]
        if (self$solver != "osqp") psi_cur = self$ridgedipolarcriterion(betapm, private$K.XX, mupmdiff, w0)
        sol = private$solvedual(betapm)
        if (isTRUE(sol$failed)) break                      # v6: stop at the current split if OSQP fails
        dualsol = objval(sol, betapm)
        ## v6 acceptance rule (Proposition 1(i)): with an inexact solver, a step that would
        ## increase the criterion it minimizes is rejected and the loop stops at the current split.
        if (self$solver != "osqp" && dualsol > psi_cur) { self$n_rejected = self$n_rejected + 1L; break }
        mupmdiff = sol$mupmdiff; w0 = sol$w0
        if (dualsol < dualsol.min) { dualsol.min = dualsol; mupmdiff.min = mupmdiff; w0.min = w0 }
        i = i + 1L
        if (abs(dualsol - dualsol.old) < max(self$tolerance * dualsol, 0.1 * self$tolerance)) break
        if (i >= self$max_reorient) break
        dualsol.old = dualsol
      }
      self$last_reorient = i; self$n_splits = self$n_splits + 1L
      list(w0 = w0.min, mupmdiff = mupmdiff.min)
    }
  )
)
