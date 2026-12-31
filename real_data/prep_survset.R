## prep_survset.R  --  turn a SurvSet CSV (event, time, num_*, fac_*) into a dipole-forest data set
##
##   ds = prep_survset("../data/gbsg2.csv")
##   ds$data        data frame: time, censor, covariates (complete cases)
##   ds$covariates  covariate names
##   ds$kernel      kernel list for DipoleForest: num_* -> Gaussian (and linear), factor dummies -> linear
##                  weights 0.35 Gaussian / 0.65 linear by default
##   ds$info        one-line summary (n, events, p, dropped columns)
##
## Encoding rules
##   num_x                  kept as x (Gaussian kernel; standardized by the forest)
##   fac_x with 2 levels    one 0/1 column x_<level2> (linear kernel)
##   fac_x with 3..max_levels levels   one 0/1 column per level, x_<level> (linear kernel)
##   fac_x with > max_levels levels    dropped (say so)
##   fac_x when num_x exists           dropped (SurvSet carries ordinal variables twice)
##   constant columns                  dropped
##   factor levels labelled "missing" are treated as NA (SurvSet codes some missing values that way)
##   rows with any NA among the kept columns are dropped
##   event codes other than 0/1 (competing risks) collapsed to any event = 1
##   discrete = "codes": each factor (2..max_levels levels) becomes ONE integer column instead
##     of dummies, and the discrete kernels take them: ordinal factors (named in `ordinal`, or
##     ORDINAL_DEFAULT, e.g. gbsg2 tgrade I < II < III) coded 1..c for the ordered kernel
##     (ord_lambda), the rest coded 0..c-1 for the Aitchison-Aitken kernel (disc_kernel = "aa",
##     aa_lambda) or the overlap kernel ("overlap"); weight discweight. The continuous
##     covariates keep the Gaussian + linear kernels.
##   log_skewed = TRUE: skewed non-negative continuous covariates -> log(1 + x)
##   linear_numeric = TRUE (default): the continuous covariates enter the linear kernel as well
##     as the Gaussian one, so K = 0.35 K_gauss(continuous) + 0.65 x'x(continuous + dummies).
##     FALSE gives the METRON assignment (Gaussian on continuous, linear on dummies only), under
##     which the weights trade continuous against categorical covariates rather than
##     curved against flat splits.
## drop = extra column names to remove (leakage, dates, duplicates); DROP_DEFAULT below has
## the ones known for the shortlist in export_survset.py.

## level order of known ordinal factors (used when discrete = "codes")
ORDINAL_DEFAULT = list(
  gbsg2    = list(tgrade = c("I", "II", "III")),
  colon    = list(differ = c("1", "2", "3")),                                   # well < moderate < poor differentiation
  whas500  = list(year = c("1", "2", "3")),                                     # cohort 1997 < 1999 < 2001
  prostate = list(pf = c("normal activity", "in bed < 50% daytime", "in bed > 50% daytime", "confined to bed"),
                  rx = c("placebo", "0.2 mg estrogen", "1.0 mg estrogen", "5.0 mg estrogen")),
  uis      = list(ivhx = c("1", "2", "3"))                                      # IV drug use: never < previous < recent
)

MISSING_LABELS = c("missing", "Missing", "MISSING", "NA", "")

DROP_DEFAULT = list(
  prostate    = "num_sdate",                                    # date of entry
  flchain     = c("fac_chapter", "num_flc_grp", "fac_sample_yr"),   # cause of death (leakage); flc group = f(kappa, lambda); duplicate year
  framingham  = "fac_month",                                    # month of exam
  retinopathy = "fac_risk",                                     # duplicate of num_risk
  whas500     = "num_week"                                      # week of the year of admission (calendar artifact, smoothHR version)
)

prep_survset = function(path, drop = NULL, max_levels = 6L, gaussweight = 0.35, linearweight = 0.65, linear_numeric = TRUE,
                        log_skewed = FALSE, skew_cut = 1,
                        discrete = c("dummies", "codes"), disc_kernel = c("aa", "overlap"), ordinal = NULL,
                        discweight = 1, aa_lambda = 0.1, ord_lambda = 0.5, verbose = TRUE) {
  discrete = match.arg(discrete); disc_kernel = match.arg(disc_kernel)
  raw = read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  name = sub("\\.csv$", "", basename(path))
  if (is.null(ordinal)) ordinal = ORDINAL_DEFAULT[[tolower(name)]]
  stopifnot(all(c("time", "event") %in% names(raw)))
  drop = unique(c(drop, DROP_DEFAULT[[tolower(name)]], "pid"))
  dropped = intersect(drop, names(raw))
  raw = raw[, setdiff(names(raw), drop), drop = FALSE]
  num = grep("^num_", names(raw), value = TRUE)
  fac = grep("^fac_", names(raw), value = TRUE)
  ## ordinal variables carried twice: keep the numeric copy
  dup = fac[sub("^fac_", "", fac) %in% sub("^num_", "", num)]
  if (length(dup)) { fac = setdiff(fac, dup); dropped = c(dropped, paste0(dup, " (numeric copy kept)")) }

  ## competing-risks sets (follic: 1 = relapse, 2 = death without relapse) are turned into
  ## event-free survival: any event = 1
  if (any(!is.na(raw$event) & !(raw$event %in% c(0, 1)))) {
    dropped = c(dropped, sprintf("event codes %s collapsed to any event = 1", paste(sort(unique(raw$event[raw$event != 0])), collapse = "/")))
    raw$event = as.integer(raw$event != 0)
  }
  out = data.frame(time = raw$time, censor = as.integer(raw$event))
  gauss = character(0); linear = character(0); nominal = character(0); ordered = character(0)
  for (v in num) {
    x = suppressWarnings(as.numeric(raw[[v]])); nm = sub("^num_", "", v)
    if (length(unique(na.omit(x))) < 2) { dropped = c(dropped, paste0(v, " (constant)")); next }
    out[[nm]] = x; gauss = c(gauss, nm)
  }
  for (v in fac) {
    x = raw[[v]]; nm = sub("^fac_", "", v)
    x[as.character(x) %in% MISSING_LABELS] = NA          # SurvSet stores some missing values as a level ("missing")
    lev = sort(unique(na.omit(x)))
    if (length(lev) < 2) { dropped = c(dropped, paste0(v, " (constant)")); next }
    if (length(lev) > max_levels) { dropped = c(dropped, sprintf("%s (%d levels)", v, length(lev))); next }
    if (discrete == "codes") {
      ## one integer column per variable: ordinal variables coded 1..c in the given order
      ## (ordered kernel), the rest 0..c-1 in sorted level order (overlap / Aitchison-Aitken)
      if (!is.null(ordinal[[nm]])) {
        ord = ordinal[[nm]]
        if (!all(lev %in% ord)) stop(sprintf("%s: levels %s missing from the ordinal order", v, paste(setdiff(lev, ord), collapse = ", ")))
        out[[nm]] = match(x, ord); ordered = c(ordered, nm)
      } else {
        out[[nm]] = match(x, lev) - 1L; nominal = c(nominal, nm)
      }
      next
    }
    use = if (length(lev) == 2) lev[2] else lev
    ## level labels can collide once symbols are stripped ("in bed < 50%" / "in bed > 50%"),
    ## so the names are made unique against each other and against existing columns
    cols = make.unique(c(names(out), paste0(nm, "_", gsub("[^A-Za-z0-9]+", "", use))), sep = "_")[-seq_along(names(out))]
    for (k in seq_along(use)) {
      col = cols[k]
      out[[col]] = as.numeric(x == use[k]); out[[col]][is.na(x)] = NA
      linear = c(linear, col)
    }
  }
  n0 = nrow(out)
  out = out[complete.cases(out), ]; rownames(out) = NULL
  ## log_skewed = TRUE: continuous covariates that are non-negative with sample skewness
  ## above skew_cut are replaced by log(1 + x) (same column name; listed in $logged)
  logged = character(0)
  if (log_skewed) for (v in gauss) {
    x = out[[v]]; sk = mean((x - mean(x))^3) / sd(x)^3
    if (min(x) >= 0 && is.finite(sk) && sk > skew_cut) { out[[v]] = log1p(x); logged = c(logged, sprintf("%s (skew %.1f)", v, sk)) }
  }
  covariates = c(gauss, linear, nominal, ordered)
  if (linear_numeric) linear = c(gauss, linear)
  kernel = list(gauss = gauss, linear = linear, poly = character(0),
                gaussweight = if (length(linear)) gaussweight else 1, linearweight = if (length(gauss)) linearweight else 1, polyweight = 0,
                Ksigma = NULL, Kconstant = 1, Kpoly_order = 2)
  if (!length(gauss)) kernel$gaussweight = 0
  if (!length(linear)) kernel$linearweight = 0
  if (discrete == "codes") {
    if (length(nominal)) {
      if (disc_kernel == "aa") kernel = c(kernel, list(aa = nominal, aaweight = discweight, aa_lambda = aa_lambda))
      else kernel = c(kernel, list(overlap = nominal, overlapweight = discweight))
    }
    if (length(ordered)) kernel = c(kernel, list(ord = ordered, ordweight = discweight, ord_lambda = ord_lambda))
  }
  info = sprintf("%s: n = %d (%d rows with NA dropped), events %d (%.0f%%), p = %d (%d Gaussian, %d linear dummies from %d factors)%s",
                 name, nrow(out), n0 - nrow(out), sum(out$censor), 100 * mean(out$censor), length(covariates), length(gauss), length(setdiff(linear, gauss)), length(fac),
                 if (length(dropped)) paste0("; dropped: ", paste(dropped, collapse = ", ")) else "")
  if (length(logged)) info = paste0(info, "; log(1 + x): ", paste(logged, collapse = ", "))
  if (discrete == "codes") info = paste0(info, sprintf("; discrete coded for kernels: %s %s%s", if (disc_kernel == "aa") "Aitchison-Aitken" else "overlap",
                                                      paste(nominal, collapse = ", "), if (length(ordered)) paste0(", ordered ", paste(ordered, collapse = ", ")) else ""))
  if (verbose) cat(info, "\n")
  list(name = name, data = out, covariates = covariates, kernel = kernel, info = info, logged = sub(" .*", "", logged))
}
