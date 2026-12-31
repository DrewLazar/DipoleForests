## metabric_prep.R -- METABRIC (clinical covariates and gene expression) for the forests and the Cox models
## VITAL_STATUS is the outcome and is used only to define disease-specific survival. Endpoints:
##   "os"   overall survival (OS_MONTHS, OS_STATUS)
##   "dss"  disease-specific survival: event = VITAL_STATUS "Died of Disease", other deaths are censored
## Nodes and TMB are very right-skewed and enter as log(1 + x).

MB_CONT    = c("AGE_AT_DIAGNOSIS", "LYMPH_NODES_EXAMINED_POSITIVE", "TMB_NONSYNONYMOUS", "NPI", "mrna1", "mrna2", "mrna3")
MB_LOG     = c("LYMPH_NODES_EXAMINED_POSITIVE", "TMB_NONSYNONYMOUS")
MB_BINARY  = c("LATERALITY", "CHEMOTHERAPY", "ER_STATUS", "PR_STATUS", "HORMONE_THERAPY", "BREAST_SURGERY",
               "HER2_STATUS", "INFERRED_MENOPAUSAL_STATE", "RADIO_THERAPY")
MB_NOMINAL = c("INTCLUST", "COHORT", "CLAUDIN_SUBTYPE", "THREEGENE")
MB_ORDINAL = list(GRADE = c("1", "2", "3"), TUMOR_STAGE = c("0", "1", "2", "3", "4"), HER2_SNP6 = c("LOSS", "NEUTRAL", "GAIN"))
MB_DROPPED = c(VITAL_STATUS = "the outcome itself (used only to define the dss endpoint)",
               ER_IHC = "duplicate of ER_STATUS", CANCER_TYPE_DETAILED = "duplicate of HISTOLOGICAL_SUBTYPE",
               ONCOTREE_CODE = "duplicate of HISTOLOGICAL_SUBTYPE")

## ---------------------------------------------------------------------------------------------
## Full gene version: all_dataset.rds (clinical + 177 gene expression columns)
##   g = metabric_genes_data("../data/all_dataset.rds", endpoint = "os", genes = TRUE)
## Clinical covariates as above without the metagenes (4 continuous + 11 binary + 4 nominal + GRADE
## ordinal, factors as codes with the overlap + ordered kernels; this file codes TUMOR_STAGE and
## HER2_SNP6 as two-level factors). With genes = TRUE the 177
## genes enter as their own block: a linear kernel on the standardized genes (the class's
## polynomial term with order 1 and no constant), weighted so the gene block as a whole carries
## gene_ratio times the weight of the clinical linear block (gene_ratio = 1: equal footing).
MB_NOT_GENE = c("OS_MONTHS", "OS_STATUS", "AGE_AT_DIAGNOSIS", "LYMPH_NODES_EXAMINED_POSITIVE", "NPI", "TUMOR_SIZE",
                "TMB_NONSYNONYMOUS", "mrna1", "mrna2", "mrna3")
metabric_genes_data = function(path = "../data/all_dataset.rds", endpoint = c("os", "dss"), genes = TRUE, gene_ratio = 1,
                               gaussweight = 0.35, linearweight = 0.65, discweight = 1, ord_lambda = 0.5, verbose = TRUE) {
  endpoint = match.arg(endpoint)
  raw = as.data.frame(readRDS(path))
  for (v in names(raw)) if (is.factor(raw[[v]])) raw[[v]] = as.character(raw[[v]])
  ## in this file TUMOR_STAGE is coded Stage2L / Others and HER2_SNP6 NEUTRAL / Others: binary
  ## here (only GRADE stays ordinal); there are no UNDEF rows
  gene_cols = names(raw)[sapply(raw, is.numeric) & !(names(raw) %in% MB_NOT_GENE)]
  cont = setdiff(MB_CONT, c("mrna1", "mrna2", "mrna3"))
  time = raw$OS_MONTHS
  censor = if (endpoint == "os") as.integer(raw$OS_STATUS) else as.integer(raw$VITAL_STATUS == "Died of Disease")
  out = data.frame(time = time, censor = censor)
  for (v in cont) out[[v]] = if (v %in% MB_LOG) log1p(raw[[v]]) else as.numeric(raw[[v]])
  nominal = c(MB_BINARY, MB_NOMINAL, "TUMOR_STAGE", "HER2_SNP6"); ordinal = "GRADE"
  for (v in nominal) { lev = sort(unique(raw[[v]])); out[[v]] = match(raw[[v]], lev) - 1L }
  for (v in ordinal) out[[v]] = match(raw[[v]], MB_ORDINAL[[v]])
  frame = data.frame(time = time, censor = censor, out[, cont])
  for (v in nominal) frame[[v]] = factor(raw[[v]])
  for (v in ordinal) frame[[v]] = factor(raw[[v]], levels = MB_ORDINAL[[v]])
  gnames = character(0)
  if (genes) {
    gnames = make.names(paste0("g_", gene_cols), unique = TRUE)
    for (k in seq_along(gene_cols)) { out[[gnames[k]]] = as.numeric(raw[[gene_cols[k]]]); frame[[gnames[k]]] = out[[gnames[k]]] }
  }
  covariates = c(cont, nominal, ordinal, gnames)
  kernel = list(gauss = cont, linear = cont, poly = gnames, gaussweight = gaussweight, linearweight = linearweight,
                polyweight = if (genes) gene_ratio * linearweight * length(cont) / length(gnames) else 0,
                Ksigma = NULL, Kconstant = 0, Kpoly_order = 1,
                overlap = nominal, overlapweight = discweight, ord = ordinal, ordweight = discweight, ord_lambda = ord_lambda)
  stopifnot(!anyNA(out), !anyNA(frame))
  info = sprintf("METABRIC full, endpoint %s: n = %d, events %d (%.0f%%), clinical %d (%d continuous, %d nominal/binary, %d ordinal)%s",
                 endpoint, nrow(out), sum(censor), 100 * mean(censor), length(cont) + length(nominal) + length(ordinal),
                 length(cont), length(nominal), length(ordinal),
                 if (genes) sprintf(" + %d genes (linear block, weight %.4f, ratio %g)", length(gnames), kernel$polyweight, gene_ratio) else ", no genes")
  if (verbose) cat(info, "\n")
  list(data = out, covariates = covariates, kernel = kernel, frame = frame, info = info, genes = gnames)
}
