## build_signature_data.R -- clinical data + Oncotype DX (16 cancer genes) and PAM50 expression from the
## public METABRIC Illumina microarray file (cBioPortal datahub, brca_metabric/data_mrna_illumina_microarray.txt)
## Gene lists fixed in advance from the published assays; no outcome-based selection.
source("metabric_prep.R")
ONCOTYPE = c("MKI67", "AURKA", "BIRC5", "CCNB1", "MYBL2",          # proliferation
             "MMP11", "CTSV",                                     # invasion (CTSL2 = CTSV)
             "ERBB2", "GRB7",                                     # HER2
             "ESR1", "PGR", "BCL2", "SCUBE2",                      # estrogen
             "GSTM1", "CD68", "BAG1")                              # other
PAM50 = c("ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1", "CDC20", "CDC6", "CDH3", "CENPF",
          "CEP55", "CXXC5", "EGFR", "ERBB2", "ESR1", "EXO1", "FGFR4", "FOXA1", "FOXC1", "GPR160", "GRB7", "KIF2C",
          "KRT14", "KRT17", "KRT5", "MAPT", "MDM2", "MELK", "MIA", "MKI67", "MLPH", "MMP11", "MYBL2", "MYC", "NAT1",
          "NDC80", "NUF2", "ORC6", "PGR", "PHGDH", "PTTG1", "RRM2", "SFRP1", "SLC39A6", "TMEM45B", "TYMS", "UBE2C", "UBE2T")
ALIAS = c(CTSV = "CTSL2", NDC80 = "KNTC2", NUF2 = "CDCA1", ORC6 = "ORC6L")
want = unique(c(ONCOTYPE, PAM50))

args = commandArgs(trailingOnly = TRUE); mrna_path = if (length(args)) args[1] else "../data/metabric/data_mrna_illumina_microarray.txt"
hdr = strsplit(readLines(mrna_path, n = 1), "\t")[[1]]
## read only the rows we need: Hugo symbol in column 1
con = file(mrna_path, "r"); invisible(readLines(con, n = 1)); keep = list()
repeat { L = readLines(con, n = 5000); if (!length(L)) break
  sym = sub("\t.*", "", L); hit = sym %in% c(want, ALIAS); if (any(hit)) keep = c(keep, L[hit]) }
close(con)
M = do.call(rbind, strsplit(unlist(keep), "\t")); colnames(M) = hdr
sym = M[, "Hugo_Symbol"]; sym[sym %in% ALIAS] = names(ALIAS)[match(sym[sym %in% ALIAS], ALIAS)]
X = suppressWarnings(apply(M[, -(1:2), drop = FALSE], 2, as.numeric)); if (is.null(dim(X))) X = matrix(X, nrow = 1)
rownames(X) = sym
## duplicated symbols (several probes): keep the row with the largest variance
v = apply(X, 1, var, na.rm = TRUE); o = order(rownames(X), -v); X = X[o, , drop = FALSE]; X = X[!duplicated(rownames(X)), , drop = FALSE]
missing = setdiff(want, rownames(X)); cat("genes found:", nrow(X), "of", length(want), if (length(missing)) paste("| missing:", paste(missing, collapse = ", ")), "\n")

raw = as.data.frame(readRDS("../data/all_dataset.rds"))
old_genes = names(raw)[sapply(raw, is.numeric) & !(names(raw) %in% MB_NOT_GENE)]
## ALIGNMENT FIX. In all_dataset.rds the clinical rows are in sorted patient order
## while Sample_ID and the gene columns are in the expression file's column order:
## the two blocks were bound side by side without matching IDs. Recover each clinical row's true ID from
## the public clinical files (age + OS months, then age + NPI for the 5 ties), and fix both data sets.
rd = function(f) { L = suppressWarnings(readLines(f)); L = L[!grepl("^#", L)]; read.delim(text = L, check.names = FALSE, stringsAsFactors = FALSE) }
pdir = dirname(mrna_path)
pub = merge(rd(file.path(pdir, "data_clinical_patient.txt")), rd(file.path(pdir, "data_clinical_sample.txt")), by = "PATIENT_ID")
mm = match(paste(round(raw$AGE_AT_DIAGNOSIS, 2), round(raw$OS_MONTHS, 2)), paste(round(pub$AGE_AT_DIAGNOSIS, 2), round(pub$OS_MONTHS, 2)))
un = which(is.na(mm))
mm[un] = match(paste(round(raw$AGE_AT_DIAGNOSIS[un], 2), round(raw$NPI[un], 3)), paste(round(pub$AGE_AT_DIAGNOSIS, 2), round(pub$NPI, 3)))
stopifnot(!anyNA(mm), !anyDuplicated(mm), all(raw$ER_STATUS == pub$ER_STATUS[mm]), all(abs(raw$NPI - pub$NPI[mm]) < 1e-6 | is.na(pub$NPI[mm])), mean(is.na(pub$NPI[mm])) < 0.01)
true_id = pub$PATIENT_ID[mm]
cat("clinical rows re-keyed to their true patient IDs; rows whose Sample_ID was already right:", sum(true_id == raw$Sample_ID), "\n")
## corrected 177-gene file: genes keyed by Sample_ID, clinical data by the true ID
clin = raw[, setdiff(names(raw), old_genes)]; clin$Sample_ID = true_id
gold = raw[, c("Sample_ID", old_genes)]
fixed177 = merge(clin, gold, by = "Sample_ID", sort = FALSE)
saveRDS(fixed177, "../data/all_dataset_fixed.rds"); cat("written data/all_dataset_fixed.rds:", nrow(fixed177), "patients,", length(old_genes), "genes\n")
base = clin
ids = base$Sample_ID; m = match(ids, colnames(X)); cat("patients in the clinical data:", length(ids), "| matched in expression file:", sum(!is.na(m)), "\n")
G = t(X[, m[!is.na(m)], drop = FALSE]); G = as.data.frame(G); names(G) = rownames(X)
nas = colSums(is.na(G)); if (any(nas > 0)) cat("genes with NA:", paste(names(nas)[nas > 0], nas[nas > 0], collapse = ", "), "\n")
out = cbind(base[!is.na(m), , drop = FALSE], G); rownames(out) = NULL
out = out[complete.cases(out[, names(G)]), ]
attr(out, "gene_sets") = list(oncotype16 = intersect(ONCOTYPE, names(G)), pam50 = intersect(PAM50, names(G)))
saveRDS(out, "../data/signature_dataset.rds")
cat("written data/signature_dataset.rds:", nrow(out), "patients,", ncol(G), "genes,", ncol(base), "non-gene columns\n")
print(round(sapply(G[, c("MKI67", "AURKA", "ESR1", "ERBB2")], range), 2))
