## get_data.R -- writes the two public data sets in the layout the scripts read (event, time, num_*, fac_*)
##   cd data && Rscript get_data.R
data("GBSG2", package = "TH.data")
write.csv(with(GBSG2, data.frame(event = cens, time = time, num_age = age, num_tsize = tsize, num_pnodes = pnodes,
  num_progrec = progrec, num_estrec = estrec, fac_horTh = as.character(horTh), fac_menostat = as.character(menostat),
  fac_tgrade = as.character(tgrade))), "gbsg2.csv", row.names = FALSE)
m = survival::mgus
write.csv(data.frame(event = as.numeric(m$death), time = as.numeric(m$futime), num_age = as.numeric(m$age), num_hgb = as.numeric(m$hgb),
  num_mspike = as.numeric(m$mspike), fac_sex = as.character(m$sex)), "mgus.csv", row.names = FALSE)
cat("written gbsg2.csv (", nrow(GBSG2), " patients) and mgus.csv (", nrow(m), " patients)\n", sep = "")
