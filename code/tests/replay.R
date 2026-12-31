# Read the archived references only AFTER fitting and prediction.
source("pjm.R")
runs <- list()
for (coding in c("original","sumdiff")) for (id in c(603,671)) {
  name <- paste(id,coding,sep="-")
  cat("Comparing",name,"\n")
  branches <- if (coding=="original") c("S","P") else "P"
  runs[[name]] <- pjm$compare(pjm$simulate(id,coding), branches=branches)
}
actual <- do.call(rbind,lapply(runs,function(z) z$summary))
ref <- read.csv("reference/search.csv",stringsAsFactors=FALSE)
stopifnot(identical(names(actual),names(ref)),nrow(actual)==12L)
for (col in c("id","coding","method","start","status","E","H_sign","D_class"))
  if (!all(actual[[col]]==ref[[col]])) stop("Mismatch in ",col)
for (col in c("F","trial_dQ","KL","trial_dF","axis_deg","H_iMSE","regret")) {
  a <- actual[[col]]
  b <- ref[[col]]
  stopifnot(identical(is.na(a),is.na(b)))
  gap <- max(abs(a-b),na.rm=TRUE)
  cat(sprintf("%-12s  max absolute error %.3g\n",col,gap))
  if (!is.finite(gap) || gap>if (col=="axis_deg") 1e-4 else 1e-6)
    stop("Tolerance exceeded in ",col)
}
cat("PASS  12 paired strategy rows across the two codings\n")

