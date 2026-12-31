# Four paired strategies at one training ID. Pass 671 for the contrasting case.
source("pjm.R")
args <- commandArgs(trailingOnly=TRUE)
id <- if (length(args)) as.numeric(args[1L]) else 603L
out <- pjm$compare(pjm$simulate(id))
print(out$summary,digits=6,row.names=FALSE)
cat("Counts out of 2,048 baseline profiles\n")
print(out$changes,digits=6,row.names=FALSE)
cat("Three independent prefixes\n")
print(out$fits$P0$prefix)
for (method in c("S1","P1")) {
  fit <- out$fits[[method]]
  if (is.null(fit$trial)) next
  cat(method, "conditional and observed winners, distinct rows only\n")
  tab <- fit$scan[unique(c(fit$trial$leader,fit$trial$idx)),c("ix","angle","lb","KL","gain")]
  names(tab) <- c("trial","angle","delta_Q","KL","delta_F")
  print(tab,digits=6,row.names=FALSE)
}

