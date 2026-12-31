# Use a fresh R session, cwd=engine. No data loading or job runner.
for (name13 in c("core","criteria","engine","basis"))
  source(file.path("kernel",paste0(name13,".R")))
load_joint_cpp("kernel/joint.cpp", TRUE)
Rcpp::sourceCpp("kernel/block.cpp")
Rcpp::sourceCpp("kernel/slope.cpp")
source("direction.R")
source("guard.R")
source("journal.R")
source("adapter.R")
# Bind checkpoints to the exact source release used by this session.
source_files13 <- c("load.R","adapter.R","guard.R","journal.R","direction.R",
                    sort(list.files("kernel",pattern="[.](R|cpp|h)$",full.names=TRUE)))
source_id13 <- hash13(as.character(tools::sha256sum(source_files13)))
