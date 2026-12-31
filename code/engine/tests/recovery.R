# Three independent R processes, one temporary private directory.
options(rcpp.cache.dir=Sys.getenv("R13_CACHE",tempdir()))
source("load.R");source("tests/fixture.R")
argv <- commandArgs(TRUE); step <- argv[1]; root <- argv[2]
stopifnot(length(argv)==2L,step%in%c("prepare","finish","retry"),dir.exists(root))
j <- file.path(root,"original")
d <- make_fixture()
bound <- function(dir=j,x=d,id="fixture:01")do.call(bind13,c(x,list(journal=dir,path_id=id)))
b <- bound()
if(step=="prepare") {
  z <- b$prepare()
  stopifnot(z$status=="prepared",z$total_gem_E==37L,z$pre_post$eligible,
    z$pre_post$gic_eligible,!file.exists(file.path(j,"post")))
  cat("PASS process 1: committed pre, E=37, no post claim\n")
} else {
  z <- b$three()
  stopifnot(z$best$eligible,z$best$gic_eligible,z$total_gem_E==45L,z$status=="replaced",
    z$added_gem_E==if(step=="finish")8L else 0L,
    z$post$new_scan==(step=="finish"),z$post$cache_hit==(step=="retry"),
    abs(b$score(z$best$p)-z$best$F)<1e-7, b$three()$added_gem_E==0L)
  if(step=="finish") {
    control <- do.call(bind13,d)$three()
    stopifnot(control$total_gem_E==45L,z$selected_E==control$selected_E,
              z$selected==control$selected,abs(z$best$fit$GIC-control$best$fit$GIC)<1e-7,
              abs(z$best$F-control$best$F)<1e-7,
              isTRUE(all.equal(data_params13(z$best$p),data_params13(control$best$p),
                         tolerance=1e-10)))
    cat("PASS process 2: recovered pre, E=8, uninterrupted F, GIC, parameters and E match\n")
  } else {
    cat("PASS process 3: recovered post, E=0, no scan, total logical E=45\n")
    refused <- function(x)isTRUE(tryCatch({force(x);FALSE},error=function(e)TRUE))
    other <- d;other$ctl$rho_lambda <- 1
    stopifnot(refused(bound(id="fixture:02")),refused(bound(x=other)))
    other <- d;other$dat$full_data$Y[1] <- other$dat$full_data$Y[1]+.001
    stopifnot(refused(bound(x=other)))
    for(nm in c("busy","corrupt","wrong_stage","lost_pre")) {
      dir <- file.path(root,nm)
      stopifnot(dir.create(dir))
      for(stage in c("owner","pre","post")) {
        if(nm=="lost_pre" && stage=="pre")next
        stopifnot(dir.create(file.path(dir,stage)))
        if(nm=="busy" && stage=="post")next
        from <- if(nm=="wrong_stage" && stage=="post")"pre" else stage
        f <- file.path(dir,stage,"committed.rds")
        stopifnot(file.copy(file.path(j,from,"committed.rds"),f))
        if(nm=="corrupt" && stage=="post") {
           obj <- readRDS(f)
           obj$payload[50] <- as.raw((as.integer(obj$payload[50])+1)%%256)
           saveRDS(obj,f)
        }
      }
      w <- bound(dir)
      stopifnot(refused(w$three()),environment(w$three)$count$n==0L)
      if(nm!="lost_pre")stopifnot(isTRUE(w$prepare()$best$eligible))
    }
    cat("PASS changed ID, controls, data, busy, corrupt, stage swap and missing pre blocked\n")
  }
}
