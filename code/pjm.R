# Source this file to create one public object, pjm. No fitting or data access
# on load. The original R13.1 sources are under engine/, unchanged.
pjm <- local({
  paths <- vapply(sys.frames(), function(f) {
    if (is.character(f$ofile) && length(f$ofile)==1L) f$ofile else ""
  }, "")
  paths <- paths[nzchar(paths)]
  root <- if (length(paths)) dirname(normalizePath(tail(paths, 1))) else getwd()
  eng <- file.path(root, "engine")
  if (!file.exists(file.path(eng, "adapter.R")))
    stop("Use source('path/to/pjm.R') with the full directory intact.")
  if (!exists("sha256sum", asNamespace("tools"), inherits=FALSE))
    stop("This version requires R with tools::sha256sum (tested on R 4.5.0).")
  for (pkg in c("Rcpp","RcppArmadillo","statmod","splines","parallel"))
    if (!requireNamespace(pkg, quietly=TRUE)) stop("Missing R package: ", pkg)
  here <- environment()
  for (mod in c("core", "criteria", "engine", "basis"))
    sys.source(file.path(eng,"kernel",paste0(mod,".R")), envir=here)
  for (mod in c("direction","guard","journal","adapter"))
    sys.source(file.path(eng,paste0(mod,".R")), envir=here)
  files <- c("load.R","adapter.R","guard.R","journal.R","direction.R",
             file.path("kernel",sort(list.files(file.path(eng,"kernel"),
                                               pattern="[.](R|cpp|h)$"))))
  source_id13 <- hash13(as.character(tools::sha256sum(file.path(eng, files))))

  # Resolve the fixed engine token relative to this source file. Unlike the
  # standalone loader, register native functions in this private environment.
  compiled <- new.env(parent=emptyenv())
  compile_one <- function(file) {
    if (isTRUE(compiled[[file]])) return(invisible(NULL))
    cache <- Sys.getenv("PJM_CACHE", unset=tempdir())
    if (!dir.exists(cache)) dir.create(cache, recursive=TRUE, mode="0700")
    if (!dir.exists(cache)) stop("Cannot create PJM_CACHE.")
    Rcpp::sourceCpp(file, env=here, cacheDir=normalizePath(cache), embeddedR=FALSE)
    compiled[[file]] <- TRUE
    invisible(NULL)
  }
  load_joint_cpp <- function(cpp_file="kernel/joint.cpp", require_information=FALSE) {
    stopifnot(identical(cpp_file, "kernel/joint.cpp"))
    compile_one(file.path(eng, "kernel", "joint.cpp"))
    invisible(TRUE)
  }
  build <- function() {
    load_joint_cpp()
    for (src in c("block.cpp", "slope.cpp")) compile_one(file.path(eng,"kernel",src))
    compile_one(file.path(root,"R","areas.cpp"))
    invisible(TRUE)
  }
  for (mod in c("inputs","simulation","fit","prediction","selection","comparison","inference"))
    sys.source(file.path(root,"R",paste0(mod,".R")), envir=here)
  list(version="0.1.0", build=build, control=control, data=prepare_data,
       simulate=simulate_os, fit=fit, effects=effects, intervals=intervals, compare=compare,
       screen=screen, select=select_model)
})
