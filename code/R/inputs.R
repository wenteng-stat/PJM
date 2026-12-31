# Input contract for the two-arm linear-trajectory implementation.
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
nums <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
scalar <- function(x) nums(x) && length(x)==1L
count_in <- function(x, lo, hi=Inf) scalar(x) && x==trunc(x) && x>=lo && x<=hi
ynames <- function(d) sort(grep("^Y[1-2]$", names(d), value=TRUE))
wpool <- function(d) as.integer(sub("^W","",grep("^W[1-9][0-9]*$",names(d),value=TRUE)))
wn <- function(i) paste0("W",i)
fields <- function(x, required, label) {
  check(is.data.frame(x) && nrow(x)>0L && !anyDuplicated(names(x)),
        paste(label, "must be a nonempty data frame with unique column names."))
  miss <- setdiff(required, names(x))
  if (length(miss)) stop(label, " missing: ", paste(miss,collapse=", "), call.=FALSE)
}
numeric_fields <- function(x, names) {
  bad <- names[!vapply(x[names],nums,TRUE)]
  if (length(bad)) stop("Expected finite numeric columns: ",paste(bad,collapse=", "),call.=FALSE)
}
prepare_data <- function(survival, longitudinal) {
  keys <- c("id","X","surv_time","event","Y1")
  fields(survival,keys,"survival")
  fields(longitudinal,c("id","time","Y"),"longitudinal")
  e <- as.data.frame(survival)
  t <- as.data.frame(longitudinal)
  pool <- wpool(e)
  check(length(pool)>0L && !anyNA(pool), "Use W1, W2, ... for numeric genetic features.")
  use <- c(keys,intersect("Y2",names(e)),wn(pool))
  check(!length(setdiff(names(e),use)) && setequal(names(t),c("id","time","Y")),
        "Supply only the documented input columns. Remove identifiers and unused fields.")
  numeric_fields(e,setdiff(use,"id"))
  numeric_fields(t,c("time","Y"))
  check(!anyNA(e$id) && !anyNA(t$id) && !anyDuplicated(e$id) &&
          (is.character(e$id) || nums(e$id)) && (is.character(t$id) || nums(t$id)) &&
          is.character(e$id)==is.character(t$id) && all(nzchar(as.character(e$id))),
        "IDs must be nonmissing numbers or strings of the same type, unique in survival.")
  idx <- match(t$id,e$id)
  check(!anyNA(idx) && all(tabulate(idx,nbins=nrow(e))>0L),
        "Every ID must appear in both tables.")
  check(setequal(e$X,0:1) && all(e$event %in% 0:1) && sum(e$event)>0 && all(e$surv_time>0),
        "Need both arms (0/1), positive follow-up, binary event and at least one event.")
  check(all(t$time<=e$surv_time[idx]), "A longitudinal measurement is after follow-up.")
  e <- e[use]
  e$id <- seq_len(nrow(e))
  t$id <- idx
  t <- t[order(idx,t$time),c("id","time","Y")]
  rownames(e) <- rownames(t) <- NULL
  list(surv_data=e,full_data=t)
}
validated <- function(data) {
  check(is.list(data) && setequal(names(data),c("surv_data","full_data")) &&
          length(data)==2L,"Pass the training tables from pjm$data() or simulation$data.")
  prepare_data(data$surv_data,data$full_data)
}
control <- function(knots=c(-.75,.75), boundary=c(-3.5,3.5), rho=1, nodes=7L,
                    tol=1e-4, max_iter=500L) {
  check(nums(knots) && nums(boundary) && length(boundary)==2L &&
          all(diff(c(boundary[1],knots,boundary[2]))>0),
        "Boundary and interior knots must be finite and strictly increasing.")
  check(scalar(rho) && rho>=0 && count_in(nodes,2) && scalar(tol) && tol>0 &&
          count_in(max_iter,12,500),"Invalid smoothing, quadrature, tolerance or step limit.")
  list(max_iter=as.integer(max_iter), min_iter_stop=5L, tolerance_est=tol,
       K_lambda=length(knots)+4L,deg_lambda=3L,rho_lambda=rho,n_nodes=as.integer(nodes),
       bnd=as.numeric(boundary), knot_spec="specified",specified_interior_knots=as.numeric(knots),
       penalty_proj_long=0, penalty_proj_surv=0, info_ridge=0)
}
validate_control <- function(x) {
  check(is.list(x) && identical(names(x),names(control())) &&
          identical(x,control(x$specified_interior_knots,x$bnd,x$rho_lambda,
                               x$n_nodes,x$tolerance_est,x$max_iter)),
        "Construct the controls using pjm$control().")
}
resolve <- function(e,L,S) {
  a <- wpool(e)
  list(L=resolve_factor_numbers(L,a),S=resolve_factor_numbers(S,a))
}
link_spec <- function(link) {
  check(is.character(link) && (identical(link,"slope") || identical(link,"value") ||
         identical(link,c("value","slope"))), 'Use "slope", "value" or c("value","slope").')
  make_link_spec(c_fun_default, link,"analytic",function(t)c(0,1))
}
knots_for <- function(ctl) c(rep(ctl$bnd[1],4),ctl$specified_interior_knots,rep(ctl$bnd[2],4))

