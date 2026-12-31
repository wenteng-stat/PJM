# Within a cell, choose a start by penalized observed likelihood F. Compare
# cells only by PS-BIC on one path, or by GIC after unpenalized refitting.
try_fit <- function(...) {
  tryCatch(ordinary(...),error=function(e) list(error=conditionMessage(e)))
}
eligible <- function(z) !is.null(z$f) && scalar(z$F)
best_of <- function(x) {
  ok <- which(vapply(x,eligible,TRUE))
  if (!length(ok)) return(NULL)
  # which.max keeps the first named start on an exact tie.
  ok[which.max(vapply(x[ok],function(z) z$F,0.))]
}
attempts <- function(x,i) {
  do.call(rbind,lapply(names(x),function(k) {
    z <- x[[k]]
    data.frame(cell=i,start=k,eligible=eligible(z),
      F=if (eligible(z)) z$F else NA_real_,
      error=if (is.null(z$error)) "" else z$error)
  }))
}
warm_init <- function(p,ctl) {
  # Rebuild the source curve before transporting it to any new basis.
  p$lambda <- spline_function(p$lambda_coef,ctl$bnd,ctl$specified_interior_knots)
  p
}
support_text <- function(idx) paste(wn(idx), collapse="+")
screen <- function(data,L=NULL,S=NULL,link="slope",ctl=control(tol=.001),
                   grid=expand.grid(lambda_L=c(5,15,40),lambda_S=c(2.5,10,15,40))) {
  d <- validated(data)
  sets <- resolve(d$surv_data,L,S)
  L <- sets$L
  S <- sets$S
  validate_control(ctl)
  link_spec(link)
  fields(grid,c("lambda_L","lambda_S"),"grid")
  grid <- as.data.frame(grid)
  numeric_fields(grid,names(grid))
  check(ncol(grid)==2L && !anyDuplicated(grid) && all(as.matrix(grid)>=0),
        "Use a distinct row per pair of nonnegative directional penalties.")
  n <- nrow(grid)
  run <- function(i,init=NULL) {
    cc <- ctl
    cc$penalty_proj_long <- grid$lambda_L[i]
    cc$penalty_proj_surv <- grid$lambda_S[i]
    try_fit(d,L,S,cc,link,init,mode="PS_BIC")
  }
  # Finish every cold start before transporting an eligible cold solution.
  cold <- lapply(seq_len(n),run)
  ok <- which(vapply(cold,eligible,TRUE))
  rows <- log <- starts <- vector("list",n)
  for (i in seq_len(n)) {
    trials <- list(cold=cold[[i]])
    sources <- setdiff(ok,i)
    from <- NA_integer_
    if (length(sources)) {
      target <- vapply(sources,function(j)
        penalized(cold[[j]]$f,grid$lambda_L[i],grid$lambda_S[i]),0.)
      from <- sources[which.max(target)]
      trials$warm <- run(i,warm_init(data_params13(cold[[from]]$f$params),ctl))
    }
    log[[i]] <- attempts(trials,i)
    winner <- best_of(trials)
    row <- data.frame(cell=i,lambda_L=grid$lambda_L[i],lambda_S=grid$lambda_S[i],
      warm_source=from,chosen=NA_character_,eligible=FALSE,F=NA_real_,logLik=NA_real_,
      PS_BIC=NA_real_,L=NA_character_,S=NA_character_)
    if (length(winner)) {
      z <- trials[[winner]]
      f <- z$f
      p <- data_params13(f$params)
      il <- which(abs(p$proj_long)>1e-4)
      is <- which(abs(p$proj_surv)>1e-4)
      check(scalar(f$PS_BIC) && abs(f$PS_BIC-projection_criterion(f$final_observed_loglik,
              nrow(d$surv_data),length(il),length(is)))<1e-8,"Invalid screening criterion.")
      row$chosen <- names(trials)[winner]
      row$eligible <- TRUE
      row$F <- z$F
      row$logLik <- f$final_observed_loglik
      row$PS_BIC <- f$PS_BIC
      row$L <- support_text(L[il])
      row$S <- support_text(S[is])
      p$proj_long <- normalize_vec(p$proj_long[il])
      p$proj_surv <- normalize_vec(p$proj_surv[is])
      starts[[i]] <- list(L=L[il],S=S[is],p=p)
    }
    rows[[i]] <- row
  }
  path <- do.call(rbind,rows)
  path$delta <- NA_real_
  ix <- which(path$eligible)
  if (length(ix)) {
    path$delta[ix] <- path$PS_BIC[ix]-min(path$PS_BIC[ix])
    ix <- ix[order(path$PS_BIC[ix],path$lambda_L[ix],path$lambda_S[ix])]
    ix <- ix[!duplicated(path[ix,c("L","S")])]
  }
  if (!all(path$eligible)) warning(sum(!path$eligible),
    " screening cells had no eligible endpoint. Inspect $attempts.",call.=FALSE)
  value <- list(binding=hash13(d),link=link,ctl=ctl,grid=path,
        supports=path[ix,,drop=FALSE],attempts=do.call(rbind,log),starts=starts)
  value$key <- hash13(value)
  class(value) <- "pjm_screen"
  value
}

# A shared input data object and quadrature order are required for every GIC
# comparison. Different screening paths can have different associations.
select_model <- function(data, screening, specifications=list(control()), delta=2) {
  d <- validated(data)
  if (inherits(screening,"pjm_screen")) screening <- list(screening)
  check(is.list(screening) && length(screening)>0L &&
          all(vapply(screening,inherits,TRUE,"pjm_screen")), "Expected one or more screening paths.")
  check(is.list(specifications) && length(specifications)>0 && scalar(delta) && delta>=0,
        "Supply a list of control settings and a nonnegative PS-BIC window.")
  for (cc in specifications) validate_control(cc)
  nodes <- vapply(specifications,function(x)x$n_nodes,1L)
  check(length(unique(nodes))==1L,"Compare GIC at common quadrature precision.")
  for (a in screening) {
    value <- unclass(a)
    value$key <- NULL
    check(identical(a$binding,hash13(d)) && identical(a$key,hash13(value)),
          "The screening object was modified or belongs to different data.")
  }
  # Avoid treating two starts for the same specification as two GIC candidates.
  check(!anyDuplicated(vapply(screening,function(x)paste(x$link,collapse="+"),"")) &&
        !anyDuplicated(vapply(specifications,hash13,"")),
        "Use a single screening path per link and distinct refit controls.")
  rows <- log <- fits <- list()
  for (a in screening) {
    for (cell in a$supports$cell[a$supports$delta<=delta]) {
      seed <- a$starts[[cell]]
      for (j in seq_along(specifications)) {
        cc <- specifications[[j]]
        i <- length(rows)+1L
        run <- function(init) try_fit(d,seed$L,seed$S,cc,a$link,init)
        # Exact ties favor the screening start. Keep the F winner even if
        # that start has no valid GIC. Never promote the runner-up to fill it.
        cold <- run(NULL)
        trials <- list(screen=run(warm_init(seed$p,a$ctl)),cold=cold)
        log[[i]] <- attempts(trials,i)
        w <- best_of(trials)
        row <- data.frame(cell=i,source_cell=cell,spec=j,link=paste(a$link,collapse="+"),
          L=support_text(seed$L),S=support_text(seed$S),K=cc$K_lambda,rho=cc$rho_lambda,
          chosen=NA_character_,F=NA_real_,logLik=NA_real_,GIC=NA_real_,reason="no eligible endpoint")
        if (length(w)) {
          z <- trials[[w]]
          x <- compact(z$f,z$F,z$gic,"refit",z$E)
          row$F <- x$F
          row$logLik <- x$logLik
          row$GIC <- x$GIC
          row$chosen <- names(trials)[w]
          row$reason <- if (z$gic) "" else paste("GIC unavailable",paste(x$postfit_errors,collapse=" "))
          fits[[i]] <- x
        }
        rows[[i]] <- row
      }
    }
  }
  check(length(rows)>0L,"No eligible screening supports. Inspect the screening grid.")
  tab <- do.call(rbind,rows)
  idx <- which(is.finite(tab$GIC))
  tab$delta <- NA_real_
  best <- NULL
  fit <- NULL
  if (length(idx)) {
    tab$delta[idx] <- tab$GIC[idx]-min(tab$GIC[idx])
    w <- idx[which.min(tab$GIC[idx])]
    best <- tab[w,,drop=FALSE]
    fit <- fits[[w]]
  }
  if (length(idx)<nrow(tab)) warning(nrow(tab)-length(idx),
    " GIC values unavailable. Check $grid and $attempts.",call.=FALSE)
  list(best=best,fit=fit,grid=tab,attempts=do.call(rbind,log),
       complete=length(idx)==nrow(tab) && all(vapply(screening,function(x)all(x$grid$eligible),TRUE)))
}
