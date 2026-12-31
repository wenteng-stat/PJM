# This evaluation helper is deliberately separate from fitting and selection.
# 'sample' must be the output of simulate(). Losses use the same 2,048 profiles.
compare <- function(sample, ctl=control(), branches=c("S","P")) {
  check(is.list(sample) && all(c("data","L","S","coding","profiles","truth")%in%names(sample)),
        "Supply one simulation from pjm$simulate().")
  check(length(branches)>0 && all(branches %in% c("S","P")) && !anyDuplicated(branches),
        "Choose S, P, or both.")
  validate_control(ctl)
  d <- validated(sample$data)
  fits <- list()
  for (method in branches) {
    pair <- branch(d,sample$L,sample$S,ctl,method=="P",TRUE)
    fits[[paste0(method,"0")]] <- pair$before
    fits[[paste0(method,"1")]] <- pair$after
  }
  truth <- sample$truth
  check(nrow(sample$profiles)==nrow(truth) && nrow(truth)==2048L, "Unexpected evaluation panel.")
  pred <- list()
  for (key in names(fits)) {
    f <- fits[[key]]
    # When the incumbent survived, reuse its identical predictions.
    pred[[key]] <- if (endsWith(key,"1") && f$status!="replaced")
      pred[[sub("1$","0",key)]] else effects(f,sample$profiles)
  }
  target <- decision(truth$D,.5)
  one <- function(key) {
    p <- pred[[key]]
    f <- fits[[key]]
    v <- f$params$proj_surv
    if (sample$coding=="sumdiff") v <- c(sum(v),v[1]-v[2])/sqrt(2)
    axis_error <- acos(min(1,abs(sum(v*c(.8,-.6)))))*180/pi
    trial <- if (is.null(f$trial)) c(NA_real_,NA_real_,NA_real_) else
      c(f$trial$lb,f$trial$kl,f$trial$gain)
    data.frame(id=sample$id,coding=sample$coding,method=key,
      start=f$selected_angle,E=f$gem_E,status=f$status,F=f$F,axis_deg=axis_error,
      trial_dQ=trial[1],KL=trial[2],trial_dF=trial[3],
      H_iMSE=mean((p$H-truth$H)^2),H_sign=mean(sign(p$H)!=sign(truth$H)),
      D_class=mean(p$D_group!=target),
      regret=mean(pmax(truth$D,0)-truth$D*(p$D>=0)),row.names=NULL)
  }
  table <- do.call(rbind,lapply(names(fits),one))
  paired <- function(a,b) {
    ref <- pred[[a]]$D_group
    new <- pred[[b]]$D_group
    data.frame(contrast=paste0(b,"-",a),changed=sum(ref!=new),
      corrected=sum(ref!=target & new==target),introduced=sum(ref==target & new!=target),
      n=length(ref),gain_F=fits[[b]]$F-fits[[a]]$F)
  }
  pairs <- list(c("S0","S1"),c("S0","P0"),c("P0","P1"))
  changes <- do.call(rbind,lapply(pairs,function(ab)
    if (all(ab %in% names(fits))) paired(ab[1],ab[2])))
  list(summary=table,changes=changes,fits=fits,predictions=pred)
}
