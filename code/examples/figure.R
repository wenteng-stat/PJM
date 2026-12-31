# Recreate the two diagnostic panels in the README using actual refits.
# From code/ run Rscript --vanilla examples/figure.R [output.png]
source("pjm.R")
args <- commandArgs(trailingOnly=TRUE)
target <- if (length(args)) args[1L] else "search.png"

draw_search <- function(runs,path) {
  ink <- "#163852"
  slate <- "#526A7C"
  teal <- "#00766C"
  rust <- "#A74125"
  rule <- "#DCE5EB"
  png(path,width=2100,height=1310,res=180,bg="white")
  on.exit(dev.off())
  par(mfrow=c(1,2),mar=c(2.9,3.4,2.7,1.4),oma=c(7.5,1.5,6.1,1.6),
      mgp=c(2,.55,0),tcl=-.21,family="sans",cex=1,xaxs="i",yaxs="i",
      col.axis=slate,fg=slate)
  for (r in runs) {
    f <- r$fits$P1
    grid <- f$scan
    best <- f$trial$idx
    plot.new()
    plot.window(c(-4,364),c(-4.05,.91))
    abline(h=-4:0,col=rule,lwd=.85)
    abline(h=.1,lty=2,col=slate,lwd=1.1)
    axis(1,at=c(0,90,180,270,360),cex.axis=.85,col=rule,col.ticks=slate)
    axis(2,at=-4:0,las=1,cex.axis=.85,col=NA,col.ticks=NA)
    mtext(sprintf("Sample %04d",r$summary$id[1]),3,1.05,adj=0,col=ink,font=2,cex=1.08)
    # Do not interpolate the two additional trials into the coarse grid.
    ok <- grid$valid
    angle <- grid$angle%%360
    segments(angle[ok],grid$lb[ok],angle[ok],grid$gain[ok],col="#C3D0DA",lwd=1.5)
    points(angle[ok],grid$lb[ok],col="#637A90",pch=1,cex=.83,lwd=1.45)
    points(angle[ok],grid$gain[ok],col=teal,pch=16,cex=.85)
    points(angle[best],grid$gain[best],col=teal,pch=21,bg="white",cex=1.63,lwd=1.7)
    points(angle[best],grid$gain[best],col=teal,pch=16,cex=.8)
    text(angle[best],grid$gain[best],sprintf("%+.3f",grid$gain[best]),
         pos=3,offset=.65,cex=.85,font=2,col=teal)
    mtext("Survival direction (degrees)",1,1.8,col=slate,cex=.84)
    s <- r$summary
    mtext(sprintf("Final change in F     %+.3f",diff(s$F)),1,4.25,adj=0,
          col=ink,cex=1,font=2)
    mtext(sprintf("RMST class error     %.1f%%  to  %.1f%%",100*s$D_class[1],100*s$D_class[2]),
          1,5.8,adj=0,col=if(diff(s$D_class)<0) teal else rust,cex=.96,font=2)
  }
  mtext("Active directional search after three starting paths",3,3.7,
        adj=.04,outer=TRUE,col=ink,cex=1.48,font=2)
  mtext("Each vertical segment joins the two gains for one trial. The circle around the top green point marks the selected trial.",
        3,2.05,adj=.06,outer=TRUE,col=slate,cex=.92)
  par(xpd=NA)
  legend("topleft",inset=c(-1.17,-.281),bty="n",horiz=TRUE,cex=.91,
         col=c("#637A90",teal,slate),text.col=ink,pch=c(1,16,NA),lty=c(0,0,2),
         lwd=c(1.3,1.3,1.1),legend=c("Conditional gain","Observed gain","Restart threshold of 0.1"))
  mtext("Two selected simulations with sum-and-difference coding. Errors use 2,048 independent profiles and a half-month margin.",
        1,5.5,adj=.06,outer=TRUE,col=slate,cex=.84)
}
runs <- lapply(c(603,671),function(id) pjm$compare(pjm$simulate(id,"sumdiff"),branches="P"))
draw_search(runs,target)
cat("Saved",target,"\n")

