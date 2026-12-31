# From the code directory run Rscript --vanilla examples/quickstart.R
source("pjm.R")
s <- pjm$simulate(1L)
cat(sprintf("Training sample: %d subjects, %d readings, %d events\n",
            nrow(s$data$surv_data),nrow(s$data$full_data),sum(s$data$surv_data$event)))
fit <- pjm$fit(s$data,L=s$L,S=s$S)
print(fit$prefix)
cat(sprintf("%s  %s  F = %.6f  GIC = %.4f  E-steps = %d\n",
            fit$strategy,fit$status,fit$F,fit$GIC,fit$gem_E))

# New baseline profiles. No future scans, treatment labels or event data.
new <- head(s$profiles,4)
p <- pjm$effects(fit,new)
print(round(p[c("static","trajectory","H","R0","R1","D")],4))
print(p[c("H_group","D_group")])
stopifnot(all(abs(p$static+p$trajectory-p$H)<1e-12),
          all(abs(p$R1-p$R0-p$D)<1e-12))

# One simultaneous family of eight comparisons, conditional on the specification.
bands <- pjm$intervals(fit,new,method="gaussian",seed=101L,draws=20000L)
cat(sprintf("Gaussian maximum critical value %.3f\n",bands$critical))
print(bands$H[c("estimate","se","lower","upper","classification")],digits=4)
print(bands$D[c("estimate","se","lower","upper","classification")],digits=4)

