# A small illustration of the two criteria, separate from the study's main grids.
source("pjm.R")
s <- pjm$simulate(1L)
grid <- expand.grid(lambda_L=c(5,40),lambda_S=c(2.5,15))
path <- pjm$screen(s$data,L=1:4,S=1:4,grid=grid)
cat("Distinct supports, ordered by PS-BIC\n")
print(path$supports)
result <- pjm$select(s$data,path,delta=2,
                     specifications=list(pjm$control(rho=.5),pjm$control(rho=1)))
cat("Refits without directional penalties\n")
print(result$grid)
if (!result$complete) {
  print(path$attempts)
  print(result$attempts)
}
if (is.null(result$fit)) stop("No GIC-eligible refit.")
cat("Lowest eligible GIC\n")
print(result$best)
print(pjm$effects(result$fit,head(s$profiles,3))[c("H","D","H_group","D_group")])

