### NUMERICAL EXAMPLE
source("source_file_count1.R")
install.packages("mpoly")
library(mpoly)

dat = read.csv("count1data.csv", header=TRUE)
cdat = dat$cdat; xdat = dat$xdat; fdat = dat$fdat; ndat = dat$ndat

### MLE estimates 

### GS - in this case we just calculate the closed form MLEs
##lambda
mlelam= mean(ndat)
mlelam
##theta
mletheta = mean(fdat)
mletheta
##p 
mlep =mean(xdat)/mean(ndat)
mlep 

### TC 
##lambda is simply 
mean(ndat)
##theta and p are found through optim
mleb(cdat, ndat) #output is theta,p

### Standard Errors for GS
fA = fInfar(theta=mletheta, p = mlep, lambda = mlelam, r=1)
##SE for alpha R
sqrt(afInfa(theta = mletheta, lambda = mlelam, p =mlep, infog = 100*fA))
##SE for alphaM
sqrt(alphaMA(theta = mletheta, lambda = mlelam, p =mlep, infog = 100*fA))
## SE lambda, p, theta
sqrt(diag(solve(100*fA)))


### Standard Errors for TC
fB = fInfbr(p=mlep, theta =mletheta, lambda = mlelam, r=1)
##SE for alpha R
sqrt(afInfb(theta = mletheta, lambda = mlelam, p =mlep, infog = 100*fB))
##SE for alphaM
sqrt(alphaMB(theta = mletheta, lambda = mlelam, p =mlep, infog = 100*fB))
## SE lambda,
sqrt(diag(solve(100*fA)))[1]
##for theta and p we need to transform it back to the original parameters
##theta
sqrt(betatopar(100*fB[1:2,1:2], par=c(mlep, mletheta)))
##p
sqrt(etatopar(100*fB[1:2,1:2], par=c(mlep, mletheta)))



