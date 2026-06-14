### SOURCE FUNCTIONS FOR GS AND TC ###### 
install.packages("mpoly")
library(mpoly)


##expected GS (also known as NF) with r
###Scenario one where we have all information 
fInfar = function(theta=2, lambda = 1, p =0.95,r){
  inf1 = matrix(0,3,3)
  inf1[1,1] = 1/lambda
  inf1[3,3] = r/theta
  inf1[2,2] = r*lambda/(p*(1-p))
  return(inf1)
}


#expected fisher for TC (also known as N) with r 
fInfbr <- function(m=NULL, p=0.95, theta=2,lambda=1,r) {
  eta = theta*(1-p)/p
  beta = eta/theta
  
  inf1 <- matrix(0,3,3)
  inf1[1,1] = r*( ((lambda + eta)*beta^2 + 2*eta*beta + eta)/(beta^3*(1 + beta)^2) ) #beta
  inf1[1,2] = -r/beta^2 
  inf1[2,1] = inf1[1,2]
  inf1[3,3] = 1/(lambda)
  
  #
  maxc=qpois(.99999,lambda)
  Pnlambda = dpois(0:maxc,lambda) 
  cumExpVal = 0
  for(i in 0:maxc){
    if (i == 0) expVal= 0
    else {
      
      
      ## Generate the range and add a bit
      krange = range(ctn(10^4, N=i, p=p, theta=theta))
      krange = c(min(krange[1]-10,0), krange[2]+10)
      expVal = sum(expCTNk1(kseq= krange[1]:krange[2], N=i, p=p, theta=theta), na.rm=TRUE)
      #cumExpVal = cumExpVal + expVal*i^2
    }
    inf1[2,2] = inf1[2,2] + -1*( -(i*p+theta)/eta^2 - i^2*expVal/(eta^2) + 
                                   2*i*p/(eta^2) + p^2*i*(i - 1)/(eta^2))*Pnlambda[i + 1] #n=0 all drop
  }	
  inf1[2,2] = r*inf1[2,2] 
  
  infm = m*inf1
  return(inf1)	
}

expCTNk1 <- function(kseq=2:3, N=2, p=0.95, theta=2) {
  eta = (1 - p)*theta/p
  den = sapply(kseq, function(k) {
    Lax1 = getLaguerre4(N-k, k-1)
    Lax = getLaguerre4(N-k,  k)
    exp(-theta)*p^k*(1 - p)^(N - k)	* Lax1(-eta)^2/Lax(-eta)
  })
  den
}

getLaguerre4 <- function(a=1, k=1) {
  ### we want L(k, a, -x)
  if (k < 0) {
    Lax = function(x) { 0	}
  } else if (a >= 0) {
    suppressMessages( {Lax = as.function(laguerre(degree = k, alpha = a, normalized=FALSE  ))} )
  } else {
    suppressMessages( {Lax2 = as.function(laguerre(degree = k+a, alpha = -a, normalized=FALSE  ))} )
    #c1 = exp( lgamma(N+1) - lgamma(N+(k-N)+1) )
    Lax = function(x) {
      Lax2(x)*gamma(k+a+1)/gamma(k+1)*abs(x)^(-a)
    }			
  }
  Lax
}

ctn <- function(k=20, N=2, p=0.95, theta=2) {
  m = rbinom(k, size=N, prob=p)
  f = rpois( k, theta)
  x = m + f
  return(x)
}






## RC (also known as F) Fisher
expAvgN.x <- function(xdat=NULL, maxN=30, wt=NULL) {
  wt =wt
  if (is.null(wt)) wt = rep(1, nrow(xdat))
  xdat = xdat
  maxN = maxN
  
  ## par = c(lambda, p)
  ## return sum_i E[N|x] step for reinspection plan
  nSeq  = 0:maxN  
  function(par=NULL){
    #dx.n = t(sapply(nSeq, function(k) { rowSums(dbinom( xdat, size=k, prob=par[2], log=TRUE)) } ))
    if(nreps==1){
      dx.n = t(sapply(nSeq, function(k) { (dbinom( xdat, size=k, prob=par[2], log=TRUE)) } ))
    } else{
      dx.n = t(sapply(nSeq, function(k) { rowSums(dbinom( xdat, size=k, prob=par[2], log=TRUE)) } ))
    }
    dxn  = exp(dx.n + dpois(nSeq, lambda=par[1], log=TRUE))
    dx = colSums( dxn )
    
    sum.expn.x = sum( t(nSeq* dxn)*wt/dx )/sum(wt)
    return(sum.expn.x)
  }
}
getx <- function(par=NULL, nreps =3, tol=1e-3  ) {
  maxX = qpois(1-1e-4, par[1] ) # for lambda = 30 this is 52, different for nSeq?
  nSeq   = 0:maxX  # for lambda = 30 this is 52
  
  tem.xdat = comboGeneral(v=0:maxX, m=nreps, repetition =TRUE)   
  
  # ( (maxN +1)  x nrow(x)   ) matrix for f( x | n) 
  if(nreps==1){
    dx.n = t(sapply(nSeq, function(k) { (dbinom( tem.xdat, size=k, prob=par[2], log=TRUE)) } ))
  } else{
    dx.n = t(sapply(nSeq, function(k) { rowSums(dbinom( tem.xdat, size=k, prob=par[2], log=TRUE)) } ))
  }
  
  dx = colSums( exp(dx.n + dpois(nSeq, lambda=par[1], log=TRUE)) )
  
  tem.xnum = apply(tem.xdat, 1, function(z) { 
    ztab = as.numeric(table(factor(z, 0:maxX)))
    exp( lfactorial(length(z)) - sum(lfactorial(ztab)) )
  } )
  dx.num = dx*tem.xnum
  
  ord.dx = order(dx.num,decreasing = TRUE)
  
  
  
  if(nreps==1){
    tem.xdat = tem.xdat[ord.dx]
    dx.ord = dx.num[ord.dx]
    ord2.dx = cumsum(dx.ord) < 1 - tol
  } else {
    tem.xdat = tem.xdat[ord.dx,]
    dx.ord = dx.num[ord.dx]
    
    ord2.dx = cumsum(dx.ord) < 1 - tol
  }
  
  # xdat and xden
  if(nreps==1){
    list(xdat=tem.xdat[ord2.dx], den=dx.ord[ord2.dx] )
  } else{
    list(xdat=tem.xdat[ord2.dx,], den=dx.ord[ord2.dx] )
  }
}



fisherInfF <- function(par1=NULL, nreps=NULL,  tol=1e-6 ) {
  ##### output is expected fisher information 
  
  xset = getx(par1, nreps=nreps, tol=tol)
  xdat = xset$xdat
  expN = expAvgN.x(xdat=xset$xdat, maxN=30,wt=xset$den )
  nab = expN(par1[1:2])
  dexpN = jacobian(expN, par1[1:2],
                   method="Richardson",method.args =list(eps=1e-4, d=0.0001, 
                                                         zero.tol=sqrt(.Machine$double.eps/7e-7), r=6, v=2, show.details=FALSE))
  #method="Richardson",method.args=list(r=6)
  mle = par1
  H1 = matrix(0,3,3)
  
  #dexpN = jacobian(expSumN.x, par1[1:2], xdat=xset$xdat, maxN=30, wt=xset$den )
  
  H1 = matrix(0,3,3)
  H1[1,1] = (nab/par1[1]^2- dexpN[1]/par1[1])
  H1[3,3] = nreps/mle[3] 
  
  H1[2,2] = nreps*mle[1]*mle[2]/mle[2]^2 + (nreps*nab - nreps*mle[1]*mle[2])/(1-mle[2])^2 + nreps*dexpN[2]/(1-mle[2]) 
  #H1[2,2] = mle[1]*mle[2]/mle[2]^2 + (nab - mle[1]*mle[2])/(1-mle[2])^2 + dexpN[2]/(1-mle[2]) 
  
  
  H1[2,1] = - dexpN[2]/par1[1]
  H1[2,1] <-  dexpN[1]/(1 - mle[2])
  
  H1
}


## ALPHA R

##GS case (this can be used for RC as well)
afInfa = function(theta=1,lambda=1,p=0.95,infog = diag(c(1,1,1))){
  paralpha = c(1,1,1)
  paralpha[1] = (p*(lambda*p + theta) - lambda*p^2)/((p*lambda + theta)^2)
  paralpha[3] = -lambda*p/((lambda*p + theta)^2)
  paralpha[2] = (lambda*(lambda*p + theta) - p*lambda^2)/((p*lambda + theta)^2)
  
  t(paralpha)%*%(solve(infog))%*%paralpha
}

##TC case
##need a different function due to the parameterization 
afInfb = function(theta=1,lambda=1,p=0.95,infog = diag(c(1,1,1))){
  paralpha = c(1,1,1)
  beta = (1-p)/p
  eta = theta*(1-p)/p
  paralpha[3] = (1/(1+beta)) / (lambda/(1+beta) + eta/beta) -
    (lambda/(1 + beta))/((1+beta)*(lambda/(1 + beta) + eta/beta)^2) #lambda 
  paralpha[1] = -(lambda/ (1 + beta)^2) / (lambda/(1 + beta) + eta/beta)  - #possible * ?
    lambda/(1 + beta) * (lambda/(1+beta) + eta/beta)^(-2) * (-lambda/(1+beta)^2 - eta/beta^2)  #beta
  paralpha[2] = - (lambda/(1 + beta))/(beta*(lambda/(1 + beta) + eta/beta)^2) #eta
  
  t(paralpha)%*%(solve(infog))%*%paralpha
}

## ALPHA M
### TC 
alphaMB = function(theta=1,lambda=1,p=0.95,infog = diag(c(1,1,1))){
  paralpha = c(1,1,1)
  beta = (1-p)/p
  eta = theta*(1-p)/p
  paralpha[3] = (1/(1+beta))^2 / (lambda/(1+beta) + eta/beta) -
    (lambda/(1 + beta)^2)/((1+beta)*(lambda/(1 + beta) + eta/beta)^2) #lambda 
  paralpha[1] = -2*lambda/ (1 + beta)^3 / (lambda/(1 + beta) + eta/beta)  -
    lambda/(1 + beta)^2 * (lambda/(1+beta) + eta/beta)^(-2) * (-lambda/(1+beta)^2 - eta/beta^2)  #beta
  paralpha[2] = - (lambda/(1 + beta)^2)/(beta*(lambda/(1 + beta) + eta/beta)^2) #eta
  
  t(paralpha)%*%(solve(infog))%*%paralpha
}
## GS and RC
alphaMA = function(theta=1,lambda=1,p=0.95,infog = diag(c(1,1,1))){
  paralpha = c(1,1,1)
  paralpha[1] = (p^2*(lambda*p + theta) - lambda*p^3)/((p*lambda + theta)^2)
  paralpha[3] = -lambda*p^2/((lambda*p + theta)^2)
  paralpha[2] = (2*lambda*p*(lambda*p + theta) - p^2*lambda^2)/((p*lambda + theta)^2)
  
  t(paralpha)%*%(solve(infog))%*%paralpha
}


#### TO FIT
### FIT TC 
denCTN2 <- function(kseq=2:3, nseq=2:3, p=0.95, theta=2) {
  den = mapply(function(k,N) {
    if (N - k >= 0) {
      xseq = 0:min(N,k)
    } else {
      xseq = 0:N
    }
    sum(dbinom(xseq, size=N, prob=p)*dpois(k-xseq, lambda=theta))				
  }, kseq,nseq)
  
  den
}

create.loglik2 <- function(kdata=NULL,ni=NULL) {
  # par = (beta, eta)
  #tkval = table(kdata)
  #val = as.numeric( names(tkval) )
  #freq = as.numeric( tkval )
  val=kdata
  ni=ni
  
  function(par=NULL) {
    #-1*(sum( freq*log(denCTN(kseq= val, N=N, p=par[2], theta=par[1]))	) + sum(log(dpois(ni,lambda=par[3]))))
    #-1*sum(sapply(ni, function(N) {sum( freq*log(denCTN(kseq= val, N=N, p=par[2], theta=par[1]))	) } )) +
    # -1*sum(log(dpois(ni,lambda=par[3])))
    -1*sum( log(denCTN2(kseq= val, nseq=ni, p=par[2], theta=par[1]))	) +
      -1*sum(log(dpois(ni,lambda=mean(ni))))
  }
}

mleb = function(kdata,ni){
  temp = create.loglik2(kdata,ni)
  optim(par=c(0.1,0.9), temp )
}

etatopar = function(fish, par){
  ##p, theta
  eta = par[2]*(1-par[1])/par[1]
  beta = (1-par[1])/par[1]
  dv = rep(0,2)
  dv[1] = -1/(beta + 1)^2
  dv[2] = 0
  t(dv) %*% solve(fish) %*% dv
}
##get theta var
betatopar = function(fish, par){
  ##,p, theta
  eta = par[2]*(1-par[1])/par[1]
  beta = (1-par[1])/par[1]
  dv = rep(0,2)
  dv[1] = -eta/beta^2
  dv[2] = 1/beta
  t(dv) %*% solve(fish) %*% dv
}

#### FIT RC 
EMr.step <- function(par=NULL, xdat=NULL, maxN=30) {
  ## EM step for reinspection plan
  nSeq  = 0:maxN  
  
  
  dx.n = t(sapply(nSeq, function(k) { rowSums(dbinom( xdat, size=k, prob=par[2], log=TRUE)) } ))
  dxn  = exp(dx.n + dpois(nSeq, lambda=par[1], log=TRUE))
  dx = colSums( dxn )
  
  expn.x = rowSums( t(nSeq * dxn)/dx )
  
  lambda.hat = mean(expn.x)
  p.hat = sum(xdat)/( ncol(xdat)*sum(expn.x))
  
  return(c(lambda.hat, p.hat))
}




