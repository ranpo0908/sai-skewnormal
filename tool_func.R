library(sn) 

produce_z <- function(xran, yran, alpha, mu, xigma) {
  X.pdf <- function(x, y) dmsn(c(x,y), mu, xigma, alpha)
  
  return(outer(xran, yran, FUN=Vectorize(X.pdf)))
}

fit_and_plot <- function(X, makePlot=FALSE) {
  fit.data <- msn.mle(y=X)
  
  X.pdf <- function(x, y) dmsn(c(x,y), fit.data$dp$beta, fit.data$dp$Omega, fit.data$dp$alpha)
  
  xran <- seq(min(X[,1]), max(X[,2]), length=101)
  yran <- seq(min(X[,2]), max(X[,2]), length=101)
  zran <- outer(xran, yran, FUN=Vectorize(X.pdf))
  
  if (makePlot == TRUE) {
    
    qseq <- seq(min(X), max(X), length=101)
    
    plot(X, xlab="Variable A", ylab="Variable B", pch=20)
    lines(qseq, qseq, col="blue")
    contour(xran, yran, zran, nlevels=5, add=TRUE)
  }
  
  return(fit.data$dp)
  
}

check.para <- function(mu, xigma, alpha) {
  sig1 <- sqrt(xigma[1,1])
  sig2 <- sqrt(xigma[2,2])
  rho <- xigma[1,2]/(sig1*sig2)
  nece <- alpha[2]/sig2 - alpha[1]/sig1
  # bo.left <- (mu[2]-mu[1])*(rho*(sig1*alpha[2]+sig2*alpha[1])+alpha[1]*sig1+alpha[2]*sig2)
  # ineq.23 <- (xigma[2,2]-xigma[1,1])/det(xigma)-(alpha[2]/sig2)^2+(alpha[1]/sig1)^2
  imq <- 1/(1-rho)
  ineq.new <- (xigma[2,2]-xigma[1,1])*((alpha[2]^2+imq)/xigma[2,2]-(alpha[1]^2+imq)/xigma[1,1])
  
  
  if(nece<0){
    print("Not satisfying the necessary conditon!")
    return(FALSE)
  }else{
    print("Necessary satisfied!")
  }
  
  if(mu[1]>=mu[2]){
    print("Not having an valid order of mu!")
  }else{
    print("Good mu!")
  }
  
  
  if(ineq.new < 0){
    print("The Inequality is not satisfied!")
    return(FALSE)
  }else{
    print("The inequality is cool!")
  }
  
  
  return(TRUE)
}


outlier.iqr <- function(x, coef=1.5) {
  xiqr <- IQR(x)
  Tmin <- quantile(x, 0.25) - coef*xiqr
  Tmax <- quantile(x, 0.75) + coef*xiqr
  
  return(list(lmin=Tmin, lmax=Tmax))
}

outlier.ind <- function(df) {
  x <- which(df[,1] %in% boxplot.stats(df[,1])$out)
  y <- which(df[,2] %in% boxplot.stats(df[,2])$out)
  return(union(x, y))
}

check.stoc <- function(df) {
  x <- seq(min(df), max(df), length=101)
  plot(sort(df$EntryAgeM), sort(df$EntryAgeF))
  lines(x, x, col="blue")
}

calc_mean <- function(mu, xigma, alpha){
  sigma1 <- sqrt(xigma[1,1])
  sigma2 <- sqrt(xigma[2,2])
  rho <- xigma[1,2]/(sigma1*sigma2)
  
  xigbar <- matrix(c(1,rho,rho,1), 2, 2)
  omega <- matrix(c(sigma1, 0, 0, sigma2), 2, 2)
  
  delta <- c((1+alpha %*% xigbar %*% alpha)^(-0.5))*xigbar%*%alpha
  
  return(as.vector(mu) + sqrt(2/pi)*omega%*%delta)
}