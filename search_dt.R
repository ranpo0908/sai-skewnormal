library(tidyr)
library(dplyr)
library(quantmod)
library(sn)


fetch_log_diff_data <- function(ticker, start="2021-01-01", end="2025-01-01"){
  dt <- getSymbols(ticker, src = "yahoo", from = start, to = end, auto.assign = FALSE)
  df <- data.frame(date=index(dt), coredata(dt))
  colnames(df) <- c("Date", "Open", "High", "Low", "Close", "Volume", "Adjusted")
  #
  df_log_diff <- df %>%
    arrange(Date) %>%  # Ensure chronological order
    mutate(across(where(is.numeric), ~ log(.) - log(lag(.)))) %>%
    drop_na()
  
  #df_diff <- df %>%
  #  mutate(across(where(is.numeric), ~c(NA, diff(.)))) %>% drop_na()
  return(df_log_diff)
}

check.para.slack <- function(fit_dp, verbo=FALSE) {
  mu <- fit_dp$beta
  xigma <- fit_dp$Omega
  alpha <- fit_dp$alpha
  
  sig1 <- sqrt(xigma[1,1])              # sigma_1
  sig2 <- sqrt(xigma[2,2])              # sigma_2
  rho <- xigma[1,2]/(sig1*sig2)         # rho
  imq <- 1-rho^2                      # (1-rho)^(-1)
  
  corr <- matrix(c(1, rho, rho, 1), 2, 2)
  b <- sqrt(2/pi)
  delta <- as.numeric(1/sqrt(1 + t(alpha) %*% corr %*% alpha))*(corr %*% alpha)
  
  nece <- alpha[2]/sig2 - alpha[1]/sig1
  ineq.new <- (1/xigma[1,1]-1/xigma[2,2])*((alpha[2]^2+imq^(-1))/xigma[2,2]-(alpha[1]^2+imq^(-1))/xigma[1,1])
  
  
  if(nece<0){
    if(verbo) {cat("Not satisfying the necessary conditon!", "Difference is:", nece, "\n")}
    return(FALSE)
  }else{
    if(verbo){print("Necessary satisfied!")}
  }
  
  if((mu[1]>mu[2]) & (mu[1]+sig1*b*delta[1]>mu[2]+sig2*b*delta[2])){
    if(verbo){cat("Not having an valid order of mu! Difference is:", mu[1]-mu[2], "\n")}
    return(FALSE)
  }else{
    if(verbo){print("Approximately good mu!")}
  }
  
  
  if(ineq.new < 0){
    if(verbo){cat("The Inequality is not satisfied! Difference is:", ineq.new, "\n")}
    return(FALSE)
  }else{
    if(verbo){print("The inequality is cool!")}
  }
  
  return(TRUE)
}

check.para <- function(fit_dp, verbo=FALSE) {
  mu <- fit_dp$beta
  xigma <- fit_dp$Omega
  alpha <- fit_dp$alpha
  
  sig1 <- sqrt(xigma[1,1])              # sigma_1
  sig2 <- sqrt(xigma[2,2])              # sigma_2
  rho <- xigma[1,2]/(sig1*sig2)         # rho
  imq <- 1-rho^2                      # (1-rho)^(-1)
  
  nece <- alpha[2]/sig2 - alpha[1]/sig1
  ineq.new <- (1/xigma[1,1]-1/xigma[2,2])*((alpha[2]^2+imq^(-1))/xigma[2,2]-(alpha[1]^2+imq^(-1))/xigma[1,1])
  
  
  if(nece<0){
    if(verbo) {cat("Not satisfying the necessary conditon!", "Difference is:", nece, "\n")}
    return(FALSE)
  }else{
    if(verbo){print("Necessary satisfied!")}
  }
  
  if(mu[1]>mu[2]){
    if(verbo){cat("Not having an valid order of mu! Difference is:", mu[1]-mu[2], "\n")}
    return(FALSE)
  }else{
    if(verbo){print("Good mu!")}
  }
  
  
  if(ineq.new < 0){
    if(verbo){cat("The Inequality is not satisfied! Difference is:", ineq.new, "\n")}
    return(FALSE)
  }else{
    if(verbo){print("The inequality is cool!")}
  }
  
  return(TRUE)
}

check.para.mat <- function(fit_dp, verbo=FALSE){
  mu <- as.vector(fit_dp$beta)
  xigma <- fit_dp$Omega
  xigma_inv <- solve(fit_dp$Omega)
  alpha <- as.vector(fit_dp$alpha)
  
  gama_inv <- solve(diag(sqrt(diag(xigma))))
  H <- gama_inv %*% outer(alpha, alpha) %*% gama_inv
  
  one <- c(1, 1)
  neg <- c(1, -1)
  J <- outer(one, one)
  
  res1 <- t(alpha) %*% gama_inv %*% neg
  if(res1>=0){
    if(verbo) {cat("Not satisfying the necessary conditon!", "Difference is:", res1, "\n")}
    return(FALSE)
  }else{
    if(verbo){print("Necessary satisfied!")}
  }
  
  res2 <- t(alpha) %*% gama_inv %*% one
  if(res2 == 0){
    if(verbo){cat("Not having an valid order of sum!", "\n")}
    return(FALSE)
  }else{
    if(verbo){print("Nonzero sum!")}
  }
  
  res3 <- t(neg) %*% (H + xigma_inv) %*% J %*% xigma_inv %*% neg
  if(res3>0){
    if(verbo){cat("Ineq 1 failed!\n")}
    return(FALSE)
  }else{
    if(verbo){cat("Ineq 1 success!\n")}
  }
  
  res4 <- t(one) %*% H %*% (outer(mu, one)-outer(one, mu)) %*% xigma_inv %*% neg
  if(res4<0){
    if(verbo){cat("Ineq 2 failed!\n")}
    return(FALSE)
  }else{
    if(verbo){cat("Ineq 2 success!\n")}
  }
  
  return(TRUE)
}



compare_two <- function(ticker1, ticker2, func, vb){
  dt1 <- fetch_log_diff_data(ticker1)
  dt2 <- fetch_log_diff_data(ticker2)
  
  col_list <- c("Open", "High", "Low", "Close", "Volume", "Adjusted")
  for(idx in 1:length(col_list)){
    tmp <- cbind(dt1[,col_list[idx]], dt2[,col_list[idx]])
    
    fit.dt1 <- msn.mle(y=tmp)
    if(func(fit.dt1$dp)){
      # break
      if(vb){print("Normal Yea!")}
      return(list(tick1=ticker1, tick2=ticker2, col=col_list[idx], order="Normal"))
    }
    
    fit.dt2 <- msn.mle(y=tmp[,2:1])
    if(func(fit.dt2$dp)){
      # break
      if(vb){print("Reverse Yea!")}
      return(list(tick1=ticker2, tick2=ticker1, col=col_list[idx], order="Reverse"))
    }
    
  }
  return(c())
}

compare_two_dts <- function(ticker1, ticker2, s_d, e_d, vb){
  dt1 <- fetch_log_diff_data(ticker1, start=s_d, end=e_d)
  dt2 <- fetch_log_diff_data(ticker2, start=s_d, end=e_d)
  
  col_list <- c("Open", "High", "Low", "Close", "Volume", "Adjusted")
  for(idx in 1:length(col_list)){
    tmp <- cbind(dt1[,col_list[idx]], dt2[,col_list[idx]])
    
    fit.dt1 <- msn.mle(y=tmp)
    if(check.para.mat(fit.dt1$dp)){
      # break
      if(vb){print("Normal Yea!")}
      return(list(tick1=ticker1, tick2=ticker2, col=col_list[idx], order="Normal"))
    }
    
    fit.dt2 <- msn.mle(y=tmp[,2:1])
    if(check.para.mat(fit.dt2$dp)){
      # break
      if(vb){print("Reverse Yea!")}
      return(list(tick1=ticker2, tick2=ticker1, col=col_list[idx], order="Reverse"))
    }
    
  }
  return(c())
}


main_process <- function(tick_list, func_check, verbo=FALSE){
  ord_list <- c()
  
  for (i in 1:(length(tick_list)-1)){
    for(j in (i+1):length(tick_list)){
      if(verbo){cat("Comparing:", tick_list[i], "v.s.", tick_list[j], "\n")}
      flag = compare_two(tick_list[i],tick_list[j], func_check, verbo)
      
      if(is.null(flag)){next}
      
      if(flag$order=="Normal"){
        ord_list <- append(ord_list, paste0(flag$tick1,"_vs_",flag$tick2,"at",flag$col))
      }
      if(flag$order=="Reverse"){
        ord_list <- append(ord_list, paste0(flag$tick1,"_vs_",flag$tick2,"at",flag$col))
      }
    }
  }
  return(ord_list)
}

search_process <- function(tick_list, start_date, end_date, verbo=FALSE){
  ord_list <- c()
  
  for (i in 1:(length(tick_list)-1)){
    for(j in (i+1):length(tick_list)){
      if(verbo){cat("Comparing:", tick_list[i], "v.s.", tick_list[j], "\n")}
      flag = compare_two_dts(tick_list[i],tick_list[j], start_date, end_date, verbo)
      
      if(is.null(flag)){next}
      
      if(flag$order=="Normal"){
        ord_list <- append(ord_list, paste0(flag$tick1,"_vs_",flag$tick2,"at",flag$col))
      }
      if(flag$order=="Reverse"){
        ord_list <- append(ord_list, paste0(flag$tick1,"_vs_",flag$tick2,"at",flag$col))
      }
    }
  }
  return(ord_list)
}

