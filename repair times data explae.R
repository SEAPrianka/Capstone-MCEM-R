library(statmod)

## Repair-time data
x <- c(
  0.2,0.3,0.5,0.5,0.5,0.5,0.6,0.6,0.7,0.7,0.7,0.8,
  0.8,1.0,1.0,1.0,1.0,1.1,1.3,1.5,1.5,1.5,1.5,2.0,
  2.0,2.2,2.5,2.7,3.0,3.0,3.3,3.3,4.0,4.0,4.5,4.7,
  5.0,5.4,5.4,7.0,7.5,8.8,9.0,10.3,22.0,24.5
)

## Complete-data MLEs
mu_full <- mean(x)

lambda_full <- 1 / mean((1/x) - (1/mu_full))

cat("Complete-data estimates:\n")
cat("mu =", mu_full, "\n")
cat("lambda =", lambda_full, "\n\n")

## Random right censoring from the paper
true_values <- c(0.8,2.2,2.5,3.0,5.0,10.3)

R <- c(0.7,0.2,1.5,1.2,0.6,5.2)

## true with censoring
x_obs <- x

for(i in 1:length(true_values)){
  
  idx <- which(x_obs == true_values[i])[1]
  
  x_obs[idx] <- R[i]
}

## Censoring indicators
delta <- rep(1, length(x))

for(i in 1:length(true_values)){
  
  idx <- which(x == true_values[i])[1]
  
  delta[idx] <- 0
}

## Observed and censored parts
obs <- x_obs[delta == 1]

censored_obs <- x_obs[delta == 0]

nc <- length(censored_obs)

n <- length(x)

## Initial values
mu0 <- mean(obs)

lambda0 <- 1 / mean((1/obs) - (1/mu0))

cat("Initial values:\n")
cat("mu0 =", mu0, "\n")
cat("lambda0 =", lambda0, "\n\n")

## MCEM settings
K <- 50000
iters <- 20

mu_path <- numeric(iters + 1)
lambda_path <- numeric(iters + 1)

#Use some random initials ??????????????????
mu_path[1] <- 1.2 #mu0
lambda_path[1] <- 6.07 #lambda0
#???????????????????????????????????????????


T2 <- sum(obs)
T3 <- sum(1/obs)

## MCEM Algorithm
for(s in 1:iters){
  
  #New STEP Added ######################################################### 
  mu = mu_path[s] 
  lambda = lambda_path[s]
  ########################################################################
  
  Zmat <- matrix(0, nrow = nc, ncol = K)
  
  for(i in 1:nc){
    
    FR <- pinvgauss(R[i],
                    mean = mu,
                    shape = lambda)
    
    U <- runif(K, min = FR, max = 1)
    
    Zmat[i, ] <- qinvgauss(U,
                           mean = mu,
                           shape = lambda)
  }
  
  V2 <- sum(rowMeans(Zmat))
  
  V3 <- sum(rowMeans(1/Zmat))
  
  ## M-step
  mu <- (T2 + V2) / n
  
  lambda <- (n * mu) /
    (mu * (T3 + V3) - n)
  
  mu_path[s + 1] <- mu
  
  lambda_path[s + 1] <- lambda
}

## Results table
results <- data.frame(
  Iteration = 0:iters,
  mu = round(mu_path, 4),
  lambda = round(lambda_path, 4)
)

print(results)

cat("\nFinal MCEM estimates:\n")
cat("mu =", round(mu,4), "\n")
cat("lambda =", round(lambda,4), "\n")
