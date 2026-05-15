library(statmod)

set.seed(123)

##  RepairtiemsData
#x1 <- c(
 # 0.2,0.3,0.5,0.5,0.5,0.5,0.6,0.6,0.7,0.7,0.7,0.8,
 # 0.8,1.0,1.0,1.0,1.0,1.1,1.3,1.5,1.5,1.5,1.5,2.0,
 # 2.0,2.2,2.5,2.7,3.0,3.0,3.3,3.3,4.0,4.0,4.5,4.7,
 # 5.0,5.4,5.4,7.0,7.5,8.8,9.0,10.3,22.0,24.5
#)

##Ballbearing data
#x <- c(
  #17.88, 28.92, 33.00, 41.52, 42.12, 45.60,
  #48.48, 51.84, 51.96, 54.12, 55.56, 67.80,
  #68.64, 68.64, 68.88, 84.12, 93.12, 98.64,
  #105.12, 105.84, 127.92, 128.04, 173.40
#)

data(trees)
x <- trees$Volume;sort(x)
length(x)
(mean(x))
real_lambda<-(1 / mean((1 / x) - (1 / mean(x))));real_lambda
phi <- (1 / mean((1 / x) - (1 / mean(x))))/mean(x);phi
ks_result <- ks.test(
  x,
  "pinvgauss",
  mean = mean(x),
  shape = real_lambda
)
ks_result

R <- 42.6
obs <- x[x <= R];obs
nc  <- sum(x > R);nc
n   <- length(x);n
mu0<-mean(obs);mu0
lambda0 <- 1 / mean((1 / obs) - (1 / mu0));lambda0

## MCEM function for inverse Gaussian
mcem_IG_path <- function(obs, R, nc, mu0, lambda0,
                         K = 50000, iters = 20) {
  
  n <- length(obs) + nc
  
  T2 <- sum(obs)
  T3 <- sum(1 / obs)
  
  mu <- mu0
  lambda <- lambda0
  
  mu_path <- numeric(iters + 1)
  lambda_path <- numeric(iters + 1)
  
  mu_path[1] <- mu
  lambda_path[1] <- lambda
  
  for (s in 1:iters) {
    
    ## inverse transform sampling from IG | X > R
    FR <- pinvgauss(R, mean = mu, shape = lambda)
    
    U <- matrix(runif(nc * K, min = FR),
                nrow = nc, ncol = K)
    
    Z <- qinvgauss(U, mean = mu, shape = lambda)
    
    V2 <- sum(rowMeans(Z))
    V3 <- sum(rowMeans(1 / Z))
    
    ## M-step
    mu <- (T2 + V2) / n
    
    lambda <- (n * mu) / (mu * (T3 + V3) - n)
    
    mu_path[s + 1] <- mu
    lambda_path[s + 1] <- lambda
  }
  
  data.frame(
    iter = 0:iters,
    mu = mu_path,
    lambda = lambda_path
  )
}

## Starting value 1: reasonable
fit1 <- mcem_IG_path(
  obs = obs,
  R = R,
  nc = nc,
  mu0 = mean(obs),
  lambda0 = lambda0,
  K = 50000,
  iters = 15
)

## Starting value 2: deliberately different
fit2 <- mcem_IG_path(
  obs = obs,
  R = R,
  nc = nc,
  mu0 = 20,
  lambda0 = 145,
  K = 50000,
  iters = 15
)

## Table like the paper
table_IG <- data.frame(
  s = fit1$iter,
  mu_start1 = round(fit1$mu, 4),
  lambda_start1 = round(fit1$lambda, 4),
  mu_start2 = round(fit2$mu, 4),
  lambda_start2 = round(fit2$lambda, 4)
)

print(table_IG)

