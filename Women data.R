

x <- women$weight;sort(x)
head(x)
length(x)

#install.packages("e1071")
#install.packages("statmod")
#install.packages("SuppDists")
library(SuppDists)
library(e1071)
library(statmod)
skewness(x)
mu_hat <- mean(x)
lambda_hat <- length(x) /
  sum((x - mu_hat)^2 / (mu_hat^2 * x))
mu_hat
lambda_hat
lambda_hat/mu_hat
hist(x,
     probability = TRUE,
     main = "Inverse Gaussian Fit",
     xlab = "Weight")
curve(
  dinvGauss(x,
            nu = mu_hat,
            lambda = lambda_hat),
  add = TRUE,
  col = "red",
  lwd = 2
)
ks.test(
  x,
  "pinvGauss",
  nu = mu_hat,
  lambda = lambda_hat
)
theoretical <- qinvGauss(
  ppoints(length(x)),
  nu = mu_hat,
  lambda = lambda_hat
)
qqplot(theoretical,
       sort(x),
       main = "Inverse Gaussian QQ Plot", col="blue")
abline(0,1,col="red")
library(MASS)
fit_gamma <- fitdistr(x, "gamma")
fit_lnorm <- fitdistr(x, "lognormal")
AIC(fit_gamma)
AIC(fit_lnorm)

loglik_ig <- sum(
  dinvGauss(x,
            nu = mu_hat,
            lambda = lambda_hat,
            log = TRUE)
)
aic_ig <- -2 * loglik_ig + 2 * 2;aic_ig

#######final table*******************
  
  R <- 140
obs <- x[x <= R];obs
nc  <- sum(x > R);nc
n   <- length(x);n
nc/n*100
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
  mu0 = 100,
  lambda0 = 10000,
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



