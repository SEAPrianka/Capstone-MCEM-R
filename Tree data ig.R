data(trees)
x <- trees$Volume;sort(x)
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
     xlab = "Volume")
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

aic_ig <- -2 * loglik_ig + 2 * 2

aic_ig

ks.test(x, "pinvgauss", mean = mu_hat, shape = lambda_hat)
