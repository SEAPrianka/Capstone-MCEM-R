
#install.packages("statmod")
#install.packages("openxlsx")
library(statmod)
library(openxlsx)

###Changes with LB+UB

rIGt <- function(nn, mu, lambda, LB = 0, UB) {
  L  <- length(LB)
  
  if (length(UB) == 1) UB <- rep(UB, L)
  
  mat <- matrix(NA, nrow = L, ncol = nn)
  for (i in seq_len(L)) {
    Fa <- pinvgauss(LB[i], mean = mu, shape = lambda)
    
    Fb <- if (is.finite(UB[i])) pinvgauss(UB[i], mean=mu, shape = lambda) else 1
    
    #new:numerical guards
    Fa <- min(max(Fa, 0), 1 - 1e-16)
    Fb <- min(max(Fb, 0), 1 - 1e-16)
    
    ##if bounds collapse, return LB(failsafe)
    if (Fb <= Fa) {
      mat[i, ] <- LB[i]
    } else {
      u <- runif(nn, Fa, Fb)
      mat[i, ] <- qinvgauss(u, mean = mu, shape = lambda)
    }
  }
  mat
}

##p controls how extreme the cap is
em_path_core <- function(obs, R, nc, K, iters, mu0, lambda0, p=0.99) {
  m <- length(obs); n <- m + nc
  T2 <- sum(obs); T3 <- sum(1 / obs)
  mu <- mu0; lam <- lambda0
  
  mu_path  <- numeric(iters)
  lam_path <- numeric(iters)
  
  for (s in seq_len(iters)) {
    
    #new: compute upper bound UB as high conditional quantile of Z | Z >= R
    # UB = qIG( F(R) + p*(1 - F(R)) )
    FR <- pinvgauss(R, mean = mu, shape = lam)
    FR <- min(max(FR, 0), 1 - 1e-16)
    UB <- qinvgauss(FR + p * (1 - FR), mean = mu, shape = lam)
    
    Z  <- rIGt(nn = K, mu = mu, lambda = lam, LB = rep(R, nc), UB=UB)
    V2 <- sum(rowMeans(Z))
    V3 <- sum(rowMeans(1 / Z))
    
    mu_new  <- (T2 + V2) / n
    denom   <- mu_new * (T3 + V3) - n
    if (!is.finite(denom) || abs(denom) < .Machine$double.eps^0.5)
      denom <- sign(denom) * .Machine$double.eps^0.5
    
    lam_new <- (n * mu_new) / denom
    
    mu <- mu_new
    lam <- lam_new
    
    mu_path[s]  <- mu
    lam_path[s] <- lam
  }
  list(mu_path = mu_path, lam_path = lam_path)
}

## ========== MCEM with burn-in (your main estimator) ==========
mcem_type2_IG <- function(obs, R, nc, K, iters, mu0, lambda0, burn_frac) {
  paths <- em_path_core(obs, R, nc, K, iters, mu0, lambda0)
  mu_path  <- paths$mu_path
  lam_path <- paths$lam_path
  
  burn <- floor(iters * burn_frac)
  if (burn >= iters) burn <- iters - 1
  
  if (burn < iters) {
    mu_hat     <- mean(mu_path[(burn + 1):iters])
    lambda_hat <- mean(lam_path[(burn + 1):iters])
  } else {
    mu_hat     <- mu_path[iters]
    lambda_hat <- lam_path[iters]
  }
  c(mu_hat = mu_hat, lambda_hat = lambda_hat)
}

## ========== One run: tt datasets ==========
run_once <- function(n, mu_true, lambda_true, cens_frac,
                     tt, jj, K,
                     mu0, lambda0, burn_frac) {
  r  <- as.integer((1 - cens_frac) * n)
  MU  <- numeric(tt)
  LAM <- numeric(tt)
  
  for (t in seq_len(tt)) {
    x  <- rinvgauss(n, mean = mu_true, shape = lambda_true)
    xs <- sort(x)
    obs <- xs[1:r]
    R   <- xs[r]
    nc  <- n - r
    
    est <- mcem_type2_IG(obs, R, nc, K, jj, mu0, lambda0, burn_frac)
    MU[t]  <- est[1]
    LAM[t] <- est[2]
  }
  
  list(MU = MU, LAM = LAM)
}

## ========== Big simulation over NREP ==========
big_simulation <- function(NREP, burn_frac, save_path, n, mu_true,
                           lambda_true, cens_frac, tt, jj, K,
                           mu0, lambda0,
                           log_file = "MCEM_type2_big_sim_results.txt") {
  
  log_path <- file.path(save_path, log_file)
  if (file.exists(log_path)) file.remove(log_path)
  
  res_mu  <- data.frame(avg = numeric(NREP), med = numeric(NREP),
                        lb  = numeric(NREP), ub  = numeric(NREP),
                        cov = numeric(NREP))
  res_lam <- res_mu
  
  pb <- txtProgressBar(min = 0, max = NREP, style = 3)
  start_time <- Sys.time()
  
  for (i in seq_len(NREP)) {
    out <- run_once(n, mu_true, lambda_true, cens_frac,
                    tt, jj, K, mu0, lambda0, burn_frac)
    MU  <- out$MU
    LAM <- out$LAM
    
    m_avg <- mean(MU); m_med <- median(MU)
    m_lb  <- quantile(MU, .025); m_ub  <- quantile(MU, .975)
    m_cov <- as.integer(mu_true >= m_lb & mu_true <= m_ub)
    
    l_avg <- mean(LAM); l_med <- median(LAM)
    l_lb  <- quantile(LAM, .025); l_ub  <- quantile(LAM, .975)
    l_cov <- as.integer(lambda_true >= l_lb & lambda_true <= l_ub)
    
    res_mu[i, ]  <- c(m_avg, m_med, m_lb, m_ub, m_cov)
    res_lam[i, ] <- c(l_avg, l_med, l_lb, l_ub, l_cov)
    
    row_i <- data.frame(
      rep  = i,
      m_avg = m_avg, m_med = m_med,
      m_lb  = as.numeric(m_lb), m_ub = as.numeric(m_ub), m_cov = m_cov,
      l_avg = l_avg, l_med = l_med,
      l_lb  = as.numeric(l_lb), l_ub = as.numeric(l_ub), l_cov = l_cov
    )
    
    write.table(row_i, file = log_path, sep = "\t",
                row.names = FALSE, col.names = (i == 1), append = (i > 1))
    
    setTxtProgressBar(pb, i)
    if (i %% 10 == 0) {
      elapsed <- difftime(Sys.time(), start_time, units = "mins")
      cat(sprintf("\n%d / %d (%.1f%%) | Elapsed: %.2f min\n",
                  i, NREP, 100 * i/NREP, as.numeric(elapsed)))
    }
  }
  close(pb)
  
  final_mu  <- colMeans(res_mu)
  final_lam <- colMeans(res_lam)
  
  wb <- createWorkbook()
  addWorksheet(wb, "MU");      writeData(wb, "MU", res_mu)
  addWorksheet(wb, "LAMBDA");  writeData(wb, "LAMBDA", res_lam)
  addWorksheet(wb, "Overall")
  final_df <- rbind(MU_mean_over_reps = final_mu,
                    LAM_mean_over_reps = final_lam)
  writeData(wb, "Overall", final_df)
  
  fname <- file.path(save_path, "MCEM_type2_big_sim_results.xlsx")
  saveWorkbook(wb, fname, overwrite = TRUE)
  
  list(mu = res_mu, lambda = res_lam, final = final_df, log_file = log_path)
}

## ========== Trace + IG plot for ONE dataset ==========
trace_and_IG_plots <- function(n, mu_true, lambda_true, cens_frac,
                               K, jj, mu0, lambda0,
                               burn_frac, save_path, prefix) {
  dir.create(save_path, showWarnings = FALSE, recursive = TRUE)
  
  r  <- as.integer((1 - cens_frac) * n)
  x  <- rinvgauss(n, mean = mu_true, shape = lambda_true)
  xs <- sort(x)
  obs <- xs[1:r]
  R   <- xs[r]
  nc  <- n - r
  
  # IG data plot
  jpeg(file.path(save_path, paste0(prefix, "_IG_data.jpg")))
  hist(x, breaks = 30, freq = FALSE,
       main = "Inverse Gaussian sample vs true density", xlab = "x")
  curve(dinvgauss(x, mean = mu_true, shape = lambda_true),
        add = TRUE, lwd = 2)
  dev.off()
  
  # EM path
  paths <- em_path_core(obs, R, nc, K, jj, mu0, lambda0)
  mu_path  <- paths$mu_path
  lam_path <- paths$lam_path
  burn <- floor(jj * burn_frac); if (burn >= jj) burn <- jj - 1
  
  # μ trace
  jpeg(file.path(save_path, paste0(prefix, "_mu_trace.jpg")))
  plot(seq_len(jj), mu_path, type = "l",
       xlab = "EM iteration", ylab = expression(mu),
       main = expression("Trace plot of " * mu))
  abline(v = burn, lty = 2, col = "grey"); abline(h = mu_true, lty = 3)
  dev.off()
  
  # λ trace
  jpeg(file.path(save_path, paste0(prefix, "_lambda_trace.jpg")))
  plot(seq_len(jj), lam_path, type = "l",
       xlab = "EM iteration", ylab = expression(lambda),
       main = expression("Trace plot of " * lambda))
  abline(v = burn, lty = 2, col = "grey"); abline(h = lambda_true, lty = 3)
  dev.off()
}

## ========== Wrapper: run everything & make density plots ==========
run_scenario_with_plots <- function(
    NREP, burn_frac, save_path,
    n, mu_true, lambda_true, cens_frac,
    tt, jj, K,
    mu0, lambda0,
    log_file = "MCEM_type2_incremental_log.txt",
    prefix = "scenario1"
) {
  trace_and_IG_plots(
    n, mu_true, lambda_true, cens_frac,
    K, jj, mu0, lambda0,
    burn_frac, save_path, prefix
  )
  
  RESULT <- big_simulation(
    NREP, burn_frac, save_path,
    n, mu_true, lambda_true, cens_frac,
    tt, jj, K, mu0, lambda0, log_file
  )
  
  mu_hat  <- RESULT$mu$avg
  lam_hat <- RESULT$lambda$avg
  
  jpeg(file.path(save_path, paste0(prefix, "_density_MU.jpg")))
  plot(density(mu_hat),
       xlab = expression(hat(mu)),
       main = expression("Density of " * hat(mu)))
  abline(v = mu_true, lty = 2)
  dev.off()
  
  jpeg(file.path(save_path, paste0(prefix, "_density_LAMBDA.jpg")))
  plot(density(lam_hat),
       xlab = expression(hat(lambda)),
       main = expression("Density of " * hat(lambda)))
  abline(v = lambda_true, lty = 2)
  dev.off()
  
  RESULT
}

save_path <- "/Users/mdibrahimtahashilder/Desktop/Project Results/Phi=5/mu=0.5, lam=2.5/10pct/"
RESULT <- run_scenario_with_plots(
  NREP      = 1000,
  burn_frac = 0.35,
  save_path = save_path,
  n         = 20,
  mu_true   = 0.5,
  lambda_true = 2.5,
  cens_frac = 0.10,
  tt        = 100,
  jj        = 200,
  K         = 1500,
  mu0       = 0.6,
  lambda0   = 2.6,
  log_file  = "MCEM_type2_incremental_log.txt",
  prefix    = "mu0.5_lam2.5_c10"
)
