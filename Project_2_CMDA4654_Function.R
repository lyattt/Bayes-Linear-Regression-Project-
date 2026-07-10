
bayes_lm <- function(X, y, sigma2 = NULL, tau2 = 100) {
  # Convert inputs to matrices
  X <- as.matrix(X)
  y <- as.matrix(y)
  
  # Add intercept column
  X <- cbind(Intercept = 1, X)
  
  n <- nrow(X)
  p <- ncol(X)
  
  # Estimate sigma^2 using linear algebra if not provided
  if (is.null(sigma2)) {
    beta_ols <- solve(t(X) %*% X) %*% t(X) %*% y
    residuals <- y - X %*% beta_ols
    sigma2 <- as.numeric(t(residuals) %*% residuals / (n - p))
  }
  
  # Prior: beta ~ N(0, tau2 * I)
  I <- diag(p)
  
  # Posterior covariance
  posterior_cov <- solve((t(X) %*% X) / sigma2 + I / tau2)
  
  # Posterior mean
  posterior_mean <- posterior_cov %*% ((t(X) %*% y) / sigma2)
  
  # Posterior standard errors
  posterior_se <- sqrt(diag(posterior_cov))
  
  # 95% credible intervals
  lower <- posterior_mean - 1.96 * posterior_se
  upper <- posterior_mean + 1.96 * posterior_se
  
  # Summary table
  table <- data.frame(
    Estimate = as.numeric(posterior_mean),
    Std_Error = posterior_se,
    Lower_95 = as.numeric(lower),
    Upper_95 = as.numeric(upper)
  )
  
  rownames(table) <- colnames(X)
  
  return(list(
    coefficients = table,
    posterior_mean = posterior_mean,
    posterior_cov = posterior_cov,
    sigma2 = sigma2,
    tau2 = tau2
  ))
}

