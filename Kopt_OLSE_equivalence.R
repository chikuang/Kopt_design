############################################################
# K-optimal design for cubic polynomial
# Fast solver + equivalence theorem verification
############################################################

rm(list = ls())

############################################################
# Fast solver for cubic K-optimal design
############################################################

Kopt_cubic_fast <- function() {
  
  obj_fun <- function(par) {
    
    a <- par[1]
    alpha <- par[2]
    beta <- 0.5 - alpha
    
    if (a <= 0 || a >= 1 || alpha <= 0 || beta <= 0) return(1e10)
    
    x <- c(-1, -a, a, 1)
    w <- c(alpha, beta, beta, alpha)
    
    M <- matrix(0, 4, 4)
    
    for (i in 1:4) {
      f <- matrix(c(1, x[i], x[i]^2, x[i]^3), ncol = 1)
      M <- M + w[i] * (f %*% t(f))
    }
    
    ev <- eigen(M, symmetric = TRUE)$values
    max(ev) / min(ev)
  }
  
  res <- optim(
    par    = c(0.45, 0.1),
    fn     = obj_fun,
    method = "L-BFGS-B",
    lower  = c(0.01, 0.001),
    upper  = c(0.99, 0.49)
  )
  
  a <- res$par[1]
  alpha <- res$par[2]
  beta <- 0.5 - alpha
  
  x <- c(-1, -a, a, 1)
  w <- c(alpha, beta, beta, alpha)
  
  list(
    a     = a,
    alpha = alpha,
    beta  = beta,
    x     = x,
    w     = w,
    kappa = res$value
  )
}

############################################################
# Solve optimal design
############################################################

res <- Kopt_cubic_fast()

cat("Optimal design:\n")
print(res)

############################################################
# Build information matrix
############################################################

x <- res$x
w <- res$w

M <- matrix(0, 4, 4)

for (i in 1:4) {
  f <- matrix(c(1, x[i], x[i]^2, x[i]^3), ncol = 1)
  M <- M + w[i] * (f %*% t(f))
}

cat("\nInformation matrix:\n")
print(round(M, 6))

############################################################
# Eigen decomposition
############################################################

eig  <- eigen(M, symmetric = TRUE)
lmax <- eig$values[1]
lmin <- eig$values[4]
umax <- eig$vectors[, 1]
umin <- eig$vectors[, 4]

############################################################
# Sensitivity / equivalence function
#
# This is the directional derivative for log(kappa(M)):
# g(x) = (u_max' A(x) u_max)/lambda_max
#      - (u_min' A(x) u_min)/lambda_min
#
# For the optimal design, we expect:
#   g(x) >= 0 for all x,
#   g(x_i) = 0 at support points.
#
# If you want a plot with everything <= 0 and support points at 0,
# simply plot psi(x) = -g(x).
############################################################

g_function <- function(x, umax, umin, lmax, lmin) {
  f <- matrix(c(1, x, x^2, x^3), ncol = 1)
  A_x <- f %*% t(f)
  
  term1 <- as.numeric(t(umax) %*% A_x %*% umax) / lmax
  term2 <- as.numeric(t(umin) %*% A_x %*% umin) / lmin
  
  term1 - term2
}

############################################################
# Evaluate on design space
############################################################

xx <- seq(-1, 1, length.out = 600)

g_val <- sapply(xx, function(z) {
  g_function(z, umax, umin, lmax, lmin)
})

# This is the version you want:
# all values <= 0, support points = 0
psi_val <- -g_val

############################################################
# Check values at support points
############################################################

g_support <- sapply(res$x, function(z) {
  g_function(z, umax, umin, lmax, lmin)
})

psi_support <- -g_support

cat("\nSensitivity g(x) at support points (should be near 0):\n")
print(data.frame(x = round(res$x, 6), g = round(g_support, 10)))

cat("\nNormalized psi(x) = -g(x) at support points (should be near 0):\n")
print(data.frame(x = round(res$x, 6), psi = round(psi_support, 10)))

############################################################
# Plot equivalence theorem verification
############################################################

plot(xx, psi_val,
     type = "l",
     lwd  = 3,
     col  = "blue",
     xlab = "x",
     ylab = expression(psi(x)),
     main = "K-optimal design equivalence function")

abline(h = 0, lty = 2)

points(res$x,
       rep(0, length(res$x)),
       col = "red",
       pch = 19,
       cex = 1.5)

############################################################
# Print summary
############################################################

cat("\nSupport points:\n")
print(round(res$x, 6))

cat("\nWeights:\n")
print(round(res$w, 6))

cat("\nCondition number:\n")
print(res$kappa)