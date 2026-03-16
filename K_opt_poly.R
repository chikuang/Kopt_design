library(CVXR)

# ============================================================
# K-optimal design for polynomial regression via CVXR 1.8.1
# robust version
# ============================================================

kopt_poly_cvxr <- function(d,
                           interval = c(-1, 1),
                           N = 101,
                           tol = 1e-5,
                           solver = "SCS",
                           verbose = FALSE) {
  stopifnot(length(interval) == 2)
  a <- interval[1]
  b <- interval[2]
  stopifnot(a < b)
  
  # grid
  u <- seq(a, b, length.out = N)
  p <- d + 1
  m <- N
  
  # build A_i = f(x_i) f(x_i)^T
  A_list <- lapply(u, function(x) {
    f <- x^(0:d)
    tcrossprod(f)
  })
  
  # variables
  v <- Variable(m, nonneg = TRUE)
  t_var <- Variable(1)
  
  # build A(v) = sum_i v_i A_i
  Aexpr <- v[1] * A_list[[1]]
  if (m >= 2) {
    for (i in 2:m) {
      Aexpr <- Aexpr + v[i] * A_list[[i]]
    }
  }
  
  I_p <- diag(p)
  
  # SDP constraints
  constraints <- list(
    (Aexpr - I_p) %>>% 0,
    (t_var * I_p - Aexpr) %>>% 0
  )
  
  prob <- Problem(Minimize(t_var), constraints)
  
  # solve
  opt_val <- psolve(prob, solver = solver, verbose = verbose)
  
  # status
  stat <- status(prob)
  if (!(stat %in% c("optimal", "optimal_inaccurate"))) {
    stop(sprintf("CVXR failed. status = %s", stat))
  }
  
  # retrieve v
  v_opt <- as.numeric(value(v))
  v_opt[v_opt < 0] <- 0
  
  # normalize
  w_opt <- v_opt / sum(v_opt)
  
  # final information matrix
  A_w <- matrix(0, p, p)
  for (i in seq_len(m)) {
    A_w <- A_w + w_opt[i] * A_list[[i]]
  }
  
  eigvals <- eigen(A_w, symmetric = TRUE, only.values = TRUE)$values
  kappa_A <- max(eigvals) / min(eigvals)
  
  support_idx <- which(w_opt > tol)
  design <- data.frame(
    x = u[support_idx],
    w = w_opt[support_idx]
  )
  
  list(
    d = d,
    interval = interval,
    N = N,
    design = design,
    weights = w_opt,
    grid = u,
    info_mat = A_w,
    eigvals = eigvals,
    kappa = kappa_A,
    status = stat,
    objective_value = opt_val
  )
}

print_kopt_result <- function(res, digits = 6) {
  cat("\n====================================================\n")
  cat(sprintf("Degree d = %d, interval = [%g, %g], N = %d\n",
              res$d, res$interval[1], res$interval[2], res$N))
  cat(sprintf("Solver status: %s\n", res$status))
  cat(sprintf("Objective value = %.10f\n", res$objective_value))
  cat(sprintf("Condition number kappa(A(w)) = %.10f\n", res$kappa))
  cat("Support points and weights:\n")
  print(round(res$design, digits))
  cat("Information matrix A(w):\n")
  print(round(res$info_mat, digits))
  invisible(res)
}

res_d1 <- kopt_poly_cvxr(d = 1, interval = c(-1, 1), N = 21, tol = 1e-5)
print_kopt_result(res_d1)


res_d1 <- kopt_poly_cvxr(d = 1, interval = c(-1, 1), N = 101, tol = 1e-5)
res_d2 <- kopt_poly_cvxr(d = 2, interval = c(-1, 1), N = 101, tol = 1e-5)
res_d3 <- kopt_poly_cvxr(d = 3, interval = c(-1, 1), N = 101, tol = 1e-5)

print_kopt_result(res_d1)
print_kopt_result(res_d2)
print_kopt_result(res_d3)



res_list <- lapply(1:5, function(dd) {
  kopt_poly_cvxr(d = dd, interval = c(-1, 1), N = 101, tol = 1e-5)
})

summary_tab <- do.call(rbind, lapply(res_list, function(res) {
  data.frame(
    d = res$d,
    objective = res$objective_value,
    kappa = res$kappa,
    n_support = nrow(res$design)
  )
}))

print(summary_tab)