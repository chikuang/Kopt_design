# =========================================================
# Super fast K-optimal design (cubic polynomial)
# search variables: a and alpha
# =========================================================

Kopt_cubic_fast <- function() {
  
  # objective: condition number
  obj_fun <- function(par) {
    
    a <- par[1]
    alpha <- par[2]
    
    # constraint: alpha + beta = 1/2
    beta <- 0.5 - alpha
    
    # invalid region
    if (a <= 0 || a >= 1 || alpha <= 0 || beta <= 0) return(1e10)
    
    x <- c(-1, -a, a, 1)
    w <- c(alpha, beta, beta, alpha)
    
    # build information matrix
    F <- rbind(
      c(1, x[1], x[1]^2, x[1]^3),
      c(1, x[2], x[2]^2, x[2]^3),
      c(1, x[3], x[3]^2, x[3]^3),
      c(1, x[4], x[4]^2, x[4]^3)
    )
    
    M <- matrix(0,4,4)
    
    for(i in 1:4){
      f <- matrix(F[i,], ncol=1)
      M <- M + w[i] * (f %*% t(f))
    }
    
    ev <- eigen(M, symmetric=TRUE)$values
    
    if(min(ev) <= 0) return(1e10)
    
    max(ev) / min(ev)
  }
  
  res <- optim(
    par=c(0.45,0.1),
    fn=obj_fun,
    method="L-BFGS-B",
    lower=c(0.01,0.001),
    upper=c(0.99,0.49)
  )
  
  a <- res$par[1]
  alpha <- res$par[2]
  beta <- 0.5 - alpha
  
  x <- c(-1,-a,a,1)
  w <- c(alpha,beta,beta,alpha)
  
  list(
    a=a,
    alpha=alpha,
    beta=beta,
    support=data.frame(x=x,w=w),
    kappa=res$value
  )
}

res <- Kopt_cubic_fast()

res$support
res$kappa