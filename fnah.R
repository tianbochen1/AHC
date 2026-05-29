rho_AH <- function(u, alpha = 0.5, psi = 1) {
  huber_sym <- function(v, psi) {
    ifelse(abs(v) <= psi, 0.5 * v^2, psi * (abs(v) - 0.5 * psi))
  }
  
  pos <- (u >= 0)
  out <- numeric(length(u))
  out[pos]  <- alpha * huber_sym(u[pos], psi)
  out[!pos] <- (1 - alpha) * huber_sym(-u[!pos], psi)
  out
}

rho_AH2 <- function(u, alpha = 0.5, psi = 1) {
  huber_sym <- function(v, psi) {
    ifelse(abs(v) <= psi, 0.5 * v^2, psi * (abs(v) - 0.5 * psi))
  }
  
  pos <- (u >= 0)
  out <- numeric(length(u))
  out[pos]  <- alpha * huber_sym(u[pos], psi)
  out[!pos] <- (1 - alpha) * huber_sym(-u[!pos], psi)
  out*(1/psi)
  
}

obj_AH <- function(beta, y, X, alpha = 0.5, psi = 1) {
  r <- y - as.numeric(X %*% beta)
  sum(rho_AH(r, alpha = alpha, psi = psi))
}

obj_AH2 <- function(beta, y, X, alpha = 0.5, psi = 1) {
  r <- y - as.numeric(X %*% beta)
  sum(rho_AH2(r, alpha = alpha, psi = psi))
}


fit_AH <- function(y, X, alpha = 0.5, psi = 1) {
  beta0 <- as.numeric(qr.solve(X, y))
  
  opt <- optim(
    par = beta0,
    fn = obj_AH,
    y = y,
    X = X,
    alpha = alpha,
    psi = psi,
    method = "BFGS",
    control = list(maxit = 500)
  )
  
  opt$par
}

fit_AH2 <- function(y, X, alpha = 0.5, psi = 1) {
  beta0 <- as.numeric(qr.solve(X, y))
  
  opt <- optim(
    par = beta0,
    fn = obj_AH2,
    y = y,
    X = X,
    alpha = alpha,
    psi = psi,
    method = "BFGS",
    control = list(maxit = 500)
  )
  
  opt$par
}


compute_z <- function(beta_hat, n) {
  complex(
    real = 0.5 * sqrt(n) * beta_hat[2],
    imaginary = -0.5 * sqrt(n) * beta_hat[3]
  )
}


AH_coherence <- function(y1, y2, omega_vec, alpha_vec, psi = 2,
                         kernel = "gaussian", bw = 0.05,
                         reflect_order = 2) {
  n <- length(y1)
  stopifnot(length(y2) == n)
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  stopifnot(reflect_order >= 0)
  
  t_idx <- 1:n
  
  coh_mat <- matrix(
    NA_real_,
    nrow = length(alpha_vec),
    ncol = length(omega_vec)
  )
  rownames(coh_mat) <- paste0("alpha=", alpha_vec)
  colnames(coh_mat) <- paste0("omega=", round(omega_vec, 4))
  
  kernel_fun <- switch(
    kernel,
    gaussian = function(x) exp(-0.5 * (x / bw)^2),
    uniform  = function(x) as.numeric(abs(x) <= bw),
    bartlett = function(x) pmax(1 - abs(x / bw), 0),
    stop("Unknown kernel")
  )
  
  for (ia in seq_along(alpha_vec)) {
    alpha <- alpha_vec[ia]
    
    z1_vec <- complex(length(omega_vec))
    z2_vec <- complex(length(omega_vec))
    
    # raw AH transforms
    for (j in seq_along(omega_vec)) {
      omega <- omega_vec[j]
      X <- cbind(
        1,
        cos(2 * pi * omega * t_idx),
        sin(2 * pi * omega * t_idx)
      )
      
      beta1 <- fit_AH(y1, X, alpha = alpha, psi = psi)
      beta2 <- fit_AH(y2, X, alpha = alpha, psi = psi)
      
      z1_vec[j] <- compute_z(beta1, n)
      z2_vec[j] <- compute_z(beta2, n)
    }
    
    # raw AH periodogram / cross-periodogram
    L11 <- Mod(z1_vec)^2
    L22 <- Mod(z2_vec)^2
    L12 <- z1_vec * Conj(z2_vec)
    
    # ------------------------------------------------------------
    # stronger boundary correction:
    # periodic extension + multiple reflections
    #
    # copies:
    #   omega + m       -> same value
    #   -omega + m      -> conjugate value
    # for m = -reflect_order, ..., reflect_order
    # ------------------------------------------------------------
    m_seq <- seq.int(-reflect_order, reflect_order)
    
    omega_aug <- numeric(0)
    L11_aug <- numeric(0)
    L22_aug <- numeric(0)
    L12_aug <- complex(0)
    
    for (m in m_seq) {
      # periodic copies
      omega_aug <- c(omega_aug, omega_vec + m)
      L11_aug   <- c(L11_aug, L11)
      L22_aug   <- c(L22_aug, L22)
      L12_aug   <- c(L12_aug, L12)
      
      # reflected copies
      omega_aug <- c(omega_aug, -omega_vec + m)
      L11_aug   <- c(L11_aug, L11)
      L22_aug   <- c(L22_aug, L22)
      L12_aug   <- c(L12_aug, Conj(L12))
    }
    
    # smoothing across normalized frequencies omega in (0, 0.5)
    for (k in seq_along(omega_vec)) {
      omega0 <- omega_vec[k]
      wts <- kernel_fun(omega_aug - omega0)
      sw <- sum(wts)
      
      if (!is.finite(sw) || sw <= 0) {
        coh_mat[ia, k] <- NA_real_
        next
      }
      
      wts <- wts / sw
      
      f11 <- sum(wts * L11_aug)
      f22 <- sum(wts * L22_aug)
      f12 <- sum(wts * L12_aug)
      
      # numerical guard
      f11 <- Re(f11)
      f22 <- Re(f22)
      
      den <- f11 * f22
      if (!is.finite(den) || den <= 0) {
        coh_mat[ia, k] <- NA_real_
      } else {
        coh_mat[ia, k] <- Mod(f12)^2 / den
      }
    }
  }
  
  if (length(alpha_vec) == 1) {
    coh_mat <- coh_mat[1, ]
  }
  
  coh_mat
}


AH_coherence2 <- function(y1, y2, omega_vec, alpha_vec, psi = 2,
                         kernel = "gaussian", bw = 0.05,
                         reflect_order = 2) {
  n <- length(y1)
  stopifnot(length(y2) == n)
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  stopifnot(reflect_order >= 0)
  
  t_idx <- 1:n
  
  coh_mat <- matrix(
    NA_real_,
    nrow = length(alpha_vec),
    ncol = length(omega_vec)
  )
  rownames(coh_mat) <- paste0("alpha=", alpha_vec)
  colnames(coh_mat) <- paste0("omega=", round(omega_vec, 4))
  
  kernel_fun <- switch(
    kernel,
    gaussian = function(x) exp(-0.5 * (x / bw)^2),
    uniform  = function(x) as.numeric(abs(x) <= bw),
    bartlett = function(x) pmax(1 - abs(x / bw), 0),
    stop("Unknown kernel")
  )
  
  for (ia in seq_along(alpha_vec)) {
    alpha <- alpha_vec[ia]
    
    z1_vec <- complex(length(omega_vec))
    z2_vec <- complex(length(omega_vec))
    
    # raw AH transforms
    for (j in seq_along(omega_vec)) {
      omega <- omega_vec[j]
      X <- cbind(
        1,
        cos(2 * pi * omega * t_idx),
        sin(2 * pi * omega * t_idx)
      )
      
      beta1 <- fit_AH2(y1, X, alpha = alpha, psi = psi)
      beta2 <- fit_AH2(y2, X, alpha = alpha, psi = psi)
      
      z1_vec[j] <- compute_z(beta1, n)
      z2_vec[j] <- compute_z(beta2, n)
    }
    
    # raw AH periodogram / cross-periodogram
    L11 <- Mod(z1_vec)^2
    L22 <- Mod(z2_vec)^2
    L12 <- z1_vec * Conj(z2_vec)
    
    # ------------------------------------------------------------
    # stronger boundary correction:
    # periodic extension + multiple reflections
    #
    # copies:
    #   omega + m       -> same value
    #   -omega + m      -> conjugate value
    # for m = -reflect_order, ..., reflect_order
    # ------------------------------------------------------------
    m_seq <- seq.int(-reflect_order, reflect_order)
    
    omega_aug <- numeric(0)
    L11_aug <- numeric(0)
    L22_aug <- numeric(0)
    L12_aug <- complex(0)
    
    for (m in m_seq) {
      # periodic copies
      omega_aug <- c(omega_aug, omega_vec + m)
      L11_aug   <- c(L11_aug, L11)
      L22_aug   <- c(L22_aug, L22)
      L12_aug   <- c(L12_aug, L12)
      
      # reflected copies
      omega_aug <- c(omega_aug, -omega_vec + m)
      L11_aug   <- c(L11_aug, L11)
      L22_aug   <- c(L22_aug, L22)
      L12_aug   <- c(L12_aug, Conj(L12))
    }
    
    # smoothing across normalized frequencies omega in (0, 0.5)
    for (k in seq_along(omega_vec)) {
      omega0 <- omega_vec[k]
      wts <- kernel_fun(omega_aug - omega0)
      sw <- sum(wts)
      
      if (!is.finite(sw) || sw <= 0) {
        coh_mat[ia, k] <- NA_real_
        next
      }
      
      wts <- wts / sw
      
      f11 <- sum(wts * L11_aug)
      f22 <- sum(wts * L22_aug)
      f12 <- sum(wts * L12_aug)
      
      # numerical guard
      f11 <- Re(f11)
      f22 <- Re(f22)
      
      den <- f11 * f22
      if (!is.finite(den) || den <= 0) {
        coh_mat[ia, k] <- NA_real_
      } else {
        coh_mat[ia, k] <- Mod(f12)^2 / den
      }
    }
  }
  
  if (length(alpha_vec) == 1) {
    coh_mat <- coh_mat[1, ]
  }
  
  coh_mat
}

AH_coherence3 <- function(y1, y2, omega_vec, alpha_vec, psi = c(1,1),
                         kernel = "gaussian", bw = 0.05,
                         reflect_order = 2) {
  n <- length(y1)
  stopifnot(length(y2) == n)
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  stopifnot(reflect_order >= 0)
  
  t_idx <- 1:n
  
  coh_mat <- matrix(
    NA_real_,
    nrow = length(alpha_vec),
    ncol = length(omega_vec)
  )
  rownames(coh_mat) <- paste0("alpha=", alpha_vec)
  colnames(coh_mat) <- paste0("omega=", round(omega_vec, 4))
  
  kernel_fun <- switch(
    kernel,
    gaussian = function(x) exp(-0.5 * (x / bw)^2),
    uniform  = function(x) as.numeric(abs(x) <= bw),
    bartlett = function(x) pmax(1 - abs(x / bw), 0),
    stop("Unknown kernel")
  )
  
  for (ia in seq_along(alpha_vec)) {
    alpha <- alpha_vec[ia]
    
    z1_vec <- complex(length(omega_vec))
    z2_vec <- complex(length(omega_vec))
    
    # raw AH transforms
    for (j in seq_along(omega_vec)) {
      omega <- omega_vec[j]
      X <- cbind(
        1,
        cos(2 * pi * omega * t_idx),
        sin(2 * pi * omega * t_idx)
      )
      
      beta1 <- fit_AH(y1, X, alpha = alpha, psi = psi[1])
      beta2 <- fit_AH(y2, X, alpha = alpha, psi = psi[2])
      
      z1_vec[j] <- compute_z(beta1, n)
      z2_vec[j] <- compute_z(beta2, n)
    }
    
    # raw AH periodogram / cross-periodogram
    L11 <- Mod(z1_vec)^2
    L22 <- Mod(z2_vec)^2
    L12 <- z1_vec * Conj(z2_vec)
    
    # ------------------------------------------------------------
    # stronger boundary correction:
    # periodic extension + multiple reflections
    #
    # copies:
    #   omega + m       -> same value
    #   -omega + m      -> conjugate value
    # for m = -reflect_order, ..., reflect_order
    # ------------------------------------------------------------
    m_seq <- seq.int(-reflect_order, reflect_order)
    
    omega_aug <- numeric(0)
    L11_aug <- numeric(0)
    L22_aug <- numeric(0)
    L12_aug <- complex(0)
    
    for (m in m_seq) {
      # periodic copies
      omega_aug <- c(omega_aug, omega_vec + m)
      L11_aug   <- c(L11_aug, L11)
      L22_aug   <- c(L22_aug, L22)
      L12_aug   <- c(L12_aug, L12)
      
      # reflected copies
      omega_aug <- c(omega_aug, -omega_vec + m)
      L11_aug   <- c(L11_aug, L11)
      L22_aug   <- c(L22_aug, L22)
      L12_aug   <- c(L12_aug, Conj(L12))
    }
    
    # smoothing across normalized frequencies omega in (0, 0.5)
    for (k in seq_along(omega_vec)) {
      omega0 <- omega_vec[k]
      wts <- kernel_fun(omega_aug - omega0)
      sw <- sum(wts)
      
      if (!is.finite(sw) || sw <= 0) {
        coh_mat[ia, k] <- NA_real_
        next
      }
      
      wts <- wts / sw
      
      f11 <- sum(wts * L11_aug)
      f22 <- sum(wts * L22_aug)
      f12 <- sum(wts * L12_aug)
      
      # numerical guard
      f11 <- Re(f11)
      f22 <- Re(f22)
      
      den <- f11 * f22
      if (!is.finite(den) || den <= 0) {
        coh_mat[ia, k] <- NA_real_
      } else {
        coh_mat[ia, k] <- Mod(f12)^2 / den
      }
    }
  }
  
  if (length(alpha_vec) == 1) {
    coh_mat <- coh_mat[1, ]
  }
  
  coh_mat
}


AH_coherence_mat <- function(Y, omega_vec, alpha_vec, psi = 2,
                             kernel = "gaussian", bw = 0.05,
                             reflect_order = 2) {
  Y <- as.matrix(Y)
  d <- ncol(Y)
  
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  stopifnot(reflect_order >= 0)
  
  n_omega <- length(omega_vec)
  n_alpha <- length(alpha_vec)
  
  res <- array(
    NA_real_,
    dim = c(d, d, n_omega, n_alpha),
    dimnames = list(
      paste0("series", 1:d),
      paste0("series", 1:d),
      paste0("omega=", round(omega_vec, 4)),
      paste0("alpha=", alpha_vec)
    )
  )
  
  for (i in 1:d) {
    for (j in i:d) {
      if (i == j) {
        res[i, j, , ] <- 1
      } else {
        tmp <- AH_coherence(
          y1 = Y[, i],
          y2 = Y[, j],
          omega_vec = omega_vec,
          alpha_vec = alpha_vec,
          psi = psi,
          kernel = kernel,
          bw = bw,
          reflect_order = reflect_order
        )
        
        if (n_alpha == 1) {
          res[i, j, , 1] <- tmp
          res[j, i, , 1] <- tmp
        } else {
          res[i, j, , ] <- t(tmp)
          res[j, i, , ] <- t(tmp)
        }
      }
    }
  }
  
  res
}

AH_coherence_mat2 <- function(Y, omega_vec, alpha_vec, psi = 2,
                             kernel = "gaussian", bw = 0.05,
                             reflect_order = 2) {
  Y <- as.matrix(Y)
  d <- ncol(Y)
  
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  stopifnot(reflect_order >= 0)
  
  n_omega <- length(omega_vec)
  n_alpha <- length(alpha_vec)
  
  res <- array(
    NA_real_,
    dim = c(d, d, n_omega, n_alpha),
    dimnames = list(
      paste0("series", 1:d),
      paste0("series", 1:d),
      paste0("omega=", round(omega_vec, 4)),
      paste0("alpha=", alpha_vec)
    )
  )
  
  for (i in 1:d) {
    for (j in i:d) {
      if (i == j) {
        res[i, j, , ] <- 1
      } else {
        tmp <- AH_coherence2(
          y1 = Y[, i],
          y2 = Y[, j],
          omega_vec = omega_vec,
          alpha_vec = alpha_vec,
          psi = psi,
          kernel = kernel,
          bw = bw,
          reflect_order = reflect_order
        )
        
        if (n_alpha == 1) {
          res[i, j, , 1] <- tmp
          res[j, i, , 1] <- tmp
        } else {
          res[i, j, , ] <- t(tmp)
          res[j, i, , ] <- t(tmp)
        }
      }
    }
  }
  
  res
}

AH_cross_periodogram <- function(y1, y2, omega_vec, alpha_vec, psi = 2) {
  n <- length(y1)
  stopifnot(length(y2) == n)
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  
  t_idx <- 1:n
  
  L12_mat <- matrix(
    complex(real = 0, imaginary = 0),
    nrow = length(alpha_vec),
    ncol = length(omega_vec)
  )
  rownames(L12_mat) <- paste0("alpha=", alpha_vec)
  colnames(L12_mat) <- paste0("omega=", round(omega_vec, 4))
  
  for (ia in seq_along(alpha_vec)) {
    alpha <- alpha_vec[ia]
    
    for (j in seq_along(omega_vec)) {
      omega <- omega_vec[j]
      
      X <- cbind(
        1,
        cos(2 * pi * omega * t_idx),
        sin(2 * pi * omega * t_idx)
      )
      
      beta1 <- fit_AH(y1, X, alpha = alpha, psi = psi)
      beta2 <- fit_AH(y2, X, alpha = alpha, psi = psi)
      
      z1 <- compute_z(beta1, n)
      z2 <- compute_z(beta2, n)
      
      L12_mat[ia, j] <- z1 * Conj(z2)
    }
  }
  
  if (length(alpha_vec) == 1) {
    L12_mat <- L12_mat[1, ]
  }
  
  return(L12_mat)
}

AH_cross_periodogram_mat <- function(Y, omega_vec, alpha_vec, psi = 2) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  d <- ncol(Y)
  
  stopifnot(all(omega_vec > 0 & omega_vec < 0.5))
  
  n_omega <- length(omega_vec)
  n_alpha <- length(alpha_vec)
  
  res <- array(
    complex(real = 0, imaginary = 0),
    dim = c(d, d, n_omega, n_alpha),
    dimnames = list(
      paste0("series", 1:d),
      paste0("series", 1:d),
      paste0("omega=", round(omega_vec, 4)),
      paste0("alpha=", alpha_vec)
    )
  )
  
  for (i in 1:d) {
    for (j in i:d) {
      tmp <- AH_cross_periodogram(
        y1 = Y[, i],
        y2 = Y[, j],
        omega_vec = omega_vec,
        alpha_vec = alpha_vec,
        psi = psi
      )
      
      if (n_alpha == 1) {
        res[i, j, , 1] <- tmp
        if (i == j) {
          res[j, i, , 1] <- tmp
        } else {
          res[j, i, , 1] <- Conj(tmp)
        }
      } else {
        res[i, j, , ] <- t(tmp)
        if (i == j) {
          res[j, i, , ] <- t(tmp)
        } else {
          res[j, i, , ] <- Conj(t(tmp))
        }
      }
    }
  }
  
  return(res)
}


gen_p1 <- function(length) {
  n <- length
  
  # P1: bivariate white noise
  # X_t = epsilon_t, epsilon_t ~ N(0, I_2)
  X <- matrix(rnorm(2 * n), nrow = n, ncol = 2)
  colnames(X) <- c("X1", "X2")
  
  return(X)
}

gen_p2 <- function(length) {
  n <- length
  burn_in <- 200
  
  # P2: VAR(1)
  # X_t = A X_{t-1} + epsilon_t
  A <- matrix(c(0.8,  0.7,
                -0.4,  0.6), nrow = 2, byrow = TRUE)
  
  total_n <- n + burn_in
  X <- matrix(0, nrow = total_n, ncol = 2)
  eps <- matrix(rnorm(2 * total_n), nrow = total_n, ncol = 2)
  
  for (t in 2:total_n) {
    X[t, ] <- A %*% X[t - 1, ] + eps[t, ]
  }
  
  X <- X[(burn_in + 1):total_n, , drop = FALSE]
  colnames(X) <- c("X1", "X2")
  
  return(X)
}

gen_p3 <- function(length) {
  n <- length
  burn_in <- 500
  
  # P3: QVAR(1)
  # X_t = A_t X_{t-1} + eta_t
  # A_t = [ 0, 1.5(U_t1 - 0.5);
  #         1.5(U_t2 - 0.5), 0 ]
  # eta_t = (Phi^{-1}(U_t1), Phi^{-1}(U_t2))'
  
  total_n <- n + burn_in
  X <- matrix(0, nrow = total_n, ncol = 2)
  
  U1 <- runif(total_n)
  U2 <- runif(total_n)
  
  for (t in 2:total_n) {
    A_t <- matrix(c(0,               1.5 * (U1[t] - 0.5),
                    1.5 * (U2[t] - 0.5), 0),
                  nrow = 2, byrow = TRUE)
    
    eta_t <- c(qnorm(U1[t]), qnorm(U2[t]))
    
    X[t, ] <- A_t %*% X[t - 1, ] + eta_t
  }
  
  X <- X[(burn_in + 1):total_n, , drop = FALSE]
  colnames(X) <- c("X1", "X2")
  
  return(X)
}


gen_correlated_normals <- function(rho) {
  z1 <- rnorm(1)
  z2 <- rnorm(1)
  c(z1, rho * z1 + sqrt(1 - rho^2) * z2)
}

task1 <- function(n, clu = 1, burn_in = 200) {
  if (!clu %in% 1:3) stop("For task1, 'clu' must be 1, 2, or 3.")
  
  total_n <- n + burn_in
  Y <- matrix(0, nrow = total_n, ncol = 3)
  eps <- matrix(rnorm(3 * total_n), nrow = total_n, ncol = 3)
  
  if (clu == 1) {
    Y <- eps
  }
  
  if (clu == 2) {
    A <- matrix(c(
      0.6,  0.5,  0.0,
      0.2,  0.2,  0.3,
      0.0, -0.5,  0.7
    ), nrow = 3, byrow = TRUE)
    
    for (t in 2:total_n) {
      Y[t, ] <- as.numeric(A %*% Y[t - 1, ] + eps[t, ])
    }
  }
  
  if (clu == 3) {
    A <- matrix(c(
      0.6,  0.5,  0.0,
      -0.2, -0.2,  0.3,
      0.0, -0.5,  0.7
    ), nrow = 3, byrow = TRUE)
    
    for (t in 2:total_n) {
      Y[t, ] <- as.numeric(A %*% Y[t - 1, ] + eps[t, ])
    }
  }
  
  Y <- Y[(burn_in + 1):total_n, , drop = FALSE]
  colnames(Y) <- paste0("Y", 1:3)
  Y
}

task2 <- function(n, clu = 1, burn_in = 500) {
  if (!clu %in% 1:4) stop("For task2, 'clu' must be 1, 2, 3, or 4.")
  
  total_n <- n + burn_in
  Y <- matrix(0, nrow = total_n, ncol = 2)
  
  if (clu == 1) {
    Y <- matrix(rnorm(2 * total_n), nrow = total_n, ncol = 2)
  }
  
  if (clu %in% 2:4) {
    U1 <- runif(total_n)
    U2 <- runif(total_n)
    eta <- cbind(qnorm(U1), qnorm(U2))
    
    coef_scale <- switch(
      as.character(clu),
      "2" =  1.5,
      "3" =  0.5,
      "4" = -0.5
    )
    
    for (t in 2:total_n) {
      A_t <- matrix(c(
        0,                          coef_scale * (U1[t] - 0.5),
        coef_scale * (U2[t] - 0.5), 0
      ), nrow = 2, byrow = TRUE)
      
      Y[t, ] <- as.numeric(A_t %*% Y[t - 1, ] + eta[t, ])
    }
  }
  
  Y <- Y[(burn_in + 1):total_n, , drop = FALSE]
  colnames(Y) <- paste0("Y", 1:2)
  Y
}

task3 <- function(n, clu = 1, burn_in = 500) {
  if (!clu %in% 1:4) stop("For task3, 'clu' must be 1, 2, 3, or 4.")
  
  total_n <- n + burn_in
  
  Y <- matrix(0, nrow = total_n, ncol = 2)
  a <- matrix(0, nrow = total_n, ncol = 2)
  sigma2 <- matrix(0, nrow = total_n, ncol = 2)
  
  sigma2[1, 1] <- 0.01 / (1 - 0.05 - 0.94)
  sigma2[1, 2] <- 0.5 / (1 - 0.2 - 0.5)
  
  rho_t <- numeric(total_n)
  
  if (clu == 1) {
    rho_t[] <- 0.5
  }
  
  if (clu == 2) {
    half <- floor(total_n / 2)
    rho_t[1:half] <- 0.7
    rho_t[(half + 1):total_n] <- -0.9
  }
  
  if (clu == 3) {
    half <- floor(total_n / 2)
    rho_t[1:half] <- 0.9
    rho_t[(half + 1):total_n] <- -0.7
  }
  
  if (clu == 4) {
    for (t in 1:total_n) {
      val <- 0.99 / log(t + 2)
      rho_t[t] <- if (t %% 2 == 1) val else -val
    }
  }
  
  rho_t <- pmin(pmax(rho_t, -0.999), 0.999)
  
  for (t in 2:total_n) {
    sigma2[t, 1] <- 0.01 + 0.05 * a[t - 1, 1]^2 + 0.94 * sigma2[t - 1, 1]
    sigma2[t, 2] <- 0.5  + 0.2  * a[t - 1, 2]^2 + 0.5  * sigma2[t - 1, 2]
    
    eps_t <- gen_correlated_normals(rho_t[t])
    
    a[t, 1] <- sqrt(sigma2[t, 1]) * eps_t[1]
    a[t, 2] <- sqrt(sigma2[t, 2]) * eps_t[2]
    
    Y[t, ] <- a[t, ]
  }
  
  Y <- Y[(burn_in + 1):total_n, , drop = FALSE]
  colnames(Y) <- paste0("Y", 1:2)
  Y
}

mse_mat <- function(A, B) {
  diff <- A - B
  sqrt( mean(diff^2, na.rm = TRUE))
}

DTW <- function(Y1, Y2, normalize = TRUE) {
  Y1 <- as.matrix(Y1)
  Y2 <- as.matrix(Y2)
  
  if (ncol(Y1) != ncol(Y2)) {
    stop("Y1 and Y2 must have the same number of components.")
  }
  
  n1 <- nrow(Y1)
  n2 <- nrow(Y2)
  d  <- ncol(Y1)
  
  # Local cost matrix:
  # one common warping path is used for all dimensions,
  # and the pointwise dissimilarity is the Euclidean distance
  # between the d-dimensional observations.
  cost_mat <- matrix(0, nrow = n1, ncol = n2)
  for (i in 1:n1) {
    diff_mat <- sweep(Y2, 2, Y1[i, ], "-")
    cost_mat[i, ] <- sqrt(rowSums(diff_mat^2))
  }
  
  # DTW on the local cost matrix
  fit <- dtw::dtw(cost_mat, distance.only = TRUE)
  
  if (normalize) {
    return(fit$normalizedDistance)
  } else {
    return(fit$distance)
  }
}

oc <- function(Y, spans, taper = 0, demean = TRUE, detrend = FALSE,
               pad = 0, fast = TRUE) {
  Y <- as.matrix(Y)
  d <- ncol(Y)
  
  if (d < 2) stop("Y must have at least two components.")
  
  sp <- stats::spec.pgram(
    x = Y,
    spans = spans,
    taper = taper,
    demean = demean,
    detrend = detrend,
    pad = pad,
    fast = fast,
    plot = FALSE
  )
  
  nfreq <- length(sp$freq)
  sqcoh <- sp$coh
  
  if (is.null(dim(sqcoh)) || nrow(sqcoh) != nfreq) {
    stop("Unexpected structure of sp$coh returned by spec.pgram.")
  }
  
  npairs <- d * (d - 1) / 2
  if (ncol(sqcoh) != npairs) {
    stop("The number of columns in sp$coh does not match choose(d, 2).")
  }
  
  OC <- array(
    NA_real_,
    dim = c(d, d, nfreq),
    dimnames = list(
      paste0("series", seq_len(d)),
      paste0("series", seq_len(d)),
      paste0("freq", seq_len(nfreq))
    )
  )
  
  for (k in seq_len(nfreq)) {
    M <- diag(1, d)
    col_id <- 1
    for (j in 2:d) {
      for (i in 1:(j - 1)) {
        val <- sqrt(max(sqcoh[k, col_id], 0))
        M[i, j] <- val
        M[j, i] <- val
        col_id <- col_id + 1
      }
    }
    OC[, , k] <- M
  }
  
  OC
}

lap.spec.new2 = function(y, f, tau=0.5, intercept=F, type=1, weights=NULL, method="fn", n.cores=1) {
  # type 1: squared L2 norm of coefficients
  # type 2: cost difference
  
  rsoid2 <- function(n, f, a, b) {
    p <- length(f)
    tt <- c(1:n)
    one <- rep(1, n)
    tmp <- (one %o% a) * cos(2*pi*(tt %o% f)) + (one %o% b) * sin(2*pi*(tt %o% f))
    tmp <- apply(tmp,1,sum)
    tmp
  }
  
  
  lap.cost<-function(y,tau=0.5,weights=NULL) {
    # cost function of quantile regression
    ns<-length(y)
    if(is.null(weights)) weights<-rep(1,ns)
    tmp<-tau*y
    sel<-which(y < 0)
    if(length(sel) > 0) tmp[sel]<-(tau-1)*y[sel]
    sum(tmp*weights,na.rm=T)
  }
  
  
  qh.parallel<-function(yy,ff,tau,tt,ns,weights,type) {
    # parallel computation of quantile harmonic regression
    # for a single value of tau (and single value of ff)
    # used when intercept = F
    if(ff==0.5) {
      fit<-try(rq(yy ~ 0+cos(2*pi*ff*tt),method=method,tau=tau,weights=weights),silent=T)
      if(length(fit)==1) {
        fit<-NULL
        fit$coefficients<-c(0,0)
      } else {
        fit$coefficients<-c(fit$coefficients,0)
      }
    }
    if(ff==0) {
      fit<-NULL
      fit$coefficients<-c(0,0)
    }
    if(ff != 0.5 & ff>0) {
      fit<-try(rq(yy ~ 0+cos(2*pi*ff*tt)+sin(2*pi*ff*tt),method=method,tau=tau,weights=weights),silent=T)
      if(length(fit)==1) {
        fit<-NULL
        fit$coefficients<-c(0,0)
      }
    }
    fit$residuals<-yy-rsoid2(ns,ff,fit$coefficients[1],fit$coefficients[2])
    if(type==1) tmp.coef<-fit$coefficients
    if(type==2) tmp.cost<-lap.cost(fit$residuals,tau=tau,weights=weights)
    rm(fit)
    if(type==1) return(tmp.coef)
    if(type==2) return(tmp.cost)
  }
  
  
  qh.parallel2<-function(yy,ff,tau,tt,ns,weights,type) {
    # parallel computation of quantile harmonic regression
    # for a vector of tau (and single value of ff)
    # used when intercept = T
    if(ff==0.5) {
      fit<-try(rq(yy ~ cos(2*pi*ff*tt),method=method,tau=tau,weights=weights),silient=T)
      if(length(fit)==1) {
        fit<-NULL
        fit$coefficients<-rbind(quantile(yy,probs=tau),rep(0,length(tau)),rep(0,length(tau)))
      } else {
        fit$coefficients<-rbind(fit$coefficients,rep(0,length(tau)))
      }
    }
    if(ff==0) {
      fit<-NULL
      fit$coefficients<-rbind(quantile(yy,probs=tau),rep(0,length(tau)),rep(0,length(tau)))
    }
    if(ff != 0.5 & ff > 0) {
      fit<-try(rq(yy ~ cos(2*pi*ff*tt)+sin(2*pi*ff*tt),method=method,tau=tau,weights=weights),silent=T)
      if(length(fit)==1) {
        fit<-NULL
        fit$coefficients<-rbind(quantile(yy,probs=tau),rep(0,length(tau)),rep(0,length(tau)))
      }
    }
    fit$coefficients<-matrix(fit$coefficients,ncol=length(tau))
    if(type==1) tmp.coef<-matrix(fit$coefficients[-1,],ncol=length(tau))
    if(type==2) {
      if(length(tau)==1) fit$coefficients<-matrix(fit$coefficients,ncol=1)
      tmp.cost<-rep(NA,length(tau))
      for(i.tau in c(1:length(tau))) {
        tmp.resid<-yy-fit$coefficients[1,i.tau]-rsoid2(ns,ff,fit$coefficients[2,i.tau],fit$coefficients[3,i.tau])
        tmp.cost[i.tau]<-lap.cost(tmp.resid,tau=tau[i.tau],weights=weights)
      }
      rm(tmp.resid)
    }
    rm(fit)
    if(type==1) return(tmp.coef)
    if(type==2) return(tmp.cost)
  }
  
  
  ns<-length(y)
  nf<-length(f)
  tt<-c(1:ns)
  ntau<-length(tau)
  
  if(n.cores>1) {
    library(foreach) 
    library(doParallel) # libraries required for parallel computing
    classify.cl <- makeCluster(n.cores)
    registerDoParallel(classify.cl) 
  }
  
  
  if(is.null(weights)) weights<-rep(1,ns)
  
  
  yy<-y
  if(intercept) {
    
    if(type==1) coef<-array(NA,dim=c(ntau,2,nf))
    if(type==2) { 
      cost<-matrix(NA,ntau,nf)
      fit<-rq(yy ~ 1,method=method,tau=tau,weights=weights)
      if(ntau==1) fit$coefficients<-matrix(fit$coefficients,ncol=1)
      cost0<-rep(NA,ntau)
      for(i.tau in c(1:ntau)) cost0[i.tau]<-lap.cost(yy-fit$coefficients[,i.tau],tau=tau[i.tau],weights=weights)
    }
    
    if(n.cores>1) {
      tmp<-foreach(i=1:nf,.packages="quantreg") %dopar% { qh.parallel2(yy,f[i],tau=tau,tt,ns,weights,type) }
    } else {
      library(foreach)
      tmp<-foreach(i=1:nf,.packages="quantreg") %do% { qh.parallel2(yy,f[i],tau=tau,tt,ns,weights,type) }
    }
    if(type==1) {
      out<-lapply(tmp,FUN=function(x) {apply(x^2,2,sum)})
      out<-matrix(unlist(out),ncol=ntau,byrow=T)
      out<-out*ns/4
    }
    if(type==2) {
      out<-matrix(unlist(tmp),ncol=ntau,byrow=T)
      out<-matrix(rep(cost0,nf),ncol=ntau,byrow=T)-out
    }
    
  } else {
    
    out<-NULL
    for(i.tau in c(1:ntau)) {
      if(type==1) coef<-matrix(NA,ncol=2,nrow=nf)
      if(type==2) yy<-y-quantile(y,probs=tau[i.tau],na.rm=T)
      cost0<-lap.cost(yy,tau=tau[i.tau],weights=weights)
      if(n.cores>1) {
        tmp<-foreach(i=1:nf,.packages="quantreg") %dopar% { qh.parallel(yy,f[i],tau=tau[i.tau],tt,ns,weights,type) }
      } else {
        library(foreach)
        tmp<-foreach(i=1:nf,.packages="quantreg") %do% { qh.parallel(yy,f[i],tau=tau[i.tau],tt,ns,weights,type) }
      }
      if(type==1) {
        coef<-matrix(unlist(tmp),ncol=2,byrow=T)
        out<-cbind(out,apply(coef^2,1,sum)*ns/4)
      }
      if(type==2) {
        cost<-c(unlist(tmp))
        out<-cbind(out,cost0-cost)
      }
    }
    
  }
  
  if(n.cores>1) stopCluster(classify.cl)
  
  out[out<0]<-0
  if(ntau==1) out<-c(out)
  out
  
}

os = function(y){
  d = dim(y)[2]
  res = matrix(0,0.5*length(y[,1]),d)
  for(i in 1:d){
    res[,i] = smooth.spline( spec.pgram(y[,i],plot=F)$spec)$y
  }
  return(res)
}
  

lp = function(y){
  d = dim(y)[2]
  n = dim(y)[1]
  freq <- c(0:(n - 1)) / n 
  freq <- freq[freq>0 & freq <0.5]
  res = matrix(0,length(freq),d)
  for(i in 1:d){
    res[,i] = smooth.spline(lap.spec.new2(y[,i],freq,0.5,intercept=T,type=1,n.cores=1))$y
  }
  return(res)
}

task4 <- function(n, clu = 1, burn_in = 500, lambda = 3, pers = 0.95) {
  # clu = 1 : class (b) common i.i.d. scale for components 1 and 2
  # clu = 2 : class (c) common persistent scale for components 1 and 2
  # clu = 3 : class (d) common persistent scale for components 1 and 3
  # clu = 4 : class (e) common persistent scale for all three components
  
  if (!clu %in% 1:4) {
    stop("For task4, 'clu' must be 1, 2, 3, or 4.")
  }
  if (lambda <= 1) {
    stop("'lambda' should be > 1.")
  }
  if (pers <= 0 || pers >= 1) {
    stop("'pers' should be in (0, 1).")
  }
  
  total_n <- n + burn_in
  
  # i.i.d. Gaussian carrier
  eps <- matrix(rnorm(3 * total_n), nrow = total_n, ncol = 3)
  
  # ------------------------------------------------------------
  # Common i.i.d. scale modulator:
  # M_t^iid = [lambda * B_t + (1-B_t)] / sqrt((1+lambda^2)/2),
  # B_t ~ Bernoulli(0.5)
  # ------------------------------------------------------------
  B <- rbinom(total_n, size = 1, prob = 0.5)
  M_iid <- (lambda * B + (1 - B)) / sqrt((1 + lambda^2) / 2)
  
  # ------------------------------------------------------------
  # Common persistent scale modulator:
  # S_t in {1, lambda}, symmetric 2-state Markov chain
  # P(S_t = same as S_{t-1}) = pers
  # normalized to have second moment 1
  # ------------------------------------------------------------
  S <- numeric(total_n)
  S[1] <- sample(c(1, lambda), size = 1)
  for (t in 2:total_n) {
    if (runif(1) < pers) {
      S[t] <- S[t - 1]
    } else {
      S[t] <- ifelse(S[t - 1] == 1, lambda, 1)
    }
  }
  M_mc <- S / sqrt((1 + lambda^2) / 2)
  
  Y <- matrix(0, nrow = total_n, ncol = 3)
  
  if (clu == 1) {
    # class (b): common i.i.d. scale for components 1 and 2
    Y[, 1] <- M_iid * eps[, 1]
    Y[, 2] <- M_iid * eps[, 2]
    Y[, 3] <- eps[, 3]
  }
  
  if (clu == 2) {
    # class (c): common persistent scale for components 1 and 2
    Y[, 1] <- M_mc * eps[, 1]
    Y[, 2] <- M_mc * eps[, 2]
    Y[, 3] <- eps[, 3]
  }
  
  if (clu == 3) {
    # class (d): common persistent scale for components 1 and 3
    Y[, 1] <- M_mc * eps[, 1]
    Y[, 2] <- eps[, 2]
    Y[, 3] <- M_mc * eps[, 3]
  }
  
  if (clu == 4) {
    # class (e): common persistent scale for all three components
    Y[, 1] <- M_mc * eps[, 1]
    Y[, 2] <- M_mc * eps[, 2]
    Y[, 3] <- M_mc * eps[, 3]
  }
  
  Y <- Y[(burn_in + 1):total_n, , drop = FALSE]
  colnames(Y) <- paste0("Y", 1:3)
  Y
}

rmse <- function(y1, y2) {
  sqrt(mean((y1 - y2)^2))
}

type1 = function(yt,out){
  yt[floor(runif(1,length(yt),n=1))] = out
  return(yt)}

type2 = function(yt,out,len){
  ind = floor(runif(1,length(yt)-len,n=1))
  yt[ind:(ind+len-1)] = yt[ind:(ind+len-1)]+ out
  return(yt)}


type3 = function(yt,out,len){
  ind = floor(runif(1,length(yt)-len,n=1))
  yt[ind:(ind+len-1)] = yt[ind:(ind+len-1)]*out
  return(yt)}

wavelet_feature_bivariate <- function(Y, wf = "la8", J = NULL) {
  Y <- as.matrix(Y)
  
  if (ncol(Y) != 2) {
    stop("Y must be a numeric matrix/data.frame with exactly 2 columns.")
  }
  if (!is.numeric(Y)) {
    stop("Y must be numeric.")
  }
  if (anyNA(Y)) {
    stop("Y contains NA. Please remove or impute missing values first.")
  }
  
  n <- nrow(Y)
  if (n < 8) {
    stop("Time series is too short for wavelet decomposition.")
  }
  
  # 默认分解层数
  Jmax <- floor(log2(n)) - 1
  if (Jmax < 1) {
    stop("Series is too short to choose a valid wavelet level J.")
  }
  if (is.null(J)) {
    J <- min(5, Jmax)
  } else {
    J <- min(J, Jmax)
  }
  
  y1 <- as.numeric(Y[, 1])
  y2 <- as.numeric(Y[, 2])
  
  # MODWT
  mod1 <- modwt(y1, wf = wf, n.levels = J)
  mod2 <- modwt(y2, wf = wf, n.levels = J)
  
  # 各尺度 wavelet variance
  wv1 <- numeric(J)
  wv2 <- numeric(J)
  
  # 各尺度两个分量之间的 wavelet correlation
  wc12 <- numeric(J)
  
  for (j in seq_len(J)) {
    w1 <- mod1[[j]]
    w2 <- mod2[[j]]
    
    wv1[j] <- mean(w1^2, na.rm = TRUE)
    wv2[j] <- mean(w2^2, na.rm = TRUE)
    wc12[j] <- suppressWarnings(cor(w1, w2, use = "complete.obs"))
    
    if (is.na(wc12[j])) wc12[j] <- 0
  }
  
  feature <- c(wv1, wv2, wc12)
  
  names(feature) <- c(
    paste0("wv_Y1_L", 1:J),
    paste0("wv_Y2_L", 1:J),
    paste0("wcorr_Y1Y2_L", 1:J)
  )
  
  return(feature)
}



wavelet_feature_matrix <- function(Y, wf = "d4", J = NULL) {
  Y <- as.matrix(Y)
  
  if (!is.numeric(Y)) {
    stop("Y must be a numeric matrix.")
  }
  if (anyNA(Y)) {
    stop("Y contains NA values.")
  }
  
  n <- nrow(Y)
  d <- ncol(Y)
  
  if (d < 2) {
    stop("Y must have at least 2 columns.")
  }
  
  # 最大允许分解层数
  Jmax <- floor(log2(n))
  if (Jmax < 1) {
    stop("The series is too short for wavelet decomposition.")
  }
  
  if (is.null(J)) {
    J <- Jmax
  } else {
    J <- min(J, Jmax)
  }
  
  # 对每个分量做 MODWT
  modwt_list <- lapply(seq_len(d), function(j) {
    modwt(Y[, j], wf = wf, n.levels = J)
  })
  
  # 列名：先 variances，再 correlations
  var_names <- paste0("wv_", seq_len(d))
  pair_idx <- combn(d, 2)
  cor_names <- apply(pair_idx, 2, function(idx) {
    paste0("wc_", idx[1], "_", idx[2])
  })
  col_names <- c(var_names, cor_names)
  
  # 特征矩阵
  feat_mat <- matrix(NA_real_, nrow = J, ncol = length(col_names))
  colnames(feat_mat) <- col_names
  rownames(feat_mat) <- paste0("scale_", seq_len(J))
  
  for (j in seq_len(J)) {
    # wavelet variances
    for (k in seq_len(d)) {
      w <- modwt_list[[k]][[j]]
      feat_mat[j, k] <- mean(w^2, na.rm = TRUE)
    }
    
    # wavelet correlations
    if (ncol(pair_idx) > 0) {
      for (m in seq_len(ncol(pair_idx))) {
        a <- pair_idx[1, m]
        b <- pair_idx[2, m]
        wa <- modwt_list[[a]][[j]]
        wb <- modwt_list[[b]][[j]]
        feat_mat[j, d + m] <- suppressWarnings(cor(wa, wb, use = "complete.obs"))
      }
    }
  }
  
  return(feat_mat)
}


cluster_count <- function(tru, res) {
  if (length(tru) != length(res)) {
    stop("tru and res must have the same length.")
  }
  
  tab <- table(res, tru)
  print(tab)
  
  list(
    cluster1_true1 = sum(res == 1 & tru == 1),
    cluster1_true2 = sum(res == 1 & tru == 2),
    cluster2_true1 = sum(res == 2 & tru == 1),
    cluster2_true2 = sum(res == 2 & tru == 2)
  )
}