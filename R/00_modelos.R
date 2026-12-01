# Los tres muestreadores comparten el esquema: n_iter iteraciones, se descartan las primeras burn
# y despues se guarda una de cada thin. Solo sobre las guardadas se acumulan trazas,
# momentos por pixel, medias por lotes (para ESS y error de Monte Carlo) y sumas para WAIC.

n_guardadas <- function(cfg) (cfg$n_iter - cfg$burn) %/% cfg$thin
toca_guardar <- function(t, cfg) t > cfg$burn && (t - cfg$burn) %% cfg$thin == 0

# ---- Acumulador por pixel ----

crear_acum <- function(n_val, n_ll, n_g, n_lotes = 50) {
  e <- new.env()
  e$b <- max(n_g %/% n_lotes, 1)
  e$n_lotes <- n_g %/% e$b
  e$n <- 0
  e$s1 <- numeric(n_val); e$s2 <- numeric(n_val); e$lote <- numeric(n_val)
  e$medias <- matrix(0, n_val, e$n_lotes)
  e$w1 <- numeric(n_ll); e$wl <- numeric(n_ll); e$wl2 <- numeric(n_ll)
  e
}

acumular <- function(e, x, ll) {
  e$n <- e$n + 1
  e$s1 <- e$s1 + x; e$s2 <- e$s2 + x^2; e$lote <- e$lote + x
  if (e$n %% e$b == 0 && e$n / e$b <= e$n_lotes) {
    e$medias[, e$n / e$b] <- e$lote / e$b
    e$lote <- numeric(length(e$lote))
  }
  e$w1 <- e$w1 + exp(ll); e$wl <- e$wl + ll; e$wl2 <- e$wl2 + ll^2
}

# ---- Ising: Gibbs + intercambio aproximado ----

S_ising <- function(x, g) sum(x * as.vector(g$A %*% x)) / 2

# barrido de Gibbs por colores; campo = y * log((1 - rho) / rho) / 2, o NULL para el modelo sin datos
barrido_ising <- function(x, beta, g, campo = NULL) {
  for (k in 1:2) {
    idx <- g$clases[[k]]
    eta <- 2 * beta * as.vector(g$A_clase[[k]] %*% x)
    if (!is.null(campo)) eta <- eta + 2 * campo[idx]
    x[idx] <- 2 * (runif(length(idx)) < 1 / (1 + exp(-eta))) - 1
  }
  x
}

r_beta_truncada <- function(a, b, sup = 0.5) qbeta(runif(1) * pbeta(sup, a, b), a, b)

correr_ising <- function(y, g, cfg, ini, beta_fijo = NULL) {
  x <- ini$x; beta <- if (is.null(beta_fijo)) ini$beta else beta_fijo; rho <- ini$rho
  n_g <- n_guardadas(cfg)
  traza <- matrix(NA_real_, n_g, 4, dimnames = list(NULL, c("beta", "rho", "S", "loglik")))
  ac <- crear_acum(g$P, g$P, n_g); acept <- 0; gi <- 0

  for (t in seq_len(cfg$n_iter)) {
    x <- barrido_ising(x, beta, g, campo = y * log((1 - rho) / rho) / 2)

    m <- sum(x != y)
    rho <- r_beta_truncada(cfg$a_rho + m, cfg$b_rho + g$P - m)

    Sx <- S_ising(x, g)
    if (is.null(beta_fijo)) {
      beta_prop <- beta + rnorm(1, 0, cfg$delta)
      if (beta_prop > 0) {
        x_aux <- x
        for (k in seq_len(cfg$K)) x_aux <- barrido_ising(x_aux, beta_prop, g)
        log_alfa <- dgamma(beta_prop, cfg$a_beta, cfg$b_beta, log = TRUE) -
          dgamma(beta, cfg$a_beta, cfg$b_beta, log = TRUE) +
          (beta_prop - beta) * (Sx - S_ising(x_aux, g))
        if (log(runif(1)) < log_alfa) { beta <- beta_prop; acept <- acept + 1 }
      }
    }

    if (toca_guardar(t, cfg)) {
      gi <- gi + 1
      ll <- ifelse(x != y, log(rho), log1p(-rho))
      traza[gi, ] <- c(beta, rho, Sx, sum(ll))
      acumular(ac, as.numeric(x == 1), ll)
    }
  }
  list(traza = traza, acum = as.list(ac), aceptacion = acept / cfg$n_iter)
}

# ---- Log-determinante de Q = tau I + lambda L ----

# log|Q| = P log(lambda) + f(kappa), con f(kappa) = log|L + kappa I| y kappa = tau / lambda.
# f se calcula por Cholesky disperso en una rejilla de log(kappa) y se interpola con un spline cubico:
# asi cada paso de Metropolis-Hastings no necesita una factorizacion nueva (unos 17 ms cada una).
# Se interpola f - log(kappa), que es suave; fuera de la rejilla se factoriza directamente.
crear_logdet <- function(g, rango = c(-28, 14), n_nodos = 600) {
  ch <- Cholesky(g$L, perm = TRUE, LDL = FALSE, Imult = 1)
  f_directo <- function(kappa) {
    ch <<- update(ch, g$L, mult = kappa)
    as.numeric(determinant(ch, sqrt = FALSE)$modulus)
  }
  u <- seq(rango[1], rango[2], length.out = n_nodos)
  h <- splinefun(u, sapply(exp(u), f_directo) - u, method = "fmm")
  f <- function(kappa) {
    lk <- log(kappa)
    if (lk < rango[1] || lk > rango[2]) f_directo(kappa) else lk + h(lk)
  }
  logdet <- function(tau, lambda) g$P * log(lambda) + f(tau / lambda)
  attr(logdet, "directo") <- function(tau, lambda) g$P * log(lambda) + f_directo(tau / lambda)
  logdet
}

# ---- GMRF en escala de grises ----

correr_gmrf <- function(y, g, cfg, ini, pixeles, logdet, lambda_fijo = NULL) {
  P <- g$P
  x <- ini$x; mu <- ini$mu; tau <- ini$tau; sigma2 <- ini$sigma2
  lambda <- if (is.null(lambda_fijo)) ini$lambda else lambda_fijo
  n_g <- n_guardadas(cfg)
  traza <- matrix(NA_real_, n_g, 5, dimnames = list(NULL, c("mu", "tau", "lambda", "sigma2", "loglik")))
  traza_x <- matrix(NA_real_, n_g, length(pixeles))
  ac <- crear_acum(P, P, n_g); acept <- c(tau = 0, lambda = 0); gi <- 0
  ld <- logdet(tau, lambda)

  for (t in seq_len(cfg$n_iter)) {
    # x_i | resto, por colores
    for (k in 1:2) {
      idx <- g$clases[[k]]
      prec <- 1 / sigma2 + tau + lambda * g$d[idx]
      media <- (y[idx] / sigma2 + tau * mu + lambda * as.vector(g$A_clase[[k]] %*% x)) / prec
      x[idx] <- media + rnorm(length(idx)) / sqrt(prec)
    }

    sigma2 <- 1 / rgamma(1, cfg$a_sigma + P / 2, cfg$b_sigma + sum((y - x)^2) / 2)

    prec_mu <- 1 / cfg$s2_mu + tau * P
    mu <- rnorm(1, (cfg$m_mu / cfg$s2_mu + tau * sum(x)) / prec_mu, 1 / sqrt(prec_mu))

    # tau y lambda: caminata aleatoria en escala log (el jacobiano aporta log(prop / actual))
    ss_mu <- sum((x - mu)^2)
    ss_L <- sum(x * as.vector(g$L %*% x))

    tau_prop <- tau * exp(cfg$delta_tau * rnorm(1))
    ld_prop <- logdet(tau_prop, lambda)
    log_alfa <- 0.5 * (ld_prop - ld) - 0.5 * (tau_prop - tau) * ss_mu +
      cfg$a_tau * log(tau_prop / tau) - cfg$b_tau * (tau_prop - tau)
    if (log(runif(1)) < log_alfa) { tau <- tau_prop; ld <- ld_prop; acept["tau"] <- acept["tau"] + 1 }

    if (is.null(lambda_fijo)) {
      lambda_prop <- lambda * exp(cfg$delta_lambda * rnorm(1))
      ld_prop <- logdet(tau, lambda_prop)
      log_alfa <- 0.5 * (ld_prop - ld) - 0.5 * (lambda_prop - lambda) * ss_L +
        cfg$a_lambda * log(lambda_prop / lambda) - cfg$b_lambda * (lambda_prop - lambda)
      if (log(runif(1)) < log_alfa) { lambda <- lambda_prop; ld <- ld_prop; acept["lambda"] <- acept["lambda"] + 1 }
    }

    if (toca_guardar(t, cfg)) {
      gi <- gi + 1
      ll <- dnorm(y, x, sqrt(sigma2), log = TRUE)
      traza[gi, ] <- c(mu, tau, lambda, sigma2, sum(ll))
      traza_x[gi, ] <- x[pixeles]
      acumular(ac, x, ll)
    }
  }
  list(traza = traza, traza_x = traza_x, acum = as.list(ac), aceptacion = acept / cfg$n_iter)
}

# ---- GMRF multivariado RGB ----

canales <- c("R", "G", "B")
tri <- which(upper.tri(diag(3), diag = TRUE), arr.ind = TRUE)
nombres_tri <- function(pref) paste0(pref, "_", canales[tri[, 1]], canales[tri[, 2]])

loglik_rgb_pixel <- function(R, Sigma) {
  Sigma_inv <- solve(Sigma)
  -1.5 * log(2 * pi) - 0.5 * as.numeric(determinant(Sigma)$modulus) - 0.5 * rowSums((R %*% Sigma_inv) * R)
}

correr_rgb <- function(Y, g, cfg, ini, pixeles, logdet, lambda_fijo = NULL) {
  P <- g$P
  X <- ini$X; mu <- ini$mu; Omega <- ini$Omega; Sigma <- ini$Sigma
  lambda <- if (is.null(lambda_fijo)) ini$lambda else lambda_fijo
  nombres <- c(paste0("mu_", canales), "lambda", nombres_tri("Sigma"), nombres_tri("Omega"), "loglik")
  n_g <- n_guardadas(cfg)
  traza <- matrix(NA_real_, n_g, length(nombres), dimnames = list(NULL, nombres))
  traza_x <- array(NA_real_, c(n_g, length(pixeles), 3))
  ac <- crear_acum(3 * P, P, n_g); acept <- 0; gi <- 0
  V_mu_inv <- solve(cfg$V_mu); S_omega_inv <- solve(cfg$S_omega)
  ld <- logdet(1, lambda)
  # solo hay tres matrices de covarianza condicional distintas: una por numero de vecinos
  grupos <- lapply(1:2, function(k) lapply(2:4, function(d) which(g$d[g$clases[[k]]] == d)))

  for (t in seq_len(cfg$n_iter)) {
    # X_i | resto, por colores
    Sigma_inv <- solve(Sigma)
    Omega_mu <- as.vector(Omega %*% mu)
    for (k in 1:2) {
      idx <- g$clases[[k]]
      lin <- Y[idx, , drop = FALSE] %*% Sigma_inv + lambda * (as.matrix(g$A_clase[[k]] %*% X) %*% Omega)
      lin <- lin + rep(Omega_mu, each = length(idx))
      for (d in 2:4) {
        sub <- grupos[[k]][[d - 1]]
        V <- solve(Sigma_inv + (1 + lambda * d) * Omega)
        X[idx[sub], ] <- lin[sub, , drop = FALSE] %*% V + matrix(rnorm(3 * length(sub)), ncol = 3) %*% chol(V)
      }
    }

    R <- Y - X
    Sigma <- solve(rWishart(1, cfg$nu_eps + P, solve(cfg$S_eps + crossprod(R)))[, , 1])

    V_post <- solve(V_mu_inv + P * Omega)
    mu <- as.vector(V_post %*% (V_mu_inv %*% cfg$m_mu + Omega %*% colSums(X)) + t(chol(V_post)) %*% rnorm(3))

    ZZ <- crossprod(X - rep(mu, each = P))
    XLX <- as.matrix(crossprod(X, g$L %*% X))

    # lambda: caminata aleatoria en escala log sobre p(lambda | x, mu), con Omega integrada;
    # lambda y Omega estan muy correlacionadas a posteriori y la condicional completa casi no se mueve
    if (is.null(lambda_fijo)) {
      lambda_prop <- lambda * exp(cfg$delta_lambda * rnorm(1))
      ld_prop <- logdet(1, lambda_prop)
      ldB <- function(l) as.numeric(determinant(S_omega_inv + ZZ + l * XLX)$modulus)
      log_alfa <- 1.5 * (ld_prop - ld) - 0.5 * (cfg$nu_omega + P) * (ldB(lambda_prop) - ldB(lambda)) +
        cfg$a_lambda * log(lambda_prop / lambda) - cfg$b_lambda * (lambda_prop - lambda)
      if (log(runif(1)) < log_alfa) { lambda <- lambda_prop; ld <- ld_prop; acept <- acept + 1 }
    }

    Omega <- rWishart(1, cfg$nu_omega + P, solve(S_omega_inv + ZZ + lambda * XLX))[, , 1]

    if (toca_guardar(t, cfg)) {
      gi <- gi + 1
      ll <- loglik_rgb_pixel(R, Sigma)
      traza[gi, ] <- c(mu, lambda, Sigma[tri], Omega[tri], sum(ll))
      traza_x[gi, , ] <- X[pixeles, ]
      acumular(ac, as.vector(X), ll)
    }
  }
  list(traza = traza, traza_x = traza_x, acum = as.list(ac), aceptacion = acept / cfg$n_iter)
}

metricas_rgb <- function(X0, Xh, etiqueta) {
  data.frame(imagen = etiqueta, canal = c("total", canales),
             mse = c(mse(X0, Xh), sapply(1:3, function(j) mse(X0[, j], Xh[, j]))),
             snr = c(snr(X0, Xh), sapply(1:3, function(j) snr(X0[, j], Xh[, j]))))
}

# ---- Verosimilitud integrada (imagen latente marginalizada) ----

# L se diagonaliza con la base de cosenos de la rejilla: en esa base los coeficientes de y son
# independientes, con varianza 1 / (tau + lambda e_k) + sigma2, y p(y | hiperparametros) es un producto.
base_espectral <- function(M, N) {
  cosenos <- function(n) {
    C <- cos(pi * outer(seq_len(n) - 0.5, 0:(n - 1)) / n) * sqrt(2 / n)
    C[, 1] <- C[, 1] / sqrt(2)
    C
  }
  list(CM = cosenos(M), CN = cosenos(N), e = valores_propios_L(M, N), P = M * N)
}
a_espectral <- function(img, be) as.vector(crossprod(be$CM, img) %*% be$CN)

loglik_int_gris <- function(yt, be, mu, tau, lambda, sigma2) {
  media <- c(mu * sqrt(be$P), numeric(be$P - 1))
  sum(dnorm(yt, media, sqrt(1 / (tau + lambda * be$e) + sigma2), log = TRUE))
}

# Yt: P x 3 con los coeficientes espectrales de cada canal. W diagonaliza a la vez Sigma y Omega^-1.
loglik_int_rgb <- function(Yt, be, mu, lambda, Sigma, Omega) {
  Ri <- solve(chol(Sigma))
  eg <- eigen(crossprod(Ri, solve(Omega)) %*% Ri, symmetric = TRUE)
  W <- Ri %*% eg$vectors
  Yt[1, ] <- Yt[1, ] - mu * sqrt(be$P)
  V <- outer(1 / (1 + lambda * be$e), eg$values) + 1
  -0.5 * sum(log(2 * pi * V) + (Yt %*% W)^2 / V) + be$P * as.numeric(determinant(W)$modulus)
}
