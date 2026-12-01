source("R/00_utils.R")
source("R/00_modelos.R")

# Verificacion de los tres muestreadores con datos simulados desde el propio modelo:
# si la implementacion es correcta, los parametros verdaderos caen dentro de sus posteriores
# y los intervalos del 95 % cubren cerca del 95 % de los pixeles.

M <- 128; N <- 128
g <- construir_grafo(M, N)
logdet <- crear_logdet(g)
set.seed(2026)

comparar <- function(traza, verdad) {
  m <- traza[, names(verdad), drop = FALSE]
  data.frame(parametro = names(verdad), verdad = verdad, media = colMeans(m),
             q025 = apply(m, 2, quantile, 0.025), q975 = apply(m, 2, quantile, 0.975),
             ess = as.vector(effectiveSize(mcmc(m))), row.names = NULL)
}

# ---- Ising ----

cfg <- list(n_iter = 6000, burn = 1000, thin = 2, K = 20, delta = 0.02, a_beta = 1, b_beta = 1, a_rho = 1, b_rho = 1)
x <- ifelse(runif(g$P) < 0.5, 1, -1)
for (k in 1:1000) x <- barrido_ising(x, 0.4, g)
y <- ifelse(runif(g$P) < 0.10, -x, x)
s <- correr_ising(y, g, cfg, list(x = y, beta = 0.2, rho = 0.25))
v_ising <- cbind(modelo = "ising", comparar(s$traza, c(beta = 0.4, rho = 0.10)))
cat("Ising: aceptacion beta =", round(s$aceptacion, 3), "\n")

# ---- GMRF grises ----

cfg <- list(n_iter = 30000, burn = 5000, thin = 10, delta_tau = 0.3, delta_lambda = 0.04,
            a_sigma = 2, b_sigma = 0.02, m_mu = 0.5, s2_mu = 0.25,
            a_tau = 1, b_tau = 0.01, a_lambda = 1, b_lambda = 0.01)
v <- c(mu = 0.5, tau = 2, lambda = 20, sigma2 = 0.01)
ch <- Cholesky(v["tau"] * Diagonal(g$P) + v["lambda"] * g$L, perm = FALSE, LDL = FALSE)
x <- v["mu"] + as.vector(solve(ch, rnorm(g$P), system = "Lt"))
y <- x + rnorm(g$P, 0, sqrt(v["sigma2"]))
s <- correr_gmrf(y, g, cfg, list(x = y, mu = mean(y), tau = 1, lambda = 5, sigma2 = 0.05), 1, logdet)
xh <- s$acum$s1 / s$acum$n; de <- sqrt(s$acum$s2 / s$acum$n - xh^2)
v_gris <- cbind(modelo = "grises", comparar(s$traza, v))
cat("Grises: aceptacion =", round(s$aceptacion, 3), " cobertura 95% =", round(mean(abs(x - xh) <= 1.96 * de), 3), "\n")

# ---- GMRF RGB ----

cfg <- list(n_iter = 8000, burn = 2000, thin = 3, delta_lambda = 0.3,
            nu_eps = 5, S_eps = 0.02 * diag(3), m_mu = rep(0.5, 3), V_mu = 0.25 * diag(3),
            nu_omega = 4, S_omega = 2.5 * diag(3), a_lambda = 1, b_lambda = 0.1)
lambda <- 20; mu <- c(0.5, 0.4, 0.3)
Omega <- solve(0.5 * matrix(c(1, 0.6, 0.3, 0.6, 1, 0.5, 0.3, 0.5, 1), 3))
Sigma <- 0.01 * matrix(c(1, 0.3, 0, 0.3, 1, 0, 0, 0, 2), 3)
ch <- Cholesky(Diagonal(g$P) + lambda * g$L, perm = FALSE, LDL = FALSE)
U <- as.matrix(solve(ch, matrix(rnorm(3 * g$P), g$P, 3), system = "Lt"))
X <- sweep(U %*% chol(solve(Omega)), 2, mu, "+")
Y <- X + matrix(rnorm(3 * g$P), g$P, 3) %*% chol(Sigma)
s <- correr_rgb(Y, g, cfg, list(X = Y, mu = colMeans(Y), Omega = diag(3), lambda = 5, Sigma = 0.05 * diag(3)), 1:2, logdet)
Xh <- matrix(s$acum$s1 / s$acum$n, g$P, 3); de <- sqrt(matrix(s$acum$s2 / s$acum$n, g$P, 3) - Xh^2)
verdad <- setNames(c(mu, lambda, Sigma[tri], Omega[tri]), setdiff(colnames(s$traza), "loglik"))
v_rgb <- cbind(modelo = "rgb", comparar(s$traza, verdad))
cat("RGB: aceptacion lambda =", round(s$aceptacion, 3), " cobertura 95% =", round(mean(abs(X - Xh) <= 1.96 * de), 3), "\n")

validacion <- rbind(v_ising, v_gris, v_rgb)
validacion$dentro <- with(validacion, verdad >= q025 & verdad <= q975)
write.csv(validacion, "resultados/validacion.csv", row.names = FALSE)
print(validacion, digits = 4)
