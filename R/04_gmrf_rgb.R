source("R/00_utils.R")
source("R/00_modelos.R")

# ---- Configuracion ----

cfg <- list(
  sigma0 = c(0.05, 0.10, 0.20),
  semilla = 2026,
  n_iter = 80000, burn = 5000, thin = 15, n_cadenas = 3,
  delta_lambda = 0.3,
  nu_eps = 5, S_eps = 0.02 * diag(3),
  m_mu = rep(0.5, 3), V_mu = 0.25 * diag(3),
  nu_omega = 4, S_omega = 2.5 * diag(3),
  a_lambda = 1, b_lambda = 0.1,
  factores_lambda = c(0.1, 1, 10)
)
cfg_sens <- modifyList(cfg, list(n_iter = 6000, burn = 1000, thin = 5))

# ---- Datos ----

img0 <- leer_rgb("imagenes/astronaut_rgb.png")
M <- dim(img0)[1]; N <- dim(img0)[2]
g <- construir_grafo(M, N)
X0 <- rgb_a_mat(img0)
logdet <- crear_logdet(g)
be <- base_espectral(M, N)
stopifnot(abs(logdet(1, 30) - sum(log(1 + 30 * be$e))) < 1e-3)

pos <- expand.grid(fila = round(M * c(0.25, 0.5, 0.75)), col = round(N * c(0.25, 0.5, 0.75)))
pixeles <- (pos$col - 1) * M + pos$fila
borde <- es_borde(X0[, 1], g, 0.1) | es_borde(X0[, 2], g, 0.1) | es_borde(X0[, 3], g, 0.1)
a_matriz <- function(v) { m <- matrix(0, 3, 3); m[tri] <- v; m[tri[, 2:1]] <- v; m }

# ---- Escenarios de ruido ----

resultados <- list(); resumen <- list(); metricas <- list(); intervalos <- list(); extra <- list()
familias <- list(); loglik <- list(); criterios <- list()

for (e in seq_along(cfg$sigma0)) {
  sigma0 <- cfg$sigma0[e]
  set.seed(cfg$semilla + e)
  Y <- X0 + matrix(rnorm(3 * g$P, 0, sigma0), g$P, 3)

  v_y <- diag(apply(Y, 2, var))
  inis <- list(list(X = Y, mu = colMeans(Y), Omega = 10 * diag(3), lambda = 5, Sigma = v_y / 2),
               list(X = matrix(colMeans(Y), g$P, 3, byrow = TRUE), mu = rep(0, 3), Omega = diag(3), lambda = 50, Sigma = v_y / 20),
               list(X = Y, mu = rep(1, 3), Omega = 0.1 * diag(3), lambda = 500, Sigma = v_y))[seq_len(cfg$n_cadenas)]
  t0 <- Sys.time()
  cadenas <- lapply(inis, function(ini) correr_rgb(Y, g, cfg, ini, pixeles, logdet))
  minutos <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  acums <- lapply(cadenas, `[[`, "acum")
  pix <- resumen_pixeles(acums)
  X_hat <- matrix(pix$media, g$P, 3); de_post <- matrix(pix$de, g$P, 3)
  trazas <- lapply(cadenas, `[[`, "traza")
  todo <- do.call(rbind, trazas)
  r <- resumen_cadenas(trazas)

  resumen[[e]] <- cbind(sigma0 = sigma0, r)
  familias[[e]] <- cbind(sigma0 = sigma0, diagnostico_familias(list(
    mu = familia_de(r, "^mu_"), lambda = familia_de(r, "^lambda$"), Sigma = familia_de(r, "^Sigma_"),
    Omega = familia_de(r, "^Omega_"), x = pix[c("ess", "emc")])))
  loglik[[e]] <- data.frame(sigma0 = sigma0, t(resumen_loglik(trazas)))

  # criterios con verosimilitud condicional p(y | x, Sigma) e integrada p(y | mu, lambda, Sigma, Omega)
  pm <- colMeans(todo)
  n_mu <- paste0("mu_", canales); n_S <- nombres_tri("Sigma"); n_O <- nombres_tri("Omega")
  dic_cond <- calc_dic(todo[, "loglik"], sum(loglik_rgb_pixel(Y - X_hat, a_matriz(pm[n_S]))))
  Yt <- sapply(1:3, function(j) a_espectral(vec_a_img(Y[, j], M, N), be))
  ll_int <- apply(todo, 1, function(p) loglik_int_rgb(Yt, be, p[n_mu], p["lambda"], a_matriz(p[n_S]), a_matriz(p[n_O])))
  dic_int <- calc_dic(ll_int, loglik_int_rgb(Yt, be, pm[n_mu], pm["lambda"], a_matriz(pm[n_S]), a_matriz(pm[n_O])))
  # referencia sin dependencia espacial: y_i iid normal trivariada (9 parametros), en el maximo verosimil
  S_mv <- crossprod(Y - rep(colMeans(Y), each = g$P)) / g$P
  dic_iid <- g$P * (3 * log(2 * pi) + as.numeric(determinant(S_mv)$modulus) + 3) + 2 * 9
  criterios[[e]] <- data.frame(sigma0 = sigma0, t(calc_waic(acums)),
                               p_dic_cond = dic_cond[["p_dic"]], dic_cond = dic_cond[["dic"]],
                               p_dic_int = dic_int[["p_dic"]], dic_int = dic_int[["dic"]], dic_int_sin_espacio = dic_iid)

  metricas[[e]] <- cbind(sigma0 = sigma0, rbind(metricas_rgb(X0, Y, "contaminada"), metricas_rgb(X0, X_hat, "restaurada")))
  extra[[e]] <- data.frame(
    sigma0 = sigma0,
    mse_borde_contaminada = mse(X0[borde, ], Y[borde, ]), mse_borde_restaurada = mse(X0[borde, ], X_hat[borde, ]),
    mse_interior_contaminada = mse(X0[!borde, ], Y[!borde, ]), mse_interior_restaurada = mse(X0[!borde, ], X_hat[!borde, ]),
    de_post_borde = mean(de_post[borde, ]), de_post_interior = mean(de_post[!borde, ]),
    cobertura_95 = mean(abs(X0 - X_hat) <= 1.96 * de_post),
    aceptacion_lambda = mean(sapply(cadenas, `[[`, "aceptacion")), minutos = minutos)

  mx <- do.call(rbind, lapply(cadenas, function(c) matrix(c$traza_x, ncol = 3 * length(pixeles))))
  intervalos[[e]] <- data.frame(sigma0 = sigma0, fila = rep(pos$fila, 3), col = rep(pos$col, 3),
                                canal = rep(canales, each = length(pixeles)),
                                original = as.vector(X0[pixeles, ]), observado = as.vector(Y[pixeles, ]),
                                media = colMeans(mx), de = apply(mx, 2, sd),
                                q025 = apply(mx, 2, quantile, 0.025), q975 = apply(mx, 2, quantile, 0.975))
  intervalos[[e]]$cubre <- with(intervalos[[e]], original >= q025 & original <= q975)
  resultados[[e]] <- list(sigma0 = sigma0, Y = Y, X_hat = X_hat, de_post = de_post, trazas = trazas)

  graficar_trazas(lapply(trazas, function(m) m[, c("mu_R", "lambda", "Sigma_RR", "Sigma_RG", "Omega_RR", "Omega_RG")]),
                  sprintf("figuras/rgb_trazas_sigma%02d.png", round(100 * sigma0)))
  cat(sprintf("sigma0 = %.2f listo en %.1f min\n", sigma0, minutos))
}

unir <- function(l) do.call(rbind, l)
resumen <- unir(resumen); metricas <- unir(metricas); intervalos <- unir(intervalos); extra <- unir(extra)
write.csv(resumen, "resultados/rgb_resumen.csv", row.names = FALSE)
write.csv(metricas, "resultados/rgb_metricas.csv", row.names = FALSE)
write.csv(extra, "resultados/rgb_metricas_regiones.csv", row.names = FALSE)
write.csv(intervalos, "resultados/rgb_intervalos.csv", row.names = FALSE)
write.csv(unir(familias), "resultados/rgb_diagnostico_familias.csv", row.names = FALSE)
write.csv(unir(loglik), "resultados/rgb_loglik.csv", row.names = FALSE)
write.csv(unir(criterios), "resultados/rgb_criterios.csv", row.names = FALSE)

# ---- Sensibilidad a lambda (sigma0 = 0.10, lambda fijo en multiplos de su media posterior) ----

Y <- resultados[[2]]$Y
lambda_ref <- resumen$media[resumen$sigma0 == 0.10 & resumen$parametro == "lambda"]
set.seed(cfg$semilla + 100)
sens <- unir(lapply(cfg$factores_lambda, function(f) {
  s <- correr_rgb(Y, g, cfg_sens, list(X = Y, mu = colMeans(Y), Omega = 10 * diag(3), lambda = 5,
                                       Sigma = diag(apply(Y, 2, var)) / 2), pixeles, logdet, lambda_fijo = f * lambda_ref)
  Xh <- matrix(s$acum$s1 / s$acum$n, g$P, 3)
  resultados[[paste0("sens_", f)]] <<- Xh
  data.frame(factor = f, lambda = f * lambda_ref, mse = mse(X0, Xh), snr = snr(X0, Xh),
             mse_borde = mse(X0[borde, ], Xh[borde, ]), mse_interior = mse(X0[!borde, ], Xh[!borde, ]))
}))
write.csv(sens, "resultados/rgb_sensibilidad_lambda.csv", row.names = FALSE)

saveRDS(list(cfg = cfg, X0 = X0, borde = borde, pixeles = pos, resultados = resultados), "resultados/rgb_cadenas.rds")

# ---- Figuras ----

esc <- seq_along(cfg$sigma0)
graficar_loglik(lapply(resultados[esc], `[[`, "trazas"), sprintf("sigma0 = %.2f", cfg$sigma0), "figuras/rgb_loglik.png")

de_total <- function(r) sqrt(rowMeans(r$de_post^2))
imgs <- list(); tit <- character()
for (e in esc) {
  r <- resultados[[e]]
  imgs <- c(imgs, list(mat_a_rgb(X0, M, N), mat_a_rgb(r$Y, M, N), mat_a_rgb(r$X_hat, M, N),
                       mapa_color(vec_a_img(de_total(r), M, N)),
                       mapa_color(vec_a_img(sqrt(rowMeans((X0 - r$X_hat)^2)), M, N), c(0, 0.5))))
  tit <- c(tit, "Original", sprintf("Contaminada (sigma0 = %.2f)", r$sigma0), "Restaurada",
           sprintf("DE posterior (%.3f a %.3f)", min(de_total(r)), max(de_total(r))), "Error RMS")
}
panel_imagenes(imgs, tit, "figuras/rgb_comparacion.png", ncol = 5)

panel_imagenes(c(list(mat_a_rgb(Y, M, N)), lapply(cfg$factores_lambda, function(f) mat_a_rgb(resultados[[paste0("sens_", f)]], M, N))),
               c("Contaminada", sprintf("lambda = %.1f", cfg$factores_lambda * lambda_ref)),
               "figuras/rgb_sensibilidad_lambda.png", ncol = 4)

png("figuras/rgb_intervalos.png", width = 2400, height = 800, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
d <- intervalos[intervalos$sigma0 == 0.10, ]
for (cn in canales) {
  dc <- d[d$canal == cn, ]
  k <- seq_len(nrow(dc))
  plot(k, dc$media, ylim = range(c(d$q025, d$q975, d$original)), pch = 19, col = "#1A3A5A",
       xlab = "Pixel seleccionado", ylab = "Intensidad", main = paste("IC 95%, canal", cn, "(sigma0 = 0.10)"), xaxt = "n")
  axis(1, at = k, labels = paste0("(", dc$fila, ",", dc$col, ")"), las = 2, cex.axis = 0.6)
  segments(k, dc$q025, k, dc$q975, col = "#1A3A5A", lwd = 2)
  points(k, dc$original, pch = 4, col = "red3", lwd = 2)
  points(k, dc$observado, pch = 1, col = "grey50")
}
dev.off()

options(width = 160)
print(resumen, digits = 4); print(metricas, digits = 4); print(extra, digits = 4); print(unir(familias), digits = 4)
print(unir(loglik), digits = 6); print(unir(criterios), digits = 6); print(sens, digits = 4)
