source("R/00_utils.R")
source("R/00_modelos.R")

# ---- Configuracion ----

cfg <- list(
  sigma0 = c(0.05, 0.10, 0.20),
  semilla = 2026,
  n_iter = 60000, burn = 10000, thin = 10, n_cadenas = 3,
  # elegidas con corridas piloto para aceptaciones cercanas al 40 %
  delta_tau = 2.5, delta_lambda = 0.03,
  a_sigma = 2, b_sigma = 0.02,
  m_mu = 0.5, s2_mu = 0.25,
  a_tau = 1, b_tau = 0.01,
  a_lambda = 1, b_lambda = 0.01,
  factores_lambda = c(0.1, 1, 10)
)
cfg_sens <- modifyList(cfg, list(n_iter = 12000, burn = 2000, thin = 5))

# ---- Datos ----

x0_img <- leer_gris("imagenes/camera_grises.png")
M <- nrow(x0_img); N <- ncol(x0_img)
g <- construir_grafo(M, N)
x0 <- img_a_vec(x0_img)
logdet <- crear_logdet(g)
be <- base_espectral(M, N)

# verificacion del log-determinante (spline y Cholesky directo) contra los valores propios exactos
stopifnot(abs(logdet(2, 30) - sum(log(2 + 30 * be$e))) < 1e-3,
          abs(attr(logdet, "directo")(2, 30) - sum(log(2 + 30 * be$e))) < 1e-6)

# pixeles para intervalos de credibilidad: rejilla fija, definida sin mirar la imagen
pos <- expand.grid(fila = round(M * c(0.25, 0.5, 0.75)), col = round(N * c(0.25, 0.5, 0.75)))
pixeles <- (pos$col - 1) * M + pos$fila
borde <- es_borde(x0, g, tol = 0.1)
hiper <- c("mu", "tau", "lambda", "sigma2")

# ---- Escenarios de ruido ----

resultados <- list(); resumen <- list(); metricas <- list(); intervalos <- list()
familias <- list(); loglik <- list(); criterios <- list()

for (e in seq_along(cfg$sigma0)) {
  sigma0 <- cfg$sigma0[e]
  set.seed(cfg$semilla + e)
  y <- x0 + rnorm(g$P, 0, sigma0)

  inis <- list(list(x = y, mu = mean(y), tau = 1, lambda = 10, sigma2 = var(y) / 2),
               list(x = rep(mean(y), g$P), mu = 0, tau = 20, lambda = 300, sigma2 = var(y) / 20),
               list(x = y, mu = 1, tau = 0.01, lambda = 100, sigma2 = var(y)))[seq_len(cfg$n_cadenas)]
  t0 <- Sys.time()
  cadenas <- lapply(inis, function(ini) correr_gmrf(y, g, cfg, ini, pixeles, logdet))
  minutos <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  acums <- lapply(cadenas, `[[`, "acum")
  pix <- resumen_pixeles(acums)
  x_hat <- pix$media; de_post <- pix$de
  trazas <- lapply(cadenas, `[[`, "traza")
  mx <- do.call(rbind, lapply(cadenas, `[[`, "traza_x"))
  todo <- do.call(rbind, trazas)
  r <- resumen_cadenas(trazas)

  resumen[[e]] <- cbind(sigma0 = sigma0, sigma2_0 = sigma0^2, r)
  familias[[e]] <- cbind(sigma0 = sigma0, diagnostico_familias(c(
    lapply(setNames(hiper, hiper), function(p) familia_de(r, paste0("^", p, "$"))), list(x = pix[c("ess", "emc")]))))
  loglik[[e]] <- data.frame(sigma0 = sigma0, t(resumen_loglik(trazas)))

  # criterios con verosimilitud condicional p(y | x, sigma2) e integrada p(y | mu, tau, lambda, sigma2)
  pm <- colMeans(todo)
  dic_cond <- calc_dic(todo[, "loglik"], sum(dnorm(y, x_hat, sqrt(pm["sigma2"]), log = TRUE)))
  yt <- a_espectral(vec_a_img(y, M, N), be)
  ll_int <- apply(todo, 1, function(p) loglik_int_gris(yt, be, p["mu"], p["tau"], p["lambda"], p["sigma2"]))
  dic_int <- calc_dic(ll_int, loglik_int_gris(yt, be, pm["mu"], pm["tau"], pm["lambda"], pm["sigma2"]))
  # referencia sin dependencia espacial: y_i iid normal (2 parametros), evaluada en el maximo verosimil
  dic_iid <- -2 * sum(dnorm(y, mean(y), sqrt(mean((y - mean(y))^2)), log = TRUE)) + 2 * 2
  criterios[[e]] <- data.frame(sigma0 = sigma0, t(calc_waic(acums)),
                               p_dic_cond = dic_cond[["p_dic"]], dic_cond = dic_cond[["dic"]],
                               p_dic_int = dic_int[["p_dic"]], dic_int = dic_int[["dic"]], dic_int_sin_espacio = dic_iid)

  intervalos[[e]] <- data.frame(sigma0 = sigma0, fila = pos$fila, col = pos$col,
                                original = x0[pixeles], observado = y[pixeles],
                                media = colMeans(mx), de = apply(mx, 2, sd),
                                q025 = apply(mx, 2, quantile, 0.025), q975 = apply(mx, 2, quantile, 0.975))
  intervalos[[e]]$cubre <- with(intervalos[[e]], original >= q025 & original <= q975)
  acept <- rowMeans(sapply(cadenas, `[[`, "aceptacion"))
  metricas[[e]] <- data.frame(
    sigma0 = sigma0,
    mse_contaminada = mse(x0, y), mse_restaurada = mse(x0, x_hat),
    snr_contaminada = snr(x0, y), snr_restaurada = snr(x0, x_hat),
    mse_borde_contaminada = mse(x0[borde], y[borde]), mse_borde_restaurada = mse(x0[borde], x_hat[borde]),
    mse_interior_contaminada = mse(x0[!borde], y[!borde]), mse_interior_restaurada = mse(x0[!borde], x_hat[!borde]),
    de_post_media = mean(de_post), de_post_borde = mean(de_post[borde]), de_post_interior = mean(de_post[!borde]),
    cobertura_95 = mean(abs(x0 - x_hat) <= 1.96 * de_post),
    aceptacion_tau = acept["tau"], aceptacion_lambda = acept["lambda"], minutos = minutos, row.names = NULL)
  resultados[[e]] <- list(sigma0 = sigma0, y = y, x_hat = x_hat, de_post = de_post, trazas = trazas, traza_x = mx)

  graficar_trazas(lapply(trazas, function(m) m[, hiper]), sprintf("figuras/grises_trazas_sigma%02d.png", round(100 * sigma0)))
  cat(sprintf("sigma0 = %.2f listo en %.1f min\n", sigma0, minutos))
}

unir <- function(l) do.call(rbind, l)
resumen <- unir(resumen); metricas <- unir(metricas); intervalos <- unir(intervalos)
write.csv(resumen, "resultados/grises_resumen.csv", row.names = FALSE)
write.csv(metricas, "resultados/grises_metricas.csv", row.names = FALSE)
write.csv(intervalos, "resultados/grises_intervalos.csv", row.names = FALSE)
write.csv(unir(familias), "resultados/grises_diagnostico_familias.csv", row.names = FALSE)
write.csv(unir(loglik), "resultados/grises_loglik.csv", row.names = FALSE)
write.csv(unir(criterios), "resultados/grises_criterios.csv", row.names = FALSE)

# ---- Sensibilidad a lambda (sigma0 = 0.10, lambda fijo en multiplos de su media posterior) ----

y <- resultados[[2]]$y
lambda_ref <- resumen$media[resumen$sigma0 == 0.10 & resumen$parametro == "lambda"]
set.seed(cfg$semilla + 100)
sens <- unir(lapply(cfg$factores_lambda, function(f) {
  s <- correr_gmrf(y, g, cfg_sens, list(x = y, mu = mean(y), tau = 1, lambda = 10, sigma2 = var(y) / 2),
                   pixeles, logdet, lambda_fijo = f * lambda_ref)
  xh <- s$acum$s1 / s$acum$n
  resultados[[paste0("sens_", f)]] <<- xh
  pm <- colMeans(s$traza)
  data.frame(factor = f, lambda = f * lambda_ref, mse = mse(x0, xh), snr = snr(x0, xh),
             mse_borde = mse(x0[borde], xh[borde]), mse_interior = mse(x0[!borde], xh[!borde]),
             tau_media = pm["tau"], sigma2_media = pm["sigma2"], row.names = NULL)
}))
write.csv(sens, "resultados/grises_sensibilidad_lambda.csv", row.names = FALSE)

saveRDS(list(cfg = cfg, x0 = x0, borde = borde, pixeles = pos, resultados = resultados), "resultados/grises_cadenas.rds")

# ---- Figuras ----

esc <- seq_along(cfg$sigma0)
graficar_loglik(lapply(resultados[esc], `[[`, "trazas"), sprintf("sigma0 = %.2f", cfg$sigma0), "figuras/grises_loglik.png")

imgs <- list(); tit <- character()
for (e in esc) {
  r <- resultados[[e]]
  imgs <- c(imgs, list(vec_a_img(x0, M, N), vec_a_img(r$y, M, N), vec_a_img(r$x_hat, M, N),
                       mapa_color(vec_a_img(r$de_post, M, N)),
                       mapa_color(vec_a_img(abs(x0 - r$x_hat), M, N), c(0, 0.5))))
  tit <- c(tit, "Original", sprintf("Contaminada (sigma0 = %.2f)", r$sigma0), "Restaurada",
           sprintf("DE posterior (%.3f a %.3f)", min(r$de_post), max(r$de_post)), "|Error|")
}
panel_imagenes(imgs, tit, "figuras/grises_comparacion.png", ncol = 5)

panel_imagenes(c(list(vec_a_img(y, M, N)), lapply(cfg$factores_lambda, function(f) vec_a_img(resultados[[paste0("sens_", f)]], M, N))),
               c("Contaminada", sprintf("lambda = %.0f", cfg$factores_lambda * lambda_ref)),
               "figuras/grises_sensibilidad_lambda.png", ncol = 4)

png("figuras/grises_intervalos.png", width = 2200, height = 800, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
for (s in cfg$sigma0) {
  d <- intervalos[intervalos$sigma0 == s, ]
  k <- seq_len(nrow(d))
  plot(k, d$media, ylim = range(c(d$q025, d$q975, d$observado, d$original)), pch = 19, col = "#1A3A5A",
       xlab = "Pixel seleccionado", ylab = "Intensidad", main = sprintf("IC 95%% (sigma0 = %.2f)", s), xaxt = "n")
  axis(1, at = k, labels = paste0("(", d$fila, ",", d$col, ")"), las = 2, cex.axis = 0.6)
  segments(k, d$q025, k, d$q975, col = "#1A3A5A", lwd = 2)
  points(k, d$original, pch = 4, col = "red3", lwd = 2)
  points(k, d$observado, pch = 1, col = "grey50")
  legend("topleft", c("Media posterior", "Original", "Observado"), pch = c(19, 4, 1),
         col = c("#1A3A5A", "red3", "grey50"), bty = "n", cex = 0.7)
}
dev.off()

options(width = 160)
print(resumen, digits = 4); print(metricas, digits = 4); print(unir(familias), digits = 4)
print(unir(loglik), digits = 6); print(unir(criterios), digits = 6); print(intervalos, digits = 3); print(sens, digits = 4)
