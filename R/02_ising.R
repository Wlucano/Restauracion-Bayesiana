source("R/00_utils.R")
source("R/00_modelos.R")

# ---- Configuracion ----

cfg <- list(
  rho0 = c(0.05, 0.10, 0.20),
  semilla = 2026,
  n_iter = 22000, burn = 2000, thin = 4, n_cadenas = 3,
  K = 20,
  # una desviacion de propuesta por escenario, elegida con corridas piloto para una aceptacion de beta cercana al 40 %
  delta = c(0.015, 0.0125, 0.010),
  a_beta = 1, b_beta = 1,
  a_rho = 1, b_rho = 1,
  betas_fijos = c(0, 0.25, 0.5, 1, 2)
)
cfg_sens <- modifyList(cfg, list(n_iter = 6000, burn = 1000, thin = 5))

# ---- Datos ----

x0_img <- leer_binaria("imagenes/horse_binaria.png")
M <- nrow(x0_img); N <- ncol(x0_img)
g <- construir_grafo(M, N)
x0 <- img_a_vec(x0_img)
borde <- es_borde(x0, g)

# ---- Escenarios de ruido ----

resultados <- list(); resumen <- list(); metricas <- list(); familias <- list(); loglik <- list(); criterios <- list()

for (e in seq_along(cfg$rho0)) {
  rho0 <- cfg$rho0[e]
  set.seed(cfg$semilla + e)
  y <- ifelse(runif(g$P) < rho0, -x0, x0)

  inis <- list(list(x = y, beta = 0.3, rho = 0.25),
               list(x = ifelse(runif(g$P) < 0.5, 1, -1), beta = 1.5, rho = 0.05),
               list(x = y, beta = 0.8, rho = 0.40))[seq_len(cfg$n_cadenas)]
  t0 <- Sys.time()
  cfg_e <- modifyList(cfg, list(delta = cfg$delta[e]))
  cadenas <- lapply(inis, function(ini) correr_ising(y, g, cfg_e, ini))
  minutos <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  acums <- lapply(cadenas, `[[`, "acum")
  pix <- resumen_pixeles(acums)
  pi_post <- pix$media
  x_hat <- ifelse(pi_post > 0.5, 1, -1)
  trazas <- lapply(cadenas, `[[`, "traza")
  r <- resumen_cadenas(lapply(trazas, function(m) m[, c("beta", "rho", "loglik")]))

  resumen[[e]] <- cbind(rho0 = rho0, r)
  familias[[e]] <- cbind(rho0 = rho0, diagnostico_familias(list(
    beta = familia_de(r, "^beta$"), rho = familia_de(r, "^rho$"), x = pix[c("ess", "emc")])))
  loglik[[e]] <- data.frame(rho0 = rho0, t(resumen_loglik(trazas)))

  # estimacion puntual para el DIC: probabilidad posterior media de cada observacion, p(y_i | y);
  # con la imagen restaurada (discreta) como estimacion puntual pD puede salir negativo
  w <- calc_waic(acums)
  criterios[[e]] <- data.frame(rho0 = rho0, t(w),
                               t(calc_dic(unlist(lapply(trazas, function(m) m[, "loglik"])), w[["lppd"]])))

  metricas[[e]] <- data.frame(
    rho0 = rho0,
    flips_realizados = mean(y != x0),
    acierto_contaminada = mean(y == x0),
    acierto_restaurada = mean(x_hat == x0),
    acierto_borde_contaminada = mean(y[borde] == x0[borde]),
    acierto_borde_restaurada = mean(x_hat[borde] == x0[borde]),
    acierto_interior_contaminada = mean(y[!borde] == x0[!borde]),
    acierto_interior_restaurada = mean(x_hat[!borde] == x0[!borde]),
    incertidumbre_borde = mean(pi_post[borde] * (1 - pi_post[borde])),
    incertidumbre_interior = mean(pi_post[!borde] * (1 - pi_post[!borde])),
    pixeles_sin_variacion = mean(pix$de == 0),
    delta = cfg$delta[e],
    aceptacion_beta = mean(sapply(cadenas, `[[`, "aceptacion")),
    minutos = minutos)
  resultados[[e]] <- list(rho0 = rho0, y = y, pi = pi_post, x_hat = x_hat, trazas = trazas)

  graficar_trazas(lapply(trazas, function(m) m[, c("beta", "rho")]),
                  sprintf("figuras/ising_trazas_rho%02d.png", round(100 * rho0)))
  cat(sprintf("rho0 = %.2f listo en %.1f min\n", rho0, minutos))
}

unir <- function(l) do.call(rbind, l)
resumen <- unir(resumen); metricas <- unir(metricas)
write.csv(resumen, "resultados/ising_resumen.csv", row.names = FALSE)
write.csv(metricas, "resultados/ising_metricas.csv", row.names = FALSE)
write.csv(unir(familias), "resultados/ising_diagnostico_familias.csv", row.names = FALSE)
write.csv(unir(loglik), "resultados/ising_loglik.csv", row.names = FALSE)
write.csv(unir(criterios), "resultados/ising_criterios.csv", row.names = FALSE)

# ---- Sensibilidad a beta (rho0 = 0.10, beta fijo) ----

y <- resultados[[2]]$y
set.seed(cfg$semilla + 100)
sens <- unir(lapply(cfg$betas_fijos, function(b) {
  s <- correr_ising(y, g, cfg_sens, list(x = y, beta = b, rho = 0.25), beta_fijo = b)
  xh <- ifelse(s$acum$s1 / s$acum$n > 0.5, 1, -1)
  resultados[[paste0("sens_", b)]] <<- xh
  data.frame(beta = b, acierto = mean(xh == x0), acierto_borde = mean(xh[borde] == x0[borde]),
             acierto_interior = mean(xh[!borde] == x0[!borde]), rho_media = mean(s$traza[, "rho"]))
}))
write.csv(sens, "resultados/ising_sensibilidad_beta.csv", row.names = FALSE)

saveRDS(list(cfg = cfg, x0 = x0, borde = borde, resultados = resultados), "resultados/ising_cadenas.rds")

# ---- Figuras ----

esc <- seq_along(cfg$rho0)
graficar_loglik(lapply(resultados[esc], `[[`, "trazas"), sprintf("rho0 = %.2f", cfg$rho0), "figuras/ising_loglik.png")

imgs <- list(); tit <- character()
for (e in esc) {
  r <- resultados[[e]]
  imgs <- c(imgs, list(bin_a_gris(x0, M, N), bin_a_gris(r$y, M, N), bin_a_gris(r$x_hat, M, N),
                       mapa_color(vec_a_img(r$pi, M, N), c(0, 1)),
                       mapa_color(vec_a_img(r$pi * (1 - r$pi), M, N), c(0, 0.25))))
  tit <- c(tit, "Original", sprintf("Contaminada (rho0 = %.2f)", r$rho0), "Restaurada",
           "Pr(X = +1 | y)", "Varianza posterior")
}
panel_imagenes(imgs, tit, "figuras/ising_comparacion.png", ncol = 5)

panel_imagenes(c(list(bin_a_gris(y, M, N)), lapply(cfg$betas_fijos, function(b) bin_a_gris(resultados[[paste0("sens_", b)]], M, N))),
               c("Contaminada", paste("beta =", cfg$betas_fijos)), "figuras/ising_sensibilidad_beta.png", ncol = 3)

png("figuras/ising_posteriores.png", width = 2000, height = 800, res = 200)
par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
cols <- c("#3498DB", "#1A3A5A", "#E67E22")
for (p in c("beta", "rho")) {
  dens <- lapply(resultados[esc], function(r) density(unlist(lapply(r$trazas, function(m) m[, p]))))
  plot(NA, xlim = range(sapply(dens, function(d) range(d$x))), ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
       xlab = p, ylab = "Densidad", main = paste("Posterior de", p))
  for (e in seq_along(dens)) lines(dens[[e]], col = cols[e], lwd = 2)
  if (p == "rho") abline(v = cfg$rho0, col = cols, lty = 2)
  legend("topright", sprintf("rho0 = %.2f", cfg$rho0), col = cols, lwd = 2, bty = "n", cex = 0.8)
}
dev.off()

options(width = 160)
print(resumen, digits = 4); print(metricas, digits = 4); print(unir(familias), digits = 4)
print(unir(loglik), digits = 6); print(unir(criterios), digits = 6); print(sens, digits = 4)
