suppressPackageStartupMessages({
  library(Matrix)
  library(png)
  library(coda)
})

dir.create("resultados", showWarnings = FALSE)
dir.create("figuras", showWarnings = FALSE)

# ---- Grafo de 4 vecinos ----

construir_grafo <- function(M, N) {
  camino <- function(n) bandSparse(n, k = c(-1, 1), diagonals = list(rep(1, n - 1), rep(1, n - 1)))
  A <- kronecker(Diagonal(N), camino(M)) + kronecker(camino(N), Diagonal(M))
  A <- as(as(A, "generalMatrix"), "CsparseMatrix")
  d <- as.vector(rowSums(A))
  L <- as(as(Diagonal(x = d) - A, "symmetricMatrix"), "CsparseMatrix")
  fila <- rep(seq_len(M), N)
  col <- rep(seq_len(N), each = M)
  # el grafo es bipartito: dado un color, los pixeles del otro son independientes
  negro <- which((fila + col) %% 2 == 0)
  blanco <- which((fila + col) %% 2 == 1)
  list(M = M, N = N, P = M * N, A = A, d = d, L = L,
       fila = fila, col = col, n_aristas = sum(d) / 2,
       clases = list(negro, blanco),
       A_clase = list(A[negro, , drop = FALSE], A[blanco, , drop = FALSE]))
}

# valores propios exactos de L en la rejilla (solo para verificar el log-determinante)
valores_propios_L <- function(M, N) {
  em <- 2 - 2 * cos(pi * (0:(M - 1)) / M)
  en <- 2 - 2 * cos(pi * (0:(N - 1)) / N)
  as.vector(outer(em, en, "+"))
}

# ---- Imagen <-> vector (orden por columnas) ----

img_a_vec <- function(img) as.vector(img)
vec_a_img <- function(x, M, N) matrix(x, M, N)
rgb_a_mat <- function(img) matrix(img, dim(img)[1] * dim(img)[2], 3)
mat_a_rgb <- function(X, M, N) array(X, c(M, N, 3))

leer_gris <- function(archivo) {
  img <- readPNG(archivo)
  if (length(dim(img)) == 3) img <- img[, , 1]
  img
}
leer_binaria <- function(archivo) ifelse(leer_gris(archivo) < 0.5, 1, -1)
leer_rgb <- function(archivo) readPNG(archivo)[, , 1:3]

# ---- Metricas ----

mse <- function(x0, xh) mean((x0 - xh)^2)
snr <- function(x0, xh) 10 * log10(sum(x0^2) / sum((x0 - xh)^2))

# pixeles de borde: al menos un vecino con valor distinto en la imagen de referencia
es_borde <- function(x0, g, tol = 0) {
  dif <- abs(x0[g$A@i + 1] - x0[rep(seq_len(g$P), diff(g$A@p))]) > tol
  as.vector(tapply(dif, factor(g$A@i + 1, levels = seq_len(g$P)), any))
}

# ---- Diagnosticos ----

# cadenas: lista de matrices (muestras guardadas x parametros), una por cadena
resumen_cadenas <- function(cadenas) {
  ml <- mcmc.list(lapply(cadenas, mcmc))
  todo <- do.call(rbind, cadenas)
  rhat <- if (length(ml) > 1) gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1] else NA
  ess <- as.vector(effectiveSize(ml))
  de <- apply(todo, 2, sd)
  data.frame(parametro = colnames(todo),
             media = colMeans(todo),
             de = de,
             q025 = apply(todo, 2, quantile, 0.025),
             q975 = apply(todo, 2, quantile, 0.975),
             ess = ess,
             emc = de / sqrt(ess),
             rhat = as.vector(rhat),
             row.names = NULL)
}

# media, DE, error de Monte Carlo y ESS por pixel a partir de los acumuladores de cada cadena.
# El EMC usa medias por lotes centradas en la media global, asi que incluye diferencias entre cadenas.
resumen_pixeles <- function(acums) {
  n <- sum(sapply(acums, `[[`, "n"))
  media <- Reduce(`+`, lapply(acums, `[[`, "s1")) / n
  v <- pmax(Reduce(`+`, lapply(acums, `[[`, "s2")) / n - media^2, 0)
  lotes <- do.call(cbind, lapply(acums, `[[`, "medias"))
  var_lotes <- rowMeans((lotes - media)^2)
  list(media = media, de = sqrt(v), emc = sqrt(var_lotes / ncol(lotes)),
       ess = ifelse(var_lotes > 0 & v > 0, n * v / (acums[[1]]$b * var_lotes), NA))
}

cinco_numeros <- function(x) {
  x <- x[is.finite(x)]
  q <- quantile(x, c(0.25, 0.5, 0.75))
  c(n = length(x), min = min(x), q1 = q[[1]], mediana = q[[2]], media = mean(x), q3 = q[[3]], max = max(x))
}

# familias: lista con nombre; cada elemento es list(ess = ..., emc = ...)
diagnostico_familias <- function(familias) {
  do.call(rbind, lapply(names(familias), function(f) rbind(
    data.frame(familia = f, medida = "ESS", t(cinco_numeros(familias[[f]]$ess))),
    data.frame(familia = f, medida = "EMC", t(cinco_numeros(familias[[f]]$emc))))))
}

familia_de <- function(res, patron) {
  k <- grepl(patron, res$parametro)
  list(ess = res$ess[k], emc = res$emc[k])
}

# WAIC con la verosimilitud condicional (de medicion), una contribucion por pixel
calc_waic <- function(acums) {
  n <- sum(sapply(acums, `[[`, "n"))
  suma <- function(campo) Reduce(`+`, lapply(acums, `[[`, campo))
  lppd <- sum(log(suma("w1") / n))
  p_waic <- sum(suma("wl2") / n - (suma("wl") / n)^2)
  c(lppd = lppd, p_waic = p_waic, waic = -2 * (lppd - p_waic))
}

# DIC = Dbar + pD, con pD = Dbar - D(estimacion puntual)
calc_dic <- function(loglik, loglik_puntual) {
  dbar <- -2 * mean(loglik)
  c(p_dic = dbar + 2 * loglik_puntual, dic = 2 * dbar + 2 * loglik_puntual)
}

resumen_loglik <- function(cadenas) {
  ll <- unlist(lapply(cadenas, function(m) m[, "loglik"]))
  c(media = mean(ll), de = sd(ll), minimo = min(ll), maximo = max(ll))
}

colores_cadena <- c("#1A3A5A", "#3498DB", "#E67E22", "#27AE60")

# lista_cadenas: un elemento por escenario; cada uno es la lista de trazas de sus cadenas
graficar_loglik <- function(lista_cadenas, titulos, archivo) {
  k <- length(lista_cadenas)
  png(archivo, width = 750 * k, height = 750, res = 200)
  par(mfrow = c(1, k), mar = c(4, 4.2, 2.5, 1))
  for (e in seq_len(k)) {
    ll <- lapply(lista_cadenas[[e]], function(m) m[, "loglik"])
    plot(NA, xlim = c(1, length(ll[[1]])), ylim = range(unlist(ll)), xlab = "Muestra guardada",
         ylab = "Log-verosimilitud", main = titulos[e], cex.main = 0.95)
    for (c in seq_along(ll)) points(ll[[c]], col = adjustcolor(colores_cadena[c], 0.35), pch = 16, cex = 0.3)
    abline(h = mean(unlist(ll)), col = "red3", lwd = 1.5)
  }
  dev.off()
}

graficar_trazas <- function(cadenas, archivo, etiquetas = colnames(cadenas[[1]])) {
  k <- ncol(cadenas[[1]])
  png(archivo, width = 1800, height = 420 * k, res = 200)
  par(mfrow = c(k, 2), mar = c(4, 4, 2, 1))
  for (j in seq_len(k)) {
    plot(NA, xlim = c(1, nrow(cadenas[[1]])), ylim = range(sapply(cadenas, function(m) range(m[, j]))),
         xlab = "Muestra guardada", ylab = etiquetas[j], main = paste("Traza de", etiquetas[j]))
    for (c in seq_along(cadenas)) lines(cadenas[[c]][, j], col = colores_cadena[c], lwd = 0.5)
    dens <- lapply(cadenas, function(m) density(m[, j]))
    plot(NA, xlim = range(sapply(dens, function(d) range(d$x))), ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
         xlab = etiquetas[j], ylab = "Densidad", main = paste("Posterior de", etiquetas[j]))
    for (c in seq_along(dens)) lines(dens[[c]], col = colores_cadena[c], lwd = 1.5)
  }
  dev.off()
}

# ---- Visualizacion ----

recortar <- function(x) pmin(pmax(x, 0), 1)

mapa_color <- function(z, limites = range(z)) {
  pal <- hcl.colors(256, "viridis")
  k <- 1 + floor(255 * (z - limites[1]) / max(diff(limites), 1e-12))
  matrix(pal[pmin(pmax(k, 1), 256)], nrow(z), ncol(z))
}

# cada elemento de `imagenes`: matriz en [0,1], arreglo RGB o matriz de colores
panel_imagenes <- function(imagenes, titulos, archivo, ncol = length(imagenes)) {
  nfil <- ceiling(length(imagenes) / ncol)
  png(archivo, width = 520 * ncol, height = 560 * nfil, res = 200)
  par(mfrow = c(nfil, ncol), mar = c(0.3, 0.3, 1.8, 0.3))
  for (k in seq_along(imagenes)) {
    plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", asp = 1, main = titulos[k], cex.main = 0.9)
    im <- imagenes[[k]]
    if (is.numeric(im)) im <- recortar(im)
    rasterImage(as.raster(im), 0, 0, 1, 1, interpolate = FALSE)
  }
  dev.off()
}

bin_a_gris <- function(x, M, N) vec_a_img((1 - x) / 2, M, N)
