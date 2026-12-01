library(ggplot2)
library(dplyr)
library(tidyr)
library(png)

# Figuras del informe. Lee lo que guardaron los scripts 01 a 04 (resultados/*.rds y *.csv)
# y no vuelve a correr ninguna cadena. Cada figura es un panel suelto; el informe las agrupa.

dir.create("figuras", showWarnings = FALSE)

# ---- Paleta ----

col_cadena <- c("1" = "#257de0", "2" = "#f47230", "3" = "#00b894")
col_ruido <- c("#84b9f3", "#2370cd", "#0e3d7e")
rampa_azul <- c("#f5f9fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
rampa_naranja <- c("#fff6f0", "#fde0cc", "#fbbf97", "#f79a62", "#f47230", "#d65a1c", "#a94312", "#73300e")
tinta <- "#191919"
tinta_2 <- "#666666"
canal_col <- c(R = "#d1495b", G = "#2a9d5c", B = "#2370cd")

tema <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "#ececec", linewidth = 0.3),
        axis.text = element_text(color = tinta_2),
        axis.title = element_text(color = tinta),
        legend.text = element_text(color = tinta),
        legend.title = element_text(color = tinta),
        plot.title = element_text(color = tinta, face = "bold", size = 11),
        legend.position = "bottom")

tema_img <- theme_void(base_size = 10) +
  theme(legend.position = "right",
        legend.key.width = unit(3, "mm"),
        legend.key.height = unit(16, "mm"),
        legend.text = element_text(color = tinta, size = 8),
        legend.title = element_blank(),
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(2, 2, 2, 2))

M <- 128
N <- 128
fila <- rep(1:M, N)
col <- rep(1:N, each = M)
ruidos_txt <- c("05", "10", "20")

# ---- Exploracion ----

bin0 <- readPNG("imagenes/horse_binaria.png")
if (length(dim(bin0)) == 3) bin0 <- bin0[, , 1]
gris0 <- readPNG("imagenes/camera_grises.png")
if (length(dim(gris0)) == 3) gris0 <- gris0[, , 1]
rgb0 <- readPNG("imagenes/astronaut_rgb.png")[, , 1:3]

df <- data.frame(col, fila, v = as.vector(ifelse(bin0 < 0.5, 0, 1)))
g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
  scale_fill_gradient(low = "black", high = "white", guide = "none") + tema_img
ggsave("figuras/orig_binaria.png", g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

df <- data.frame(col, fila, v = as.vector(gris0))
g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
  scale_fill_gradient(low = "black", high = "white", limits = c(0, 1), guide = "none") + tema_img
ggsave("figuras/orig_grises.png", g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

df <- data.frame(col, fila, v = rgb(as.vector(rgb0[, , 1]), as.vector(rgb0[, , 2]), as.vector(rgb0[, , 3])))
g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
  scale_fill_identity() + tema_img
ggsave("figuras/orig_rgb.png", g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

frec <- read.csv("resultados/exploracion_binaria.csv")
g <- ggplot(frec, aes(estado, proporcion)) +
  geom_col(width = 0.55, fill = c("#0e3d7e", "#9dc8f7")) +
  geom_text(aes(label = sprintf("%.1f %%", 100 * proporcion)), vjust = -0.5, color = tinta, size = 3.5) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = NULL, y = "Proporci\u00f3n de p\u00edxeles") + tema
ggsave("figuras/expl_frec_binaria.pdf", g, width = 4, height = 3.4, device = cairo_pdf)

g <- ggplot(data.frame(v = as.vector(gris0)), aes(v)) +
  geom_histogram(bins = 40, fill = "#2370cd", color = "white", linewidth = 0.3) +
  labs(x = "Intensidad", y = "N\u00famero de p\u00edxeles") + tema
ggsave("figuras/expl_hist_grises.pdf", g, width = 4, height = 3.4, device = cairo_pdf)

df <- data.frame(R = as.vector(rgb0[, , 1]), G = as.vector(rgb0[, , 2]), B = as.vector(rgb0[, , 3])) |>
  pivot_longer(everything(), names_to = "canal", values_to = "v") |>
  mutate(canal = factor(canal, levels = c("R", "G", "B")))
g <- ggplot(df, aes(v, color = canal)) + geom_density(linewidth = 0.8, bounds = c(0, 1)) +
  scale_color_manual(values = canal_col, name = "Canal") +
  labs(x = "Intensidad", y = "Densidad") + tema
ggsave("figuras/expl_dens_rgb.pdf", g, width = 4, height = 3.4, device = cairo_pdf)

# ---- Ising ----

ising <- readRDS("resultados/ising_cadenas.rds")
x0 <- ising$x0

for (e in 1:3) {
  r <- ising$resultados[[e]]
  k <- ruidos_txt[e]

  df <- data.frame(col, fila, v = (1 - r$y) / 2)
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradient(low = "black", high = "white", guide = "none") + tema_img
  ggsave(sprintf("figuras/ising_%s_contaminada.png", k), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = (1 - r$x_hat) / 2)
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradient(low = "black", high = "white", guide = "none") + tema_img
  ggsave(sprintf("figuras/ising_%s_restaurada.png", k), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = r$pi)
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradientn(colors = rampa_azul, limits = c(0, 1)) + tema_img
  ggsave(sprintf("figuras/ising_%s_prob.png", k), g, width = 3.8, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = r$pi * (1 - r$pi))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradientn(colors = rampa_naranja, limits = c(0, 0.25)) + tema_img
  ggsave(sprintf("figuras/ising_%s_var.png", k), g, width = 3.8, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  # pixeles mal clasificados sobre la silueta original en gris claro
  df <- data.frame(col, fila, v = ifelse(r$x_hat != x0, "error", ifelse(x0 == 1, "silueta", "fondo")))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_manual(values = c(error = "#d65a1c", silueta = "#c9c9c9", fondo = "white"),
                      breaks = "error", labels = "P\u00edxel mal recuperado") +
    tema_img + theme(legend.position = "bottom", legend.key.height = unit(3, "mm"), legend.key.width = unit(3, "mm"))
  ggsave(sprintf("figuras/ising_%s_error.png", k), g, width = 3.2, height = 3.6, dpi = 220, bg = "white", type = "cairo")

  for (p in c("beta", "rho", "loglik")) {
    df <- bind_rows(data.frame(cadena = "1", t = seq_len(nrow(r$trazas[[1]])), v = r$trazas[[1]][, p]),
                    data.frame(cadena = "2", t = seq_len(nrow(r$trazas[[2]])), v = r$trazas[[2]][, p]),
                    data.frame(cadena = "3", t = seq_len(nrow(r$trazas[[3]])), v = r$trazas[[3]][, p]))
    etiqueta <- c(beta = "beta", rho = "rho", loglik = "Log-verosimilitud")[p]
    g <- ggplot(df, aes(t, v, color = cadena)) +
      geom_line(linewidth = 0.25, alpha = 0.6) +
      geom_hline(yintercept = mean(df$v), color = tinta, linewidth = 0.5, linetype = "dashed") +
      scale_color_manual(values = col_cadena, name = "Cadena") +
      labs(x = "Muestra guardada", y = if (p == "loglik") etiqueta else parse(text = etiqueta)) + tema
    ggsave(sprintf("figuras/ising_traza_%s_%s.pdf", p, k), g, width = 4.6, height = 3.2, device = cairo_pdf)
  }
}

for (p in c("beta", "rho")) {
  df <- bind_rows(
    data.frame(nivel = "0.05", v = unlist(lapply(ising$resultados[[1]]$trazas, `[`, , p))),
    data.frame(nivel = "0.10", v = unlist(lapply(ising$resultados[[2]]$trazas, `[`, , p))),
    data.frame(nivel = "0.20", v = unlist(lapply(ising$resultados[[3]]$trazas, `[`, , p))))
  g <- ggplot(df, aes(v, fill = nivel, color = nivel)) +
    geom_density(alpha = 0.35, linewidth = 0.6) +
    scale_fill_manual(values = col_ruido, name = expression(rho[0])) +
    scale_color_manual(values = col_ruido, name = expression(rho[0])) +
    labs(x = parse(text = p), y = "Densidad posterior") + tema
  if (p == "rho") {
    verdad <- data.frame(nivel = c("0.05", "0.10", "0.20"), v = c(0.05, 0.10, 0.20))
    g <- g + facet_wrap(~nivel, scales = "free", labeller = label_bquote(rho[0] == .(nivel))) +
      geom_vline(data = verdad, aes(xintercept = v), color = tinta, linetype = "dashed", linewidth = 0.5) +
      theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
  }
  ggsave(sprintf("figuras/ising_post_%s.pdf", p), g, width = 4.6, height = 3.4, device = cairo_pdf)
}

for (b in c(0, 0.25, 0.5, 1, 2)) {
  df <- data.frame(col, fila, v = (1 - ising$resultados[[paste0("sens_", b)]]) / 2)
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradient(low = "black", high = "white", guide = "none") + tema_img
  ggsave(sprintf("figuras/ising_sens_beta_%s.png", gsub("\\.", "", format(b))), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")
}

# ---- Escala de grises ----

gr <- readRDS("resultados/grises_cadenas.rds")
x0 <- gr$x0

for (e in 1:3) {
  r <- gr$resultados[[e]]
  k <- ruidos_txt[e]

  df <- data.frame(col, fila, v = pmin(pmax(r$y, 0), 1))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradient(low = "black", high = "white", limits = c(0, 1), guide = "none") + tema_img
  ggsave(sprintf("figuras/grises_%s_contaminada.png", k), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = pmin(pmax(r$x_hat, 0), 1))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradient(low = "black", high = "white", limits = c(0, 1), guide = "none") + tema_img
  ggsave(sprintf("figuras/grises_%s_restaurada.png", k), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = r$de_post)
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradientn(colors = rampa_azul) + tema_img
  ggsave(sprintf("figuras/grises_%s_de.png", k), g, width = 3.8, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = abs(x0 - r$x_hat))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradientn(colors = rampa_naranja, limits = c(0, 0.5), oob = scales::squish) + tema_img
  ggsave(sprintf("figuras/grises_%s_error.png", k), g, width = 3.8, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  for (p in c("mu", "tau", "lambda", "sigma2", "loglik")) {
    df <- bind_rows(data.frame(cadena = "1", t = seq_len(nrow(r$trazas[[1]])), v = r$trazas[[1]][, p]),
                    data.frame(cadena = "2", t = seq_len(nrow(r$trazas[[2]])), v = r$trazas[[2]][, p]),
                    data.frame(cadena = "3", t = seq_len(nrow(r$trazas[[3]])), v = r$trazas[[3]][, p]))
    etiqueta <- c(mu = "mu", tau = "tau", lambda = "lambda", sigma2 = "sigma^2", loglik = "Log-verosimilitud")[p]
    g <- ggplot(df, aes(t, v, color = cadena)) +
      geom_line(linewidth = 0.25, alpha = 0.6) +
      geom_hline(yintercept = mean(df$v), color = tinta, linewidth = 0.5, linetype = "dashed") +
      scale_color_manual(values = col_cadena, name = "Cadena") +
      labs(x = "Muestra guardada", y = if (p == "loglik") etiqueta else parse(text = etiqueta)) + tema
    ggsave(sprintf("figuras/grises_traza_%s_%s.pdf", p, k), g, width = 4.6, height = 3.2, device = cairo_pdf)
  }
}

for (p in c("mu", "tau", "lambda", "sigma2")) {
  df <- bind_rows(
    data.frame(nivel = "0.05", v = unlist(lapply(gr$resultados[[1]]$trazas, `[`, , p))),
    data.frame(nivel = "0.10", v = unlist(lapply(gr$resultados[[2]]$trazas, `[`, , p))),
    data.frame(nivel = "0.20", v = unlist(lapply(gr$resultados[[3]]$trazas, `[`, , p))))
  etiqueta <- c(mu = "mu", tau = "tau", lambda = "lambda", sigma2 = "sigma^2")[p]
  g <- ggplot(df, aes(v, fill = nivel, color = nivel)) +
    geom_density(alpha = 0.35, linewidth = 0.6) +
    scale_fill_manual(values = col_ruido, name = expression(sigma[0])) +
    scale_color_manual(values = col_ruido, name = expression(sigma[0])) +
    labs(x = parse(text = etiqueta), y = "Densidad posterior") + tema
  # sigma2 tiene posteriores muy separadas: escala log para verlas juntas con los valores verdaderos
  if (p == "sigma2") {
    verdad <- data.frame(nivel = c("0.05", "0.10", "0.20"), v = c(0.05, 0.10, 0.20)^2)
    g <- g + facet_wrap(~nivel, scales = "free", labeller = label_bquote(sigma[0] == .(nivel))) +
      geom_vline(data = verdad, aes(xintercept = v), color = tinta, linetype = "dashed", linewidth = 0.5) +
      theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
  }
  ggsave(sprintf("figuras/grises_post_%s.pdf", p), g, width = 4.6, height = 3.4, device = cairo_pdf)
}

for (f in c(0.1, 1, 10)) {
  df <- data.frame(col, fila, v = pmin(pmax(gr$resultados[[paste0("sens_", f)]], 0), 1))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradient(low = "black", high = "white", limits = c(0, 1), guide = "none") + tema_img
  ggsave(sprintf("figuras/grises_sens_lambda_%s.png", gsub("\\.", "", format(f))), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")
}

ic <- read.csv("resultados/grises_intervalos.csv")
for (e in 1:3) {
  d <- ic |> filter(abs(sigma0 - c(0.05, 0.10, 0.20)[e]) < 1e-9) |>
    mutate(pixel = factor(paste0("(", fila, ",", col, ")"), levels = paste0("(", fila, ",", col, ")")))
  g <- ggplot(d, aes(pixel)) +
    geom_errorbar(aes(ymin = q025, ymax = q975), width = 0.25, color = "#2370cd", linewidth = 0.6) +
    geom_point(aes(y = media, shape = "Media posterior"), color = "#2370cd", size = 2.2) +
    geom_point(aes(y = original, shape = "Original"), color = "#d65a1c", size = 2.4, stroke = 1) +
    geom_point(aes(y = observado, shape = "Observado"), color = tinta_2, size = 2) +
    scale_shape_manual(values = c("Media posterior" = 16, "Original" = 4, "Observado" = 1), name = NULL) +
    labs(x = "P\u00edxel (fila, columna)", y = "Intensidad") + tema +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(sprintf("figuras/grises_ic_%s.pdf", ruidos_txt[e]), g, width = 4.6, height = 3.6, device = cairo_pdf)
}

# ---- RGB ----

rgbr <- readRDS("resultados/rgb_cadenas.rds")
X0 <- rgbr$X0
nombres_rgb <- c("lambda", "Sigma_RR", "Sigma_GG", "Sigma_BB", "Sigma_RG", "Omega_RR", "Omega_RG", "loglik")
etiquetas_rgb <- c(lambda = "lambda", Sigma_RR = "Sigma[RR]", Sigma_GG = "Sigma[GG]", Sigma_BB = "Sigma[BB]",
                   Sigma_RG = "Sigma[RG]", Omega_RR = "Omega[RR]", Omega_RG = "Omega[RG]", loglik = "Log-verosimilitud")

for (e in 1:3) {
  r <- rgbr$resultados[[e]]
  k <- ruidos_txt[e]

  Yc <- pmin(pmax(r$Y, 0), 1)
  df <- data.frame(col, fila, v = rgb(Yc[, 1], Yc[, 2], Yc[, 3]))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_identity() + tema_img
  ggsave(sprintf("figuras/rgb_%s_contaminada.png", k), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  Xc <- pmin(pmax(r$X_hat, 0), 1)
  df <- data.frame(col, fila, v = rgb(Xc[, 1], Xc[, 2], Xc[, 3]))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_identity() + tema_img
  ggsave(sprintf("figuras/rgb_%s_restaurada.png", k), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = sqrt(rowMeans(r$de_post^2)))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradientn(colors = rampa_azul) + tema_img
  ggsave(sprintf("figuras/rgb_%s_de.png", k), g, width = 3.8, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  df <- data.frame(col, fila, v = sqrt(rowMeans((X0 - r$X_hat)^2)))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_gradientn(colors = rampa_naranja, limits = c(0, 0.5), oob = scales::squish) + tema_img
  ggsave(sprintf("figuras/rgb_%s_error.png", k), g, width = 3.8, height = 3.2, dpi = 220, bg = "white", type = "cairo")

  for (p in nombres_rgb) {
    df <- bind_rows(data.frame(cadena = "1", t = seq_len(nrow(r$trazas[[1]])), v = r$trazas[[1]][, p]),
                    data.frame(cadena = "2", t = seq_len(nrow(r$trazas[[2]])), v = r$trazas[[2]][, p]),
                    data.frame(cadena = "3", t = seq_len(nrow(r$trazas[[3]])), v = r$trazas[[3]][, p]))
    g <- ggplot(df, aes(t, v, color = cadena)) +
      geom_line(linewidth = 0.25, alpha = 0.6) +
      geom_hline(yintercept = mean(df$v), color = tinta, linewidth = 0.5, linetype = "dashed") +
      scale_color_manual(values = col_cadena, name = "Cadena") +
      labs(x = "Muestra guardada", y = if (p == "loglik") etiquetas_rgb[p] else parse(text = etiquetas_rgb[p])) + tema
    ggsave(sprintf("figuras/rgb_traza_%s_%s.pdf", p, k), g, width = 4.6, height = 3.2, device = cairo_pdf)
  }
}

for (p in c("lambda", "Sigma_RR", "Sigma_GG", "Sigma_BB", "Omega_RR")) {
  df <- bind_rows(
    data.frame(nivel = "0.05", v = unlist(lapply(rgbr$resultados[[1]]$trazas, `[`, , p))),
    data.frame(nivel = "0.10", v = unlist(lapply(rgbr$resultados[[2]]$trazas, `[`, , p))),
    data.frame(nivel = "0.20", v = unlist(lapply(rgbr$resultados[[3]]$trazas, `[`, , p))))
  g <- ggplot(df, aes(v, fill = nivel, color = nivel)) +
    geom_density(alpha = 0.35, linewidth = 0.6) +
    scale_fill_manual(values = col_ruido, name = expression(sigma[0])) +
    scale_color_manual(values = col_ruido, name = expression(sigma[0])) +
    labs(x = parse(text = etiquetas_rgb[p]), y = "Densidad posterior") + tema
  if (grepl("^Sigma", p)) {
    verdad <- data.frame(nivel = c("0.05", "0.10", "0.20"), v = c(0.05, 0.10, 0.20)^2)
    g <- g + facet_wrap(~nivel, scales = "free", labeller = label_bquote(sigma[0] == .(nivel))) +
      geom_vline(data = verdad, aes(xintercept = v), color = tinta, linetype = "dashed", linewidth = 0.5) +
      theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
  }
  ggsave(sprintf("figuras/rgb_post_%s.pdf", p), g, width = 4.6, height = 3.4, device = cairo_pdf)
}

for (f in c(0.1, 1, 10)) {
  Xc <- pmin(pmax(rgbr$resultados[[paste0("sens_", f)]], 0), 1)
  df <- data.frame(col, fila, v = rgb(Xc[, 1], Xc[, 2], Xc[, 3]))
  g <- ggplot(df, aes(col, fila, fill = v)) + geom_raster() + scale_y_reverse() + coord_fixed(expand = FALSE) +
    scale_fill_identity() + tema_img
  ggsave(sprintf("figuras/rgb_sens_lambda_%s.png", gsub("\\.", "", format(f))), g, width = 3.2, height = 3.2, dpi = 220, bg = "white", type = "cairo")
}

ic <- read.csv("resultados/rgb_intervalos.csv")
for (cn in c("R", "G", "B")) {
  d <- ic |> filter(abs(sigma0 - 0.10) < 1e-9, canal == cn) |>
    mutate(pixel = factor(paste0("(", fila, ",", col, ")"), levels = paste0("(", fila, ",", col, ")")))
  g <- ggplot(d, aes(pixel)) +
    geom_errorbar(aes(ymin = q025, ymax = q975), width = 0.25, color = canal_col[cn], linewidth = 0.6) +
    geom_point(aes(y = media, shape = "Media posterior"), color = canal_col[cn], size = 2.2) +
    geom_point(aes(y = original, shape = "Original"), color = tinta, size = 2.4, stroke = 1) +
    geom_point(aes(y = observado, shape = "Observado"), color = tinta_2, size = 2) +
    scale_shape_manual(values = c("Media posterior" = 16, "Original" = 4, "Observado" = 1), name = NULL) +
    labs(x = "P\u00edxel (fila, columna)", y = "Intensidad") + tema +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(sprintf("figuras/rgb_ic_%s.pdf", cn), g, width = 4.6, height = 3.6, device = cairo_pdf)
}

cat("Figuras listas en figuras/\n")
