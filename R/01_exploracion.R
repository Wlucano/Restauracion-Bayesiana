source("R/00_utils.R")

# ---- Lectura ----

bin <- leer_binaria("imagenes/horse_binaria.png")
gris <- leer_gris("imagenes/camera_grises.png")
color <- leer_rgb("imagenes/astronaut_rgb.png")
M <- nrow(gris); N <- ncol(gris)

# ---- Grafo y verificaciones ----

g <- construir_grafo(M, N)

grados <- as.data.frame(table(vecinos = g$d))
grados$esperado <- c(4, 2 * (M - 2) + 2 * (N - 2), (M - 2) * (N - 2))
esquinas <- c(1, M, (N - 1) * M + 1, M * N)
stopifnot(all(g$d[esquinas] == 2), all(grados$Freq == grados$esperado))
stopifnot(isSymmetric(g$L), max(abs(rowSums(g$L))) == 0, g$n_aristas == M * (N - 1) + N * (M - 1))
write.csv(grados, "resultados/exploracion_grados.csv", row.names = FALSE)

# ida y vuelta imagen <-> vector; el pixel (f, c) ocupa la posicion (c - 1) * M + f
stopifnot(identical(vec_a_img(img_a_vec(gris), M, N), gris))
stopifnot(identical(mat_a_rgb(rgb_a_mat(color), M, N), color))
stopifnot(img_a_vec(gris)[(5 - 1) * M + 3] == gris[3, 5])
stopifnot(all(rgb_a_mat(color)[(5 - 1) * M + 3, ] == color[3, 5, ]))

# ---- Caracteristicas ----

frec_bin <- data.frame(estado = c("+1 (negro)", "-1 (blanco)"),
                       frecuencia = c(sum(bin == 1), sum(bin == -1)))
frec_bin$proporcion <- frec_bin$frecuencia / g$P
write.csv(frec_bin, "resultados/exploracion_binaria.csv", row.names = FALSE)

X <- rgb_a_mat(color)
colnames(X) <- c("R", "G", "B")
intens <- cbind(gris = img_a_vec(gris), X)
resumen <- data.frame(canal = colnames(intens),
                      media = colMeans(intens),
                      de = apply(intens, 2, sd),
                      minimo = apply(intens, 2, min),
                      mediana = apply(intens, 2, median),
                      maximo = apply(intens, 2, max),
                      row.names = NULL)
write.csv(resumen, "resultados/exploracion_intensidades.csv", row.names = FALSE)
write.csv(cor(X), "resultados/exploracion_cor_rgb.csv")

# proporcion de aristas con estados iguales y correlacion entre vecinos
x_bin <- img_a_vec(bin)
vecindad <- data.frame(
  imagen = c("binaria", "grises", "R", "G", "B"),
  medida = c("aristas concordantes", rep("correlacion entre vecinos", 4)),
  valor = c((sum(x_bin * (g$A %*% x_bin)) / 2 / g$n_aristas + 1) / 2,
            sapply(1:4, function(j) cor(intens[g$A@i + 1, j], intens[rep(seq_len(g$P), diff(g$A@p)), j]))))
write.csv(vecindad, "resultados/exploracion_vecindad.csv", row.names = FALSE)

# ---- Figuras ----

panel_imagenes(list(bin_a_gris(x_bin, M, N), gris, color),
               c("Binaria (horse)", "Escala de grises (camera)", "RGB (astronaut)"),
               "figuras/exploracion_originales.png")

png("figuras/exploracion_distribuciones.png", width = 2200, height = 700, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
barplot(frec_bin$proporcion, names.arg = frec_bin$estado, col = c("black", "grey85"),
        ylab = "Proporcion", main = "Binaria: frecuencias", ylim = c(0, 1))
hist(intens[, "gris"], breaks = 50, col = "grey60", border = "white", freq = FALSE,
     xlab = "Intensidad", ylab = "Densidad", main = "Grises: intensidades", xlim = c(0, 1))
dens <- lapply(c("R", "G", "B"), function(k) density(X[, k], from = 0, to = 1))
plot(NA, xlim = c(0, 1), ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
     xlab = "Intensidad", ylab = "Densidad", main = "RGB: intensidades por canal")
for (k in 1:3) lines(dens[[k]], col = c("red3", "green4", "blue3")[k], lwd = 2)
legend("topright", c("R", "G", "B"), col = c("red3", "green4", "blue3"), lwd = 2, bty = "n")
dev.off()

print(grados); print(frec_bin); print(resumen); print(vecindad)
