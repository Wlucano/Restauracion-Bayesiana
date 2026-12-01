# Restauracion bayesiana de imagenes

## Como correrlo

1. Copiar la carpeta `imagenes/` del curso (horse_binaria.png, camera_grises.png, astronaut_rgb.png) en la raiz del proyecto.
2. Instalar paquetes: `install.packages(c("Matrix", "png", "coda"))`.
3. Con la raiz del proyecto como directorio de trabajo, correr en orden:

| Script | Actividad | Tiempo aprox. (2 nucleos lentos) |
|---|---|---|
| `R/01_exploracion.R` | 3.1 grafo, verificaciones, exploracion | segundos |
| `R/02_ising.R` | 3.2 Ising + intercambio | 55 min |
| `R/03_gmrf_grises.R` | 3.3 GMRF escala de grises | 20 min |
| `R/04_gmrf_rgb.R` | 3.4 GMRF multivariado RGB | 80 min (estimado) |
| `R/05_validacion.R` | chequeo de los muestreadores con datos simulados | 8 min |
| `R/06_figuras.R` | figuras del informe, a partir de lo que guardaron 01 a 04 | 20 s |

`R/00_utils.R` (grafo, lectura, metricas, diagnosticos, figuras) y `R/00_modelos.R` (los tres muestreadores) se cargan solos.
Toda la configuracion (iteraciones, calentamiento, adelgazamiento, propuestas, hiperparametros, semilla) esta en la lista `cfg` al inicio de cada script.

`derivaciones/derivaciones.pdf` (fuente `.tex`) contiene las posteriores conjuntas y las condicionales completas.

## Informe

`informe_restauracion_bayesiana.Rmd` arma el informe completo en PDF (xelatex). No recalcula nada: lee las tablas de `resultados/` y las figuras de `figuras/`, y toma los apendices de `informe/apendices.tex`. Para compilarlo, desde la raiz del proyecto:

1. correr `R/06_figuras.R` (despues de 01 a 04);
2. `rmarkdown::render("informe_restauracion_bayesiana.Rmd")`.

Necesita `knitr`, `kableExtra`, `dplyr`, `tidyr`, `ggplot2` y `logo2.jpg` en la raiz. Los diagramas de los modelos (`figuras/dag_*.pdf`) se generan desde `dags/` con xelatex.

## Archivos que produce cada modelo

`<m>` es `ising`, `grises` o `rgb`.

| Archivo en `resultados/` | Contenido |
|---|---|
| `<m>_resumen.csv` | media, DE, IC 95 %, ESS, error de Monte Carlo y R-hat de cada hiperparametro y de la log-verosimilitud |
| `<m>_diagnostico_familias.csv` | resumen de cinco numeros del ESS y del error de Monte Carlo por familia de parametros, incluidos los pixeles |
| `<m>_loglik.csv` | media, DE y rango de la log-verosimilitud por escenario |
| `<m>_criterios.csv` | WAIC y DIC |
| `<m>_metricas.csv` | calidad de la restauracion, tasas de aceptacion, tiempo |
| `<m>_intervalos.csv` | IC 95 % de los pixeles seleccionados (grises y RGB) |
| `<m>_sensibilidad_*.csv` | restauracion con el parametro de suavidad fijo |
| `<m>_cadenas.rds` | muestras guardadas, imagenes restauradas y mapas de incertidumbre |

Figuras en `figuras/`: `<m>_comparacion`, `<m>_trazas_*`, `<m>_loglik`, `<m>_sensibilidad_*`, `<m>_intervalos`, `ising_posteriores`.

## Esquema MCMC y diagnosticos

- **Cadenas**: tres por escenario, con valores iniciales dispersos. Se descartan `burn` iteraciones y despues se guarda una de cada `thin`; quedan 5000 muestras por cadena, 15000 por escenario.
- **Log-verosimilitud**: en cada muestra guardada se evalua la verosimilitud de medicion, p(y | imagen, parametros del ruido). Es la cantidad de `<m>_loglik` y de la figura.
- **R-hat**: Gelman-Rubin sobre las tres cadenas (`coda::gelman.diag`).
- **ESS y error de Monte Carlo (EMC)**:
  - hiperparametros: `coda::effectiveSize` y EMC = DE / sqrt(ESS);
  - pixeles: no se guardan sus trazas (serian 16384 o 49152 series); se usan medias por lotes de 100 muestras guardadas, EMC = DE de las medias de lote / sqrt(numero de lotes) y ESS = n * varianza posterior / (100 * varianza entre lotes). Las medias de lote se centran en la media global, asi que el EMC incluye diferencias entre cadenas.
  - En el Ising, los pixeles que nunca cambian de estado tienen varianza cero y ESS indefinido; la columna `n` dice cuantos entran al resumen y `pixeles_sin_variacion` en `ising_metricas.csv` da la proporcion.
- **WAIC**: con la verosimilitud de medicion, una contribucion por pixel; `p_waic` es la suma de las varianzas posteriores de la log-verosimilitud puntual.
- **DIC** = Dbar + pD, con pD = Dbar - D(estimacion puntual).
  - Condicional (`dic_cond`): estimacion puntual = imagen restaurada y media posterior de los parametros del ruido. En el Ising se usa la probabilidad posterior media de cada observacion, porque con una imagen discreta como estimacion puntual pD puede salir negativo.
  - Integrado (`dic_int`, solo grises y RGB): con la imagen latente marginalizada, p(y | hiperparametros). Se calcula exacto en la base de cosenos que diagonaliza L. `dic_int_sin_espacio` es la referencia sin dependencia espacial: pixeles iid normales, evaluados en el maximo verosimil mas 2 por parametro.
  - En el Ising no hay version integrada: exigiria sumar sobre las 2^P imagenes.

### Como leer los criterios

- El foco condicional premia a los modelos que dejan la imagen latente pegada a los datos, asi que no sirve para decidir cuanto suavizar. Se reporta por completitud.
- La comparacion valida es `dic_int` contra `dic_int_sin_espacio`, sobre los mismos datos: mide cuanto mejora el ajuste al incorporar dependencia espacial.
- Los criterios no son comparables entre niveles de ruido ni entre imagenes, porque los datos cambian.

## Ajuste de las propuestas de Metropolis-Hastings

Criterio: tasa de aceptacion entre 30 % y 50 %. Cada delta se eligio con corridas piloto cortas (una cadena, iniciada cerca de la posterior) sobre una rejilla de valores, tomando el que deja la aceptacion cerca del 40 %.

| Parametro | Rejilla probada | Elegido | Aceptacion piloto |
|---|---|---|---|
| beta (Ising), rho0 = 0.05 | 0.008 a 0.018 | 0.015 | 41 % |
| beta (Ising), rho0 = 0.10 | 0.008 a 0.018 | 0.0125 | 41 % |
| beta (Ising), rho0 = 0.20 | 0.008 a 0.018 | 0.010 | 39 % |
| tau (grises) | 1.5 a 3.0 | 2.5 | 39 % en los tres escenarios |
| lambda (grises) | 0.025 a 0.04 | 0.03 | 39-40 % en los tres escenarios |
| lambda (RGB) | sin cambio | 0.3 | 34-41 % en la corrida completa |

En el Ising el delta cambia con el escenario porque, con un mismo delta, la aceptacion baja al aumentar el ruido (con delta = 0.0125 seria 47 %, 41 % y 33 %). El delta es un parametro del algoritmo, no del modelo, asi que ajustarlo por escenario no cambia las condiciones del analisis.

## Decisiones de implementacion

- **Gibbs por colores.** La rejilla de 4 vecinos es bipartita; se actualizan a la vez todos los pixeles de un color dado el otro.
- **Semilla fija** por escenario (`semilla + indice`): una sola realizacion del ruido, definida de antemano.
- **Imagen original**: solo se usa para contaminar y para calcular errores.
- **Pixeles para intervalos**: rejilla fija 3x3 (filas y columnas 32, 64, 96), elegida sin mirar la imagen.
- **Borde / interior**: un pixel es de borde si difiere de algun vecino en la imagen original (en mas de 0.1 para grises y RGB). Solo se usa para evaluar.
- **SNR** = 10 log10( sum x0^2 / sum (x0 - xhat)^2 ).
- **Log-determinante.** log|tau I + lambda L| = P log(lambda) + f(tau / lambda), con f(kappa) = log|L + kappa I|. f se calcula con Cholesky disperso (`Matrix::Cholesky` + `update`) en 600 nodos de log(kappa) y se interpola con un spline cubico; el error frente a los valores propios exactos es menor que 1e-4 en una cantidad del orden de 1e4. Evita una factorizacion de 17 ms en cada paso de Metropolis-Hastings, que es lo que permite cadenas largas. El Cholesky directo queda disponible en `attr(logdet, "directo")`.

### Ising (3.2)
- Previas: beta ~ G(1, 1) (media 1, cubre con holgura valores por debajo y por encima del critico 0.44); rho ~ Beta(1, 1) truncada, es decir uniforme en (0, 1/2).
- delta = 0.015, 0.0125 y 0.010 para rho0 = 0.05, 0.10 y 0.20; K = 20 barridos auxiliares, iniciados en la imagen actual x.
- 22000 iteraciones, 2000 de calentamiento, una de cada 4.
- Sensibilidad: restauracion con beta fijo en {0, 0.25, 0.5, 1, 2} para rho0 = 0.10 (cadena corta, `cfg_sens`).

### GMRF grises (3.3)
- Previas: sigma2 ~ IG(2, 0.02) (media 0.02, varianza infinita); mu ~ N(0.5, 0.25); tau, lambda ~ G(1, 0.01).
- tau y lambda: caminata aleatoria en escala log (delta 2.5 y 0.03).
- 60000 iteraciones, 10000 de calentamiento, una de cada 10.
- Sensibilidad: lambda fijo en 0.1, 1 y 10 veces su media posterior (sigma0 = 0.10).

### GMRF RGB (3.4)
- Previas: Sigma ~ IW(5, 0.02 I) (media 0.02 I); mu ~ N(0.5, 0.25 I); Omega ~ W(4, 2.5 I) (media 10 I); lambda ~ G(1, 0.1).
- lambda: Metropolis-Hastings en escala log (delta 0.3) sobre la condicional con Omega integrada, seguido de Omega | lambda (ver derivaciones, seccion 3.7). Con la condicional completa de lambda las cadenas no convergen (R-hat > 1.5) por la correlacion posterior entre lambda y Omega.
- Solo hay tres covarianzas condicionales distintas por iteracion (2, 3 o 4 vecinos).
- 80000 iteraciones, 5000 de calentamiento, una de cada 15.
- Sensibilidad: lambda fijo en 0.1, 1 y 10 veces su media posterior. Omega se sigue muestreando y compensa el cambio, asi que la restauracion casi no varia.

## Estado de los resultados

- `resultados/` y `figuras/` contienen las corridas finales con las imagenes del curso.
- Ising y grises se volvieron a correr con las escalas de propuesta ajustadas (aceptacion de 40-42 % en beta y de 39-40 % en tau y lambda).
- RGB y la validacion son las corridas anteriores; su aceptacion (34-41 %) ya estaba en el rango, asi que no se repitieron.
- `ejemplo_salida/` es de la primera version, con replicas propias de las imagenes; ya no se usa.
