#===== 3.1.C EXPLORACION DE LA IMAGEN RGB =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR DATOS.R, 02_GRAFO.R

NOMBRES_CANALES <- c("Rojo", "Verde", "Azul")
COLORES_CANALES <- c(COLOR_ROJO, COLOR_VERDE, COLOR_AZUL)

##==== 3.1.C.0 MATRIZ DE DATOS P x 3 ====
#CADA CANAL SE VECTORIZA POR COLUMNAS: EL PIXEL i ES EL MISMO EN LOS 3 CANALES Y EN EL GRAFO
MATRIZ_RGB <- cbind(Rojo  = c(ASTRONAUTA[, , 1]),
                    Verde = c(ASTRONAUTA[, , 2]),
                    Azul  = c(ASTRONAUTA[, , 3]))

#LA FILA i DEBE SER EL MISMO (R_i, G_i, B_i) DE ASTRONAUTA_VECTOR
stopifnot(dim(MATRIZ_RGB) == c(P, 3),
          identical(c(t(MATRIZ_RGB)), ASTRONAUTA_VECTOR))

N_TONOS_RGB <- apply(MATRIZ_RGB, 2, function(X) length(unique(X)))   #SE USA EN 3.1.D
MEDIAS_RGB  <- colMeans(MATRIZ_RGB)                                    #SE USA EN 3.1.D

##==== 3.1.C.1 TABLA: MEDIDAS DESCRIPTIVAS POR CANAL ====
RESUMIR_CANAL <- function(X) {
  unname(c(min(X), quantile(X, 0.25), median(X), mean(X),
           quantile(X, 0.75), max(X), sd(X)))
}

TABLA_RESUMEN_RGB <- data.frame(
  Medida = c("Mínimo", "Cuartil 1", "Mediana", "Media",
             "Cuartil 3", "Máximo", "Desviación estándar"),
  apply(MATRIZ_RGB, 2, RESUMIR_CANAL),
  check.names = FALSE
)

GUARDAR_TABLA(TABLA_RESUMEN_RGB,
              file.path(TABLAS$S3_1_RGB, "tabla_resumen_rgb"),
              TITULO   = "Medidas descriptivas de cada canal de la imagen RGB.",
              ETIQUETA = "resumen-rgb")

##==== 3.1.C.2 FIGURA: HISTOGRAMAS POR CANAL ====
DIBUJAR_HISTOGRAMAS_RGB <- function() {
  par(mfrow = c(1, 3), mar = c(4, 4.5, 2, 0.5))
  for (k in 1:3) {
    hist(MATRIZ_RGB[, k], breaks = 50, xlim = c(0, 1), las = 1,
         col = COLORES_CANALES[k], border = "white", main = NOMBRES_CANALES[k],
         xlab = "Intensidad", ylab = "Número de píxeles")
    abline(v = mean(MATRIZ_RGB[, k]), col = "gray20", lwd = 2, lty = 2)
  }
}

DIBUJAR_HISTOGRAMAS_RGB()
GUARDAR_FIGURA(DIBUJAR_HISTOGRAMAS_RGB(),
               file.path(FIGURAS$S3_1_RGB, "histogramas_rgb.pdf"),
               ANCHO = 6.5, ALTO = 3)

##==== 3.1.C.3 FIGURA: BOXPLOTS VERTICALES DE LOS 3 CANALES ====
DIBUJAR_BOXPLOTS_RGB <- function() {
  par(mar = c(3, 4.5, 1, 1))
  boxplot(MATRIZ_RGB, col = COLORES_CANALES, border = "gray20",
          ylim = c(0, 1), las = 1, ylab = "Intensidad")
}

DIBUJAR_BOXPLOTS_RGB()
GUARDAR_FIGURA(DIBUJAR_BOXPLOTS_RGB(),
               file.path(FIGURAS$S3_1_RGB, "boxplots_rgb.pdf"),
               ANCHO = 5.5, ALTO = 4)

##==== 3.1.C.4 TABLAS: COVARIANZAS Y CORRELACIONES ====
COVARIANZAS_RGB   <- cov(MATRIZ_RGB)
CORRELACIONES_RGB <- cor(MATRIZ_RGB)

GUARDAR_TABLA(data.frame(Canal = NOMBRES_CANALES, COVARIANZAS_RGB, check.names = FALSE),
              file.path(TABLAS$S3_1_RGB, "tabla_covarianzas_rgb"),
              TITULO   = "Matriz de covarianzas entre los canales de la imagen RGB.",
              ETIQUETA = "covarianzas-rgb",
              DEC      = 4)

GUARDAR_TABLA(data.frame(Canal = NOMBRES_CANALES, CORRELACIONES_RGB, check.names = FALSE),
              file.path(TABLAS$S3_1_RGB, "tabla_correlaciones_rgb"),
              TITULO   = "Matriz de correlaciones entre los canales de la imagen RGB.",
              ETIQUETA = "correlaciones-rgb")

##==== 3.1.C.5 FIGURA: DISPERSION ENTRE PAREJAS DE CANALES ====
PAREJAS_CANALES <- list(c(1, 2), c(1, 3), c(2, 3))
COLORES_PAREJAS <- c(COLOR_ROJO_VERDE, COLOR_ROJO_AZUL, COLOR_VERDE_AZUL)

DIBUJAR_DISPERSION_RGB <- function() {
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 0.5), pty = "s")
  for (k in 1:3) {
    a <- PAREJAS_CANALES[[k]][1]
    b <- PAREJAS_CANALES[[k]][2]
    plot(MATRIZ_RGB[, a], MATRIZ_RGB[, b], pch = 16, cex = 0.2,
         col = adjustcolor(COLORES_PAREJAS[k], alpha.f = 0.15),
         xlim = c(0, 1), ylim = c(0, 1), las = 1,
         xlab = NOMBRES_CANALES[a], ylab = NOMBRES_CANALES[b],
         main = paste0("r = ", round(CORRELACIONES_RGB[a, b], 3)))
    abline(a = 0, b = 1, col = "gray40", lty = 2)
  }
}

DIBUJAR_DISPERSION_RGB()
GUARDAR_FIGURA(DIBUJAR_DISPERSION_RGB(),
               file.path(FIGURAS$S3_1_RGB, "dispersion_canales_rgb.pdf"),
               ANCHO = 6.5, ALTO = 2.8)

##==== 3.1.C.6 TABLAS: COMPONENTES PRINCIPALES ====
#scale. = FALSE: SE USA LA MATRIZ DE COVARIANZAS (LOS 3 CANALES ESTAN EN LA MISMA ESCALA [0, 1])
PCA_RGB       <- prcomp(MATRIZ_RGB, center = TRUE, scale. = FALSE)
VARIANZAS_PCA <- PCA_RGB$sdev^2
stopifnot(isTRUE(all.equal(sum(VARIANZAS_PCA), sum(diag(COVARIANZAS_RGB)))))

TABLA_PCA_RGB <- data.frame(
  Componente             = c("CP1", "CP2", "CP3"),
  Varianza               = VARIANZAS_PCA,
  Proporción             = VARIANZAS_PCA / sum(VARIANZAS_PCA),
  `Proporción acumulada` = cumsum(VARIANZAS_PCA) / sum(VARIANZAS_PCA),
  check.names = FALSE
)

GUARDAR_TABLA(TABLA_PCA_RGB,
              file.path(TABLAS$S3_1_RGB, "tabla_pca_rgb"),
              TITULO   = "Varianza explicada por los componentes principales de la imagen RGB.",
              ETIQUETA = "pca-rgb",
              DEC      = 4)

#CARGAS: PESO DE CADA CANAL EN CADA COMPONENTE (EL SIGNO DE CADA COLUMNA ES ARBITRARIO)
GUARDAR_TABLA(data.frame(Canal = NOMBRES_CANALES, unname(PCA_RGB$rotation),
                         check.names = FALSE) |> setNames(c("Canal", "CP1", "CP2", "CP3")),
              file.path(TABLAS$S3_1_RGB, "tabla_cargas_pca_rgb"),
              TITULO   = "Cargas de los componentes principales de la imagen RGB.",
              ETIQUETA = "cargas-pca-rgb")

##==== 3.1.C.7 TABLA: SEMEJANZA ENTRE VECINOS POR CANAL ====
CORRELACION_VECINOS_RGB <- apply(MATRIZ_RGB, 2, function(X) cor(X[PIXEL_i], X[VECINO_j]))   #3.1.D
DIFERENCIAS_RGB         <- abs(MATRIZ_RGB[PIXEL_i, ] - MATRIZ_RGB[VECINO_j, ])

TABLA_VECINOS_RGB <- data.frame(
  Canal                = NOMBRES_CANALES,
  Correlación          = CORRELACION_VECINOS_RGB,
  `Diferencia media`   = colMeans(DIFERENCIAS_RGB),
  `Diferencia mediana` = apply(DIFERENCIAS_RGB, 2, median),
  check.names = FALSE
)

GUARDAR_TABLA(TABLA_VECINOS_RGB,
              file.path(TABLAS$S3_1_RGB, "tabla_vecinos_rgb"),
              TITULO   = "Semejanza entre píxeles vecinos en cada canal de la imagen RGB.",
              ETIQUETA = "vecinos-rgb")

##==== 3.1.C.8 FIGURA: VALOR DEL PIXEL CONTRA EL DE SU VECINO, POR CANAL ====
DIBUJAR_VECINOS_RGB <- function() {
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 0.5), pty = "s")
  for (k in 1:3) {
    plot(MATRIZ_RGB[PIXEL_i, k], MATRIZ_RGB[VECINO_j, k], pch = 16, cex = 0.2,
         col = adjustcolor(COLORES_CANALES[k], alpha.f = 0.15),
         xlim = c(0, 1), ylim = c(0, 1), las = 1,
         xlab = "Valor del píxel", ylab = "Valor del vecino",
         main = paste0(NOMBRES_CANALES[k], ": r = ", round(CORRELACION_VECINOS_RGB[k], 3)))
    abline(a = 0, b = 1, col = "gray20", lwd = 1.5, lty = 2)
  }
}

DIBUJAR_VECINOS_RGB()
GUARDAR_FIGURA(DIBUJAR_VECINOS_RGB(),
               file.path(FIGURAS$S3_1_RGB, "vecinos_rgb.pdf"),
               ANCHO = 6.5, ALTO = 2.8)

message("Exploracion RGB lista")
