#===== 3.1.B EXPLORACION DE LA IMAGEN EN ESCALA DE GRISES =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR DATOS.R, 02_GRAFO.R

N_TONOS_CAMARA <- length(unique(CAMARA_VECTOR))   #TONOS DISTINTOS (SE USA EN 3.1.D)

##==== 3.1.B.1 TABLA: MEDIDAS DESCRIPTIVAS ====
TABLA_RESUMEN_CAMARA <- data.frame(
  Medida = c("Mínimo", "Cuartil 1", "Mediana", "Media",
             "Cuartil 3", "Máximo", "Desviación estándar"),
  Valor  = unname(c(min(CAMARA_VECTOR), quantile(CAMARA_VECTOR, 0.25),
                    median(CAMARA_VECTOR), mean(CAMARA_VECTOR),
                    quantile(CAMARA_VECTOR, 0.75), max(CAMARA_VECTOR),
                    sd(CAMARA_VECTOR))),
  Significado = c("Píxel más oscuro", "El 25 % de los píxeles es más oscuro",
                  "Divide los píxeles en dos mitades", "Intensidad promedio de la imagen",
                  "El 75 % de los píxeles es más oscuro", "Píxel más claro",
                  "Contraste: dispersión alrededor de la media")
)

GUARDAR_TABLA(TABLA_RESUMEN_CAMARA,
              file.path(TABLAS$S3_1_GRISES, "tabla_resumen_camara"),
              TITULO   = "Medidas descriptivas de las intensidades de la imagen en escala de grises.",
              ETIQUETA = "resumen-camara")

##==== 3.1.B.2 FIGURA: HISTOGRAMA + BOXPLOT HORIZONTAL ====
DIBUJAR_HISTOGRAMA_CAMARA <- function() {
  layout(matrix(1:2, ncol = 1), heights = c(3, 1))   #ARRIBA HISTOGRAMA, ABAJO BOXPLOT

  #HISTOGRAMA: CADA BARRA CON EL GRIS QUE REPRESENTA
  par(mar = c(1, 5, 1, 1))
  HIST <- hist(CAMARA_VECTOR, breaks = 50, plot = FALSE)
  plot(HIST, col = gray(HIST$mids), border = "gray50", main = "",
       xlab = "", ylab = "", xlim = c(0, 1), las = 1, xaxt = "n")
  mtext("Número de píxeles", side = 2, line = 3.5)
  abline(v = mean(CAMARA_VECTOR),   col = "firebrick", lwd = 2)
  abline(v = median(CAMARA_VECTOR), col = "steelblue", lwd = 2, lty = 2)
  legend("topright", inset = 0.01, cex = 0.8, bg = "white",
         legend = c(paste0("Media = ",   round(mean(CAMARA_VECTOR), 3)),
                    paste0("Mediana = ", round(median(CAMARA_VECTOR), 3))),
         col = c("firebrick", "steelblue"), lwd = 2, lty = c(1, 2))

  #BOXPLOT HORIZONTAL CON EL MISMO EJE X
  par(mar = c(4, 5, 0, 1))
  boxplot(CAMARA_VECTOR, horizontal = TRUE, ylim = c(0, 1),
          col = "gray80", border = "gray20", frame = FALSE)
  title(xlab = "Intensidad (0 = negro, 1 = blanco)")
}

DIBUJAR_HISTOGRAMA_CAMARA()
GUARDAR_FIGURA(DIBUJAR_HISTOGRAMA_CAMARA(),
               file.path(FIGURAS$S3_1_GRISES, "histograma_camara.pdf"),
               ANCHO = 6.5, ALTO = 5)

##==== 3.1.B.3 TABLA: SEMEJANZA ENTRE VECINOS ====
GRIS_PIXEL  <- CAMARA_VECTOR[PIXEL_i]
GRIS_VECINO <- CAMARA_VECTOR[VECINO_j]
DIFERENCIA_VECINOS_CAMARA  <- abs(GRIS_PIXEL - GRIS_VECINO)
CORRELACION_VECINOS_CAMARA <- cor(GRIS_PIXEL, GRIS_VECINO)   #SE USA EN 3.1.D

TABLA_RESUMEN_VECINOS_CAMARA <- data.frame(
  Medida = c("Correlación entre vecinos", "Diferencia media", "Diferencia mediana"),
  Valor  = c(CORRELACION_VECINOS_CAMARA,
             mean(DIFERENCIA_VECINOS_CAMARA),
             median(DIFERENCIA_VECINOS_CAMARA)),
  Significado = c("Cerca de 1: un píxel predice a su vecino",
                  "Cambio promedio de gris entre vecinos",
                  "La mitad de las parejas cambia menos")
)

GUARDAR_TABLA(TABLA_RESUMEN_VECINOS_CAMARA,
              file.path(TABLAS$S3_1_GRISES, "tabla_resumen_vecinos_camara"),
              TITULO   = "Semejanza entre píxeles vecinos en la imagen en escala de grises.",
              ETIQUETA = "resumen-vecinos-camara")

##==== 3.1.B.4 TABLA: PAREJAS SEGUN LA DIFERENCIA DE GRIS ====
#UMBRALES 0.05 Y 0.25: ELECCION DESCRIPTIVA, NO VIENEN DEL ENUNCIADO
PAREJAS <- c(sum(DIFERENCIA_VECINOS_CAMARA < 0.05),
             sum(DIFERENCIA_VECINOS_CAMARA >= 0.05 & DIFERENCIA_VECINOS_CAMARA <= 0.25),
             sum(DIFERENCIA_VECINOS_CAMARA > 0.25))
stopifnot(sum(PAREJAS) == nrow(ARISTAS))

TABLA_VECINOS_CAMARA <- data.frame(
  `Tipo de pareja` = c("Casi iguales (< 0.05)", "Intermedias (0.05 a 0.25)",
                       "Muy distintas (> 0.25)", "Total"),
  Parejas          = c(PAREJAS, nrow(ARISTAS)),
  `Porcentaje (%)` = 100 * c(PAREJAS, nrow(ARISTAS)) / nrow(ARISTAS),
  Significado      = c("Vecinos dentro de zonas uniformes", "Vecinos con cambios suaves de tono",
                       "Vecinos en bordes entre zonas", "Todas las parejas de vecinos"),
  check.names = FALSE
)

GUARDAR_TABLA(TABLA_VECINOS_CAMARA,
              file.path(TABLAS$S3_1_GRISES, "tabla_vecinos_camara"),
              TITULO   = "Distribución de las parejas de píxeles vecinos según la diferencia de sus grises.",
              ETIQUETA = "vecinos-camara",
              DEC      = 1)

##==== 3.1.B.5 FIGURA: GRIS DEL PIXEL CONTRA EL DE SU VECINO ====
DIBUJAR_VECINOS_CAMARA <- function() {
  par(pty = "s", mar = c(5, 5, 1, 1))
  plot(GRIS_PIXEL, GRIS_VECINO, pch = 16, cex = 0.3, col = rgb(0, 0, 0, 0.1),
       xlim = c(0, 1), ylim = c(0, 1), las = 1,
       xlab = "Gris del píxel", ylab = "Gris del vecino")
  abline(a = 0, b = 1, col = "firebrick", lwd = 2, lty = 2)
  legend("topleft", inset = 0.01, cex = 0.8, bg = "white",
         legend = c("Vecinos con el mismo gris",
                    paste0("Correlación = ", round(CORRELACION_VECINOS_CAMARA, 3))),
         col = c("firebrick", NA), lwd = c(2, NA), lty = c(2, NA))
}

DIBUJAR_VECINOS_CAMARA()
GUARDAR_FIGURA(DIBUJAR_VECINOS_CAMARA(),
               file.path(FIGURAS$S3_1_GRISES, "vecinos_camara.pdf"),
               ANCHO = 5.5, ALTO = 5.5)

message("Exploracion grises lista")
