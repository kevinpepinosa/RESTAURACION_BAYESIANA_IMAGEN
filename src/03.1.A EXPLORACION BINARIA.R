#===== 3.1.A EXPLORACION DE LA IMAGEN BINARIA =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR DATOS.R, 02_GRAFO.R

##==== 3.1.A.1 TABLA: FRECUENCIAS ====
FRECUENCIAS_CABALLO <- table(factor(CABALLO_VECTOR, levels = c(0, 1)))

TABLA_FRECUENCIAS_CABALLO <- data.frame(
  Valor      = c("0 (negro)", "1 (blanco)"),
  Píxeles    = as.numeric(FRECUENCIAS_CABALLO),
  Proporción = as.numeric(prop.table(FRECUENCIAS_CABALLO))
)
stopifnot(sum(TABLA_FRECUENCIAS_CABALLO$Píxeles) == P)

GUARDAR_TABLA(TABLA_FRECUENCIAS_CABALLO,
              file.path(TABLAS$S3_1_BINARIA, "tabla_frecuencias_caballo"),
              TITULO   = "Distribución de frecuencias de los píxeles de la imagen binaria.",
              ETIQUETA = "frecuencias-caballo")

##==== 3.1.A.2 FIGURA: BARRAS ====
DIBUJAR_BARRAS_CABALLO <- function() {
  PIXELES <- TABLA_FRECUENCIAS_CABALLO$Píxeles
  Y_MAX   <- max(PIXELES) * 1.15

  par(mar = c(4, 5, 2, 1))
  CENTROS <- barplot(PIXELES, names.arg = c("Negro (0)", "Blanco (1)"),
                     col = c("gray10", "white"), border = "gray10",
                     ylim = c(0, Y_MAX), las = 1)
  abline(h = pretty(c(0, Y_MAX)), col = "gray85", lty = 3)
  mtext("Número de píxeles", side = 2, line = 4)
  text(CENTROS, PIXELES, pos = 3,
       labels = paste0(PIXELES, " (", round(100 * PIXELES / P, 1), "%)"))
}

DIBUJAR_BARRAS_CABALLO()   #VER EN PANTALLA
GUARDAR_FIGURA(DIBUJAR_BARRAS_CABALLO(),
               file.path(FIGURAS$S3_1_BINARIA, "barras_caballo.pdf"),
               ANCHO = 6.5, ALTO = 4.5)

##==== 3.1.A.3 TABLA: PAREJAS DE VECINOS SEGUN SU COLOR ====
COLOR_PIXEL  <- CABALLO_VECTOR[PIXEL_i]
COLOR_VECINO <- CABALLO_VECTOR[VECINO_j]

PAREJAS <- c(sum(COLOR_PIXEL == 0 & COLOR_VECINO == 0),   #NEGRO - NEGRO
             sum(COLOR_PIXEL == 1 & COLOR_VECINO == 1),   #BLANCO - BLANCO
             sum(COLOR_PIXEL != COLOR_VECINO))            #NEGRO - BLANCO
stopifnot(sum(PAREJAS) == nrow(ARISTAS))

TABLA_VECINOS_CABALLO <- data.frame(
  `Tipo de pareja` = c("Negro - Negro", "Blanco - Blanco", "Negro - Blanco", "Total"),
  Parejas          = c(PAREJAS, nrow(ARISTAS)),
  `Porcentaje (%)` = 100 * c(PAREJAS, nrow(ARISTAS)) / nrow(ARISTAS),
  Significado      = c("Vecinos dentro de la silueta", "Vecinos dentro del fondo",
                       "Vecinos en el contorno", "Todas las parejas de vecinos"),
  check.names = FALSE
)

GUARDAR_TABLA(TABLA_VECINOS_CABALLO,
              file.path(TABLAS$S3_1_BINARIA, "tabla_vecinos_caballo"),
              TITULO   = "Distribución de las parejas de píxeles vecinos según su color.",
              ETIQUETA = "vecinos-caballo",
              DEC      = 1)

#PROPORCION DE PAREJAS DEL MISMO COLOR (SE USA EN LA COMPARACION 3.1.D)
PROPORCION_IGUALES_CABALLO <- mean(COLOR_PIXEL == COLOR_VECINO)

message("Exploracion binaria lista")
