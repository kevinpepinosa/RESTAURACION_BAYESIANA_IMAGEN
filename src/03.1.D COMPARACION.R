#===== 3.1.D PRINCIPALES DIFERENCIAS ENTRE LAS TRES REPRESENTACIONES =====
#REQUIERE: 03.1.A, 03.1.B Y 03.1.C (USA OBJETOS CREADOS EN LOS TRES)

#VERIFICAR QUE EXISTEN LOS OBJETOS DE A, B Y C
OBJETOS_NECESARIOS <- c("PROPORCION_IGUALES_CABALLO",
                        "N_TONOS_CAMARA", "CORRELACION_VECINOS_CAMARA",
                        "N_TONOS_RGB", "MEDIAS_RGB", "CORRELACION_VECINOS_RGB")
FALTAN <- OBJETOS_NECESARIOS[!sapply(OBJETOS_NECESARIOS, exists)]
if (length(FALTAN) > 0) stop("Correr antes 03.1.A, B y C. Faltan: ", paste(FALTAN, collapse = ", "))

#FORMATO DE NUMEROS COMO TEXTO (LAS COLUMNAS MEZCLAN TEXTO Y NUMEROS)
F3 <- function(X) formatC(X, format = "f", digits = 3)

##==== 3.1.D.1 TABLA: DIFERENCIAS ENTRE LAS TRES IMAGENES ====
#UNA FILA POR CARACTERISTICA Y UNA COLUMNA POR IMAGEN (CABE EN EL ANCHO DE LA PAGINA)
TABLA_DIFERENCIAS <- data.frame(
  Característica = c("Valor por píxel", "Largo del vector", "Valores distintos",
                     "Media", "Semejanza entre vecinos", "Modelo"),
  Binaria = c("Un estado: 0 o 1",
              length(CABALLO_VECTOR),
              length(unique(CABALLO_VECTOR)),
              F3(mean(CABALLO_VECTOR)),
              paste0(round(100 * PROPORCION_IGUALES_CABALLO, 1), " % parejas iguales"),
              "Ising"),
  `Escala de grises` = c("Una intensidad en [0, 1]",
              length(CAMARA_VECTOR),
              N_TONOS_CAMARA,
              F3(mean(CAMARA_VECTOR)),
              paste0("cor = ", F3(CORRELACION_VECINOS_CAMARA)),
              "GMRF"),
  RGB     = c("Vector (R, G, B) en [0, 1]",
              length(ASTRONAUTA_VECTOR),
              paste(N_TONOS_RGB, collapse = " / "),
              paste(F3(MEDIAS_RGB), collapse = " / "),
              paste0("cor = ", paste(F3(CORRELACION_VECINOS_RGB), collapse = " / ")),
              "GMRF multivariado"),
  check.names = FALSE
)

GUARDAR_TABLA(TABLA_DIFERENCIAS,
              file.path(TABLAS$S3_1_COMPARACION, "tabla_diferencias"),
              TITULO   = "Principales diferencias entre las tres representaciones.",
              ETIQUETA = "diferencias")

message("Comparacion lista")
