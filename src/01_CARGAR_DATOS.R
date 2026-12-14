#===== 1 CARGAR DATOS =====
#REQUIERE: 00_CONFIGURACION.R

##==== 1.1 CARGAR LAS IMAGENES ====
CABALLO    <- readPNG(file.path(RUTA_DATOS, "horse_binaria.png"))
CAMARA     <- readPNG(file.path(RUTA_DATOS, "camera_grises.png"))
ASTRONAUTA <- readPNG(file.path(RUTA_DATOS, "astronaut_rgb.png"))

##==== 1.2 VERIFICAR DIMENSIONES Y VALORES ====
stopifnot(dim(CABALLO) == c(128, 128),
          dim(CAMARA) == c(128, 128),
          dim(ASTRONAUTA) == c(128, 128, 3),
          all(CABALLO %in% c(0, 1)),
          min(CAMARA) >= 0, max(CAMARA) <= 1,
          min(ASTRONAUTA) >= 0, max(ASTRONAUTA) <= 1)

##==== 1.3 DIMENSIONES DEL PROBLEMA ====
M <- nrow(CABALLO)
N <- ncol(CABALLO)
P <- M * N

##==== 1.4 RECODIFICAR LA BINARIA PARA EL ISING ====
#0 (NEGRO) -> +1   Y   1 (BLANCO) -> -1
CABALLO_ISING <- 1 - 2 * CABALLO

message("Datos cargados: P = ", P, " pixeles")
