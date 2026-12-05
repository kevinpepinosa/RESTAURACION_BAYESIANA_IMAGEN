#===== 3.1 VISUALIZACION Y EXPLORACION DE LAS IMAGENES =====
#REQUIERE: 01, 02 Y 03.0 GRAFO.R (USA ARISTAS DEL GRAFO Y LOS VECTORES)
#ENUNCIADO 3.1: VISUALIZAR LAS TRES IMAGENES ORIGINALES Y EXPLORAR FRECUENCIAS (BINARIA),
#DISTRIBUCION DE INTENSIDADES (GRISES) Y DISTRIBUCIONES POR CANAL (RGB)
#SOLO DESCRIPTIVO: NADA DE AQUI SE USA PARA ELEGIR HIPERPARAMETROS

#CARPETA DONDE SE GUARDAN LOS GRAFICOS DE 3.1 (PARA LA PRESENTACION)
#dir.create CREA LA CARPETA; recursive = TRUE CREA TAMBIEN "resultados" 
#SI NO EXISTE showWarnings EVITA EL AVISO CUANDO LA CARPETA YA EXISTE 

CARPETA_FIGURAS <- "resultados/figuras/3_1"
dir.create(CARPETA_FIGURAS, recursive = TRUE, showWarnings = FALSE)

#PALETA DE COLORES DEL PROYECTO 
#LOS MISMOS ROJO, VERDE Y AZUL EN TODOS LOS GRAFICOS

COLOR_ROJO  <- "#FF6961"
COLOR_VERDE <- "#77DD77"
COLOR_AZUL  <- "#84B6F4"

#COLORES PARA LAS PAREJAS DE CANALES: LA MEZCLA DE LOS DOS COLORES 
#ROJO + VERDE = AMARILLO, 
#ROJO + AZUL = MORADO, 
#VERDE + AZUL = TURQUESA,
#EN TONOS OSCUROS PARA QUE SE VEAN SOBRE EL FONDO BLANCO
COLOR_ROJO_VERDE <- "#EFB810"
COLOR_ROJO_AZUL  <- "#E0B0FF"
COLOR_VERDE_AZUL <- "#5DC1B9"

##==== 3.1.0 LAS TRES IMAGENES ORIGINALES ====

#EL ENUNCIADO PIDE VISUALIZAR LAS TRES IMAGENES ORIGINALES: LAS PONEMOS LADO A LADO
#mfrow = c(1, 3): UNA FILA Y TRES COLUMNAS; mar PEQUENO PORQUE LAS IMAGENES NO TIENEN EJES
par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2, 0.5), oma = c(0, 0, 0, 0), pty = "m")

plot(as.raster(caballo));    title("Caballo (binaria)")
#MARCO NEGRO PARA QUE EL FONDO BLANCO DEL CABALLO NO SE PIERDA
rect(0, 0, ncol(caballo), nrow(caballo), border = "black", lwd = 2, xpd = NA)
plot(as.raster(camara));     title("Camara (grises)")
plot(as.raster(astronauta)); title("Astronauta (RGB)")

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS
dev.copy(png, file.path(CARPETA_FIGURAS, "0_imagenes_originales.png"),
         width = 1800, height = 650, res = 150)
dev.off()

#DEVOLVEMOS LA VENTANA A UN SOLO GRAFICO Y LOS MARGENES POR DEFECTO
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

##==== 3.1.A CABALLO (BINARIA): ANALISIS INICIAL ====

#QUEREMOS SABER QUE VALORES TIENE LA IMAGEN.
#SI ES BINARIA SOLO DEBEN APARECER EL 0 (NEGRO) Y EL 1 (BLANCO).
VALORES_CABALLO <- sort(unique(CABALLO_VECTOR))
VALORES_CABALLO

###=== 3.1.A.1 TABLA: FRECUENCIAS DEL CABALLO ====

#CUANTOS PIXELES SON NEGROS Y CUANTOS BLANCOS, 
#Y QUE PARTE DE LA IMAGEN OCUPA CADA COLOR

#CUENTA CUANTOS 0 Y CUANTOS 1
FRECUENCIAS_CABALLO  <- table(CABALLO_VECTOR)           

#DIVIDE CADA CONTEO ENTRE P
PROPORCIONES_CABALLO <- prop.table(FRECUENCIAS_CABALLO) 

#TABLA DE TRABAJO: UNA FILA POR VALOR 
#(SE USA EN EL GRAFICO Y EN LAS VERIFICACIONES)
TABLA_CABALLO <- data.frame(
  VALOR      = c("0 (negro)", "1 (blanco)"),
  PIXELES    = as.numeric(FRECUENCIAS_CABALLO),
  PROPORCION = round(as.numeric(PROPORCIONES_CABALLO), 3)
)
TABLA_CABALLO

#LOS CONTEOS DEBEN SUMAR EL TOTAL DE PIXELES: DEBE DAR TRUE
sum(TABLA_CABALLO$PIXELES) == P

#TABLA PARA EL INFORME: LA MISMA, CON UNA FILA DE TOTAL AL FINAL
#rbind() PEGA UNA FILA NUEVA DEBAJO; LA FILA DEBE TENER LAS MISMAS COLUMNAS
TABLA_CABALLO_TOTAL <- rbind(TABLA_CABALLO,
                             data.frame(VALOR      = "TOTAL",
                                        PIXELES    = sum(TABLA_CABALLO$PIXELES),
                                        PROPORCION = sum(TABLA_CABALLO$PROPORCION)))
TABLA_CABALLO_TOTAL


###=== 3.1.A.2 TABLA: VECINOS DEL MISMO COLOR ====

#QUEREMOS SABER SI LOS PIXELES VECINOS TIENEN EL MISMO COLOR:
#ES LO QUE SUPONE EL MODELO DE ISING DEL 3.2 (UN PIXEL SE PARECE A SUS VECINOS)

#PAREJAS_VECINOS TIENE CADA PAREJA DOS VECES: (i, j) Y (j, i).
#NOS QUEDAMOS CON UNA SOLA VEZ CADA PAREJA (PIXEL < VECINO): 
#SON LAS ARISTAS DEL GRAFO
ARISTAS <- PAREJAS_VECINOS[PAREJAS_VECINOS[, "PIXEL"] < PAREJAS_VECINOS[, "VECINO"], ]
nrow(ARISTAS)   #NUMERO DE ARISTAS: DEBE SER LA MITAD DE 65024 = 32512

#POSICION DEL PIXEL Y DE SU VECINO EN CADA ARISTA
PIXEL_i  <- ARISTAS[, "PIXEL"]
VECINO_j <- ARISTAS[, "VECINO"]

#COLOR DEL PIXEL Y COLOR DE SU VECINO EN CADA ARISTA
#CABALLO_VECTOR[PIXEL_i] TOMA EL VALOR DE CADA PIXEL DE LA LISTA, EN EL MISMO ORDEN
COLOR_PIXEL  <- CABALLO_VECTOR[PIXEL_i]
COLOR_VECINO <- CABALLO_VECTOR[VECINO_j]

#PROPORCION DE PAREJAS DEL MISMO COLOR (UN SOLO NUMERO QUE RESUME LA TABLA)
#== DA TRUE SI SON IGUALES; mean() DE TRUE/FALSE ES LA PROPORCION DE TRUE
PROPORCION_IGUALES_CABALLO <- mean(COLOR_PIXEL == COLOR_VECINO)
round(PROPORCION_IGUALES_CABALLO, 3)

#CUANTAS PAREJAS HAY DE CADA TIPO
PAREJAS_NEGRO_NEGRO   <- sum(COLOR_PIXEL == 0 & COLOR_VECINO == 0)   #AMBOS 0
PAREJAS_BLANCO_BLANCO <- sum(COLOR_PIXEL == 1 & COLOR_VECINO == 1)   #AMBOS 1
PAREJAS_DISTINTAS     <- sum(COLOR_PIXEL != COLOR_VECINO)            #UNO 0 Y EL OTRO 1

#TABLA PARA EL INFORME: UNA FILA POR TIPO DE PAREJA, CON SU SIGNIFICADO Y TOTAL AL FINAL
TABLA_VECINOS_CABALLO_TOTAL <- data.frame(
  TIPO_DE_PAREJA = c("Negro - Negro", "Blanco - Blanco", "Negro - Blanco", "TOTAL"),
  PAREJAS        = c(PAREJAS_NEGRO_NEGRO, PAREJAS_BLANCO_BLANCO, PAREJAS_DISTINTAS,
                     nrow(ARISTAS)),
  PORCENTAJE     = round(100 * c(PAREJAS_NEGRO_NEGRO, PAREJAS_BLANCO_BLANCO,
                                 PAREJAS_DISTINTAS, nrow(ARISTAS)) / nrow(ARISTAS), 1),
  SIGNIFICADO    = c("Vecinos dentro de la silueta",
                     "Vecinos dentro del fondo",
                     "Vecinos en el contorno",
                     "Todas las parejas de vecinos")
)
TABLA_VECINOS_CABALLO_TOTAL

#VERIFICACION: LOS TRES TIPOS DEBEN SUMAR TODAS LAS ARISTAS. DEBE DAR TRUE
PAREJAS_NEGRO_NEGRO + PAREJAS_BLANCO_BLANCO + PAREJAS_DISTINTAS == nrow(ARISTAS)
###=== 3.1.A.3 GRAFICO: BARRAS DEL CABALLO ====

#VENTANA CON UN SOLO GRAFICO Y MARGENES (ABAJO, IZQUIERDA, ARRIBA, DERECHA):
#MAS ESPACIO A LA IZQUIERDA PARA LOS NUMEROS DEL EJE
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "m", mar = c(4, 5, 4, 1))

#ALTURA MAXIMA DEL EJE: 15% MAS QUE LA BARRA MAS ALTA PARA QUE QUEPAN LOS NUMEROS
Y_MAXIMO_CABALLO <- max(TABLA_CABALLO$PIXELES) * 1.15

#PRIMERO UN GRAFICO VACIO (SOLO PARA TENER EL ESPACIO)
#Y LINEAS GUIA GRISES CLARAS, ASI QUEDAN DETRAS DE LAS BARRAS
barplot(TABLA_CABALLO$PIXELES, ylim = c(0, Y_MAXIMO_CABALLO),
        col = NA, border = NA, axes = FALSE)
abline(h = pretty(c(0, Y_MAXIMO_CABALLO)), col = "gray85")

#AHORA SI LAS BARRAS, ENCIMA DE LAS LINEAS GUIA (add = TRUE)
#las = 1 PONE LOS NUMEROS DEL EJE EN HORIZONTAL
#barplot DEVUELVE EL CENTRO DE CADA BARRA: LO GUARDAMOS PARA SABER DONDE ESCRIBIR
CENTROS_BARRAS <- barplot(TABLA_CABALLO$PIXELES,
                          names.arg = TABLA_CABALLO$VALOR,
                          col       = c("gray1", "white"),
                          border    = "gray1",
                          ylim      = c(0, Y_MAXIMO_CABALLO),
                          las       = 1,
                          main      = "Caballo: pixeles por valor",
                          ylab      = "",
                          add       = TRUE)

#NOMBRE DEL EJE Y, UN POCO SEPARADO DE LOS NUMEROS (line = 4)
mtext("Numero de pixeles", side = 2, line = 4)

#SUBTITULO DEBAJO DEL TITULO: EL TOTAL DE PIXELES
mtext(paste0("P = ", P, " pixeles"), side = 3, line = 0.3, cex = 0.85, col = "gray40")

#ENCIMA DE CADA BARRA: CUANTOS PIXELES TIENE Y SU PORCENTAJE
#pos = 3 PONE EL TEXTO JUSTO ARRIBA DEL PUNTO (x, y)
text(x      = CENTROS_BARRAS,
     y      = TABLA_CABALLO$PIXELES,
     labels = paste0(TABLA_CABALLO$PIXELES, " (",
                     round(100 * TABLA_CABALLO$PROPORCION, 1), "%)"),
     pos    = 3)

#GUARDAR EL GRAFICO QUE ESTA EN PANTALLA COMO PNG EN CARPETA_FIGURAS (CREADA AL INICIO DE 3.1)
#dev.copy COPIA EL GRAFICO ACTUAL A UN ARCHIVO; dev.off CIERRA EL ARCHIVO (SI NO, QUEDA VACIO)
#width Y height EN PIXELES, res = RESOLUCION
dev.copy(png, file.path(CARPETA_FIGURAS, "A3_barras_caballo.png"),
         width = 1200, height = 900, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES A LOS VALORES POR DEFECTO DE R
par(mar = c(5, 4, 4, 2) + 0.1) 
##==== 3.1.B CAMARA (ESCALA DE GRISES): ANALISIS INICIAL ====

#QUEREMOS SABER CUANTOS TONOS DE GRIS DISTINTOS TIENE LA IMAGEN.
#A DIFERENCIA DEL CABALLO, AQUI ESPERAMOS MUCHOS VALORES ENTRE 0 Y 1
VALORES_CAMARA <- sort(unique(CAMARA_VECTOR))
head(VALORES_CAMARA)     #LOS 6 TONOS MAS OSCUROS
tail(VALORES_CAMARA)     #LOS 6 TONOS MAS CLAROS

#NUMERO DE TONOS DE GRIS DISTINTOS
N_TONOS_CAMARA <- length(VALORES_CAMARA)
cat("La imagen de la camara tiene", N_TONOS_CAMARA, "intensidades diferentes\n")

#EL MINIMO Y EL MAXIMO DE LA IMAGEN
range(CAMARA_VECTOR)

###=== 3.1.B.1 TABLA: RESUMEN DE LAS INTENSIDADES CUARTILES====

#COMO SE REPARTEN LOS GRISES: MEDIDAS DE POSICION Y DE DISPERSION
#(0 = NEGRO, 1 = BLANCO)
TABLA_CAMARA <- data.frame(
  MEDIDA      = c("Minimo", "Cuartil 1", "Mediana", "Media",
                  "Cuartil 3", "Maximo", "Desviacion estandar"),
  VALOR       = round(c(min(CAMARA_VECTOR),
                        quantile(CAMARA_VECTOR, 0.25),
                        median(CAMARA_VECTOR),
                        mean(CAMARA_VECTOR),
                        quantile(CAMARA_VECTOR, 0.75),
                        max(CAMARA_VECTOR),
                        sd(CAMARA_VECTOR)), 3),
  SIGNIFICADO = c("Pixel mas oscuro",
                  "El 25% de los pixeles es mas oscuro que este valor",
                  "La mitad de los pixeles es mas oscura y la otra mitad mas clara",
                  "Intensidad promedio de la imagen",
                  "El 75% de los pixeles es mas oscuro que este valor",
                  "Pixel mas claro",
                  "Que tan separados estan los grises de la media (contraste)")
)
TABLA_CAMARA


###=== 3.1.B.2 TABLA: RESUMEN DE VECINOS ====

#QUEREMOS SABER SI LOS PIXELES VECINOS TIENEN GRISES PARECIDOS:
#ES LO QUE SUPONE EL MODELO DEL 3.3, QUE PENALIZA LAS DIFERENCIAS ENTRE VECINOS
#USAMOS LAS MISMAS ARISTAS DEL CABALLO (PIXEL_i, VECINO_j): LAS TRES IMAGENES TIENEN LA MISMA CUADRICULA

#GRIS DEL PIXEL Y GRIS DE SU VECINO EN CADA ARISTA
GRIS_PIXEL  <- CAMARA_VECTOR[PIXEL_i]
GRIS_VECINO <- CAMARA_VECTOR[VECINO_j]

#DIFERENCIA ENTRE CADA PIXEL Y SU VECINO, SIN SIGNO (abs = VALOR ABSOLUTO)
#0 = MISMO GRIS; MIENTRAS MAS GRANDE, MAS DISTINTOS
#(SE USA TAMBIEN EN LA TABLA DE CONTEOS B.3)
DIFERENCIA_VECINOS_CAMARA <- abs(GRIS_PIXEL - GRIS_VECINO)

#CORRELACION ENTRE EL GRIS DE UN PIXEL Y EL DE SU VECINO
CORRELACION_VECINOS_CAMARA <- round(cor(GRIS_PIXEL, GRIS_VECINO), 3)

#TABLA PARA EL INFORME: QUE TAN PARECIDOS SON LOS VECINOS EN PROMEDIO
TABLA_RESUMEN_VECINOS_CAMARA <- data.frame(
  MEDIDA      = c("Correlacion entre vecinos",
                  "Diferencia media",
                  "Diferencia mediana"),
  VALOR       = c(CORRELACION_VECINOS_CAMARA,
                  round(mean(DIFERENCIA_VECINOS_CAMARA), 3),
                  round(median(DIFERENCIA_VECINOS_CAMARA), 3)),
  SIGNIFICADO = c("Cerca de 1: el gris de un pixel predice bien el de su vecino",
                  "Cuanto cambia el gris, en promedio, de un pixel a su vecino",
                  "La mitad de las parejas cambia menos que este valor")
)
TABLA_RESUMEN_VECINOS_CAMARA

###=== 3.1.B.3 TABLA: CONTEO DE PAREJAS DE VECINOS ====

#CUANTAS PAREJAS DE VECINOS HAY SEGUN QUE TAN DISTINTO ES SU GRIS
#USA DIFERENCIA_VECINOS_CAMARA, CALCULADA EN LA B.2
#LOS UMBRALES 0.05 Y 0.25 SON UNA DECISION NUESTRA PARA DESCRIBIR, NO VIENEN DEL ENUNCIADO
PAREJAS_CASI_IGUALES  <- sum(DIFERENCIA_VECINOS_CAMARA < 0.05)
PAREJAS_INTERMEDIAS   <- sum(DIFERENCIA_VECINOS_CAMARA >= 0.05 & DIFERENCIA_VECINOS_CAMARA <= 0.25)
PAREJAS_MUY_DISTINTAS <- sum(DIFERENCIA_VECINOS_CAMARA > 0.25)

#TABLA PARA EL INFORME: UNA FILA POR TIPO DE PAREJA, CON SU SIGNIFICADO Y TOTAL AL FINAL
TABLA_VECINOS_CAMARA <- data.frame(
  TIPO_DE_PAREJA = c("Casi iguales (< 0.05)", "Intermedias (0.05 a 0.25)",
                     "Muy distintas (> 0.25)", "TOTAL"),
  PAREJAS        = c(PAREJAS_CASI_IGUALES, PAREJAS_INTERMEDIAS, PAREJAS_MUY_DISTINTAS,
                     nrow(ARISTAS)),
  PORCENTAJE     = round(100 * c(PAREJAS_CASI_IGUALES, PAREJAS_INTERMEDIAS,
                                 PAREJAS_MUY_DISTINTAS, nrow(ARISTAS)) / nrow(ARISTAS), 1),
  SIGNIFICADO    = c("Vecinos dentro de zonas uniformes",
                     "Vecinos con cambios suaves de tono",
                     "Vecinos en bordes entre zonas",
                     "Todas las parejas de vecinos")
)
TABLA_VECINOS_CAMARA

#VERIFICACION: LOS TRES TIPOS DEBEN SUMAR TODAS LAS ARISTAS. DEBE DAR TRUE
PAREJAS_CASI_IGUALES + PAREJAS_INTERMEDIAS + PAREJAS_MUY_DISTINTAS == nrow(ARISTAS)
###=== 3.1.B.4 GRAFICO: HISTOGRAMA DE LA CAMARA ====

#VENTANA CON UN SOLO GRAFICO Y MARGENES: MAS ESPACIO A LA IZQUIERDA PARA LOS NUMEROS DEL EJE
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "m", mar = c(5, 5, 4, 1))

#CALCULAMOS EL HISTOGRAMA SIN DIBUJARLO (plot = FALSE)
#PARA SABER LA ALTURA DE LA BARRA MAS ALTA Y AJUSTAR EL EJE
#breaks = 50: DIVIDE [0, 1] EN APROXIMADAMENTE 50 INTERVALOS
HIST_CAMARA <- hist(CAMARA_VECTOR, breaks = 50, plot = FALSE)
Y_MAXIMO_CAMARA <- max(HIST_CAMARA$counts) * 1.10

#GRAFICO VACIO + LINEAS GUIA, PARA QUE LAS LINEAS QUEDEN DETRAS DE LAS BARRAS
plot(HIST_CAMARA, col = NA, border = NA, ylim = c(0, Y_MAXIMO_CAMARA),
     axes = FALSE, main = "", xlab = "", ylab = "")
abline(h = pretty(c(0, Y_MAXIMO_CAMARA)), col = "gray85")

#CADA BARRA SE PINTA CON EL GRIS QUE REPRESENTA:
#$mids ES EL PUNTO MEDIO DE CADA INTERVALO (UN NUMERO ENTRE 0 Y 1)
#gray() CONVIERTE ESE NUMERO EN UN COLOR: gray(0) = NEGRO, gray(1) = BLANCO
COLORES_BARRAS_CAMARA <- gray(HIST_CAMARA$mids)

#AHORA SI EL HISTOGRAMA, ENCIMA DE LAS LINEAS GUIA (add = TRUE)
#EL BORDE GRIS EVITA QUE LAS BARRAS CASI BLANCAS SE PIERDAN EN EL FONDO BLANCO
plot(HIST_CAMARA, col = COLORES_BARRAS_CAMARA, border = "gray50", add = TRUE)
axis(1)            #EJE X
axis(2, las = 1)   #EJE Y CON NUMEROS EN HORIZONTAL

#TITULOS Y NOMBRES DE LOS EJES
title(main = "Camara: distribucion de intensidades")
mtext(paste0("P = ", P, " pixeles"), side = 3, line = 0.3, cex = 0.85, col = "gray40")
title(xlab = "Intensidad (0 = negro, 1 = blanco)")
mtext("Numero de pixeles", side = 2, line = 4)

#LINEAS VERTICALES DE LA MEDIA Y LA MEDIANA:
#AYUDAN A VER HACIA DONDE SE CARGA LA IMAGEN (OSCURA O CLARA)
abline(v = mean(CAMARA_VECTOR),   col = "firebrick", lwd = 2)
abline(v = median(CAMARA_VECTOR), col = "steelblue", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO EN LA ESQUINA SUPERIOR DERECHA
#inset = 0.01 LA SEPARA UN POCO DEL BORDE DEL GRAFICO
#cex = 0.75 TEXTO MAS PEQUENO (ESO TAMBIEN ACHICA LA CAJA)
#seg.len = 1.5 LINEAS DE MUESTRA MAS CORTAS (POR DEFECTO SON 2)
#x.intersp = 0.5 MENOS ESPACIO ENTRE LA LINEA Y EL TEXTO
#y.intersp = 0.9 MENOS ESPACIO ENTRE LOS RENGLONES
legend("topright", inset = 0.01,
       legend = c(paste0("Media = ",   round(mean(CAMARA_VECTOR), 3)),
                  paste0("Mediana = ", round(median(CAMARA_VECTOR), 3))),
       col = c("firebrick", "steelblue"), lwd = 2, lty = c(1, 2),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (CREADA AL INICIO DE 3.1)
dev.copy(png, file.path(CARPETA_FIGURAS, "B4_histograma_camara.png"),
         width = 1200, height = 900, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1)
###=== 3.1.B.5 GRAFICO: CAMARA, PIXEL CONTRA SU VECINO ====

#CADA PUNTO ES UNA PAREJA DE VECINOS: EJE X = GRIS DEL PIXEL, EJE Y = GRIS DE SU VECINO
#SI LOS PUNTOS CAEN CERCA DE LA DIAGONAL, LOS VECINOS TIENEN GRISES PARECIDOS
#USA GRIS_PIXEL Y GRIS_VECINO, CREADOS EN LA B.2

#VENTANA CON UN SOLO GRAFICO CUADRADO (pty = "s") Y MARGENES
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "s", mar = c(5, 5, 4, 1))

#PUNTOS NEGROS MUY TRANSPARENTES (rgb(0, 0, 0, 0.1)): DONDE SE ACUMULAN, SE VE MAS OSCURO
#pch = 16 PUNTOS RELLENOS, cex = 0.3 PUNTOS PEQUENOS (SON 32512)
#xlim E ylim IGUALES: LOS DOS EJES TIENEN LA MISMA ESCALA Y LA DIAGONAL QUEDA A 45 GRADOS
plot(GRIS_PIXEL, GRIS_VECINO,
     pch = 16, cex = 0.3, col = rgb(0, 0, 0, 0.1),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Camara: gris de cada pixel contra el de su vecino",
     xlab = "Gris del pixel", ylab = "Gris del vecino")

#DIAGONAL y = x: LOS PUNTOS SOBRE ELLA SON VECINOS CON EL MISMO GRIS
abline(a = 0, b = 1, col = "firebrick", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO, IGUAL QUE EN EL HISTOGRAMA
legend("topleft", inset = 0.01,
       legend = c("Vecinos con el mismo gris",
                  paste0("Correlacion = ", CORRELACION_VECINOS_CAMARA)),
       col = c("firebrick", NA), lwd = c(2, NA), lty = c(2, NA),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (CUADRADO: MISMO ANCHO Y ALTO)
dev.copy(png, file.path(CARPETA_FIGURAS, "B5_vecinos_camara.png"),
         width = 1000, height = 1000, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES Y EL AREA DEL GRAFICO A LOS VALORES POR DEFECTO
#pty = "m" USA TODO EL ESPACIO DISPONIBLE (NORMAL)
par(mar = c(5, 4, 4, 2) + 0.1, pty = "m")

#INTERPRETACION:
#La mayoría de las parejas de vecinos se ubica sobre la diagonal, 
#concentrada en tres zonas que corresponden a los tonos predominantes 
#de la imagen; la zona clara es la más uniforme y la zona gris la que 
#presenta más variación entre vecinos. Los puntos alejados de la diagonal, 
#poco frecuentes, corresponden a los bordes entre regiones.
##==== 3.1.C ASTRONAUTA (RGB): ANALISIS INICIAL ====

#SEPARAMOS CADA CANAL (CAPA) COMO UN VECTOR DE TAMANO P, SOLO PARA DESCRIBIRLOS
#astronauta[, , 1] TOMA TODAS LAS FILAS, TODAS LAS COLUMNAS Y LA CAPA 1 (ROJO)
#c() LO CONVIERTE EN VECTOR CON EL MISMO ORDEN POR COLUMNAS DE MATRIZ_POSICIONES
#(PARA LOS MODELOS SE USA ASTRONAUTA_VECTOR, CON EL ORDEN R1,G1,B1,R2,...)
CANAL_R <- c(astronauta[, , 1])
CANAL_G <- c(astronauta[, , 2])
CANAL_B <- c(astronauta[, , 3])

#CUANTAS INTENSIDADES DISTINTAS TIENE CADA CANAL
N_TONOS_R <- length(unique(CANAL_R))
N_TONOS_G <- length(unique(CANAL_G))
N_TONOS_B <- length(unique(CANAL_B))
cat("El canal rojo tiene",  N_TONOS_R, "intensidades diferentes\n")
cat("El canal verde tiene", N_TONOS_G, "intensidades diferentes\n")
cat("El canal azul tiene",  N_TONOS_B, "intensidades diferentes\n")

#MINIMO Y MAXIMO DE TODA LA IMAGEN (LOS TRES CANALES JUNTOS)
range(astronauta)

###=== 3.1.C.1 TABLA: RESUMEN DE INTENSIDADES DEL ROJO ====

#LAS MISMAS MEDIDAS QUE LA CAMARA, PARA LA INTENSIDAD DEL ROJO
#(0 = NADA DE ROJO, 1 = ROJO AL MAXIMO)
TABLA_R <- data.frame(
  MEDIDA      = c("Minimo", "Cuartil 1", "Mediana", "Media",
                  "Cuartil 3", "Maximo", "Desviacion estandar"),
  VALOR       = round(c(min(CANAL_R),
                        quantile(CANAL_R, 0.25),
                        median(CANAL_R),
                        mean(CANAL_R),
                        quantile(CANAL_R, 0.75),
                        max(CANAL_R),
                        sd(CANAL_R)), 3),
  SIGNIFICADO = c("Pixel con menos rojo",
                  "El 25% de los pixeles tiene menos rojo que este valor",
                  "La mitad de los pixeles tiene menos rojo y la otra mitad mas",
                  "Intensidad promedio del rojo",
                  "El 75% de los pixeles tiene menos rojo que este valor",
                  "Pixel con mas rojo",
                  "Que tan separadas estan las intensidades de la media (contraste del rojo)")
)
TABLA_R

###=== 3.1.C.2 TABLA: RESUMEN DE VECINOS DEL ROJO ====

#QUEREMOS SABER SI LOS PIXELES VECINOS TIENEN UNA INTENSIDAD DE ROJO PARECIDA:
#ES LO QUE SUPONE EL MODELO DEL 3.4, QUE PENALIZA LAS DIFERENCIAS ENTRE VECINOS
#USAMOS LAS MISMAS ARISTAS DEL CABALLO (PIXEL_i, VECINO_j)

#ROJO DEL PIXEL Y ROJO DE SU VECINO EN CADA ARISTA
ROJO_PIXEL  <- CANAL_R[PIXEL_i]
ROJO_VECINO <- CANAL_R[VECINO_j]

#DIFERENCIA ENTRE CADA PIXEL Y SU VECINO, SIN SIGNO (abs = VALOR ABSOLUTO)
#0 = MISMO ROJO; MIENTRAS MAS GRANDE, MAS DISTINTOS
#(SE USA TAMBIEN EN LA TABLA DE CONTEOS C.3)
DIFERENCIA_VECINOS_R <- abs(ROJO_PIXEL - ROJO_VECINO)

#CORRELACION ENTRE EL ROJO DE UN PIXEL Y EL DE SU VECINO
CORRELACION_VECINOS_R <- round(cor(ROJO_PIXEL, ROJO_VECINO), 3)

#TABLA PARA EL INFORME: QUE TAN PARECIDOS SON LOS VECINOS EN PROMEDIO
TABLA_RESUMEN_VECINOS_R <- data.frame(
  MEDIDA      = c("Correlacion entre vecinos",
                  "Diferencia media",
                  "Diferencia mediana"),
  VALOR       = c(CORRELACION_VECINOS_R,
                  round(mean(DIFERENCIA_VECINOS_R), 3),
                  round(median(DIFERENCIA_VECINOS_R), 3)),
  SIGNIFICADO = c("Cerca de 1: el rojo de un pixel predice bien el de su vecino",
                  "Cuanto cambia el rojo, en promedio, de un pixel a su vecino",
                  "La mitad de las parejas cambia menos que este valor")
)
TABLA_RESUMEN_VECINOS_R

###=== 3.1.C.3 TABLA: CONTEO DE PAREJAS DE VECINOS DEL ROJO ====

#CUANTAS PAREJAS DE VECINOS HAY SEGUN QUE TAN DISTINTO ES SU ROJO
#USA DIFERENCIA_VECINOS_R, CALCULADA EN LA C.2
#LOS UMBRALES 0.05 Y 0.25 SON LOS MISMOS DE LA CAMARA (DECISION NUESTRA PARA DESCRIBIR)
PAREJAS_CASI_IGUALES_R  <- sum(DIFERENCIA_VECINOS_R < 0.05)
PAREJAS_INTERMEDIAS_R   <- sum(DIFERENCIA_VECINOS_R >= 0.05 & DIFERENCIA_VECINOS_R <= 0.25)
PAREJAS_MUY_DISTINTAS_R <- sum(DIFERENCIA_VECINOS_R > 0.25)

#TABLA PARA EL INFORME: UNA FILA POR TIPO DE PAREJA, CON SU SIGNIFICADO Y TOTAL AL FINAL
TABLA_VECINOS_R <- data.frame(
  TIPO_DE_PAREJA = c("Casi iguales (< 0.05)", "Intermedias (0.05 a 0.25)",
                     "Muy distintas (> 0.25)", "TOTAL"),
  PAREJAS        = c(PAREJAS_CASI_IGUALES_R, PAREJAS_INTERMEDIAS_R,
                     PAREJAS_MUY_DISTINTAS_R, nrow(ARISTAS)),
  PORCENTAJE     = round(100 * c(PAREJAS_CASI_IGUALES_R, PAREJAS_INTERMEDIAS_R,
                                 PAREJAS_MUY_DISTINTAS_R, nrow(ARISTAS)) / nrow(ARISTAS), 1),
  SIGNIFICADO    = c("Vecinos dentro de zonas uniformes",
                     "Vecinos con cambios suaves de rojo",
                     "Vecinos en bordes entre zonas",
                     "Todas las parejas de vecinos")
)
TABLA_VECINOS_R

#VERIFICACION: LOS TRES TIPOS DEBEN SUMAR TODAS LAS ARISTAS. DEBE DAR TRUE
PAREJAS_CASI_IGUALES_R + PAREJAS_INTERMEDIAS_R + PAREJAS_MUY_DISTINTAS_R == nrow(ARISTAS)

###=== 3.1.C.4 GRAFICO: HISTOGRAMA DEL ROJO ====

#VENTANA CON UN SOLO GRAFICO Y MARGENES: MAS ESPACIO A LA IZQUIERDA PARA LOS NUMEROS DEL EJE
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "m", mar = c(5, 5, 4, 1))

#CORTES DEL HISTOGRAMA: 50 INTERVALOS IGUALES ENTRE 0 Y 1 (51 CORTES)
#SE CREAN AQUI (PRIMER HISTOGRAMA DEL ASTRONAUTA) Y SE USAN LOS MISMOS PARA LOS TRES CANALES,
#ASI LOS HISTOGRAMAS SON COMPARABLES
CORTES_RGB <- seq(0, 1, length.out = 51)

#CALCULAMOS EL HISTOGRAMA SIN DIBUJARLO (plot = FALSE)
HIST_R <- hist(CANAL_R, breaks = CORTES_RGB, plot = FALSE)

#ALTURA MAXIMA DEL EJE: 25% MAS QUE LA BARRA MAS ALTA, PARA DEJAR ESPACIO A LA LEYENDA
Y_MAXIMO_R <- max(HIST_R$counts) * 1.25

#GRAFICO VACIO + LINEAS GUIA, PARA QUE LAS LINEAS QUEDEN DETRAS DE LAS BARRAS
plot(HIST_R, col = NA, border = NA, ylim = c(0, Y_MAXIMO_R),
     axes = FALSE, main = "", xlab = "", ylab = "")
abline(h = pretty(c(0, Y_MAXIMO_R)), col = "gray85")

#CADA BARRA VA DE NEGRO (INTENSIDAD 0) AL ROJO DE LA PALETA (INTENSIDAD 1)
#colorRampPalette(c("black", COLOR_ROJO)) CREA UN DEGRADADO ENTRE LOS DOS COLORES;
#(length(HIST_R$mids)) PIDE UN COLOR POR CADA BARRA, DEL MAS OSCURO AL MAS INTENSO
COLORES_BARRAS_R <- colorRampPalette(c("black", COLOR_ROJO))(length(HIST_R$mids))

#AHORA SI EL HISTOGRAMA, ENCIMA DE LAS LINEAS GUIA (add = TRUE)
plot(HIST_R, col = COLORES_BARRAS_R, border = "gray50", add = TRUE)
axis(1)            #EJE X
axis(2, las = 1)   #EJE Y CON NUMEROS EN HORIZONTAL

#TITULOS Y NOMBRES DE LOS EJES
title(main = "Astronauta: canal rojo")
mtext(paste0("P = ", P, " pixeles"), side = 3, line = 0.3, cex = 0.85, col = "gray40")
title(xlab = "Intensidad del rojo (0 = nada, 1 = maximo)")
mtext("Numero de pixeles", side = 2, line = 4)

#LINEAS VERTICALES DE LA MEDIA (NEGRA, PARA QUE SE VEA SOBRE LAS BARRAS) Y LA MEDIANA
abline(v = mean(CANAL_R),   col = "black",     lwd = 2)
abline(v = median(CANAL_R), col = "steelblue", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO EN LA ESQUINA SUPERIOR DERECHA
legend("topright", inset = 0.01,
       legend = c(paste0("Media = ",   round(mean(CANAL_R), 3)),
                  paste0("Mediana = ", round(median(CANAL_R), 3))),
       col = c("black", "steelblue"), lwd = 2, lty = c(1, 2),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS
dev.copy(png, file.path(CARPETA_FIGURAS, "C4_histograma_rojo.png"),
         width = 1200, height = 900, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1)

###=== 3.1.C.5 GRAFICO: PIXEL CONTRA SU VECINO DEL ROJO ====

#CADA PUNTO ES UNA PAREJA DE VECINOS: EJE X = ROJO DEL PIXEL, EJE Y = ROJO DE SU VECINO
#SI LOS PUNTOS CAEN CERCA DE LA DIAGONAL, LOS VECINOS TIENEN UN ROJO PARECIDO
#USA ROJO_PIXEL Y ROJO_VECINO, CREADOS EN LA C.2

#VENTANA CON UN SOLO GRAFICO CUADRADO (pty = "s") Y MARGENES
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "s", mar = c(5, 5, 4, 1))

#PUNTOS DEL COLOR DE LA PALETA, TRANSPARENTES (alpha.f = 0.2): DONDE SE ACUMULAN, SE VE MAS INTENSO
#pch = 16 PUNTOS RELLENOS, cex = 0.3 PUNTOS PEQUENOS (SON 32512)
#xlim E ylim IGUALES: LOS DOS EJES TIENEN LA MISMA ESCALA Y LA DIAGONAL QUEDA A 45 GRADOS
plot(ROJO_PIXEL, ROJO_VECINO,
     pch = 16, cex = 0.3, col = adjustcolor(COLOR_ROJO, alpha.f = 0.2),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Astronauta: rojo de cada pixel contra el de su vecino",
     xlab = "Rojo del pixel", ylab = "Rojo del vecino")

#DIAGONAL y = x: LOS PUNTOS SOBRE ELLA SON VECINOS CON EL MISMO ROJO
abline(a = 0, b = 1, col = "black", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO
legend("topleft", inset = 0.01,
       legend = c("Vecinos con el mismo rojo",
                  paste0("Correlacion = ", CORRELACION_VECINOS_R)),
       col = c("black", NA), lwd = c(2, NA), lty = c(2, NA),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (CUADRADO: MISMO ANCHO Y ALTO)
dev.copy(png, file.path(CARPETA_FIGURAS, "C5_vecinos_rojo.png"),
         width = 1000, height = 1000, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES Y EL AREA DEL GRAFICO A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1, pty = "m")

###=== 3.1.C.6 TABLA: RESUMEN DE INTENSIDADES DEL VERDE ====

#LAS MISMAS MEDIDAS QUE LA CAMARA, PARA LA INTENSIDAD DEL VERDE
#(0 = NADA DE VERDE, 1 = VERDE AL MAXIMO)
TABLA_G <- data.frame(
  MEDIDA      = c("Minimo", "Cuartil 1", "Mediana", "Media",
                  "Cuartil 3", "Maximo", "Desviacion estandar"),
  VALOR       = round(c(min(CANAL_G),
                        quantile(CANAL_G, 0.25),
                        median(CANAL_G),
                        mean(CANAL_G),
                        quantile(CANAL_G, 0.75),
                        max(CANAL_G),
                        sd(CANAL_G)), 3),
  SIGNIFICADO = c("Pixel con menos verde",
                  "El 25% de los pixeles tiene menos verde que este valor",
                  "La mitad de los pixeles tiene menos verde y la otra mitad mas",
                  "Intensidad promedio del verde",
                  "El 75% de los pixeles tiene menos verde que este valor",
                  "Pixel con mas verde",
                  "Que tan separadas estan las intensidades de la media (contraste del verde)")
)
TABLA_G

###=== 3.1.C.7 TABLA: RESUMEN DE VECINOS DEL VERDE ====

#QUEREMOS SABER SI LOS PIXELES VECINOS TIENEN UNA INTENSIDAD DE VERDE PARECIDA:
#ES LO QUE SUPONE EL MODELO DEL 3.4, QUE PENALIZA LAS DIFERENCIAS ENTRE VECINOS
#USAMOS LAS MISMAS ARISTAS DEL CABALLO (PIXEL_i, VECINO_j)

#VERDE DEL PIXEL Y VERDE DE SU VECINO EN CADA ARISTA
VERDE_PIXEL  <- CANAL_G[PIXEL_i]
VERDE_VECINO <- CANAL_G[VECINO_j]

#DIFERENCIA ENTRE CADA PIXEL Y SU VECINO, SIN SIGNO (abs = VALOR ABSOLUTO)
#0 = MISMO VERDE; MIENTRAS MAS GRANDE, MAS DISTINTOS
#(SE USA TAMBIEN EN LA TABLA DE CONTEOS C.8)
DIFERENCIA_VECINOS_G <- abs(VERDE_PIXEL - VERDE_VECINO)

#CORRELACION ENTRE EL VERDE DE UN PIXEL Y EL DE SU VECINO
CORRELACION_VECINOS_G <- round(cor(VERDE_PIXEL, VERDE_VECINO), 3)

#TABLA PARA EL INFORME: QUE TAN PARECIDOS SON LOS VECINOS EN PROMEDIO
TABLA_RESUMEN_VECINOS_G <- data.frame(
  MEDIDA      = c("Correlacion entre vecinos",
                  "Diferencia media",
                  "Diferencia mediana"),
  VALOR       = c(CORRELACION_VECINOS_G,
                  round(mean(DIFERENCIA_VECINOS_G), 3),
                  round(median(DIFERENCIA_VECINOS_G), 3)),
  SIGNIFICADO = c("Cerca de 1: el verde de un pixel predice bien el de su vecino",
                  "Cuanto cambia el verde, en promedio, de un pixel a su vecino",
                  "La mitad de las parejas cambia menos que este valor")
)
TABLA_RESUMEN_VECINOS_G

###=== 3.1.C.8 TABLA: CONTEO DE PAREJAS DE VECINOS DEL VERDE ====

#CUANTAS PAREJAS DE VECINOS HAY SEGUN QUE TAN DISTINTO ES SU VERDE
#USA DIFERENCIA_VECINOS_G, CALCULADA EN LA C.7
#LOS UMBRALES 0.05 Y 0.25 SON LOS MISMOS DE LA CAMARA (DECISION NUESTRA PARA DESCRIBIR)
PAREJAS_CASI_IGUALES_G  <- sum(DIFERENCIA_VECINOS_G < 0.05)
PAREJAS_INTERMEDIAS_G   <- sum(DIFERENCIA_VECINOS_G >= 0.05 & DIFERENCIA_VECINOS_G <= 0.25)
PAREJAS_MUY_DISTINTAS_G <- sum(DIFERENCIA_VECINOS_G > 0.25)

#TABLA PARA EL INFORME: UNA FILA POR TIPO DE PAREJA, CON SU SIGNIFICADO Y TOTAL AL FINAL
TABLA_VECINOS_G <- data.frame(
  TIPO_DE_PAREJA = c("Casi iguales (< 0.05)", "Intermedias (0.05 a 0.25)",
                     "Muy distintas (> 0.25)", "TOTAL"),
  PAREJAS        = c(PAREJAS_CASI_IGUALES_G, PAREJAS_INTERMEDIAS_G,
                     PAREJAS_MUY_DISTINTAS_G, nrow(ARISTAS)),
  PORCENTAJE     = round(100 * c(PAREJAS_CASI_IGUALES_G, PAREJAS_INTERMEDIAS_G,
                                 PAREJAS_MUY_DISTINTAS_G, nrow(ARISTAS)) / nrow(ARISTAS), 1),
  SIGNIFICADO    = c("Vecinos dentro de zonas uniformes",
                     "Vecinos con cambios suaves de verde",
                     "Vecinos en bordes entre zonas",
                     "Todas las parejas de vecinos")
)
TABLA_VECINOS_G

#VERIFICACION: LOS TRES TIPOS DEBEN SUMAR TODAS LAS ARISTAS. DEBE DAR TRUE
PAREJAS_CASI_IGUALES_G + PAREJAS_INTERMEDIAS_G + PAREJAS_MUY_DISTINTAS_G == nrow(ARISTAS)

###=== 3.1.C.9 GRAFICO: HISTOGRAMA DEL VERDE ====

#VENTANA CON UN SOLO GRAFICO Y MARGENES: MAS ESPACIO A LA IZQUIERDA PARA LOS NUMEROS DEL EJE
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "m", mar = c(5, 5, 4, 1))

#USA LOS MISMOS CORTES DEL ROJO (CORTES_RGB, CREADOS EN LA C.4)

#CALCULAMOS EL HISTOGRAMA SIN DIBUJARLO (plot = FALSE)
HIST_G <- hist(CANAL_G, breaks = CORTES_RGB, plot = FALSE)

#ALTURA MAXIMA DEL EJE: 25% MAS QUE LA BARRA MAS ALTA, PARA DEJAR ESPACIO A LA LEYENDA
Y_MAXIMO_G <- max(HIST_G$counts) * 1.25

#GRAFICO VACIO + LINEAS GUIA, PARA QUE LAS LINEAS QUEDEN DETRAS DE LAS BARRAS
plot(HIST_G, col = NA, border = NA, ylim = c(0, Y_MAXIMO_G),
     axes = FALSE, main = "", xlab = "", ylab = "")
abline(h = pretty(c(0, Y_MAXIMO_G)), col = "gray85")

#CADA BARRA VA DE NEGRO (INTENSIDAD 0) AL VERDE DE LA PALETA (INTENSIDAD 1)
#colorRampPalette(c("black", COLOR_VERDE)) CREA UN DEGRADADO ENTRE LOS DOS COLORES;
#(length(HIST_G$mids)) PIDE UN COLOR POR CADA BARRA, DEL MAS OSCURO AL MAS INTENSO
COLORES_BARRAS_G <- colorRampPalette(c("black", COLOR_VERDE))(length(HIST_G$mids))

#AHORA SI EL HISTOGRAMA, ENCIMA DE LAS LINEAS GUIA (add = TRUE)
plot(HIST_G, col = COLORES_BARRAS_G, border = "gray50", add = TRUE)
axis(1)            #EJE X
axis(2, las = 1)   #EJE Y CON NUMEROS EN HORIZONTAL

#TITULOS Y NOMBRES DE LOS EJES
title(main = "Astronauta: canal verde")
mtext(paste0("P = ", P, " pixeles"), side = 3, line = 0.3, cex = 0.85, col = "gray40")
title(xlab = "Intensidad del verde (0 = nada, 1 = maximo)")
mtext("Numero de pixeles", side = 2, line = 4)

#LINEAS VERTICALES DE LA MEDIA (NEGRA, PARA QUE SE VEA SOBRE LAS BARRAS) Y LA MEDIANA
abline(v = mean(CANAL_G),   col = "black",     lwd = 2)
abline(v = median(CANAL_G), col = "steelblue", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO EN LA ESQUINA SUPERIOR DERECHA
legend("topright", inset = 0.01,
       legend = c(paste0("Media = ",   round(mean(CANAL_G), 3)),
                  paste0("Mediana = ", round(median(CANAL_G), 3))),
       col = c("black", "steelblue"), lwd = 2, lty = c(1, 2),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS
dev.copy(png, file.path(CARPETA_FIGURAS, "C9_histograma_verde.png"),
         width = 1200, height = 900, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1)

###=== 3.1.C.10 GRAFICO: PIXEL CONTRA SU VECINO DEL VERDE ====

#CADA PUNTO ES UNA PAREJA DE VECINOS: EJE X = VERDE DEL PIXEL, EJE Y = VERDE DE SU VECINO
#SI LOS PUNTOS CAEN CERCA DE LA DIAGONAL, LOS VECINOS TIENEN UN VERDE PARECIDO
#USA VERDE_PIXEL Y VERDE_VECINO, CREADOS EN LA C.7

#VENTANA CON UN SOLO GRAFICO CUADRADO (pty = "s") Y MARGENES
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "s", mar = c(5, 5, 4, 1))

#PUNTOS DEL COLOR DE LA PALETA, TRANSPARENTES (alpha.f = 0.2): DONDE SE ACUMULAN, SE VE MAS INTENSO
#pch = 16 PUNTOS RELLENOS, cex = 0.3 PUNTOS PEQUENOS (SON 32512)
#xlim E ylim IGUALES: LOS DOS EJES TIENEN LA MISMA ESCALA Y LA DIAGONAL QUEDA A 45 GRADOS
plot(VERDE_PIXEL, VERDE_VECINO,
     pch = 16, cex = 0.3, col = adjustcolor(COLOR_VERDE, alpha.f = 0.2),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Astronauta: verde de cada pixel contra el de su vecino",
     xlab = "Verde del pixel", ylab = "Verde del vecino")

#DIAGONAL y = x: LOS PUNTOS SOBRE ELLA SON VECINOS CON EL MISMO VERDE
abline(a = 0, b = 1, col = "black", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO
legend("topleft", inset = 0.01,
       legend = c("Vecinos con el mismo verde",
                  paste0("Correlacion = ", CORRELACION_VECINOS_G)),
       col = c("black", NA), lwd = c(2, NA), lty = c(2, NA),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (CUADRADO: MISMO ANCHO Y ALTO)
dev.copy(png, file.path(CARPETA_FIGURAS, "C10_vecinos_verde.png"),
         width = 1000, height = 1000, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES Y EL AREA DEL GRAFICO A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1, pty = "m")

###=== 3.1.C.11 TABLA: RESUMEN DE INTENSIDADES DEL AZUL ====

#LAS MISMAS MEDIDAS QUE LA CAMARA, PARA LA INTENSIDAD DEL AZUL
#(0 = NADA DE AZUL, 1 = AZUL AL MAXIMO)
TABLA_B <- data.frame(
  MEDIDA      = c("Minimo", "Cuartil 1", "Mediana", "Media",
                  "Cuartil 3", "Maximo", "Desviacion estandar"),
  VALOR       = round(c(min(CANAL_B),
                        quantile(CANAL_B, 0.25),
                        median(CANAL_B),
                        mean(CANAL_B),
                        quantile(CANAL_B, 0.75),
                        max(CANAL_B),
                        sd(CANAL_B)), 3),
  SIGNIFICADO = c("Pixel con menos azul",
                  "El 25% de los pixeles tiene menos azul que este valor",
                  "La mitad de los pixeles tiene menos azul y la otra mitad mas",
                  "Intensidad promedio del azul",
                  "El 75% de los pixeles tiene menos azul que este valor",
                  "Pixel con mas azul",
                  "Que tan separadas estan las intensidades de la media (contraste del azul)")
)
TABLA_B

###=== 3.1.C.12 TABLA: RESUMEN DE VECINOS DEL AZUL ====

#QUEREMOS SABER SI LOS PIXELES VECINOS TIENEN UNA INTENSIDAD DE AZUL PARECIDA:
#ES LO QUE SUPONE EL MODELO DEL 3.4, QUE PENALIZA LAS DIFERENCIAS ENTRE VECINOS
#USAMOS LAS MISMAS ARISTAS DEL CABALLO (PIXEL_i, VECINO_j)

#AZUL DEL PIXEL Y AZUL DE SU VECINO EN CADA ARISTA
AZUL_PIXEL  <- CANAL_B[PIXEL_i]
AZUL_VECINO <- CANAL_B[VECINO_j]

#DIFERENCIA ENTRE CADA PIXEL Y SU VECINO, SIN SIGNO (abs = VALOR ABSOLUTO)
#0 = MISMO AZUL; MIENTRAS MAS GRANDE, MAS DISTINTOS
#(SE USA TAMBIEN EN LA TABLA DE CONTEOS C.13)
DIFERENCIA_VECINOS_B <- abs(AZUL_PIXEL - AZUL_VECINO)

#CORRELACION ENTRE EL AZUL DE UN PIXEL Y EL DE SU VECINO
CORRELACION_VECINOS_B <- round(cor(AZUL_PIXEL, AZUL_VECINO), 3)

#TABLA PARA EL INFORME: QUE TAN PARECIDOS SON LOS VECINOS EN PROMEDIO
TABLA_RESUMEN_VECINOS_B <- data.frame(
  MEDIDA      = c("Correlacion entre vecinos",
                  "Diferencia media",
                  "Diferencia mediana"),
  VALOR       = c(CORRELACION_VECINOS_B,
                  round(mean(DIFERENCIA_VECINOS_B), 3),
                  round(median(DIFERENCIA_VECINOS_B), 3)),
  SIGNIFICADO = c("Cerca de 1: el azul de un pixel predice bien el de su vecino",
                  "Cuanto cambia el azul, en promedio, de un pixel a su vecino",
                  "La mitad de las parejas cambia menos que este valor")
)
TABLA_RESUMEN_VECINOS_B

###=== 3.1.C.13 TABLA: CONTEO DE PAREJAS DE VECINOS DEL AZUL ====

#CUANTAS PAREJAS DE VECINOS HAY SEGUN QUE TAN DISTINTO ES SU AZUL
#USA DIFERENCIA_VECINOS_B, CALCULADA EN LA C.12
#LOS UMBRALES 0.05 Y 0.25 SON LOS MISMOS DE LA CAMARA (DECISION NUESTRA PARA DESCRIBIR)
PAREJAS_CASI_IGUALES_B  <- sum(DIFERENCIA_VECINOS_B < 0.05)
PAREJAS_INTERMEDIAS_B   <- sum(DIFERENCIA_VECINOS_B >= 0.05 & DIFERENCIA_VECINOS_B <= 0.25)
PAREJAS_MUY_DISTINTAS_B <- sum(DIFERENCIA_VECINOS_B > 0.25)

#TABLA PARA EL INFORME: UNA FILA POR TIPO DE PAREJA, CON SU SIGNIFICADO Y TOTAL AL FINAL
TABLA_VECINOS_B <- data.frame(
  TIPO_DE_PAREJA = c("Casi iguales (< 0.05)", "Intermedias (0.05 a 0.25)",
                     "Muy distintas (> 0.25)", "TOTAL"),
  PAREJAS        = c(PAREJAS_CASI_IGUALES_B, PAREJAS_INTERMEDIAS_B,
                     PAREJAS_MUY_DISTINTAS_B, nrow(ARISTAS)),
  PORCENTAJE     = round(100 * c(PAREJAS_CASI_IGUALES_B, PAREJAS_INTERMEDIAS_B,
                                 PAREJAS_MUY_DISTINTAS_B, nrow(ARISTAS)) / nrow(ARISTAS), 1),
  SIGNIFICADO    = c("Vecinos dentro de zonas uniformes",
                     "Vecinos con cambios suaves de azul",
                     "Vecinos en bordes entre zonas",
                     "Todas las parejas de vecinos")
)
TABLA_VECINOS_B

#VERIFICACION: LOS TRES TIPOS DEBEN SUMAR TODAS LAS ARISTAS. DEBE DAR TRUE
PAREJAS_CASI_IGUALES_B + PAREJAS_INTERMEDIAS_B + PAREJAS_MUY_DISTINTAS_B == nrow(ARISTAS)

###=== 3.1.C.14 GRAFICO: HISTOGRAMA DEL AZUL ====

#VENTANA CON UN SOLO GRAFICO Y MARGENES: MAS ESPACIO A LA IZQUIERDA PARA LOS NUMEROS DEL EJE
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "m", mar = c(5, 5, 4, 1))

#USA LOS MISMOS CORTES DEL ROJO (CORTES_RGB, CREADOS EN LA C.4)

#CALCULAMOS EL HISTOGRAMA SIN DIBUJARLO (plot = FALSE)
HIST_B <- hist(CANAL_B, breaks = CORTES_RGB, plot = FALSE)

#ALTURA MAXIMA DEL EJE: 25% MAS QUE LA BARRA MAS ALTA, PARA DEJAR ESPACIO A LA LEYENDA
Y_MAXIMO_B <- max(HIST_B$counts) * 1.25

#GRAFICO VACIO + LINEAS GUIA, PARA QUE LAS LINEAS QUEDEN DETRAS DE LAS BARRAS
plot(HIST_B, col = NA, border = NA, ylim = c(0, Y_MAXIMO_B),
     axes = FALSE, main = "", xlab = "", ylab = "")
abline(h = pretty(c(0, Y_MAXIMO_B)), col = "gray85")

#CADA BARRA VA DE NEGRO (INTENSIDAD 0) AL AZUL DE LA PALETA (INTENSIDAD 1)
#colorRampPalette(c("black", COLOR_AZUL)) CREA UN DEGRADADO ENTRE LOS DOS COLORES;
#(length(HIST_B$mids)) PIDE UN COLOR POR CADA BARRA, DEL MAS OSCURO AL MAS INTENSO
COLORES_BARRAS_B <- colorRampPalette(c("black", COLOR_AZUL))(length(HIST_B$mids))

#AHORA SI EL HISTOGRAMA, ENCIMA DE LAS LINEAS GUIA (add = TRUE)
plot(HIST_B, col = COLORES_BARRAS_B, border = "gray50", add = TRUE)
axis(1)            #EJE X
axis(2, las = 1)   #EJE Y CON NUMEROS EN HORIZONTAL

#TITULOS Y NOMBRES DE LOS EJES
title(main = "Astronauta: canal azul")
mtext(paste0("P = ", P, " pixeles"), side = 3, line = 0.3, cex = 0.85, col = "gray40")
title(xlab = "Intensidad del azul (0 = nada, 1 = maximo)")
mtext("Numero de pixeles", side = 2, line = 4)

#LINEAS VERTICALES DE LA MEDIA (NEGRA, PARA QUE SE VEA SOBRE LAS BARRAS) Y LA MEDIANA
abline(v = mean(CANAL_B),   col = "black",     lwd = 2)
abline(v = median(CANAL_B), col = "darkorange", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO EN LA ESQUINA SUPERIOR DERECHA
legend("topright", inset = 0.01,
       legend = c(paste0("Media = ",   round(mean(CANAL_B), 3)),
                  paste0("Mediana = ", round(median(CANAL_B), 3))),
       col = c("black", "darkorange"), lwd = 2, lty = c(1, 2),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS
dev.copy(png, file.path(CARPETA_FIGURAS, "C14_histograma_azul.png"),
         width = 1200, height = 900, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1)

###=== 3.1.C.15 GRAFICO: PIXEL CONTRA SU VECINO DEL AZUL ====

#CADA PUNTO ES UNA PAREJA DE VECINOS: EJE X = AZUL DEL PIXEL, EJE Y = AZUL DE SU VECINO
#SI LOS PUNTOS CAEN CERCA DE LA DIAGONAL, LOS VECINOS TIENEN UN AZUL PARECIDO
#USA AZUL_PIXEL Y AZUL_VECINO, CREADOS EN LA C.12

#VENTANA CON UN SOLO GRAFICO CUADRADO (pty = "s") Y MARGENES
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), pty = "s", mar = c(5, 5, 4, 1))

#PUNTOS DEL COLOR DE LA PALETA, TRANSPARENTES (alpha.f = 0.2): DONDE SE ACUMULAN, SE VE MAS INTENSO
#pch = 16 PUNTOS RELLENOS, cex = 0.3 PUNTOS PEQUENOS (SON 32512)
#xlim E ylim IGUALES: LOS DOS EJES TIENEN LA MISMA ESCALA Y LA DIAGONAL QUEDA A 45 GRADOS
plot(AZUL_PIXEL, AZUL_VECINO,
     pch = 16, cex = 0.3, col = adjustcolor(COLOR_AZUL, alpha.f = 0.2),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Astronauta: azul de cada pixel contra el de su vecino",
     xlab = "Azul del pixel", ylab = "Azul del vecino")

#DIAGONAL y = x: LOS PUNTOS SOBRE ELLA SON VECINOS CON EL MISMO AZUL
abline(a = 0, b = 1, col = "black", lwd = 2, lty = 2)

#LEYENDA EN UNA CAJITA PEQUENA CON FONDO BLANCO
legend("topleft", inset = 0.01,
       legend = c("Vecinos con el mismo azul",
                  paste0("Correlacion = ", CORRELACION_VECINOS_B)),
       col = c("black", NA), lwd = c(2, NA), lty = c(2, NA),
       bty = "o", bg = "white", box.col = "gray60",
       cex = 0.75, seg.len = 1.5, x.intersp = 0.5, y.intersp = 0.9)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (CUADRADO: MISMO ANCHO Y ALTO)
dev.copy(png, file.path(CARPETA_FIGURAS, "C15_vecinos_azul.png"),
         width = 1000, height = 1000, res = 150)
dev.off()

#DEVOLVEMOS LOS MARGENES Y EL AREA DEL GRAFICO A LOS VALORES POR DEFECTO
par(mar = c(5, 4, 4, 2) + 0.1, pty = "m")
###=== 3.1.C.16 TABLA: RESUMEN DE INTENSIDADES DE LOS TRES CANALES ====

#UNE TABLA_R, TABLA_G Y TABLA_B EN UNA SOLA TABLA: UNA COLUMNA POR COLOR
#LAS TRES TIENEN LAS MISMAS MEDIDAS EN EL MISMO ORDEN, ASI QUE SE TOMA LA COLUMNA MEDIDA DE UNA
#Y LA COLUMNA VALOR DE CADA UNA. PERMITE VER QUE COLOR DOMINA (MEDIA MAS ALTA)
#Y CUAL TIENE MAS CONTRASTE (DESVIACION ESTANDAR MAS ALTA)
TABLA_RGB <- data.frame(
  MEDIDA = TABLA_R$MEDIDA,
  ROJO   = TABLA_R$VALOR,
  VERDE  = TABLA_G$VALOR,
  AZUL   = TABLA_B$VALOR
)
TABLA_RGB

###=== 3.1.C.17 TABLA: RESUMEN DE VECINOS DE LOS TRES CANALES ====

#UNE TABLA_RESUMEN_VECINOS_R, _G Y _B: QUE TAN PARECIDOS SON LOS VECINOS EN CADA COLOR
#SE AGREGA LA COLUMNA SIGNIFICADO (ES LA MISMA EN LOS TRES, SOLO CAMBIA EL NOMBRE DEL COLOR)
TABLA_RESUMEN_VECINOS_RGB <- data.frame(
  MEDIDA      = TABLA_RESUMEN_VECINOS_R$MEDIDA,
  ROJO        = TABLA_RESUMEN_VECINOS_R$VALOR,
  VERDE       = TABLA_RESUMEN_VECINOS_G$VALOR,
  AZUL        = TABLA_RESUMEN_VECINOS_B$VALOR,
  SIGNIFICADO = c("Cerca de 1: el color de un pixel predice bien el de su vecino",
                  "Cuanto cambia el color, en promedio, de un pixel a su vecino",
                  "La mitad de las parejas cambia menos que este valor")
)
TABLA_RESUMEN_VECINOS_RGB

###=== 3.1.C.18 TABLA: CONTEO DE PAREJAS DE VECINOS DE LOS TRES CANALES ====

#UNE TABLA_VECINOS_R, _G Y _B: CUANTAS PAREJAS HAY DE CADA TIPO EN CADA COLOR
#PARA CADA COLOR SE TOMAN DOS COLUMNAS: NUMERO DE PAREJAS Y PORCENTAJE
TABLA_VECINOS_RGB <- data.frame(
  TIPO_DE_PAREJA = TABLA_VECINOS_R$TIPO_DE_PAREJA,
  ROJO_PAREJAS   = TABLA_VECINOS_R$PAREJAS,
  ROJO_PCT       = TABLA_VECINOS_R$PORCENTAJE,
  VERDE_PAREJAS  = TABLA_VECINOS_G$PAREJAS,
  VERDE_PCT      = TABLA_VECINOS_G$PORCENTAJE,
  AZUL_PAREJAS   = TABLA_VECINOS_B$PAREJAS,
  AZUL_PCT       = TABLA_VECINOS_B$PORCENTAJE
)
TABLA_VECINOS_RGB
###=== 3.1.C.19 GRAFICO: LOS TRES HISTOGRAMAS LADO A LADO ====

#COMPARA LOS TRES COLORES EN UNA SOLA FIGURA, CON LA MISMA ESCALA VERTICAL
#USA HIST_R, HIST_G Y HIST_B (CALCULADOS EN C.4, C.9 Y C.14 CON LOS MISMOS CORTES)

#ALTURA MAXIMA COMUN: LA BARRA MAS ALTA DE LOS TRES HISTOGRAMAS, MAS UN 10%
Y_MAXIMO_RGB <- max(HIST_R$counts, HIST_G$counts, HIST_B$counts) * 1.10

#VENTANA DIVIDIDA EN 1 FILA Y 3 COLUMNAS (mfrow = c(1, 3))
#oma = MARGEN EXTERIOR ARRIBA, PARA EL TITULO GENERAL DE LOS TRES
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1), oma = c(0, 0, 3, 0), pty = "m")

#HISTOGRAMA DEL ROJO (MISMOS COLORES DE BARRA QUE EN LA C.4)
plot(HIST_R, col = COLORES_BARRAS_R, border = "gray50",
     ylim = c(0, Y_MAXIMO_RGB), las = 1,
     main = "Rojo (R)", xlab = "Intensidad", ylab = "")
mtext("Numero de pixeles", side = 2, line = 4, cex = 0.8)
abline(v = mean(CANAL_R), col = "black", lwd = 2)

#HISTOGRAMA DEL VERDE (MISMOS COLORES DE BARRA QUE EN LA C.9)
plot(HIST_G, col = COLORES_BARRAS_G, border = "gray50",
     ylim = c(0, Y_MAXIMO_RGB), las = 1,
     main = "Verde (G)", xlab = "Intensidad", ylab = "")
abline(v = mean(CANAL_G), col = "black", lwd = 2)

#HISTOGRAMA DEL AZUL (MISMOS COLORES DE BARRA QUE EN LA C.14)
plot(HIST_B, col = COLORES_BARRAS_B, border = "gray50",
     ylim = c(0, Y_MAXIMO_RGB), las = 1,
     main = "Azul (B)", xlab = "Intensidad", ylab = "")
abline(v = mean(CANAL_B), col = "black", lwd = 2)

#TITULO GENERAL ENCIMA DE LOS TRES (outer = TRUE LO PONE EN EL MARGEN EXTERIOR)
mtext("Astronauta: distribucion de intensidades por canal (linea negra = media)",
      side = 3, outer = TRUE, line = 1, font = 2)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (ANCHO, PORQUE SON TRES)
dev.copy(png, file.path(CARPETA_FIGURAS, "C19_histogramas_rgb.png"),
         width = 1800, height = 700, res = 150)
dev.off()

#DEVOLVEMOS LA VENTANA A UN SOLO GRAFICO Y LOS MARGENES POR DEFECTO
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, oma = c(0, 0, 0, 0))
###=== 3.1.C.20 TABLA: RELACION POR PAREJAS DE CANALES ====

#QUEREMOS SABER SI LOS TRES COLORES DE UN MISMO PIXEL ESTAN RELACIONADOS
#SI LO ESTAN, CONVIENE MODELARLOS JUNTOS (MATRIZ OMEGA DEL 3.4)
#Y NO COMO TRES IMAGENES EN GRISES SEPARADAS
#OJO (NOTA DEL ENUNCIADO): ES SOLO DESCRIPTIVO, NO SE USA PARA ELEGIR LA PREVIA DE OMEGA

#MATRIZ CON LOS TRES CANALES COMO COLUMNAS: UNA FILA POR PIXEL (P x 3)
#cbind() PEGA LOS TRES VECTORES COMO COLUMNAS; LA FILA i TIENE (R_i, G_i, B_i)
#SOLO PARA DESCRIBIR; PARA EL MODELO SE USA ASTRONAUTA_VECTOR
CANALES_RGB <- cbind(R = CANAL_R, G = CANAL_G, B = CANAL_B)
dim(CANALES_RGB)   #DEBE SER 16384 x 3

#MATRIZ DE CORRELACION (3 x 3): LA CORRELACION DE CADA PAREJA DE COLORES
#EN LA DIAGONAL VA 1 (CADA COLOR CONSIGO MISMO)
CORRELACION_RGB <- round(cor(CANALES_RGB), 3)
CORRELACION_RGB

#MATRIZ DE COVARIANZA (3 x 3): LO MISMO PERO EN LA ESCALA DE LOS DATOS
#EN LA DIAGONAL ESTA LA VARIANZA DE CADA COLOR Y FUERA DE ELLA LA COVARIANZA DE CADA PAREJA
#ES EL TIPO DE OBJETO QUE MODELA SIGMA (Y SU INVERSA OMEGA) EN EL 3.4
COVARIANZA_RGB <- round(cov(CANALES_RGB), 4)
COVARIANZA_RGB

#TABLA PARA EL INFORME: UNA FILA POR PAREJA, CON SU CORRELACION Y SIGNIFICADO
#CORRELACION_RGB["R", "G"] TOMA DE LA MATRIZ LA FILA R Y LA COLUMNA G
TABLA_PAREJAS_RGB <- data.frame(
  PAREJA      = c("Rojo - Verde", "Rojo - Azul", "Verde - Azul"),
  CORRELACION = c(CORRELACION_RGB["R", "G"],
                  CORRELACION_RGB["R", "B"],
                  CORRELACION_RGB["G", "B"]),
  SIGNIFICADO = c("Si un pixel tiene mucho rojo, que tanto tiende a tener mucho verde",
                  "Si un pixel tiene mucho rojo, que tanto tiende a tener mucho azul",
                  "Si un pixel tiene mucho verde, que tanto tiende a tener mucho azul")
)
TABLA_PAREJAS_RGB
###=== 3.1.C.21 GRAFICO: DISPERSION POR PAREJAS DE CANALES ====

#TRES DIAGRAMAS LADO A LADO, UNO POR PAREJA DE COLORES: CADA PUNTO ES UN PIXEL
#EJE X = INTENSIDAD DE UN COLOR, EJE Y = INTENSIDAD DEL OTRO COLOR EN EL MISMO PIXEL
#SI LOS PUNTOS FORMAN UNA NUBE ALARGADA HACIA ARRIBA A LA DERECHA, LOS DOS COLORES SUBEN JUNTOS
#CADA PAREJA SE PINTA CON LA MEZCLA DE SUS DOS COLORES (PALETA AL INICIO DE 3.1)
#LA LINEA PUNTEADA y = x MARCA LOS PIXELES CON LA MISMA INTENSIDAD EN LOS DOS COLORES

#VENTANA DIVIDIDA EN 1 FILA Y 3 COLUMNAS, CADA GRAFICO CUADRADO (pty = "s")
#oma = MARGEN EXTERIOR ARRIBA, PARA EL TITULO GENERAL
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1), oma = c(0, 0, 3, 0), pty = "s")

#ROJO - VERDE
#adjustcolor(..., alpha.f = 0.25) HACE LOS PUNTOS TRANSPARENTES: DONDE SE ACUMULAN, SE VE MAS INTENSO
plot(CANAL_R, CANAL_G, pch = 16, cex = 0.3,
     col = adjustcolor(COLOR_ROJO_VERDE, alpha.f = 0.25),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Rojo - Verde", xlab = "Rojo", ylab = "Verde")
abline(a = 0, b = 1, col = "gray40", lwd = 1, lty = 2)
legend("topleft", inset = 0.01, legend = paste0("r = ", CORRELACION_RGB["R", "G"]),
       bty = "o", bg = "white", box.col = "gray60", cex = 0.8)

#ROJO - AZUL
plot(CANAL_R, CANAL_B, pch = 16, cex = 0.3,
     col = adjustcolor(COLOR_ROJO_AZUL, alpha.f = 0.25),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Rojo - Azul", xlab = "Rojo", ylab = "Azul")
abline(a = 0, b = 1, col = "gray40", lwd = 1, lty = 2)
legend("topleft", inset = 0.01, legend = paste0("r = ", CORRELACION_RGB["R", "B"]),
       bty = "o", bg = "white", box.col = "gray60", cex = 0.8)

#VERDE - AZUL
plot(CANAL_G, CANAL_B, pch = 16, cex = 0.3,
     col = adjustcolor(COLOR_VERDE_AZUL, alpha.f = 0.25),
     xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), las = 1,
     main = "Verde - Azul", xlab = "Verde", ylab = "Azul")
abline(a = 0, b = 1, col = "gray40", lwd = 1, lty = 2)
legend("topleft", inset = 0.01, legend = paste0("r = ", CORRELACION_RGB["G", "B"]),
       bty = "o", bg = "white", box.col = "gray60", cex = 0.8)

#TITULO GENERAL ENCIMA DE LOS TRES
mtext("Astronauta: relacion entre los colores de un mismo pixel (cada punto es un pixel)",
      side = 3, outer = TRUE, line = 1, font = 2)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS
dev.copy(png, file.path(CARPETA_FIGURAS, "C21_parejas_rgb.png"),
         width = 1800, height = 700, res = 150)
dev.off()

#DEVOLVEMOS LA VENTANA A UN SOLO GRAFICO, LOS MARGENES Y EL AREA A LOS VALORES POR DEFECTO
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, oma = c(0, 0, 0, 0), pty = "m")
###=== 3.1.C.22 TABLA: LOS TRES CANALES AL TIEMPO (MULTIVARIADO) ====

#HASTA AQUI MIRAMOS LOS COLORES DE UNO EN UNO Y DE DOS EN DOS.
#AHORA LOS MIRAMOS LOS TRES AL TIEMPO: CADA PIXEL ES UN PUNTO x_i = (R_i, G_i, B_i).
#ESTO ES LO QUE MODELA EL 3.4: UN VECTOR DE 3 COLORES POR PIXEL, CON MEDIA mu Y COVARIANZA SIGMA.
#OJO (NOTA DEL ENUNCIADO): ES SOLO DESCRIPTIVO, NO SE USA PARA ELEGIR LA PREVIA DE mu NI DE SIGMA

#VECTOR DE MEDIAS: EL "COLOR PROMEDIO" DE LA IMAGEN (UNA MEDIA POR CANAL)
#colMeans() SACA LA MEDIA DE CADA COLUMNA DE CANALES_RGB (P x 3, CREADA EN LA C.20)
MEDIAS_RGB <- round(colMeans(CANALES_RGB), 3)
MEDIAS_RGB

#COMPONENTES PRINCIPALES: BUSCA LAS DIRECCIONES EN LAS QUE MAS VARIAN LOS COLORES.
#  SI UNA SOLA COMPONENTE EXPLICA CASI TODA LA VARIACION, LOS TRES CANALES SE MUEVEN JUNTOS
#  (SUBEN Y BAJAN A LA VEZ). ENTONCES NO SON INDEPENDIENTES Y CONVIENE MODELARLOS JUNTOS.
#prcomp() RECIBE LA MATRIZ P x 3 Y DEVUELVE UNA LISTA CON:
#  $sdev     -> DESVIACION ESTANDAR DE CADA COMPONENTE (AL CUADRADO ES SU VARIANZA)
#  $rotation -> LOS PESOS DE R, G Y B EN CADA COMPONENTE
#  $x        -> LAS COORDENADAS DE CADA PIXEL EN LAS NUEVAS DIRECCIONES
#center = TRUE LE RESTA LA MEDIA A CADA CANAL; scale. = FALSE NO LOS REESCALA
#(LOS TRES CANALES YA ESTAN EN LA MISMA ESCALA [0, 1])
PCA_RGB <- prcomp(CANALES_RGB, center = TRUE, scale. = FALSE)

#TABLA PARA EL INFORME: CUANTA VARIACION EXPLICA CADA COMPONENTE
VARIANZAS_CP <- PCA_RGB$sdev^2
TABLA_PCA_RGB <- data.frame(
  COMPONENTE           = c("CP1", "CP2", "CP3"),
  VARIANZA             = round(VARIANZAS_CP, 4),
  PORCENTAJE           = round(100 * VARIANZAS_CP / sum(VARIANZAS_CP), 1),
  PORCENTAJE_ACUMULADO = round(100 * cumsum(VARIANZAS_CP) / sum(VARIANZAS_CP), 1)
)
TABLA_PCA_RGB

#PESOS DE CADA CANAL EN CADA COMPONENTE:
#SI EN CP1 LOS TRES PESOS TIENEN EL MISMO SIGNO Y TAMANOS PARECIDOS,
#CP1 ES EL "BRILLO" DEL PIXEL (MAS CLARO O MAS OSCURO EN LOS TRES COLORES A LA VEZ)
PESOS_PCA_RGB <- round(PCA_RGB$rotation, 3)
PESOS_PCA_RGB
###=== 3.1.C.23 GRAFICO: LOS TRES CANALES AL TIEMPO ====

#DOS GRAFICOS LADO A LADO:
#  IZQUIERDA: CUANTA VARIACION EXPLICA CADA COMPONENTE (BARRAS)
#  DERECHA:   CADA PIXEL EN LAS DOS PRIMERAS COMPONENTES (RESUMEN DE LOS 3 COLORES EN 2 EJES)
#USA TABLA_PCA_RGB Y PCA_RGB, CREADOS EN LA C.22
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), oma = c(0, 0, 3, 0), pty = "m")

#BARRAS DEL PORCENTAJE DE VARIACION, TODAS EN EL AZUL DE LA PALETA, CON EL NUMERO ENCIMA
#ylim HASTA 110 PARA QUE QUEPA EL NUMERO DE LA BARRA MAS ALTA
CENTROS_PCA <- barplot(TABLA_PCA_RGB$PORCENTAJE,
                       names.arg = TABLA_PCA_RGB$COMPONENTE,
                       col = COLOR_AZUL, border = "gray40",
                       ylim = c(0, 110), las = 1,
                       main = "Variacion explicada", ylab = "Porcentaje (%)")
text(CENTROS_PCA, TABLA_PCA_RGB$PORCENTAJE,
     labels = paste0(TABLA_PCA_RGB$PORCENTAJE, "%"), pos = 3)

#COLOR DE CADA PUNTO SEGUN SU TONO (CP2), CON LOS COLORES DE LA PALETA:
#  CP2 NEGATIVO (ROJIZO) -> COLOR_ROJO, CP2 CERCA DE 0 (NEUTRO) -> GRIS, CP2 POSITIVO (AZULADO) -> COLOR_AZUL
#colorRampPalette CREA 100 COLORES EN ESE ORDEN
PALETA_TONO <- colorRampPalette(c(COLOR_ROJO, "gray80", COLOR_AZUL))(100)

#CADA PIXEL RECIBE UNO DE LOS 100 COLORES SEGUN SU VALOR DE CP2:
#  LIMITE_CP2 ES EL VALOR MAS EXTREMO DE CP2 (EN VALOR ABSOLUTO), PARA QUE EL 0 QUEDE EN EL GRIS
#  cut() PARTE EL RANGO DE -LIMITE A +LIMITE EN 100 PEDAZOS Y DICE EN CUAL CAE CADA PIXEL
#  as.integer() CONVIERTE ESE PEDAZO EN UN NUMERO DE 1 A 100, QUE ES LA POSICION EN LA PALETA
LIMITE_CP2 <- max(abs(PCA_RGB$x[, 2]))
POSICION_COLOR <- as.integer(cut(PCA_RGB$x[, 2],
                                 breaks = seq(-LIMITE_CP2, LIMITE_CP2, length.out = 101),
                                 include.lowest = TRUE))
COLORES_PUNTOS_PCA <- adjustcolor(PALETA_TONO[POSICION_COLOR], alpha.f = 0.5)

#PIXELES EN LAS DOS PRIMERAS COMPONENTES
#PCA_RGB$x[, 1] ES LA COORDENADA DE CADA PIXEL EN CP1 Y PCA_RGB$x[, 2] EN CP2
plot(PCA_RGB$x[, 1], PCA_RGB$x[, 2], pch = 16, cex = 0.4,
     col = COLORES_PUNTOS_PCA, las = 1,
     main = "Pixeles en CP1 y CP2", xlab = "CP1 (brillo)", ylab = "CP2 (tono)")
abline(h = 0, v = 0, col = "gray60", lty = 2)

#TITULO GENERAL
mtext("Astronauta: los tres colores al tiempo (componentes principales)",
      side = 3, outer = TRUE, line = 1, font = 2)

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS
dev.copy(png, file.path(CARPETA_FIGURAS, "C23_multivariado_rgb.png"),
         width = 1800, height = 800, res = 150)
dev.off()

#DEVOLVEMOS LA VENTANA A UN SOLO GRAFICO Y LOS MARGENES POR DEFECTO
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, oma = c(0, 0, 0, 0))
###=== 3.1.C.24 GRAFICO: CADA CANAL COMO IMAGEN ====

#LOS HISTOGRAMAS DICEN CUANTO HAY DE CADA COLOR, PERO NO DONDE.
#AQUI DIBUJAMOS CADA CAPA SOLA, PINTADA CON SU COLOR DE LA PALETA:
#COLOR INTENSO = MUCHO DE ESE COLOR, NEGRO = NADA.
#ASI SE VE COMO ESTAN REPRESENTADOS LOS TRES CANALES (LO PIDE EL ENUNCIADO)

#CADA INTENSIDAD SE CONVIERTE EN UN COLOR ENTRE NEGRO (0) Y EL COLOR DE LA PALETA (1):
#colorRamp(c("black", COLOR)) DEVUELVE, PARA CADA VALOR ENTRE 0 Y 1, LAS CANTIDADES
#DE ROJO, VERDE Y AZUL (DE 0 A 255) DEL COLOR QUE LE CORRESPONDE EN EL DEGRADADO
#rgb(..., maxColorValue = 255) CONVIERTE ESAS CANTIDADES EN COLORES
#rgb() DEVUELVE UN VECTOR, ASI QUE CON matrix() LO VOLVEMOS A PONER COMO IMAGEN M x N
IMAGEN_ROJA  <- matrix(rgb(colorRamp(c("black", COLOR_ROJO))(CANAL_R),  maxColorValue = 255),
                       nrow = M, ncol = N)
IMAGEN_VERDE <- matrix(rgb(colorRamp(c("black", COLOR_VERDE))(CANAL_G), maxColorValue = 255),
                       nrow = M, ncol = N)
IMAGEN_AZUL  <- matrix(rgb(colorRamp(c("black", COLOR_AZUL))(CANAL_B),  maxColorValue = 255),
                       nrow = M, ncol = N)

#CUATRO IMAGENES LADO A LADO: LA ORIGINAL Y LOS TRES CANALES
#mar PEQUENO PORQUE LAS IMAGENES NO TIENEN EJES
par(mfrow = c(1, 4), mar = c(0.5, 0.5, 2, 0.5), oma = c(0, 0, 0, 0), pty = "m")

plot(as.raster(astronauta));   title("Original (RGB)")
plot(as.raster(IMAGEN_ROJA));  title("Canal rojo (R)")
plot(as.raster(IMAGEN_VERDE)); title("Canal verde (G)")
plot(as.raster(IMAGEN_AZUL));  title("Canal azul (B)")

#GUARDAR EL GRAFICO COMO PNG EN CARPETA_FIGURAS (ANCHO, PORQUE SON CUATRO)
dev.copy(png, file.path(CARPETA_FIGURAS, "C24_canales_como_imagen.png"),
         width = 2000, height = 600, res = 150)
dev.off()

#DEVOLVEMOS LA VENTANA A UN SOLO GRAFICO Y LOS MARGENES POR DEFECTO
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

#===== 3.1.1 PRINCIPALES DIFERENCIAS ENTRE SUS REPRESENTACIONES =====

#EL ENUNCIADO PIDE DESCRIBIR LAS PRINCIPALES DIFERENCIAS ENTRE LAS TRES REPRESENTACIONES.
#ESTA TABLA RESUME, PARA CADA IMAGEN: QUE GUARDA CADA PIXEL, CUANTOS VALORES DISTINTOS TIENE,
#SU MEDIA Y QUE TANTO SE PARECEN LOS VECINOS (LO QUE APROVECHAN LOS MODELOS)
#USA OBJETOS CREADOS EN 3.0 Y EN 3.1.A, 3.1.B Y 3.1.C

TABLA_DIFERENCIAS <- data.frame(
  IMAGEN            = c("Caballo", "Camara", "Astronauta"),
  TIPO              = c("Binaria", "Escala de grises", "RGB"),
  VALOR_POR_PIXEL   = c("Un estado: 0 o 1", "Una intensidad en [0, 1]",
                        "Un vector (R, G, B) en [0, 1]^3"),
  LARGO_DEL_VECTOR  = c(length(CABALLO_VECTOR), length(CAMARA_VECTOR),
                        length(ASTRONAUTA_VECTOR)),
  VALORES_DISTINTOS = c(length(VALORES_CABALLO), N_TONOS_CAMARA,
                        paste(N_TONOS_R, N_TONOS_G, N_TONOS_B, sep = " / ")),
  MEDIA             = c(round(mean(CABALLO_VECTOR), 3), round(mean(CAMARA_VECTOR), 3),
                        paste(MEDIAS_RGB, collapse = " / ")),
  VECINOS           = c(paste0(round(100 * PROPORCION_IGUALES_CABALLO, 1), "% de parejas iguales"),
                        paste0("cor = ", CORRELACION_VECINOS_CAMARA),
                        paste0("cor = ", CORRELACION_VECINOS_R, " / ",
                               CORRELACION_VECINOS_G, " / ", CORRELACION_VECINOS_B)),
  MODELO            = c("Ising (3.2)", "GMRF (3.3)", "GMRF multivariado (3.4)")
)
TABLA_DIFERENCIAS
