#===== 2.0 CARGAR DATOS =====
#REQUIERE: 01 PAQUETES.R

#REVISAR QUE ARCHIVOS HAY EN LA CARPETA "data"
#PARA VER NOMBRES COMO LOS PUEDO LLAMAR
print(list.files("data"))

##==== 2.1 CABALLO (BINARIA) ====
CABALLO <- readPNG("data/horse_binaria.png")  #CARGAR IMAGEN
plot(as.raster(CABALLO))                      #MOSTRAR IMAGEN EN EL PANEL PLOTS

##==== 2.2 CAMARA (ESCALA DE GRISES) ====
CAMARA <- readPNG("data/camera_grises.png")
plot(as.raster(CAMARA))

##==== 2.3 ASTRONAUTA (RGB) ====
ASTRONAUTA <- readPNG("data/astronaut_rgb.png")
plot(as.raster(ASTRONAUTA))

##==== 2.4 LAS TRES IMAGENES JUNTAS, CON MARCO Y TITULO ====

#DIVIDIR LA VENTANA EN 1 FILA Y 3 COLUMNAS (Y GUARDAR LA CONFIGURACION ANTERIOR)
#mar = MARGENES (ABAJO, IZQUIERDA, ARRIBA, DERECHA); ARRIBA SE DEJA ESPACIO PARA EL TITULO
PAR_ANTERIOR <- par(mfrow = c(1, 3), mar = c(0.5, 0.5, 3, 0.5))

#BINARIA
plot(as.raster(CABALLO))                                                #DIBUJAR IMAGEN
rect(0, 0, ncol(CABALLO), nrow(CABALLO), border = "black", lwd = 2)    #MARCO NEGRO
text(x = ncol(CABALLO) / 2, y = nrow(CABALLO), labels = "Binaria",      #TITULO SOBRE LA IMAGEN
     pos = 3, offset = 0.4, cex = 1.6, font = 2, xpd = NA)

#ESCALA DE GRISES
plot(as.raster(CAMARA))
rect(0, 0, ncol(CAMARA), nrow(CAMARA), border = "black", lwd = 2)
text(x = ncol(CAMARA) / 2, y = nrow(CAMARA), labels = "Escala de grises",
     pos = 3, offset = 0.4, cex = 1.6, font = 2, xpd = NA)

#RGB
plot(as.raster(ASTRONAUTA))
rect(0, 0, ncol(ASTRONAUTA), nrow(ASTRONAUTA), border = "black", lwd = 2)
text(x = ncol(ASTRONAUTA) / 2, y = nrow(ASTRONAUTA), labels = "RGB",
     pos = 3, offset = 0.4, cex = 1.6, font = 2, xpd = NA)

#VOLVER A LA CONFIGURACION ORIGINAL DE LA VENTANA
par(PAR_ANTERIOR)
