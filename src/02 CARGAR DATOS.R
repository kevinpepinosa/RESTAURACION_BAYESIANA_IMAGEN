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

