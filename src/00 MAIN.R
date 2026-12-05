#===== MAIN: CORRE TODO EL PROYECTO EN ORDEN =====
#ESTE ARCHIVO ESTA EN src/, PERO LAS RUTAS SON DESDE LA RAIZ DEL PROYECTO ("src/...")
#ABRIR SIEMPRE DESDE EL .Rproj PARA QUE EL DIRECTORIO DE TRABAJO SEA LA RAIZ DEL PROYECTO
#getwd() DEBE TERMINAR EN "BAYESIANA PROYECTO"
print(getwd())

#===== 1 PAQUETES =====
source("src/01 PAQUETES.R", encoding = "UTF-8")

#===== 2 DATOS =====
source("src/02 CARGAR DATOS.R", encoding = "UTF-8")

#===== 3.0 GRAFO Y REPRESENTACION =====
source("src/03.0 GRAFO.R", encoding = "UTF-8")

#===== 3.1 VISUALIZACION Y EXPLORACION =====
source("src/03.1 EXPLORACION.R", encoding = "UTF-8")

#===== 3.2 MODELO DE ISING =====
source("src/03.2 ISING.R", encoding = "UTF-8")
