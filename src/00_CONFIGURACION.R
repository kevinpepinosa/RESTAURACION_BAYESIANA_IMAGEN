#===== 0 CONFIGURACION DEL PROYECTO =====

##==== 0.1 PAQUETES ====
if (!require("pacman")) install.packages("pacman")
p_load(
  png,          #LEER IMAGENES
  Matrix,       #MATRICES DISPERSAS
  tidyverse,    #MANEJO DE DATOS
  coda,         #DIAGNOSTICOS MCMC
  parallel,     #CADENAS EN PARALELO
  mvtnorm,      #NORMAL MULTIVARIADA
  tictoc,       #TIEMPOS
  progress,     #BARRA DE PROGRESO
  RColorBrewer, #PALETAS
  knitr,        #TABLAS
  kableExtra,   #TABLAS A LATEX
  here          #RUTAS DESDE LA RAIZ
)

##==== 0.2 SEMILLA Y OPCIONES GLOBALES ====
SEMILLA <- 194820252
set.seed(SEMILLA)
options(scipen = 999)   #SIN NOTACION CIENTIFICA

##==== 0.3 RUTAS ====
RUTA_DATOS   <- here("data")
RUTA_CADENAS <- here("resultados", "cadenas")

FIGURAS <- list(
  S2_1         = here("resultados", "figuras", "2_1"),
  S2_2         = here("resultados", "figuras", "2_2"),
  S3_1         = here("resultados", "figuras", "3_1"),
  S3_1_BINARIA = here("resultados", "figuras", "3_1", "3_1_BINARIA"),
  S3_1_GRISES  = here("resultados", "figuras", "3_1", "3_1_GRISES"),
  S3_1_RGB     = here("resultados", "figuras", "3_1", "3_1_RGB"),
  S3_2         = here("resultados", "figuras", "3_2"),
  S3_3         = here("resultados", "figuras", "3_3"),
  S3_4         = here("resultados", "figuras", "3_4"),
  S4           = here("resultados", "figuras", "4"),
  PILOTO       = here("resultados", "figuras", "piloto")
)

TABLAS <- list(
  S2_2             = here("resultados", "tablas", "2_2"),
  S3_1_BINARIA     = here("resultados", "tablas", "3_1", "3_1_BINARIA"),
  S3_1_GRISES      = here("resultados", "tablas", "3_1", "3_1_GRISES"),
  S3_1_RGB         = here("resultados", "tablas", "3_1", "3_1_RGB"),
  S3_1_COMPARACION = here("resultados", "tablas", "3_1", "3_1_COMPARACION"),
  S3_2             = here("resultados", "tablas", "3_2"),
  S3_3             = here("resultados", "tablas", "3_3"),
  S3_4             = here("resultados", "tablas", "3_4"),
  S4               = here("resultados", "tablas", "4"),
  PILOTO           = here("resultados", "tablas", "piloto")
)

#CREAR TODAS LAS CARPETAS (SI YA EXISTEN, NO HACE NADA)
invisible(lapply(c(unlist(FIGURAS), unlist(TABLAS), RUTA_CADENAS),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

##==== 0.4 ESTILOS ====
COLOR_ROJO       <- "#FF6961"
COLOR_VERDE      <- "#77DD77"
COLOR_AZUL       <- "#84B6F4"
COLOR_ROJO_VERDE <- "#EFB810"
COLOR_ROJO_AZUL  <- "#E0B0FF"
COLOR_VERDE_AZUL <- "#5DC1B9"

#PALETAS (RColorBrewer)
PALETA_SECUENCIAL <- colorRampPalette(brewer.pal(9, "Blues"))(100)  #MAPAS DE 0 A MAXIMO
PALETA_DIVERGENTE <- colorRampPalette(brewer.pal(11, "RdBu"))(100)  #MAPAS CON CENTRO

ANCHO_FIGURA <- 7   #PULGADAS
ALTO_FIGURA  <- 5
DECIMALES    <- 3

##==== 0.5 FUNCIONES DE UTILIDAD ====

#GUARDAR FIGURA EN PDF
GUARDAR_FIGURA <- function(GRAFICO, ARCHIVO,
                           ANCHO = ANCHO_FIGURA, ALTO = ALTO_FIGURA) {
  pdf(ARCHIVO, width = ANCHO, height = ALTO)
  on.exit(dev.off())
  force(GRAFICO)
}

#GUARDAR TABLA EN .rds (PARA R) Y .tex (PARA OVERLEAF)
#ESCAPAR = FALSE PERMITE ESCRIBIR LATEX EN LA TABLA ($\\beta$, \\%)
GUARDAR_TABLA <- function(TABLA, ARCHIVO, TITULO, ETIQUETA,
                          DEC = DECIMALES, ESCAPAR = TRUE) {
  saveRDS(TABLA, paste0(ARCHIVO, ".rds"))
  TEX <- kbl(TABLA, format = "latex", booktabs = TRUE, digits = DEC,
             caption = TITULO, label = ETIQUETA, row.names = FALSE,
             escape = ESCAPAR) |>
    kable_styling(latex_options = "HOLD_position")
  writeLines(TEX, paste0(ARCHIVO, ".tex"))
}

#DIBUJAR IMAGENES A PARTIR DE VECTORES (SE RECORTA A [0, 1] SOLO PARA GRAFICAR)
DIBUJAR_GRIS <- function(V, TITULO = "") {
  plot(as.raster(matrix(pmin(pmax(V, 0), 1), M, N)))
  title(TITULO)
}

DIBUJAR_RGB <- function(XM, TITULO = "") {   #XM: MATRIZ P x 3
  plot(as.raster(array(pmin(pmax(XM, 0), 1), dim = c(M, N, 3))))
  title(TITULO)
}

#MAPA DE UN VALOR POR PIXEL CON UNA PALETA (PROBABILIDADES, DESVIACIONES, ...)
DIBUJAR_MAPA <- function(V, PALETA, RANGO = range(V), TITULO = "") {
  V <- pmin(pmax(V, RANGO[1]), RANGO[2])
  K <- cut(V, breaks = seq(RANGO[1], RANGO[2], length.out = length(PALETA) + 1),
           include.lowest = TRUE, labels = FALSE)
  plot(as.raster(matrix(PALETA[K], M, N)))
  title(TITULO)
}

#METRICAS DE CALIDAD: MSE Y SNR EN DECIBELES
MSE <- function(X_EST, X_VERDAD) mean((X_EST - X_VERDAD)^2)
SNR <- function(X_EST, X_VERDAD) 10 * log10(sum(X_VERDAD^2) / sum((X_EST - X_VERDAD)^2))

##==== 0.6 INTERRUPTORES Y CONDICIONES DEL MCMC ====
if (!exists("FASE")) FASE        <- "FINAL"     #"PILOTO": CALIBRACION; "FINAL": RESULTADOS DEL INFORME
if (!exists("SOBREESCRIBIR")) SOBREESCRIBIR <- FALSE    #FALSE: CORRE SOLO LAS CADENAS QUE NO ESTAN GUARDADAS; TRUE: VUELVE A CORRER TODO
if (!exists("MODO_PRUEBA")) MODO_PRUEBA <- FALSE      #TRUE: CORRIDA CORTA SOLO PARA VERIFICAR QUE EL CODIGO FUNCIONA

N_CADENAS <- 6            #CADENAS POR CORRIDA (VALORES INICIALES DISPERSOS)
N_NUCLEOS <- 6            #NUCLEOS USADOS (DE 8)

N_ADAPT             <- if (MODO_PRUEBA) 100 else 1000   #AJUSTE DE delta: SOLO EN ESTAS ITERACIONES
ACEPTACION_OBJETIVO <- 0.44                             #OPTIMA PARA PROPUESTAS DE DIMENSION 1

#PILOTO: SE GUARDAN TODAS LAS ITERACIONES PARA ELEGIR EL CALENTAMIENTO DESPUES
N_ITER_PILOTO <- if (MODO_PRUEBA) 300 else 5000
K_PILOTO      <- if (MODO_PRUEBA) c(5, 10) else c(5, 10, 20, 50, 100)
INICIOS_AUX   <- c("ACTUAL", "TABLERO")   #INICIO DE LA IMAGEN AUXILIAR QUE SE COMPARA EN EL PILOTO
K_ACTUAL      <- if (MODO_PRUEBA) c(5, 10) else c(5, 10, 20)   #EL INICIO "ACTUAL" SOLO COMO COMPARACION
METODOS_DET   <- c("CHOLESKY", "VALORES_PROPIOS")   #LOG-DETERMINANTE: SE COMPARAN EN EL PILOTO (GRISES Y RGB)

#FINAL: FIJADOS CON EL PILOTO (VER BITACORA)
ESS_OBJETIVO     <- 16000
K_FINAL          <- 20                                   #beta A < 1 DE POSTERIOR DE K = 100, 4.6 VECES MAS BARATO
METODO_DET_FINAL <- "VALORES_PROPIOS"                    #CADENAS IDENTICAS A CHOLESKY, 22 VECES MAS RAPIDO
N_CAL            <- if (MODO_PRUEBA) 100 else 2000       #R-HAT < 1.01 DESDE ~300 ITERACIONES; 2 000 DA MARGEN
N_ITER_ISING     <- if (MODO_PRUEBA) 300 else 52000      #~50 000 RETENIDAS POR CADENA -> n_eff(beta) ~ 16 000
N_ITER_GRISES    <- if (MODO_PRUEBA) rep(300, 3) else c(420000, 140000, 205000)   #POR ESCENARIO (sigma_0 = 0.05, 0.10, 0.20): n_eff > 10 000 CON MARGEN
N_ITER_RGB       <- if (MODO_PRUEBA) 300 else 160000     #PILOTO CON REESCALAMIENTO: n_eff(Sigma_11) ~ 16 000

##==== 0.7 FUNCIONES DEL MCMC ====
COLORES_CADENAS <- brewer.pal(8, "Dark2")[1:N_CADENAS]
ARCHIVO_AVANCE  <- file.path(RUTA_CADENAS, "avance.log")

#AVANCE CADA 10 %: TIEMPO TRANSCURRIDO Y TIEMPO QUE FALTA (EN PARALELO SE ESCRIBE EN avance.log)
AVANCE <- function(IT, TOTAL, INICIO, ETIQUETA = "") {
  if (IT %% max(1, TOTAL %/% 10) == 0) {
    TRANS <- as.numeric(difftime(Sys.time(), INICIO, units = "secs"))
    message(sprintf("%s %3d %% | %7.1f s transcurridos | faltan ~%7.1f s",
                    ETIQUETA, round(100 * IT / TOTAL), TRANS, TRANS / IT * (TOTAL - IT)))
  }
}

#AJUSTE DE delta CADA 50 ITERACIONES: SUBE SI SE ACEPTA MAS DE LO BUSCADO, BAJA SI MENOS
ADAPTAR <- function(DELTA, TASA) DELTA * exp(TASA - ACEPTACION_OBJETIVO)

#UNA CADENA: RECIBE UNA LISTA CON TODOS SUS ARGUMENTOS (LA LLAMA CADA NUCLEO)
EJECUTAR_CADENA <- function(TAREA) do.call(MODELO_ACTUAL, TAREA)

#CORRER LAS CADENAS DE UNA CORRIDA EN PARALELO Y GUARDARLAS; SI YA ESTAN GUARDADAS, SE CARGAN.
#LAS DE MODO_PRUEBA LLEVAN EL PREFIJO "prueba_" PARA NO MEZCLARSE CON LAS REALES
CORRER_CADENAS <- function(NOMBRE, MODELO, INICIALES, SEMILLAS, ARGS) {
  ARCHIVO <- file.path(RUTA_CADENAS, paste0(if (MODO_PRUEBA) "prueba_" else "", NOMBRE, ".rds"))
  if (!SOBREESCRIBIR && file.exists(ARCHIVO)) { message(NOMBRE, ": cargada"); return(readRDS(ARCHIVO)) }
  message(NOMBRE, ": ", length(SEMILLAS), " cadenas en ", N_NUCLEOS, " nucleos (avance en avance.log)")
  
  TAREAS <- lapply(seq_along(SEMILLAS), function(j)
    c(list(INI = INICIALES[[j]], SEMILLA_CADENA = SEMILLAS[j], CADENA = j), ARGS))
  MODELO_ACTUAL <- MODELO
  
  CL <- makeCluster(N_NUCLEOS, outfile = ARCHIVO_AVANCE)
  on.exit(stopCluster(CL))
  clusterEvalQ(CL, suppressMessages(library(Matrix)))
  clusterExport(CL, ls(globalenv()), envir = globalenv())
  clusterExport(CL, "MODELO_ACTUAL", envir = environment())
  
  INICIO <- Sys.time()
  RES <- parLapplyLB(CL, TAREAS, EJECUTAR_CADENA)
  message(sprintf("   lista en %.1f min", as.numeric(difftime(Sys.time(), INICIO, units = "mins"))))
  saveRDS(RES, ARCHIVO)
  RES
}

##==== 0.8 DIAGNOSTICOS DE CONVERGENCIA (LIBRO, SECCION 6.3) ====
#CADENAS SIN EL CALENTAMIENTO, EN FORMATO coda
A_MCMC <- function(RES, PARAMS, CAL) {
  mcmc.list(lapply(RES, function(R) mcmc(R$CAD[(CAL + 1):nrow(R$CAD), PARAMS, drop = FALSE])))
}

#TABLA DE DIAGNOSTICOS POR PARAMETRO (TODAS LAS CADENAS JUNTAS)
DIAGNOSTICAR <- function(RES, PARAMS, CAL) {
  L     <- A_MCMC(RES, PARAMS, CAL)
  TODO  <- as.matrix(L)
  MEDIA <- colMeans(TODO)
  DE    <- apply(TODO, 2, sd)
  NEFF  <- effectiveSize(L)                     #SUMA SOBRE LAS CADENAS
  EEMC  <- DE / sqrt(NEFF)
  GR    <- gelman.diag(L, autoburnin = FALSE, multivariate = FALSE)$psrf
  ACF1  <- sapply(PARAMS, function(p) mean(sapply(L, function(C) acf(C[, p], lag.max = 1, plot = FALSE)$acf[2])))
  data.frame(Parámetro = PARAMS, Media = MEDIA, DE = DE,
             Q2.5 = apply(TODO, 2, quantile, 0.025), Q97.5 = apply(TODO, 2, quantile, 0.975),
             n_eff = NEFF, EEMC = EEMC, CVMC = EEMC / abs(MEDIA), ACF1 = ACF1,
             Rhat = GR[, 1], Rhat_sup = GR[, 2],
             Iter_necesarias = ceiling(ESS_OBJETIVO * nrow(L[[1]]) / NEFF),   #POR CADENA, PARA ESS_OBJETIVO
             row.names = NULL)
}

#RESUMEN DE LOS DIAGNOSTICOS DE TODOS LOS PARAMETROS (COMO LA TABLA 7.2 DEL LIBRO)
RESUMIR_DIAGNOSTICOS <- function(D) {
  R <- t(sapply(D[c("n_eff", "EEMC", "CVMC", "Rhat")], summary))
  colnames(R) <- c("Mín.", "Q1", "Mediana", "Media", "Q3", "Máx.")
  data.frame(Diagnóstico = c("$n_{\\text{eff}}$", "EEMC", "CVMC", "$\\hat R$"), R, check.names = FALSE)
}

#GUARDAR LA TABLA DE DIAGNOSTICOS CON ENCABEZADOS EN LATEX
GUARDAR_DIAGNOSTICO <- function(D, TEX_PARAM, ARCHIVO, TITULO, ETIQUETA) {
  D$Parámetro <- TEX_PARAM
  names(D) <- c("Parámetro", "Media", "DE", "$Q_{2.5}$", "$Q_{97.5}$", "$n_{\\text{eff}}$", "EEMC",
                "CVMC", "$r_1$", "$\\hat R$", "$\\hat R_{\\sup}$", "Iter./cadena")
  GUARDAR_TABLA(D, ARCHIVO, TITULO, ETIQUETA, DEC = 4, ESCAPAR = FALSE)
}

#R-HAT DESCARTANDO LAS PRIMERAS b ITERACIONES, PARA VARIOS CORTES b
RHAT_POR_CORTE <- function(RES, PARAMS) {
  N <- nrow(RES[[1]]$CAD)
  CORTES <- seq(0, N / 2, by = N / 50)
  R <- t(sapply(CORTES, function(b)
    gelman.diag(A_MCMC(RES, PARAMS, b), autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]))
  data.frame(CORTE = CORTES, matrix(R, ncol = length(PARAMS), dimnames = list(NULL, PARAMS)))
}

#CALENTAMIENTO SUGERIDO: PRIMER CORTE DESDE EL CUAL TODOS LOS R-HAT QUEDAN < 1.01 (Y >= N_ADAPT)
CALENTAMIENTO_SUGERIDO <- function(CURVA, UMBRAL = 1.01) {
  OK <- apply(CURVA[, -1, drop = FALSE] < UMBRAL, 1, all)
  ESTABLE <- rev(cumprod(rev(OK))) == 1
  if (!any(ESTABLE)) return(NA)
  max(N_ADAPT, CURVA$CORTE[which(ESTABLE)[1]])
}

#COMPARACION DE METODOS DEL LOG-DETERMINANTE (MISMAS SEMILLAS): TIEMPO Y DIFERENCIA MAXIMA ENTRE CADENAS
COMPARAR_METODOS <- function(RES_METODOS, PARAMS) {
  REF <- RES_METODOS[["CHOLESKY"]]
  N_COMUN <- min(sapply(RES_METODOS, function(R) nrow(R[[1]]$CAD)))   #SE COMPARAN LAS ITERACIONES COMUNES
  do.call(rbind, lapply(names(RES_METODOS), function(MET) {
    RES <- RES_METODOS[[MET]]
    DIF <- max(sapply(seq_along(RES), function(j)
      max(abs(RES[[j]]$CAD[1:N_COMUN, PARAMS] - REF[[j]]$CAD[1:N_COMUN, PARAMS]))))
    data.frame(Método = c(CHOLESKY = "Cholesky dispersa", VALORES_PROPIOS = "Valores propios")[[MET]],
               `s/iter.` = mean(sapply(RES, `[[`, "TIEMPO")) / nrow(RES[[1]]$CAD),
               `Aceleración` = (mean(sapply(REF, `[[`, "TIEMPO")) / nrow(REF[[1]]$CAD)) /
                 (mean(sapply(RES, `[[`, "TIEMPO")) / nrow(RES[[1]]$CAD)),
               `Máx. dif. con Cholesky` = DIF,
               check.names = FALSE)
  }))
}

##==== 0.9 GRAFICOS DE LAS CADENAS ====
#POR PARAMETRO: TRAZA (TODAS LAS ITERACIONES), ACF Y DENSIDAD (SIN CALENTAMIENTO), UNA LINEA POR CADENA
DIBUJAR_CADENAS <- function(RES, PARAMS, ETIQ, CAL, LOGY = rep(FALSE, length(PARAMS))) {
  par(mfrow = c(length(PARAMS), 3), mar = c(4, 4.5, 2, 1))
  for (p in seq_along(PARAMS)) {
    TR <- sapply(RES, function(R) R$CAD[, PARAMS[p]])
    IDX <- unique(round(seq(1, nrow(TR), length.out = min(nrow(TR), 4000))))
    matplot(IDX, TR[IDX, , drop = FALSE], type = "l", lty = 1, col = COLORES_CADENAS, log = if (LOGY[p]) "y" else "",
            las = 1, xlab = "Iteración", ylab = ETIQ[[p]], main = "Traza")
    abline(v = c(N_ADAPT, CAL), col = c("gray40", "firebrick"), lty = c(3, 2))
    
    POS <- TR[(CAL + 1):nrow(TR), , drop = FALSE]
    AC  <- apply(POS, 2, function(v) acf(v, lag.max = 50, plot = FALSE)$acf[-1])
    matplot(1:50, AC, type = "l", lty = 1, col = COLORES_CADENAS, ylim = c(-0.1, 1), las = 1,
            xlab = "Rezago", ylab = "ACF", main = "Autocorrelación")
    abline(h = 0, lty = 3)
    
    DENS <- lapply(seq_len(ncol(POS)), function(j) density(POS[, j]))
    plot(NA, xlim = range(sapply(DENS, function(d) range(d$x))),
         ylim = c(0, max(sapply(DENS, function(d) max(d$y)))),
         las = 1, xlab = ETIQ[[p]], ylab = "Densidad", main = "Densidad posterior")
    for (j in seq_along(DENS)) lines(DENS[[j]], col = COLORES_CADENAS[j])
  }
}

#R-HAT SEGUN EL NUMERO DE ITERACIONES DESCARTADAS
DIBUJAR_RHAT <- function(CURVA, ETIQ, CAL) {
  par(mar = c(4, 4.5, 1, 1))
  R <- as.matrix(CURVA[, -1])
  COL <- colorRampPalette(brewer.pal(9, "Set1"))(ncol(R))
  matplot(CURVA$CORTE, R, type = "l", lty = 1, lwd = 1.5, col = COL,
          ylim = c(1, min(1.5, max(R))), las = 1,
          xlab = "Iteraciones descartadas", ylab = expression(hat(R)))
  abline(h = 1.01, lty = 2); abline(v = c(N_ADAPT, CAL), col = c("gray40", "firebrick"), lty = c(3, 2))
  legend("topright", legend = as.expression(ETIQ), col = COL, lty = 1, lwd = 1.5, bty = "n", cex = 0.8,
         ncol = ceiling(ncol(R) / 6))
}

message("Configuracion cargada (version 11)")