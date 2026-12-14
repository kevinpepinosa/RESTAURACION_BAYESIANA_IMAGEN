#===== 3.4.F CORRIDA FINAL Y RESULTADOS DEL MODELO GAUSSIANO MULTIVARIADO =====
#REQUIERE: 03.4 RGB.R Y 03.3.F RESULTADOS GRISES.R (MOMENTOS_POST, RECORTAR).
#USA N_CAL, N_ITER_RGB Y METODO_DET_FINAL DE 00_CONFIGURACION.R

SIGMA_0_RGB   <- ESCENARIOS_RGB$SIGMA_0
NOMBRES_ESC_R <- paste0("$\\sigma_0 = ", SIGMA_0_RGB, "$")

#PARAMETROS MONITOREADOS. LO11, LO22, LO33: DIAGONAL DE lambda Omega, LO QUE LOS DATOS IDENTIFICAN
PARAM_FINAL_RGB <- c("LAMBDA", paste0("MU", 1:3), paste0("SIGMA", ELEM_NOMBRES),
                     paste0("OMEGA", ELEM_NOMBRES), paste0("LO", c("11", "22", "33")), "LOGVER")
TEX_FINAL_RGB   <- c("$\\lambda$", paste0("$\\mu_", 1:3, "$"),
                     paste0("$\\Sigma_{", ELEM_NOMBRES, "}$"), paste0("$\\Omega_{", ELEM_NOMBRES, "}$"),
                     paste0("$\\lambda\\Omega_{", c("11", "22", "33"), "}$"), "Log-verosimilitud")
TEX_PIX_RGB     <- paste0("$x_{(", rep(COORD_SEL[, 1], each = 3), ",", rep(COORD_SEL[, 2], each = 3), ")}^{",
                          c("R", "G", "B"), "}$")
PIX_RGB         <- paste0("X", rep(seq_along(PIX_SEL), each = 3), c("R", "G", "B"))

FIG1_F_RGB  <- c("LAMBDA", "SIGMA11", "SIGMA22", "SIGMA33", "LOGVER")
ETIQ1_F_RGB <- list(quote(lambda), quote(Sigma[11]), quote(Sigma[22]), quote(Sigma[33]), "Log-verosimilitud")
FIG2_F_RGB  <- c("OMEGA11", "OMEGA22", "OMEGA33", "LO11", "LO22", "LO33")
ETIQ2_F_RGB <- list(quote(Omega[11]), quote(Omega[22]), quote(Omega[33]),
                    quote(lambda * Omega[11]), quote(lambda * Omega[22]), quote(lambda * Omega[33]))

#AGREGA lambda Omega_kk A LA MATRIZ DE CADA CADENA
AGREGAR_LO <- function(RES) lapply(RES, function(R) {
  R$CAD <- cbind(R$CAD, LO11 = R$CAD[, "LAMBDA"] * R$CAD[, "OMEGA11"],
                 LO22 = R$CAD[, "LAMBDA"] * R$CAD[, "OMEGA22"], LO33 = R$CAD[, "LAMBDA"] * R$CAD[, "OMEGA33"])
  R
})

##==== 3.4.4 CORRIDA FINAL (CON PASO DE REESCALAMIENTO) ====
RES_FINAL_RGB <- lapply(seq_along(SIGMA_0_RGB), function(k)
  AGREGAR_LO(CORRER_CADENAS(paste0("final_rgb_sigma_", SIGMA_0_RGB[k]), MCMC_RGB, VALORES_INICIALES_RGB(Y_RGB[[k]]),
                            SEMILLAS = SEMILLA + 7000 + 100 * k + 1:N_CADENAS,
                            ARGS = list(Y = Y_RGB[[k]], H = H_RGB, N_ITER = N_ITER_RGB, N_CAL = N_CAL,
                                        METODO_DET = METODO_DET_FINAL, CRESTA = TRUE))))
JUNTAR_R <- function(RES, PAR) as.matrix(A_MCMC(RES, PAR, N_CAL))[, 1]

##==== 3.4.4 CONDICIONES DE EJECUCION Y ACEPTACION ====
GUARDAR_TABLA(data.frame(
  Elemento = c("Cadenas por escenario", "Iteraciones por cadena", "Calentamiento",
               "Iteraciones retenidas por escenario", "Log-determinante", "Propuesta de $\\lambda$",
               "Paso de reescalamiento", "Ajuste de $\\delta$", "Adelgazamiento"),
  Valor = c(N_CADENAS, format(N_ITER_RGB, big.mark = " "), format(N_CAL, big.mark = " "),
            format(N_CADENAS * (N_ITER_RGB - N_CAL), big.mark = " "),
            if (METODO_DET_FINAL == "CHOLESKY") "Cholesky dispersa" else "Valores propios de $\\mathbf{L}$",
            "Caminata aleatoria en escala logarítmica",
            "$(\\lambda, \\boldsymbol{\\Omega}) \\to (c\\lambda, \\boldsymbol{\\Omega}/c)$, $\\log c \\sim \\mathcal{N}(0, \\delta^2)$",
            paste0("Primeras ", N_ADAPT, " iteraciones; aceptación objetivo ", ACEPTACION_OBJETIVO), "Ninguno")),
  file.path(TABLAS$S3_4, "tabla_condiciones_rgb"),
  TITULO = "Condiciones de ejecución del algoritmo MCMC del modelo gaussiano multivariado.",
  ETIQUETA = "condiciones-rgb", ESCAPAR = FALSE)

PROMEDIO_R <- function(RES, CAMPO, PASO) mean(sapply(RES, function(R) R[[CAMPO]][[PASO]]))
GUARDAR_TABLA(data.frame(
  `$\\sigma_0$`             = SIGMA_0_RGB,
  `Acept. $\\lambda$`       = sapply(RES_FINAL_RGB, PROMEDIO_R, "TASA", "LAMBDA"),
  `Acept. reescalamiento`           = sapply(RES_FINAL_RGB, PROMEDIO_R, "TASA", "CRESTA"),
  `$\\delta_\\lambda$`      = sapply(RES_FINAL_RGB, PROMEDIO_R, "DELTA", "LAMBDA"),
  `$\\delta_{\\text{reesc.}}$` = sapply(RES_FINAL_RGB, PROMEDIO_R, "DELTA", "CRESTA"),
  `Tiempo por cadena (min)` = sapply(RES_FINAL_RGB, function(RES) mean(sapply(RES, `[[`, "TIEMPO")) / 60),
  check.names = FALSE),
  file.path(TABLAS$S3_4, "tabla_aceptacion_rgb"),
  TITULO = "Tasas de aceptación y desviaciones finales de las propuestas de $\\lambda$ y del paso de reescalamiento (promedio de las cadenas).",
  ETIQUETA = "aceptacion-rgb", DEC = 3, ESCAPAR = FALSE)

##==== 3.4.4 DIAGNOSTICOS ====
DIAG_FINAL_RGB <- lapply(RES_FINAL_RGB, DIAGNOSTICAR, PARAMS = c(PARAM_FINAL_RGB, PIX_RGB), CAL = N_CAL)
for (k in seq_along(SIGMA_0_RGB)) {
  GUARDAR_DIAGNOSTICO(DIAG_FINAL_RGB[[k]], c(TEX_FINAL_RGB, TEX_PIX_RGB),
                      file.path(TABLAS$S3_4, paste0("diagnostico_rgb_sigma_", SIGMA_0_RGB[k])),
                      TITULO = paste0("Diagnósticos de convergencia del modelo gaussiano multivariado (", NOMBRES_ESC_R[k], ")."),
                      ETIQUETA = paste0("diag-rgb-", k))
  GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_FINAL_RGB[[k]], FIG1_F_RGB, ETIQ1_F_RGB, N_CAL,
                                 LOGY = c(TRUE, TRUE, TRUE, TRUE, FALSE)),
                 file.path(FIGURAS$S3_4, paste0("convergencia_rgb_1_sigma_", SIGMA_0_RGB[k], ".pdf")), ANCHO = 8, ALTO = 11)
  GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_FINAL_RGB[[k]], FIG2_F_RGB, ETIQ2_F_RGB, N_CAL,
                                 LOGY = rep(TRUE, 6)),
                 file.path(FIGURAS$S3_4, paste0("convergencia_rgb_2_sigma_", SIGMA_0_RGB[k], ".pdf")), ANCHO = 8, ALTO = 13)
}

#RESUMEN DE TODOS LOS DIAGNOSTICOS (PARAMETROS Y PIXELES) POR ESCENARIO
GUARDAR_TABLA(do.call(rbind, lapply(seq_along(SIGMA_0_RGB), function(k)
  data.frame(`$\\sigma_0$` = SIGMA_0_RGB[k], RESUMIR_DIAGNOSTICOS(DIAG_FINAL_RGB[[k]]), check.names = FALSE))),
  file.path(TABLAS$S3_4, "resumen_diagnostico_rgb"),
  TITULO = "Resumen de los diagnósticos de todas las cantidades monitoreadas del modelo gaussiano multivariado.",
  ETIQUETA = "resumen-diag-rgb", DEC = 4, ESCAPAR = FALSE)

##==== 3.4.5 DISTRIBUCIONES POSTERIORES DE LOS PARAMETROS ====
FILAS_POST_R <- match(PARAM_FINAL_RGB[PARAM_FINAL_RGB != "LOGVER"], DIAG_FINAL_RGB[[1]]$Parámetro)
TABLA_POSTERIOR_RGB <- do.call(rbind, lapply(seq_along(SIGMA_0_RGB), function(k) {
  D <- DIAG_FINAL_RGB[[k]][FILAS_POST_R, ]
  data.frame(`$\\sigma_0$` = SIGMA_0_RGB[k], Parámetro = TEX_FINAL_RGB[seq_along(FILAS_POST_R)],
             Media = D$Media, DE = D$DE, `$Q_{2.5}$` = D$Q2.5, `$Q_{97.5}$` = D$Q97.5,
             `$n_{\\text{eff}}$` = D$n_eff, `EEMC/DE (\\%)` = 100 * D$EEMC / D$DE, `$\\hat R$` = D$Rhat,
             check.names = FALSE, row.names = NULL)
}))
GUARDAR_TABLA(TABLA_POSTERIOR_RGB, file.path(TABLAS$S3_4, "tabla_posterior_rgb"),
              TITULO = paste0("Resumen posterior de los parámetros del modelo gaussiano multivariado (",
                              format(N_CADENAS * (N_ITER_RGB - N_CAL), big.mark = " "),
                              " iteraciones retenidas por escenario). La penúltima columna expresa el EEMC como porcentaje de la desviación estándar posterior."),
              ETIQUETA = "posterior-rgb", DEC = 5, ESCAPAR = FALSE)

#DENSIDADES: VARIANZAS DEL RUIDO (CON sigma_0^2) Y DIAGONAL DE lambda Omega
DIBUJAR_DENSIDADES_RGB <- function() {
  par(mfrow = c(2, 3), mar = c(4, 4.5, 1, 1))
  COL <- brewer.pal(3, "Set1")
  PAR <- c("SIGMA11", "SIGMA22", "SIGMA33", "LO11", "LO22", "LO33")
  ETQ <- list(quote(Sigma[11]), quote(Sigma[22]), quote(Sigma[33]),
              quote(lambda * Omega[11]), quote(lambda * Omega[22]), quote(lambda * Omega[33]))
  for (p in seq_along(PAR)) {
    DENS <- lapply(RES_FINAL_RGB, function(R) density(JUNTAR_R(R, PAR[p])))
    ES_SIG <- p <= 3
    plot(NA, xlim = range(sapply(DENS, function(d) range(d$x)), if (ES_SIG) SIGMA_0_RGB^2),
         ylim = c(0, max(sapply(DENS, function(d) max(d$y)))), las = 1, xlab = ETQ[[p]], ylab = "Densidad",
         log = if (ES_SIG) "x" else "")
    for (k in seq_along(DENS)) lines(DENS[[k]], col = COL[k], lwd = 1.5)
    if (ES_SIG) abline(v = SIGMA_0_RGB^2, col = COL, lty = 2)
    if (p == 1) legend("topright", legend = as.expression(lapply(SIGMA_0_RGB, function(s) bquote(sigma[0] == .(s)))),
                       col = COL, lwd = 1.5, bty = "n")
  }
}
GUARDAR_FIGURA(DIBUJAR_DENSIDADES_RGB(), file.path(FIGURAS$S3_4, "densidades_rgb.pdf"), ANCHO = 10, ALTO = 6)

#REESCALAMIENTO: lambda FRENTE A Omega_11 EN ESCALA LOG (sigma_0 = 0.10): LA NUBE SIGUE lambda Omega ~ CONSTANTE
DIBUJAR_CRESTA_FINAL <- function() {
  par(mar = c(4, 4.5, 1, 1))
  I <- seq(N_CAL + 1, N_ITER_RGB, by = 20)
  CAD <- do.call(rbind, lapply(RES_FINAL_RGB[[2]], function(R) R$CAD[I, c("LAMBDA", "OMEGA11")]))
  plot(CAD[, "LAMBDA"], CAD[, "OMEGA11"], log = "xy", pch = 16, cex = 0.3, col = adjustcolor("gray30", 0.3),
       las = 1, xlab = quote(lambda), ylab = quote(Omega[11]))
  curve(mean(CAD[, "LAMBDA"] * CAD[, "OMEGA11"]) / x, add = TRUE, col = "red", lwd = 2)
}
GUARDAR_FIGURA(DIBUJAR_CRESTA_FINAL(), file.path(FIGURAS$S3_4, "cresta_final_rgb.pdf"), ANCHO = 5, ALTO = 4.5)

##==== 3.4.5 RESTAURACION E INCERTIDUMBRE ====
MOM_RGB <- lapply(RES_FINAL_RGB, MOMENTOS_POST)   #MEDIA Y DE: MATRICES P x 3

#INTERVALOS DE CREDIBILIDAD DE LOS PIXELES SELECCIONADOS (sigma_0 = 0.10)
D_PIX  <- DIAG_FINAL_RGB[[2]][match(PIX_RGB, DIAG_FINAL_RGB[[2]]$Parámetro), ]
X0_SEL <- as.vector(t(X0_RGB[PIX_SEL, ]))
GUARDAR_TABLA(data.frame(
  `Píxel (fila, col.)` = paste0("(", rep(COORD_SEL[, 1], each = 3), ", ", rep(COORD_SEL[, 2], each = 3), ")"),
  Canal = rep(CANALES, length(PIX_SEL)),
  `$x^{(0)}_i$` = X0_SEL, `$y_i$` = as.vector(t(Y_RGB[[2]][PIX_SEL, ])),
  `$\\hat x_i$` = D_PIX$Media, DE = D_PIX$DE, `$Q_{2.5}$` = D_PIX$Q2.5, `$Q_{97.5}$` = D_PIX$Q97.5,
  `¿Contiene $x^{(0)}_i$?` = ifelse(X0_SEL >= D_PIX$Q2.5 & X0_SEL <= D_PIX$Q97.5, "Sí", "No"),
  check.names = FALSE),
  file.path(TABLAS$S3_4, "tabla_ic_rgb"),
  TITULO = "Media, desviación estándar e intervalo de credibilidad del 95\\,\\% de píxeles seleccionados en cada canal ($\\sigma_0 = 0.10$).",
  ETIQUETA = "ic-rgb", DEC = 3, ESCAPAR = FALSE)

#COBERTURA DE LOS INTERVALOS DEL 95 % EN TODOS LOS PIXELES (APROXIMACION NORMAL CON LA MEDIA Y LA DE)
COBERTURA_RGB <- sapply(seq_along(SIGMA_0_RGB), function(k)
  100 * mean(abs(X0_RGB - MOM_RGB[[k]]$MEDIA) <= 1.96 * MOM_RGB[[k]]$DE))

#FILA DE FIGURA: ORIGINAL, CONTAMINADA, RESTAURADA, DE POSTERIOR Y ERROR ABSOLUTO (PROMEDIO DE LOS CANALES)
RANGO_DE_R  <- c(0, max(sapply(MOM_RGB, function(M) max(rowMeans(M$DE)))))
RANGO_ERR_R <- c(0, 0.3)
FILA_RGB <- function(k, TITULOS = TRUE) {
  T <- if (TITULOS) c("Original", "Contaminada", "Restaurada", "DE posterior", "Error absoluto") else rep("", 5)
  DIBUJAR_RGB(X0_RGB, T[1])
  DIBUJAR_RGB(Y_RGB[[k]], T[2])
  DIBUJAR_RGB(MOM_RGB[[k]]$MEDIA, T[3])
  DIBUJAR_MAPA(rowMeans(MOM_RGB[[k]]$DE), PALETA_SECUENCIAL, RANGO_DE_R, T[4])
  DIBUJAR_MAPA(pmin(rowMeans(abs(MOM_RGB[[k]]$MEDIA - X0_RGB)), RANGO_ERR_R[2]), PALETA_SECUENCIAL, RANGO_ERR_R, T[5])
}
DIBUJAR_RESTAURACION_RGB <- function() { par(mfrow = c(1, 5), mar = c(0.5, 0.5, 2, 0.5)); FILA_RGB(2) }
GUARDAR_FIGURA(DIBUJAR_RESTAURACION_RGB(), file.path(FIGURAS$S3_4, "restauracion_rgb.pdf"), ANCHO = 10, ALTO = 2.4)
DIBUJAR_ESCENARIOS_RGB <- function() {
  par(mfrow = c(3, 5), mar = c(0.5, 0.5, 2, 0.5))
  for (k in seq_along(SIGMA_0_RGB)) FILA_RGB(k, TITULOS = (k == 1))
}
GUARDAR_FIGURA(DIBUJAR_ESCENARIOS_RGB(), file.path(FIGURAS$S3_4, "escenarios_rgb.pdf"), ANCHO = 10, ALTO = 6.5)

##==== 3.4.6 CALIDAD: MSE, SNR Y Sigma ESTIMADA ====
SIGMA_HAT <- lapply(RES_FINAL_RGB, function(R)
  sapply(c("SIGMA11", "SIGMA22", "SIGMA33", "SIGMA12", "SIGMA13", "SIGMA23"), function(p) mean(JUNTAR_R(R, p))))
GUARDAR_TABLA(data.frame(
  `$\\sigma_0$`             = SIGMA_0_RGB,
  `MSE contaminada`         = sapply(Y_RGB, MSE, X0_RGB),
  `MSE restaurada`          = sapply(MOM_RGB, function(M) MSE(M$MEDIA, X0_RGB)),
  `Reducción del MSE (\\%)` = 100 * (1 - sapply(MOM_RGB, function(M) MSE(M$MEDIA, X0_RGB)) / sapply(Y_RGB, MSE, X0_RGB)),
  `SNR contaminada (dB)`    = sapply(Y_RGB, SNR, X0_RGB),
  `SNR restaurada (dB)`     = sapply(MOM_RGB, function(M) SNR(M$MEDIA, X0_RGB)),
  `Cobertura IC 95\\,\\% (\\%)` = COBERTURA_RGB,
  `DE posterior media`      = sapply(MOM_RGB, function(M) mean(M$DE)),
  check.names = FALSE),
  file.path(TABLAS$S3_4, "tabla_calidad_rgb"),
  TITULO = "Calidad de la restauración de la imagen RGB en los tres escenarios (los tres canales juntos).",
  ETIQUETA = "calidad-rgb", DEC = 4, ESCAPAR = FALSE)

#POR CANAL Y DIAGONAL DE Sigma FRENTE A sigma_0^2; CORRELACION ESTIMADA DEL RUIDO ENTRE CANALES
TABLA_CANALES_RGB <- do.call(rbind, lapply(seq_along(SIGMA_0_RGB), function(k) {
  S <- SIGMA_HAT[[k]]
  data.frame(`$\\sigma_0$` = SIGMA_0_RGB[k], Canal = CANALES,
             `MSE contaminada` = colMeans((Y_RGB[[k]] - X0_RGB)^2),
             `MSE restaurada`  = colMeans((MOM_RGB[[k]]$MEDIA - X0_RGB)^2),
             `$\\sigma_0^2$` = SIGMA_0_RGB[k]^2, `$\\hat\\Sigma_{cc}$` = S[1:3],
             `Residuo medio $(y - \\hat x)^2$` = colMeans((Y_RGB[[k]] - MOM_RGB[[k]]$MEDIA)^2),
             `Corr. estimada con el siguiente canal` = c(S["SIGMA12"] / sqrt(S["SIGMA11"] * S["SIGMA22"]),
                                                          S["SIGMA23"] / sqrt(S["SIGMA22"] * S["SIGMA33"]),
                                                          S["SIGMA13"] / sqrt(S["SIGMA11"] * S["SIGMA33"])),
             check.names = FALSE, row.names = NULL)
}))
TABLA_CANALES_RGB$`Reducción del MSE (\\%)` <- 100 * (1 - TABLA_CANALES_RGB$`MSE restaurada` / TABLA_CANALES_RGB$`MSE contaminada`)
GUARDAR_TABLA(TABLA_CANALES_RGB, file.path(TABLAS$S3_4, "tabla_canales_rgb"),
              TITULO = paste0("Restauración por canal y estimación de la matriz de covarianzas del ruido. La correlación se ",
                              "calcula para los pares rojo--verde, verde--azul y azul--rojo; el ruido simulado es independiente entre canales."),
              ETIQUETA = "canales-rgb", DEC = 4, ESCAPAR = FALSE)

##==== 3.4.6 BORDES, ZONAS INTERMEDIAS Y REGIONES HOMOGENEAS ====
#MISMOS UMBRALES QUE EN GRISES; LA DIFERENCIA ENTRE VECINOS ES LA MAYOR ENTRE LOS TRES CANALES
DIF_PAREJA_R <- apply(abs(X0_RGB[PAREJAS_VECINOS[, 1], ] - X0_RGB[PAREJAS_VECINOS[, 2], ]), 1, max)
DIF_MAX_R    <- tapply(DIF_PAREJA_R, PAREJAS_VECINOS[, 1], max)[as.character(1:P)]
REGION_R     <- cut(DIF_MAX_R, c(-Inf, 0.05, 0.25, Inf), labels = c("Homogénea", "Intermedia", "Borde"))

TABLA_REGIONES_RGB <- do.call(rbind, lapply(seq_along(SIGMA_0_RGB), function(k) do.call(rbind, lapply(levels(REGION_R), function(R) {
  I <- REGION_R == R
  data.frame(`$\\sigma_0$` = SIGMA_0_RGB[k], Región = R, `Píxeles` = sum(I),
             `MSE contaminada` = mean((Y_RGB[[k]][I, ] - X0_RGB[I, ])^2),
             `MSE restaurada`  = mean((MOM_RGB[[k]]$MEDIA[I, ] - X0_RGB[I, ])^2),
             `DE posterior media` = mean(MOM_RGB[[k]]$DE[I, ]),
             check.names = FALSE)
}))))
TABLA_REGIONES_RGB$`Reducción del MSE (\\%)` <- 100 * (1 - TABLA_REGIONES_RGB$`MSE restaurada` / TABLA_REGIONES_RGB$`MSE contaminada`)
GUARDAR_TABLA(TABLA_REGIONES_RGB, file.path(TABLAS$S3_4, "tabla_regiones_rgb"),
              TITULO = "Restauración por región según la mayor diferencia de cada píxel con sus vecinos en la imagen original (máximo entre canales; umbrales 0.05 y 0.25).",
              ETIQUETA = "regiones-rgb", DEC = 4, ESCAPAR = FALSE)

DIBUJAR_REGIONES_RGB <- function() {
  par(mfrow = c(1, 4), mar = c(0.5, 0.5, 2, 0.5))
  DIBUJAR_MAPA(as.integer(REGION_R), c("white", "gray60", "black"), c(1, 3), "Regiones")
  for (k in seq_along(SIGMA_0_RGB))
    DIBUJAR_MAPA(pmin(rowMeans(abs(MOM_RGB[[k]]$MEDIA - X0_RGB)), RANGO_ERR_R[2]), PALETA_SECUENCIAL, RANGO_ERR_R,
                 bquote("Error, " * sigma[0] == .(SIGMA_0_RGB[k])))
}
GUARDAR_FIGURA(DIBUJAR_REGIONES_RGB(), file.path(FIGURAS$S3_4, "regiones_errores_rgb.pdf"), ANCHO = 9, ALTO = 2.6)

print(TABLA_POSTERIOR_RGB, digits = 4)
print(TABLA_CANALES_RGB, digits = 4)
print(TABLA_REGIONES_RGB, digits = 4)
message("Resultados RGB listos")
