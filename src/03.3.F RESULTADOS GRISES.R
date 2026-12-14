#===== 3.3.F CORRIDA FINAL Y RESULTADOS DEL MODELO GAUSSIANO ESPACIAL =====
#REQUIERE: 03.3 GRISES.R. USA N_CAL, N_ITER_GRISES Y METODO_DET_FINAL DE 00_CONFIGURACION.R

SIGMA_0       <- ESCENARIOS_GRIS$SIGMA_0
NOMBRES_ESC_G <- paste0("$\\sigma_0 = ", SIGMA_0, "$")
PARAM_FINAL_GRIS <- c("MU", "TAU", "LAMBDA", "SIGMA2", "LOGVER")
TEX_FINAL_GRIS   <- c("$\\mu$", "$\\tau$", "$\\lambda$", "$\\sigma^2$", "Log-verosimilitud")
RECORTAR <- function(V) pmin(pmax(V, 0), 1)   #SOLO PARA GRAFICAR

#MEDIA Y DE POSTERIORES DE CADA PIXEL CON TODAS LAS CADENAS (SIRVE PARA VECTORES Y MATRICES)
MOMENTOS_POST <- function(RES) {
  N  <- sum(sapply(RES, `[[`, "N_SUMA"))
  M  <- Reduce(`+`, lapply(RES, `[[`, "SUMA_X")) / N
  M2 <- Reduce(`+`, lapply(RES, `[[`, "SUMA_X2")) / N
  list(MEDIA = M, DE = sqrt(pmax(M2 - M^2, 0)))
}

##==== 3.3.4 CORRIDA FINAL ====
RES_FINAL_GRIS <- lapply(seq_along(SIGMA_0), function(k)
  CORRER_CADENAS(paste0("final_grises_sigma_", SIGMA_0[k]), MCMC_GRISES, VALORES_INICIALES_GRISES(Y_GRIS[[k]]),
                 SEMILLAS = SEMILLA + 6000 + 100 * k + 1:N_CADENAS,
                 ARGS = list(Y = Y_GRIS[[k]], H = H_GRIS, N_ITER = N_ITER_GRISES[k], N_CAL = N_CAL,
                             METODO_DET = METODO_DET_FINAL)))
JUNTAR_G <- function(RES, PAR) as.matrix(A_MCMC(RES, PAR, N_CAL))[, 1]

##==== 3.3.4 CONDICIONES DE EJECUCION Y ACEPTACION ====
GUARDAR_TABLA(data.frame(
  Elemento = c("Cadenas por escenario", "Iteraciones por cadena", "Calentamiento",
               "Iteraciones retenidas por escenario", "Log-determinante", "Propuestas de $\\tau$ y $\\lambda$",
               "Ajuste de $\\delta$", "Adelgazamiento"),
  #ITERACIONES Y RETENIDAS: sigma_0 = 0.05 / 0.10 / 0.20
  Valor = c(N_CADENAS, paste(format(N_ITER_GRISES, big.mark = " "), collapse = " / "), format(N_CAL, big.mark = " "),
            paste(format(N_CADENAS * (N_ITER_GRISES - N_CAL), big.mark = " "), collapse = " / "),
            if (METODO_DET_FINAL == "CHOLESKY") "Cholesky dispersa" else "Valores propios de $\\mathbf{L}$",
            "Caminata aleatoria en escala logarítmica",
            paste0("Primeras ", N_ADAPT, " iteraciones; aceptación objetivo ", ACEPTACION_OBJETIVO), "Ninguno")),
  file.path(TABLAS$S3_3, "tabla_condiciones_grises"),
  TITULO = "Condiciones de ejecución del algoritmo MCMC del modelo gaussiano espacial.",
  ETIQUETA = "condiciones-grises", ESCAPAR = FALSE)

GUARDAR_TABLA(data.frame(
  `$\\sigma_0$` = SIGMA_0,
  `Acept. $\\tau$`    = sapply(RES_FINAL_GRIS, function(RES) mean(sapply(RES, function(R) R$TASA[["TAU"]]))),
  `Acept. $\\lambda$` = sapply(RES_FINAL_GRIS, function(RES) mean(sapply(RES, function(R) R$TASA[["LAMBDA"]]))),
  `$\\delta_\\tau$`    = sapply(RES_FINAL_GRIS, function(RES) mean(sapply(RES, function(R) R$DELTA[["TAU"]]))),
  `$\\delta_\\lambda$` = sapply(RES_FINAL_GRIS, function(RES) mean(sapply(RES, function(R) R$DELTA[["LAMBDA"]]))),
  `Tiempo por cadena (min)` = sapply(RES_FINAL_GRIS, function(RES) mean(sapply(RES, `[[`, "TIEMPO")) / 60),
  check.names = FALSE),
  file.path(TABLAS$S3_3, "tabla_aceptacion_grises"),
  TITULO = "Tasas de aceptación y desviaciones finales de las propuestas de $\\tau$ y $\\lambda$ (promedio de las cadenas).",
  ETIQUETA = "aceptacion-grises", DEC = 3, ESCAPAR = FALSE)

##==== 3.3.4 DIAGNOSTICOS ====
DIAG_FINAL_GRIS <- lapply(RES_FINAL_GRIS, DIAGNOSTICAR, PARAMS = c(PARAM_FINAL_GRIS, paste0("X", seq_along(PIX_SEL))),
                          CAL = N_CAL)
for (k in seq_along(SIGMA_0)) {
  GUARDAR_DIAGNOSTICO(DIAG_FINAL_GRIS[[k]],
                      c(TEX_FINAL_GRIS, paste0("$x_{(", COORD_SEL[, 1], ",", COORD_SEL[, 2], ")}$")),
                      file.path(TABLAS$S3_3, paste0("diagnostico_grises_sigma_", SIGMA_0[k])),
                      TITULO = paste0("Diagnósticos de convergencia del modelo gaussiano espacial (", NOMBRES_ESC_G[k], ")."),
                      ETIQUETA = paste0("diag-grises-", k))
  GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_FINAL_GRIS[[k]], PARAM_FINAL_GRIS,
                                 list(quote(mu), quote(tau), quote(lambda), quote(sigma^2), "Log-verosimilitud"),
                                 N_CAL, LOGY = c(FALSE, TRUE, TRUE, TRUE, FALSE)),
                 file.path(FIGURAS$S3_3, paste0("convergencia_grises_sigma_", SIGMA_0[k], ".pdf")), ANCHO = 8, ALTO = 11)
}

##==== 3.3.5 DISTRIBUCIONES POSTERIORES DE LOS PARAMETROS ====
TABLA_POSTERIOR_GRIS <- do.call(rbind, lapply(seq_along(SIGMA_0), function(k) {
  D <- DIAG_FINAL_GRIS[[k]][1:4, ]
  data.frame(`$\\sigma_0$` = SIGMA_0[k], Parámetro = TEX_FINAL_GRIS[1:4],
             Media = D$Media, DE = D$DE, `$Q_{2.5}$` = D$Q2.5, `$Q_{97.5}$` = D$Q97.5,
             `$n_{\\text{eff}}$` = D$n_eff, EEMC = D$EEMC, `$\\hat R$` = D$Rhat,
             check.names = FALSE, row.names = NULL)
}))
GUARDAR_TABLA(TABLA_POSTERIOR_GRIS, file.path(TABLAS$S3_3, "tabla_posterior_grises"),
              TITULO = paste0("Resumen posterior de los parámetros del modelo gaussiano espacial (",
                              paste(format(N_CADENAS * (N_ITER_GRISES - N_CAL), big.mark = " "), collapse = ", "),
                              " iteraciones retenidas para $\\sigma_0 = 0.05$, $0.10$ y $0.20$)."),
              ETIQUETA = "posterior-grises", DEC = 5, ESCAPAR = FALSE)

DIBUJAR_DENSIDADES_GRIS <- function() {
  par(mfrow = c(2, 2), mar = c(4, 4.5, 1, 1))
  COL <- brewer.pal(3, "Set1")
  ETQ <- list(quote(mu), quote(tau), quote(lambda), quote(sigma^2))
  for (p in 1:4) {
    DENS <- lapply(RES_FINAL_GRIS, function(R) density(JUNTAR_G(R, PARAM_FINAL_GRIS[p])))
    plot(NA, xlim = range(sapply(DENS, function(d) range(d$x)), if (p == 4) SIGMA_0^2),
         ylim = c(0, max(sapply(DENS, function(d) max(d$y)))), las = 1, xlab = ETQ[[p]], ylab = "Densidad")
    for (k in seq_along(DENS)) lines(DENS[[k]], col = COL[k], lwd = 1.5)
    if (p == 4) abline(v = SIGMA_0^2, col = COL, lty = 2)
    if (p == 1) legend("topright", legend = as.expression(lapply(SIGMA_0, function(s) bquote(sigma[0] == .(s)))),
                       col = COL, lwd = 1.5, bty = "n")
  }
}
GUARDAR_FIGURA(DIBUJAR_DENSIDADES_GRIS(), file.path(FIGURAS$S3_3, "densidades_grises.pdf"), ANCHO = 8, ALTO = 6)

##==== 3.3.5 PREVIA FRENTE A POSTERIOR: CUANTO APRENDEN LOS DATOS DE CADA PARAMETRO (sigma_0 = 0.10) ====
#tau SOLO ACTUA EN EL VALOR PROPIO NULO DE L (EL NIVEL MEDIO DE LA IMAGEN): PARA e_jk > 0, lambda e_jk >> tau.
#POR ESO LOS DATOS APORTAN UN SOLO GRADO DE LIBERTAD A tau: SU POSTERIOR ES APROX. G(a_tau + 1/2, ...) CON CV ~ 1/sqrt(1.5)
PREVIA_GRIS <- data.frame(
  Parámetro = TEX_FINAL_GRIS[1:4],
  `Media previa` = c(H_GRIS$M_MU, H_GRIS$A_TAU / H_GRIS$B_TAU, H_GRIS$A_LAMBDA / H_GRIS$B_LAMBDA, NA),
  `DE previa`    = c(sqrt(H_GRIS$S2_MU), sqrt(H_GRIS$A_TAU) / H_GRIS$B_TAU, sqrt(H_GRIS$A_LAMBDA) / H_GRIS$B_LAMBDA, NA),
  check.names = FALSE)
D2 <- DIAG_FINAL_GRIS[[2]][1:4, ]
PREVIA_GRIS$`Media posterior` <- D2$Media
PREVIA_GRIS$`DE posterior`    <- D2$DE
PREVIA_GRIS$`CV posterior`    <- D2$DE / abs(D2$Media)
PREVIA_GRIS$`DE posterior / DE previa` <- PREVIA_GRIS$`DE posterior` / PREVIA_GRIS$`DE previa`
GUARDAR_TABLA(PREVIA_GRIS, file.path(TABLAS$S3_3, "tabla_previa_posterior_grises"),
              TITULO = paste0("Distribuciones previa y posterior de los parámetros del modelo gaussiano espacial ($\\sigma_0 = 0.10$). ",
                              "La previa de $\\sigma^2$ no tiene media ni varianza finitas."),
              ETIQUETA = "previa-posterior-grises", DEC = 5, ESCAPAR = FALSE)

#POSTERIOR DE tau EN LOS TRES ESCENARIOS FRENTE A LA GAMMA CON UN SOLO GRADO DE LIBERTAD DE INFORMACION
DIBUJAR_TAU_GRIS <- function() {
  par(mar = c(4, 4.5, 1, 1))
  COL <- brewer.pal(3, "Set1")
  TAUS <- lapply(RES_FINAL_GRIS, JUNTAR_G, "TAU")
  DENS <- lapply(TAUS, density, from = 0)
  plot(NA, xlim = c(0, max(sapply(TAUS, quantile, 0.995))), ylim = c(0, max(sapply(DENS, function(d) max(d$y)))),
       las = 1, xlab = quote(tau), ylab = "Densidad posterior")
  for (k in seq_along(DENS)) lines(DENS[[k]], col = COL[k], lwd = 1.5)
  TASA_REF <- (H_GRIS$A_TAU + 0.5) / mean(TAUS[[2]])          #GAMMA(a + 1/2) CON LA MEDIA DE sigma_0 = 0.10
  curve(dgamma(x, H_GRIS$A_TAU + 0.5, TASA_REF), add = TRUE, lty = 2, lwd = 1.5)
  legend("topright", c(as.expression(lapply(SIGMA_0, function(s) bquote(sigma[0] == .(s)))),
                       expression(G(a[tau] + 1/2))), col = c(COL, "black"), lty = c(1, 1, 1, 2), lwd = 1.5, bty = "n")
}
GUARDAR_FIGURA(DIBUJAR_TAU_GRIS(), file.path(FIGURAS$S3_3, "tau_grises.pdf"), ANCHO = 6, ALTO = 4)
print(PREVIA_GRIS, digits = 4)

##==== 3.3.5 RESTAURACION E INCERTIDUMBRE ====
MOM_GRIS <- lapply(RES_FINAL_GRIS, MOMENTOS_POST)

#INTERVALOS DE CREDIBILIDAD DE LOS PIXELES SELECCIONADOS
TABLA_IC_GRIS <- do.call(rbind, lapply(seq_along(SIGMA_0), function(k) {
  D <- DIAG_FINAL_GRIS[[k]][-(1:5), ]
  data.frame(`$\\sigma_0$` = SIGMA_0[k],
             `Píxel (fila, col.)` = paste0("(", COORD_SEL[, 1], ", ", COORD_SEL[, 2], ")"),
             `$x^{(0)}_i$` = X0_GRIS[PIX_SEL], `$y_i$` = Y_GRIS[[k]][PIX_SEL],
             `$\\hat x_i$` = D$Media, DE = D$DE, `$Q_{2.5}$` = D$Q2.5, `$Q_{97.5}$` = D$Q97.5,
             `¿Contiene $x^{(0)}_i$?` = ifelse(X0_GRIS[PIX_SEL] >= D$Q2.5 & X0_GRIS[PIX_SEL] <= D$Q97.5, "Sí", "No"),
             check.names = FALSE, row.names = NULL)
}))
GUARDAR_TABLA(TABLA_IC_GRIS, file.path(TABLAS$S3_3, "tabla_ic_grises"),
              TITULO = "Media, desviación estándar e intervalo de credibilidad del 95\\,\\% de píxeles seleccionados.",
              ETIQUETA = "ic-grises", DEC = 3, ESCAPAR = FALSE)

#FILA DE FIGURA: ORIGINAL, CONTAMINADA, RESTAURADA, DE POSTERIOR Y ERROR ABSOLUTO
RANGO_DE_G  <- c(0, max(sapply(MOM_GRIS, function(M) max(M$DE))))
RANGO_ERR_G <- c(0, 0.3)
FILA_GRIS <- function(k, TITULOS = TRUE) {
  T <- if (TITULOS) c("Original", "Contaminada", "Restaurada", "DE posterior", "Error absoluto") else rep("", 5)
  DIBUJAR_GRIS(X0_GRIS, T[1])
  DIBUJAR_GRIS(RECORTAR(Y_GRIS[[k]]), T[2])
  DIBUJAR_GRIS(RECORTAR(MOM_GRIS[[k]]$MEDIA), T[3])
  DIBUJAR_MAPA(MOM_GRIS[[k]]$DE, PALETA_SECUENCIAL, RANGO_DE_G, T[4])
  DIBUJAR_MAPA(pmin(abs(MOM_GRIS[[k]]$MEDIA - X0_GRIS), RANGO_ERR_G[2]), PALETA_SECUENCIAL, RANGO_ERR_G, T[5])
}
DIBUJAR_RESTAURACION_GRIS <- function() { par(mfrow = c(1, 5), mar = c(0.5, 0.5, 2, 0.5)); FILA_GRIS(2) }
GUARDAR_FIGURA(DIBUJAR_RESTAURACION_GRIS(), file.path(FIGURAS$S3_3, "restauracion_grises.pdf"), ANCHO = 10, ALTO = 2.4)
DIBUJAR_ESCENARIOS_GRIS <- function() {
  par(mfrow = c(3, 5), mar = c(0.5, 0.5, 2, 0.5))
  for (k in seq_along(SIGMA_0)) FILA_GRIS(k, TITULOS = (k == 1))
}
GUARDAR_FIGURA(DIBUJAR_ESCENARIOS_GRIS(), file.path(FIGURAS$S3_3, "escenarios_grises.pdf"), ANCHO = 10, ALTO = 6.5)

##==== 3.3.6 CALIDAD: MSE, SNR Y sigma^2 ESTIMADO ====
GUARDAR_TABLA(data.frame(
  `$\\sigma_0$`             = SIGMA_0,
  `MSE contaminada`         = sapply(Y_GRIS, MSE, X0_GRIS),
  `MSE restaurada`          = sapply(MOM_GRIS, function(M) MSE(M$MEDIA, X0_GRIS)),
  `Reducción del MSE (\\%)` = 100 * (1 - sapply(MOM_GRIS, function(M) MSE(M$MEDIA, X0_GRIS)) / sapply(Y_GRIS, MSE, X0_GRIS)),
  `SNR contaminada (dB)`    = sapply(Y_GRIS, SNR, X0_GRIS),
  `SNR restaurada (dB)`     = sapply(MOM_GRIS, function(M) SNR(M$MEDIA, X0_GRIS)),
  `$\\sigma_0^2$`           = SIGMA_0^2,
  `Var. empírica del ruido` = sapply(Y_GRIS, function(Y) mean((Y - X0_GRIS)^2)),
  `$\\hat\\sigma^2$`        = sapply(RES_FINAL_GRIS, function(R) mean(JUNTAR_G(R, "SIGMA2"))),
  `Residuo medio $(y - \\hat x)^2$` = sapply(seq_along(SIGMA_0), function(k) mean((Y_GRIS[[k]] - MOM_GRIS[[k]]$MEDIA)^2)),
  `DE posterior media`      = sapply(MOM_GRIS, function(M) mean(M$DE)),
  check.names = FALSE),
  file.path(TABLAS$S3_3, "tabla_calidad_grises"),
  TITULO = paste0("Calidad de la restauración y estimación de la varianza del ruido. El residuo medio es la parte de ",
                  "$\\mathbf{y}$ que el modelo atribuye al ruido; la diferencia con la varianza empírica queda dentro de $\\hat{\\mathbf{x}}$."),
  ETIQUETA = "calidad-grises", DEC = 4, ESCAPAR = FALSE)

##==== 3.3.6 BORDES, ZONAS INTERMEDIAS Y REGIONES HOMOGENEAS ====
#MISMOS UMBRALES DE LA SECCION 3.1.2: MAYOR DIFERENCIA CON UN VECINO EN LA ORIGINAL
DIF_MAX_G <- tapply(abs(X0_GRIS[PAREJAS_VECINOS[, 1]] - X0_GRIS[PAREJAS_VECINOS[, 2]]),
                    PAREJAS_VECINOS[, 1], max)[as.character(1:P)]
REGION_G  <- cut(DIF_MAX_G, c(-Inf, 0.05, 0.25, Inf), labels = c("Homogénea", "Intermedia", "Borde"))

TABLA_REGIONES_GRIS <- do.call(rbind, lapply(seq_along(SIGMA_0), function(k) do.call(rbind, lapply(levels(REGION_G), function(R) {
  I <- REGION_G == R
  data.frame(`$\\sigma_0$` = SIGMA_0[k], Región = R, `Píxeles` = sum(I),
             `MSE contaminada` = mean((Y_GRIS[[k]][I] - X0_GRIS[I])^2),
             `MSE restaurada`  = mean((MOM_GRIS[[k]]$MEDIA[I] - X0_GRIS[I])^2),
             `DE posterior media` = mean(MOM_GRIS[[k]]$DE[I]),
             check.names = FALSE)
}))))
TABLA_REGIONES_GRIS$`Reducción del MSE (\\%)` <- 100 * (1 - TABLA_REGIONES_GRIS$`MSE restaurada` / TABLA_REGIONES_GRIS$`MSE contaminada`)
GUARDAR_TABLA(TABLA_REGIONES_GRIS, file.path(TABLAS$S3_3, "tabla_regiones_grises"),
              TITULO = "Restauración por región según la mayor diferencia de cada píxel con sus vecinos en la imagen original (umbrales 0.05 y 0.25).",
              ETIQUETA = "regiones-grises", DEC = 4, ESCAPAR = FALSE)

#MAPA DE REGIONES Y ERROR ABSOLUTO DE LA RESTAURACION EN CADA ESCENARIO (ANALOGO A LOS BORDES DEL ISING)
DIBUJAR_REGIONES_GRIS <- function() {
  par(mfrow = c(1, 4), mar = c(0.5, 0.5, 2, 0.5))
  DIBUJAR_MAPA(as.integer(REGION_G), c("white", "gray60", "black"), c(1, 3), "Regiones")
  for (k in seq_along(SIGMA_0))
    DIBUJAR_MAPA(pmin(abs(MOM_GRIS[[k]]$MEDIA - X0_GRIS), RANGO_ERR_G[2]), PALETA_SECUENCIAL, RANGO_ERR_G,
                 bquote("Error, " * sigma[0] == .(SIGMA_0[k])))
}
GUARDAR_FIGURA(DIBUJAR_REGIONES_GRIS(), file.path(FIGURAS$S3_3, "regiones_errores_grises.pdf"), ANCHO = 9, ALTO = 2.6)

##==== 3.3.6 INFLUENCIA DE lambda (sigma_0 = 0.10) ====
#CON mu, tau Y sigma^2 FIJOS, x | y ES NORMAL CON PRECISION (1/s2 + tau) I + lambda L Y MEDIA
#((1/s2 + tau) I + lambda L)^{-1} (y/s2 + tau mu 1): SE OBTIENE EXACTA RESOLVIENDO UN SISTEMA DISPERSO
PAR_HAT <- sapply(c("MU", "TAU", "LAMBDA", "SIGMA2"), function(p) mean(JUNTAR_G(RES_FINAL_GRIS[[2]], p)))
MEDIA_COND_GRIS <- function(LAMBDA) {
  A <- (1 / PAR_HAT[["SIGMA2"]] + PAR_HAT[["TAU"]]) * I_P + LAMBDA * L_SIM
  as.vector(solve(A, Y_GRIS[[2]] / PAR_HAT[["SIGMA2"]] + PAR_HAT[["TAU"]] * PAR_HAT[["MU"]]))
}
LAMBDAS_G <- PAR_HAT[["LAMBDA"]] * c(0, 0.1, 0.3, 1, 3, 10)
X_LAMBDA  <- lapply(LAMBDAS_G, MEDIA_COND_GRIS)

GUARDAR_TABLA(data.frame(
  `$\\lambda$`        = LAMBDAS_G,
  `$\\lambda/\\hat\\lambda$` = c(0, 0.1, 0.3, 1, 3, 10),
  `MSE total`         = sapply(X_LAMBDA, MSE, X0_GRIS),
  `MSE homogénea`     = sapply(X_LAMBDA, function(X) mean((X - X0_GRIS)[REGION_G == "Homogénea"]^2)),
  `MSE intermedia`    = sapply(X_LAMBDA, function(X) mean((X - X0_GRIS)[REGION_G == "Intermedia"]^2)),
  `MSE borde`         = sapply(X_LAMBDA, function(X) mean((X - X0_GRIS)[REGION_G == "Borde"]^2)),
  `SNR (dB)`          = sapply(X_LAMBDA, SNR, X0_GRIS),
  check.names = FALSE),
  file.path(TABLAS$S3_3, "tabla_lambda_grises"),
  TITULO = paste0("Media posterior condicional de $\\mathbf{x}$ para distintos valores de $\\lambda$, con $\\mu$, $\\tau$ y ",
                  "$\\sigma^2$ fijos en sus medias posteriores ($\\sigma_0 = 0.10$)."),
  ETIQUETA = "lambda-grises", DEC = 4, ESCAPAR = FALSE)

DIBUJAR_LAMBDA_GRIS <- function() {
  par(mfrow = c(1, length(LAMBDAS_G)), mar = c(0.5, 0.5, 2, 0.5))
  for (l in seq_along(LAMBDAS_G))
    DIBUJAR_GRIS(RECORTAR(X_LAMBDA[[l]]), bquote(lambda == .(c(0, 0.1, 0.3, 1, 3, 10)[l]) * hat(lambda)))
}
GUARDAR_FIGURA(DIBUJAR_LAMBDA_GRIS(), file.path(FIGURAS$S3_3, "lambda_grises.pdf"), ANCHO = 11, ALTO = 2.2)

print(TABLA_POSTERIOR_GRIS, digits = 4)
print(TABLA_REGIONES_GRIS, digits = 4)
message("Resultados grises listos")
