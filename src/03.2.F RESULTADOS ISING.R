#===== 3.2.F CORRIDA FINAL Y RESULTADOS DEL MODELO DE ISING =====
#REQUIERE: 03.2 ISING.R. USA K_FINAL, N_CAL Y N_ITER_ISING DE 00_CONFIGURACION.R (FIJADOS CON EL PILOTO)

RHO_0       <- ESCENARIOS_ISING$RHO_0
NOMBRES_ESC <- paste0("$\\rho_0 = ", RHO_0, "$")
PARAM_FINAL_ISING <- c("BETA", "RHO", "LOGVER", "S", "N_D")
TEX_FINAL_ISING   <- c("$\\beta$", "$\\rho$", "Log-verosimilitud", "$S(\\mathbf{x})$", "$n_d$")
N_ARISTAS <- nrow(ARISTAS)

##==== 3.2.1 CONTAMINACION: PIXELES ESPERADOS Y OBSERVADOS ====
#N_c ~ BINOMIAL(P, rho_0): SU ESPERANZA ES P rho_0
N_C <- sapply(Y_ISING, function(Y) sum(Y != X0_ISING))
GUARDAR_TABLA(data.frame(`$\\rho_0$`                  = RHO_0,
                         `Esperados ($P\\rho_0$)`     = P * RHO_0,
                         `Observados ($N_c$)`         = N_C,
                         `Proporción efectiva (\\%)`  = 100 * N_C / P,
                         check.names = FALSE),
              file.path(TABLAS$S3_2, "tabla_contaminacion_ising"),
              TITULO = "Píxeles contaminados en cada escenario, con $N_c \\sim \\text{Binomial}(P, \\rho_0)$.",
              ETIQUETA = "contaminacion-ising", DEC = 2, ESCAPAR = FALSE)

##==== 3.2.4 CORRIDA FINAL: N_CADENAS CADENAS POR ESCENARIO ====
RES_FINAL_ISING <- lapply(seq_along(RHO_0), function(k)
  CORRER_CADENAS(paste0("final_ising_rho_", RHO_0[k]), MCMC_ISING,
                 VALORES_INICIALES_ISING(Y_ISING[[k]], SEMILLA + 4000 + k),
                 SEMILLAS = SEMILLA + 4000 + 100 * k + 1:N_CADENAS,
                 ARGS = list(Y = Y_ISING[[k]], H = H_ISING, N_ITER = N_ITER_ISING, N_CAL = N_CAL,
                             K = K_FINAL, INICIO_AUX = "TABLERO")))

#CADENA RETENIDA DE UN PARAMETRO CON TODAS LAS CADENAS JUNTAS
JUNTAR <- function(RES, PAR) as.matrix(A_MCMC(RES, PAR, N_CAL))[, 1]

##==== 3.2.4 CONDICIONES DE EJECUCION ====
GUARDAR_TABLA(data.frame(
  Elemento = c("Previa de $\\beta$", "Previa de $\\rho$", "Cadenas por escenario", "Iteraciones por cadena",
               "Calentamiento", "Iteraciones retenidas por escenario", "Barridos auxiliares $K$",
               "Inicio de la imagen auxiliar", "Ajuste de $\\delta$", "Adelgazamiento"),
  Valor = c("$\\mathcal{G}(5,\\ 10.6)$", "$\\text{Beta}(1,1)$ truncada en $(0, 1/2)$",
            N_CADENAS, format(N_ITER_ISING, big.mark = " "), format(N_CAL, big.mark = " "),
            format(N_CADENAS * (N_ITER_ISING - N_CAL), big.mark = " "), K_FINAL, "Tablero de ajedrez",
            paste0("Primeras ", N_ADAPT, " iteraciones; aceptación objetivo ", ACEPTACION_OBJETIVO), "Ninguno")),
  file.path(TABLAS$S3_2, "tabla_condiciones_ising"),
  TITULO = "Condiciones de ejecución del algoritmo MCMC del modelo de Ising.",
  ETIQUETA = "condiciones-ising", ESCAPAR = FALSE)

GUARDAR_TABLA(data.frame(
  `$\\rho_0$`         = RHO_0,
  `$\\delta$ final`   = sapply(RES_FINAL_ISING, function(RES) mean(sapply(RES, `[[`, "DELTA"))),
  `Aceptación media`  = sapply(RES_FINAL_ISING, function(RES) mean(sapply(RES, `[[`, "TASA"))),
  `Aceptación mín.`   = sapply(RES_FINAL_ISING, function(RES) min(sapply(RES, `[[`, "TASA"))),
  `Aceptación máx.`   = sapply(RES_FINAL_ISING, function(RES) max(sapply(RES, `[[`, "TASA"))),
  `Tiempo por cadena (min)` = sapply(RES_FINAL_ISING, function(RES) mean(sapply(RES, `[[`, "TIEMPO")) / 60),
  check.names = FALSE),
  file.path(TABLAS$S3_2, "tabla_aceptacion_ising"),
  TITULO = "Desviación final de la propuesta de $\\beta$ y tasas de aceptación después del ajuste (entre cadenas).",
  ETIQUETA = "aceptacion-ising", DEC = 3, ESCAPAR = FALSE)

##==== 3.2.4 DIAGNOSTICOS DE CONVERGENCIA ====
DIAG_FINAL_ISING <- lapply(RES_FINAL_ISING, DIAGNOSTICAR, PARAMS = PARAM_FINAL_ISING, CAL = N_CAL)

for (k in seq_along(RHO_0)) {
  GUARDAR_DIAGNOSTICO(DIAG_FINAL_ISING[[k]], TEX_FINAL_ISING,
                      file.path(TABLAS$S3_2, paste0("diagnostico_ising_rho_", RHO_0[k])),
                      TITULO = paste0("Diagnósticos de convergencia del modelo de Ising (", NOMBRES_ESC[k], ")."),
                      ETIQUETA = paste0("diag-ising-", k))
  GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_FINAL_ISING[[k]], PARAM_FINAL_ISING,
                                 list(quote(beta), quote(rho), "Log-verosimilitud", quote(S(x)), quote(n[d])), N_CAL),
                 file.path(FIGURAS$S3_2, paste0("convergencia_ising_rho_", RHO_0[k], ".pdf")), ANCHO = 8, ALTO = 11)
}

##==== 3.2.5 DISTRIBUCIONES POSTERIORES DE beta Y rho ====
TABLA_POSTERIOR_ISING <- do.call(rbind, lapply(seq_along(RHO_0), function(k) {
  D <- DIAG_FINAL_ISING[[k]]
  D <- D[D$Parámetro %in% c("BETA", "RHO"), ]
  data.frame(`$\\rho_0$` = RHO_0[k], Parámetro = c("$\\beta$", "$\\rho$"),
             Media = D$Media,
             Mediana = sapply(c("BETA", "RHO"), function(p) median(JUNTAR(RES_FINAL_ISING[[k]], p))),
             DE = D$DE, `$Q_{2.5}$` = D$Q2.5, `$Q_{97.5}$` = D$Q97.5,
             `$n_{\\text{eff}}$` = D$n_eff, EEMC = D$EEMC, `$\\hat R$` = D$Rhat,
             check.names = FALSE, row.names = NULL)
}))
GUARDAR_TABLA(TABLA_POSTERIOR_ISING, file.path(TABLAS$S3_2, "tabla_posterior_ising"),
              TITULO = paste0("Resumen posterior de $\\beta$ y $\\rho$ con ", N_CADENAS * (N_ITER_ISING - N_CAL),
                              " iteraciones retenidas por escenario y diagnósticos de Monte Carlo."),
              ETIQUETA = "posterior-ising", DEC = 4, ESCAPAR = FALSE)

#rho ESTIMADO FRENTE AL NOMINAL Y AL EFECTIVO
GUARDAR_TABLA(data.frame(
  `$\\rho_0$`                     = RHO_0,
  `Proporción efectiva`           = N_C / P,
  `$\\hat\\rho$`                  = sapply(RES_FINAL_ISING, function(R) mean(JUNTAR(R, "RHO"))),
  `Error rel. vs. nominal (\\%)`  = 100 * (sapply(RES_FINAL_ISING, function(R) mean(JUNTAR(R, "RHO"))) - RHO_0) / RHO_0,
  `Error rel. vs. efectiva (\\%)` = 100 * (sapply(RES_FINAL_ISING, function(R) mean(JUNTAR(R, "RHO"))) - N_C / P) / (N_C / P),
  check.names = FALSE),
  file.path(TABLAS$S3_2, "tabla_rho_ising"),
  TITULO = "Estimación posterior de $\\rho$ frente a la contaminación nominal y efectiva.",
  ETIQUETA = "rho-ising", DEC = 4, ESCAPAR = FALSE)

DIBUJAR_DENSIDADES_ISING <- function() {
  par(mfrow = c(1, 2), mar = c(4, 4.5, 1, 1))
  COL <- brewer.pal(3, "Set1")
  for (PAR in c("BETA", "RHO")) {
    DENS <- lapply(RES_FINAL_ISING, function(R) density(JUNTAR(R, PAR)))
    plot(NA, xlim = range(sapply(DENS, function(d) range(d$x)), if (PAR == "RHO") RHO_0),
         ylim = c(0, max(sapply(DENS, function(d) max(d$y)))), las = 1,
         xlab = if (PAR == "BETA") quote(beta) else quote(rho), ylab = "Densidad posterior")
    for (k in seq_along(DENS)) lines(DENS[[k]], col = COL[k], lwd = 1.5)
    if (PAR == "RHO") abline(v = RHO_0, col = COL, lty = 2)
    legend("topright", legend = as.expression(lapply(RHO_0, function(r) bquote(rho[0] == .(r)))),
           col = COL, lwd = 1.5, bty = "n")
  }
}
GUARDAR_FIGURA(DIBUJAR_DENSIDADES_ISING(), file.path(FIGURAS$S3_2, "densidades_ising.pdf"), ANCHO = 8, ALTO = 3.5)

##==== 3.2.5 PROBABILIDADES MARGINALES, RESTAURACION E INCERTIDUMBRE ====
#pi_i = Pr(X_i = +1 | y): PROMEDIO DE LAS CADENAS. LA MODA MARGINAL (pi_i >= 1/2) MINIMIZA LA PERDIDA DE HAMMING
PI_CADENAS   <- lapply(RES_FINAL_ISING, function(RES) sapply(RES, function(R) R$SUMA_POS / R$N_SUMA))
PI_ISING     <- lapply(PI_CADENAS, rowMeans)
X_HAT_ISING  <- lapply(PI_ISING, function(PI) ifelse(PI >= 0.5, 1, -1))
INCERT_ISING <- lapply(PI_ISING, function(PI) PI * (1 - PI))        #VARIANZA DEL INDICADOR, EN [0, 1/4]
CONF_ISING   <- lapply(PI_ISING, function(PI) pmax(PI, 1 - PI))     #CONFIANZA DEL ESTADO ELEGIDO

#CONCORDANCIA ENTRE CADENAS: DIFERENCIA MEDIA DE pi_i Y PIXELES CLASIFICADOS DISTINTO (PEOR PAR)
CONCORDANCIA <- function(PIC) {
  PARES <- combn(ncol(PIC), 2)
  c(DIF = max(apply(PARES, 2, function(p) mean(abs(PIC[, p[1]] - PIC[, p[2]])))),
    PIX = max(apply(PARES, 2, function(p) sum((PIC[, p[1]] >= 0.5) != (PIC[, p[2]] >= 0.5)))))
}
CONC_ISING <- sapply(PI_CADENAS, CONCORDANCIA)

GUARDAR_TABLA(data.frame(
  Indicador = c("Incertidumbre media $\\overline{\\pi(1-\\pi)}$", "Incertidumbre mediana",
                "Confianza media (\\%)", "Píxeles con confianza $\\geq 90$ \\% (\\%)",
                "Píxeles con confianza $\\geq 95$ \\% (\\%)",
                "Máx. diferencia media de $\\hat\\pi_i$ entre cadenas", "Máx. píxeles clasificados distinto entre cadenas"),
  setNames(as.data.frame(sapply(seq_along(RHO_0), function(k) c(
    mean(INCERT_ISING[[k]]), median(INCERT_ISING[[k]]), 100 * mean(CONF_ISING[[k]]),
    100 * mean(CONF_ISING[[k]] >= 0.90), 100 * mean(CONF_ISING[[k]] >= 0.95),
    CONC_ISING["DIF", k], CONC_ISING["PIX", k]))), NOMBRES_ESC),
  check.names = FALSE),
  file.path(TABLAS$S3_2, "tabla_incertidumbre_ising"),
  TITULO = "Incertidumbre y confianza marginales, y concordancia de las restauraciones entre cadenas.",
  ETIQUETA = "incertidumbre-ising", DEC = 4, ESCAPAR = FALSE)

#FILA DE FIGURA: ORIGINAL, CONTAMINADA, RESTAURADA, pi_i E INCERTIDUMBRE
FILA_ISING <- function(k, TITULOS = TRUE) {
  T <- if (TITULOS) c("Original", "Contaminada", "Restaurada", "Pr(X = +1 | y)", "Incertidumbre") else rep("", 5)
  DIBUJAR_GRIS(A_GRIS_ISING(X0_ISING), T[1])
  DIBUJAR_GRIS(A_GRIS_ISING(Y_ISING[[k]]), T[2])
  DIBUJAR_GRIS(A_GRIS_ISING(X_HAT_ISING[[k]]), T[3])
  DIBUJAR_MAPA(PI_ISING[[k]], PALETA_DIVERGENTE, c(0, 1), T[4])
  DIBUJAR_MAPA(INCERT_ISING[[k]], PALETA_SECUENCIAL, c(0, 0.25), T[5])
}

DIBUJAR_RESTAURACION_ISING <- function() { par(mfrow = c(1, 5), mar = c(0.5, 0.5, 2, 0.5)); FILA_ISING(2) }
DIBUJAR_RESTAURACION_ISING()
GUARDAR_FIGURA(DIBUJAR_RESTAURACION_ISING(), file.path(FIGURAS$S3_2, "restauracion_ising.pdf"), ANCHO = 10, ALTO = 2.4)

DIBUJAR_ESCENARIOS_ISING <- function() {
  par(mfrow = c(3, 5), mar = c(0.5, 0.5, 2, 0.5))
  for (k in seq_along(RHO_0)) FILA_ISING(k, TITULOS = (k == 1))
}
GUARDAR_FIGURA(DIBUJAR_ESCENARIOS_ISING(), file.path(FIGURAS$S3_2, "escenarios_ising.pdf"), ANCHO = 10, ALTO = 6.5)

##==== 3.2.6 EVALUACION DE LA RESTAURACION (LA ORIGINAL SOLO SE USA PARA EVALUAR) ====
#RECUPERADOS (MAL ANTES, BIEN DESPUES), PERSISTENTES, CONSERVADOS E INTRODUCIDOS
CLASIFICAR <- function(Y, XH, REGION = rep(TRUE, P)) {
  MAL0 <- Y != X0_ISING; MALF <- XH != X0_ISING
  NR <- sum(MAL0 & !MALF & REGION); NP <- sum(MAL0 & MALF & REGION)
  NC <- sum(!MAL0 & !MALF & REGION); NI <- sum(!MAL0 & MALF & REGION)
  E0 <- NR + NP; EF <- NP + NI; N <- sum(REGION)
  c(E0 = E0, NR = NR, NP = NP, NC = NC, NI = NI, EF = EF,
    A0 = 100 * (1 - E0 / N), AF = 100 * (1 - EF / N), TR = 100 * NR / E0, TC = 100 * NC / (N - E0),
    MEJORA = 100 * (NR - NI) / N, RED = 100 * (NR - NI) / E0)
}

EVAL_ISING <- sapply(seq_along(RHO_0), function(k) CLASIFICAR(Y_ISING[[k]], X_HAT_ISING[[k]]))
GUARDAR_TABLA(data.frame(
  Indicador = c("Errores iniciales $E_0$", "Recuperados $N_R$", "Persistentes $N_P$", "Conservados $N_C$",
                "Introducidos $N_I$", "Errores finales $E_f$", "Exactitud inicial (\\%)", "Exactitud final (\\%)",
                "Recuperación $N_R/E_0$ (\\%)", "Conservación (\\%)", "Mejora absoluta (p.\\,p.)",
                "Reducción relativa del error (\\%)"),
  setNames(as.data.frame(EVAL_ISING), NOMBRES_ESC), check.names = FALSE),
  file.path(TABLAS$S3_2, "tabla_evaluacion_ising"),
  TITULO = "Evaluación de la restauración: clasificación de los píxeles frente a la imagen original.",
  ETIQUETA = "evaluacion-ising", DEC = 2, ESCAPAR = FALSE)

#CONCORDANCIA ESPACIAL: S = |E| - 2 (ARISTAS DISCORDANTES)
TABLA_S_ISING <- data.frame(
  Imagen = c("Original", paste("Contaminada,", NOMBRES_ESC), paste("Restaurada,", NOMBRES_ESC)),
  S = c(S_ISING(X0_ISING), sapply(Y_ISING, S_ISING), sapply(X_HAT_ISING, S_ISING)))
TABLA_S_ISING$`Aristas discordantes` <- (N_ARISTAS - TABLA_S_ISING$S) / 2
names(TABLA_S_ISING)[2] <- "$S(\\mathbf{x})$"
GUARDAR_TABLA(TABLA_S_ISING, file.path(TABLAS$S3_2, "tabla_S_ising"),
              TITULO = paste0("Concordancia espacial $S(\\mathbf{x}) = |E| - 2N_D$ con $|E| = ", N_ARISTAS, "$ aristas."),
              ETIQUETA = "S-ising", DEC = 0, ESCAPAR = FALSE)

##==== 3.2.6 BORDES Y REGIONES HOMOGENEAS ====
#BORDE: PIXEL CON AL MENOS UN VECINO DE DISTINTO ESTADO EN LA ORIGINAL; v_i = (d_i - x_i s_i) / 2
V_DISC <- (d_i - X0_ISING * SUMA_VECINOS(X0_ISING)) / 2
BORDE  <- V_DISC > 0

TABLA_REGIONES_ISING <- do.call(rbind, lapply(seq_along(RHO_0), function(k) do.call(rbind, lapply(c(TRUE, FALSE), function(B) {
  REG <- if (B) BORDE else !BORDE
  E <- CLASIFICAR(Y_ISING[[k]], X_HAT_ISING[[k]], REG)
  data.frame(`$\\rho_0$` = RHO_0[k], Región = if (B) "Borde" else "Homogénea",
             `Píxeles` = sum(REG), `$E_0$` = E[["E0"]], `$N_R$` = E[["NR"]], `$N_P$` = E[["NP"]],
             `$N_I$` = E[["NI"]], `Recuperación (\\%)` = E[["TR"]], `Exactitud final (\\%)` = E[["AF"]],
             `Incertidumbre media` = mean(INCERT_ISING[[k]][REG]),
             `\\% de los errores finales` = 100 * E[["EF"]] / EVAL_ISING["EF", k],
             check.names = FALSE)
}))))
GUARDAR_TABLA(TABLA_REGIONES_ISING, file.path(TABLAS$S3_2, "tabla_regiones_ising"),
              TITULO = paste0("Restauración por región: bordes (", sum(BORDE), " píxeles, ",
                              round(100 * mean(BORDE), 2), " \\%) y regiones homogéneas."),
              ETIQUETA = "regiones-ising", DEC = 3, ESCAPAR = FALSE)

DIBUJAR_BORDES_ISING <- function() {
  par(mfrow = c(1, 4), mar = c(0.5, 0.5, 2, 0.5))
  DIBUJAR_GRIS(ifelse(BORDE, 0, 1), "Bordes originales")
  for (k in seq_along(RHO_0))
    DIBUJAR_GRIS(ifelse(X_HAT_ISING[[k]] != X0_ISING, 0, 1), bquote("Errores, " * rho[0] == .(RHO_0[k])))
}
GUARDAR_FIGURA(DIBUJAR_BORDES_ISING(), file.path(FIGURAS$S3_2, "bordes_errores_ising.pdf"), ANCHO = 9, ALTO = 2.6)

##==== 3.2.6 SENSIBILIDAD A beta FIJO (rho_0 = 0.10) ====
#CON beta Y rho FIJOS SOLO SE ACTUALIZA x (NO HACE FALTA EL INTERCAMBIO). EXPLORA p(x | y, beta, rho)
MCMC_BETA_FIJO <- function(Y, BETA, RHO, INI, SEMILLA_CADENA, CADENA, N_ITER, N_CAL) {
  set.seed(SEMILLA_CADENA)
  X <- INI$X; LOGIT <- Y * log((1 - RHO) / RHO)
  SUMA_POS <- numeric(P); S_CAD <- numeric(N_ITER); INICIO <- Sys.time()
  for (t in 1:N_ITER) {
    X <- BARRIDO_ISING(X, BETA, LOGIT)
    S_CAD[t] <- S_ISING(X)
    if (t > N_CAL) SUMA_POS <- SUMA_POS + (X == 1)
  }
  list(CAD = cbind(S = S_CAD), SUMA_POS = SUMA_POS, N_SUMA = N_ITER - N_CAL,
       TIEMPO = as.numeric(difftime(Sys.time(), INICIO, units = "secs")))
}

N_ITER_FIJO <- if (MODO_PRUEBA) 200 else 2000
N_CAL_FIJO  <- if (MODO_PRUEBA) 50 else 500
BETA_HAT    <- mean(JUNTAR(RES_FINAL_ISING[[2]], "BETA"))
RHO_HAT     <- mean(JUNTAR(RES_FINAL_ISING[[2]], "RHO"))
BETAS_FIJOS <- c(0, 0.25, BETA_HAT, 0.65, 0.90)
set.seed(SEMILLA + 5000)
INI_FIJO <- list(list(X = Y_ISING[[2]]), list(X = 2 * (runif(P) < 0.5) - 1))   #OBSERVADA Y ALEATORIA

RES_FIJO <- lapply(seq_along(BETAS_FIJOS), function(b)
  CORRER_CADENAS(paste0("final_ising_beta_fijo_", b), MCMC_BETA_FIJO, INI_FIJO,
                 SEMILLAS = SEMILLA + 5000 + 10 * b + 1:2,
                 ARGS = list(Y = Y_ISING[[2]], BETA = BETAS_FIJOS[b], RHO = RHO_HAT,
                             N_ITER = N_ITER_FIJO, N_CAL = N_CAL_FIJO)))

PI_FIJO <- lapply(RES_FIJO, function(RES) rowMeans(sapply(RES, function(R) R$SUMA_POS / R$N_SUMA)))
XH_FIJO <- lapply(PI_FIJO, function(PI) ifelse(PI >= 0.5, 1, -1))

#VERIFICACION CON beta = 0: pi_i = 1 - rho SI y_i = +1 Y pi_i = rho SI y_i = -1
DIF_BETA_0 <- mean(abs(PI_FIJO[[1]] - ifelse(Y_ISING[[2]] == 1, 1 - RHO_HAT, RHO_HAT)))
message("Verificacion beta = 0: diferencia media con la probabilidad teorica = ", signif(DIF_BETA_0, 3))

TABLA_BETA_FIJO <- do.call(rbind, lapply(seq_along(BETAS_FIJOS), function(b) {
  G  <- CLASIFICAR(Y_ISING[[2]], XH_FIJO[[b]])
  EB <- CLASIFICAR(Y_ISING[[2]], XH_FIJO[[b]], BORDE)
  EH <- CLASIFICAR(Y_ISING[[2]], XH_FIJO[[b]], !BORDE)
  S_XH <- S_ISING(XH_FIJO[[b]])
  data.frame(`$\\beta$` = BETAS_FIJOS[b], `$N_R$` = G[["NR"]], `$N_P$` = G[["NP"]], `$N_I$` = G[["NI"]],
             `$E_f$` = G[["EF"]], `Exactitud (\\%)` = G[["AF"]],
             `Recup. bordes (\\%)` = EB[["TR"]], `Recup. homog. (\\%)` = EH[["TR"]], `$N_I$ en bordes` = EB[["NI"]],
             `Incert. media` = mean(PI_FIJO[[b]] * (1 - PI_FIJO[[b]])),
             `$S(\\hat{\\mathbf{x}})$` = S_XH, `$N_D$` = (N_ARISTAS - S_XH) / 2,
             `$\\hat R(S)$` = gelman.diag(A_MCMC(RES_FIJO[[b]], "S", N_CAL_FIJO), autoburnin = FALSE)$psrf[1, 1],
             check.names = FALSE)
}))
GUARDAR_TABLA(TABLA_BETA_FIJO, file.path(TABLAS$S3_2, "tabla_beta_fijo_ising"),
              TITULO = paste0("Restauración con $\\beta$ fijo y $\\rho = ", round(RHO_HAT, 4),
                              "$ ($\\rho_0 = 0.10$; 2 cadenas de ", N_ITER_FIJO, " iteraciones, ",
                              N_CAL_FIJO, " de calentamiento). La original solo se usa para evaluar."),
              ETIQUETA = "beta-fijo-ising", DEC = 3, ESCAPAR = FALSE)

DIBUJAR_BETA_FIJO <- function() {
  par(mfrow = c(1, length(BETAS_FIJOS)), mar = c(0.5, 0.5, 2, 0.5))
  for (b in seq_along(BETAS_FIJOS))
    DIBUJAR_GRIS(A_GRIS_ISING(XH_FIJO[[b]]), bquote(beta == .(round(BETAS_FIJOS[b], 3))))
}
GUARDAR_FIGURA(DIBUJAR_BETA_FIJO(), file.path(FIGURAS$S3_2, "beta_fijo_ising.pdf"), ANCHO = 10, ALTO = 2.4)

print(TABLA_POSTERIOR_ISING, digits = 4)
print(data.frame(Indicador = rownames(EVAL_ISING), round(EVAL_ISING, 2)))
print(TABLA_REGIONES_ISING, digits = 3)
print(TABLA_BETA_FIJO, digits = 3)
message("Resultados Ising listos")
