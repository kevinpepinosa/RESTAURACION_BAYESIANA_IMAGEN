#===== 3.4.P PILOTO DEL MODELO GAUSSIANO MULTIVARIADO =====
#REQUIERE: 03.4 RGB.R
#ESCENARIO sigma_0 = 0.10. CORRIDAS SIN PASO DE REESCALAMIENTO (CHOLESKY Y VALORES PROPIOS) Y CON PASO DE REESCALAMIENTO,
#TODAS CON LAS MISMAS SEMILLAS

Y_PILOTO_RGB <- Y_RGB[[2]]

PARAM_RGB <- setdiff(NOMBRES_RGB, "TR")
TEX_RGB   <- c("$\\lambda$", paste0("$\\mu_", 1:3, "$"),
               paste0("$\\Sigma_{", ELEM_NOMBRES, "}$"), paste0("$\\Omega_{", ELEM_NOMBRES, "}$"),
               "Log-verosimilitud",
               paste0("$x_{(", rep(COORD_SEL[, 1], each = 3), ",", rep(COORD_SEL[, 2], each = 3), ")}^{",
                      c("R", "G", "B"), "}$"))

#PARAMETROS PRINCIPALES PARA FIGURAS Y PARA ELEGIR EL CALENTAMIENTO
FIG1_RGB  <- c("LAMBDA", "SIGMA11", "SIGMA22", "SIGMA33", "LOGVER")
ETIQ1_RGB <- list(quote(lambda), quote(Sigma[11]), quote(Sigma[22]), quote(Sigma[33]), "Log-verosimilitud")
FIG2_RGB  <- c("MU1", "MU2", "MU3", "OMEGA11", "OMEGA22", "OMEGA33")
ETIQ2_RGB <- list(quote(mu[1]), quote(mu[2]), quote(mu[3]), quote(Omega[11]), quote(Omega[22]), quote(Omega[33]))

##==== CORRIDAS SIN PASO DE REESCALAMIENTO: UNA POR METODO DEL LOG-DETERMINANTE ====
RES_PILOTO_RGB_METODOS <- lapply(METODOS_DET, function(MET)
  CORRER_CADENAS(paste0("piloto_rgb_", tolower(MET)), MCMC_RGB, VALORES_INICIALES_RGB(Y_PILOTO_RGB),
                 SEMILLAS = SEMILLA + 3000 + 1:N_CADENAS,
                 ARGS = list(Y = Y_PILOTO_RGB, H = H_RGB, N_ITER = N_ITER_PILOTO, N_CAL = N_ADAPT,
                             METODO_DET = MET, CRESTA = FALSE)))
names(RES_PILOTO_RGB_METODOS) <- METODOS_DET
RES_SIN_CRESTA <- RES_PILOTO_RGB_METODOS[["VALORES_PROPIOS"]]

##==== CORRIDA CON PASO DE REESCALAMIENTO (MISMAS SEMILLAS) ====
RES_PILOTO_RGB <- CORRER_CADENAS("piloto_rgb_cresta", MCMC_RGB, VALORES_INICIALES_RGB(Y_PILOTO_RGB),
                                 SEMILLAS = SEMILLA + 3000 + 1:N_CADENAS,
                                 ARGS = list(Y = Y_PILOTO_RGB, H = H_RGB, N_ITER = N_ITER_PILOTO, N_CAL = N_ADAPT,
                                             METODO_DET = METODO_DET_FINAL, CRESTA = TRUE))

##==== DIAGNOSTICOS ====
CURVA_RGB   <- RHAT_POR_CORTE(RES_PILOTO_RGB, c(FIG1_RGB, FIG2_RGB))
CAL_RGB     <- CALENTAMIENTO_SUGERIDO(CURVA_RGB)
CAL_USO_RGB <- if (is.na(CAL_RGB)) N_ITER_PILOTO / 2 else CAL_RGB
DIAG_RGB    <- DIAGNOSTICAR(RES_PILOTO_RGB, PARAM_RGB, CAL_USO_RGB)

GUARDAR_DIAGNOSTICO(DIAG_RGB, TEX_RGB, file.path(TABLAS$PILOTO, "diagnostico_rgb"),
                    TITULO = paste0("Diagnósticos de convergencia del piloto del modelo gaussiano multivariado ",
                                    "($\\sigma_0 = 0.10$, ", N_CADENAS, " cadenas, calentamiento de ",
                                    CAL_USO_RGB, " iteraciones)."),
                    ETIQUETA = "diag-rgb")

GUARDAR_TABLA(RESUMIR_DIAGNOSTICOS(DIAG_RGB), file.path(TABLAS$PILOTO, "resumen_diagnostico_rgb"),
              TITULO = "Resumen de los diagnósticos de todos los parámetros del piloto del modelo gaussiano multivariado.",
              ETIQUETA = "resumen-diag-rgb", DEC = 4, ESCAPAR = FALSE)

TABLA_MH_RGB <- data.frame(
  Paso              = c("$\\lambda$", "Reescalamiento $(\\lambda, \\boldsymbol{\\Omega})$"),
  `Aceptación`      = rowMeans(sapply(RES_PILOTO_RGB, `[[`, "TASA")),
  `$\\delta$ final` = rowMeans(sapply(RES_PILOTO_RGB, `[[`, "DELTA")),
  `s/iter.`         = mean(sapply(RES_PILOTO_RGB, `[[`, "TIEMPO")) / N_ITER_PILOTO,
  check.names = FALSE)
GUARDAR_TABLA(TABLA_MH_RGB, file.path(TABLAS$PILOTO, "tabla_mh_rgb"),
              TITULO = "Tasas de aceptación y desviaciones finales de las propuestas de Metropolis--Hastings (promedio de las cadenas).",
              ETIQUETA = "mh-rgb", DEC = 4, ESCAPAR = FALSE)

TABLA_METODOS_RGB <- COMPARAR_METODOS(RES_PILOTO_RGB_METODOS, PARAM_RGB)
GUARDAR_TABLA(TABLA_METODOS_RGB, file.path(TABLAS$PILOTO, "tabla_metodos_det_rgb"),
              TITULO = paste0("Log-determinante por Cholesky dispersa y por valores propios en el piloto del modelo gaussiano multivariado ",
                              "(mismas semillas): tiempo por iteración, aceleración y máxima diferencia entre las cadenas."),
              ETIQUETA = "metodos-det-rgb", DEC = 4, ESCAPAR = FALSE)
print(TABLA_METODOS_RGB)

##==== EFECTO DEL PASO DE REESCALAMIENTO: MISMOS DIAGNOSTICOS SIN Y CON EL PASO ====
PAR_CRESTA <- c("LAMBDA", "OMEGA11", "OMEGA22", "OMEGA33", "SIGMA11", "LOGVER")
DIAG_SIN   <- DIAGNOSTICAR(RES_SIN_CRESTA, PAR_CRESTA, CAL_USO_RGB)
DIAG_CON   <- DIAG_RGB[match(PAR_CRESTA, DIAG_RGB$Parámetro), ]
TABLA_CRESTA_RGB <- data.frame(
  Parámetro = TEX_RGB[match(PAR_CRESTA, PARAM_RGB)],
  `Media sin` = DIAG_SIN$Media, `Media con` = DIAG_CON$Media,
  `$n_{\\text{eff}}$ sin` = DIAG_SIN$n_eff, `$n_{\\text{eff}}$ con` = DIAG_CON$n_eff,
  `$r_1$ sin` = DIAG_SIN$ACF1, `$r_1$ con` = DIAG_CON$ACF1,
  `$\\hat R$ sin` = DIAG_SIN$Rhat, `$\\hat R$ con` = DIAG_CON$Rhat,
  check.names = FALSE)
GUARDAR_TABLA(TABLA_CRESTA_RGB, file.path(TABLAS$PILOTO, "tabla_cresta_rgb"),
              TITULO = paste0("Diagnósticos del piloto del modelo gaussiano multivariado sin y con el paso de reescalamiento ",
                              "(mismas semillas; calentamiento de ", CAL_USO_RGB, " iteraciones)."),
              ETIQUETA = "cresta-rgb", DEC = 3, ESCAPAR = FALSE)
print(TABLA_CRESTA_RGB, digits = 3)

#TRAZAS DE lambda SIN Y CON EL PASO (ESCALA LOG)
DIBUJAR_CRESTA_RGB <- function() {
  par(mfrow = c(1, 2), mar = c(4, 4.5, 2, 1))
  YL <- range(sapply(c(RES_SIN_CRESTA, RES_PILOTO_RGB), function(R) range(R$CAD[, "LAMBDA"])))
  for (j in 1:2) {
    RES <- list(RES_SIN_CRESTA, RES_PILOTO_RGB)[[j]]
    matplot(sapply(RES, function(R) R$CAD[, "LAMBDA"]), type = "l", lty = 1, col = COLORES_CADENAS,
            log = "y", ylim = YL, las = 1, xlab = "Iteración", ylab = quote(lambda),
            main = c("Sin paso de reescalamiento", "Con paso de reescalamiento")[j])
  }
}
GUARDAR_FIGURA(DIBUJAR_CRESTA_RGB(), file.path(FIGURAS$PILOTO, "cresta_rgb.pdf"), ANCHO = 9, ALTO = 3.8)

##==== FIGURAS ====
GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_PILOTO_RGB, FIG1_RGB, ETIQ1_RGB, CAL_USO_RGB,
                               LOGY = c(TRUE, TRUE, TRUE, TRUE, FALSE)),
               file.path(FIGURAS$PILOTO, "cadenas_rgb_1.pdf"), ANCHO = 8, ALTO = 11)
GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_PILOTO_RGB, FIG2_RGB, ETIQ2_RGB, CAL_USO_RGB,
                               LOGY = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)),
               file.path(FIGURAS$PILOTO, "cadenas_rgb_2.pdf"), ANCHO = 8, ALTO = 13)
GUARDAR_FIGURA(DIBUJAR_RHAT(CURVA_RGB, c(ETIQ1_RGB, ETIQ2_RGB), CAL_USO_RGB),
               file.path(FIGURAS$PILOTO, "rhat_rgb.pdf"), ANCHO = 6, ALTO = 4)

message("Calentamiento sugerido (RGB): ", CAL_RGB)
print(RESUMIR_DIAGNOSTICOS(DIAG_RGB), digits = 4)
message("Piloto RGB listo")
