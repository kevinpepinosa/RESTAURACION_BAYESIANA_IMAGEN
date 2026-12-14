#===== 3.3.P PILOTO DEL MODELO GAUSSIANO ESPACIAL =====
#REQUIERE: 03.3 GRISES.R
#ESCENARIO sigma_0 = 0.10; UNA CORRIDA DE N_CADENAS CADENAS

Y_PILOTO_GRIS <- Y_GRIS[[2]]

PARAM_GRIS <- c("MU", "TAU", "LAMBDA", "SIGMA2", "LOGVER", paste0("X", seq_along(PIX_SEL)))
ETIQ_GRIS  <- c(list(quote(mu), quote(tau), quote(lambda), quote(sigma^2),
                     "Log-verosimilitud"),
                lapply(seq_along(PIX_SEL), function(s) bquote(x[.(s)])))
TEX_GRIS   <- c("$\\mu$", "$\\tau$", "$\\lambda$", "$\\sigma^2$", "Log-verosimilitud",
                paste0("$x_{(", COORD_SEL[, 1], ",", COORD_SEL[, 2], ")}$"))

##==== CORRIDAS: UNA POR METODO DEL LOG-DETERMINANTE, CON LAS MISMAS SEMILLAS ====
RES_PILOTO_GRIS_METODOS <- lapply(METODOS_DET, function(MET)
  CORRER_CADENAS(paste0("piloto_grises_", tolower(MET)), MCMC_GRISES, VALORES_INICIALES_GRISES(Y_PILOTO_GRIS),
                 SEMILLAS = SEMILLA + 2000 + 1:N_CADENAS,
                 ARGS = list(Y = Y_PILOTO_GRIS, H = H_GRIS, N_ITER = N_ITER_PILOTO, N_CAL = N_ADAPT, METODO_DET = MET)))
names(RES_PILOTO_GRIS_METODOS) <- METODOS_DET
RES_PILOTO_GRIS <- RES_PILOTO_GRIS_METODOS[["CHOLESKY"]]   #LOS DIAGNOSTICOS SE HACEN CON EL METODO QUE PIDE EL ENUNCIADO

##==== DIAGNOSTICOS ====
CURVA_GRIS   <- RHAT_POR_CORTE(RES_PILOTO_GRIS, PARAM_GRIS[1:5])
CAL_GRIS     <- CALENTAMIENTO_SUGERIDO(CURVA_GRIS)
CAL_USO_GRIS <- if (is.na(CAL_GRIS)) N_ITER_PILOTO / 2 else CAL_GRIS
DIAG_GRIS    <- DIAGNOSTICAR(RES_PILOTO_GRIS, PARAM_GRIS, CAL_USO_GRIS)

GUARDAR_DIAGNOSTICO(DIAG_GRIS, TEX_GRIS, file.path(TABLAS$PILOTO, "diagnostico_grises"),
                    TITULO = paste0("Diagnósticos de convergencia del piloto del modelo gaussiano espacial ",
                                    "($\\sigma_0 = 0.10$, ", N_CADENAS, " cadenas, calentamiento de ",
                                    CAL_USO_GRIS, " iteraciones)."),
                    ETIQUETA = "diag-grises")

GUARDAR_TABLA(RESUMIR_DIAGNOSTICOS(DIAG_GRIS), file.path(TABLAS$PILOTO, "resumen_diagnostico_grises"),
              TITULO = "Resumen de los diagnósticos de todos los parámetros del piloto del modelo gaussiano espacial.",
              ETIQUETA = "resumen-diag-grises", DEC = 4, ESCAPAR = FALSE)

TABLA_MH_GRIS <- data.frame(
  Parámetro     = c("$\\tau$", "$\\lambda$"),
  `Aceptación`  = rowMeans(sapply(RES_PILOTO_GRIS, `[[`, "TASA")),
  `$\\delta$ final` = rowMeans(sapply(RES_PILOTO_GRIS, `[[`, "DELTA")),
  `s/iter.`     = mean(sapply(RES_PILOTO_GRIS, `[[`, "TIEMPO")) / N_ITER_PILOTO,
  check.names = FALSE)
GUARDAR_TABLA(TABLA_MH_GRIS, file.path(TABLAS$PILOTO, "tabla_mh_grises"),
              TITULO = "Tasas de aceptación y desviaciones finales de las propuestas (promedio de las cadenas).",
              ETIQUETA = "mh-grises", DEC = 4, ESCAPAR = FALSE)

TABLA_METODOS_GRISES <- COMPARAR_METODOS(RES_PILOTO_GRIS_METODOS, PARAM_GRIS)
GUARDAR_TABLA(TABLA_METODOS_GRISES, file.path(TABLAS$PILOTO, "tabla_metodos_det_grises"),
              TITULO = paste0("Log-determinante por Cholesky dispersa y por valores propios en el piloto del modelo gaussiano espacial ",
                              "(mismas semillas): tiempo por iteración, aceleración y máxima diferencia entre las cadenas."),
              ETIQUETA = "metodos-det-grises", DEC = 4, ESCAPAR = FALSE)
print(TABLA_METODOS_GRISES)

##==== FIGURAS ====
GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_PILOTO_GRIS, PARAM_GRIS[1:5], ETIQ_GRIS[1:5], CAL_USO_GRIS,
                               LOGY = c(FALSE, TRUE, TRUE, TRUE, FALSE)),
               file.path(FIGURAS$PILOTO, "cadenas_grises.pdf"), ANCHO = 8, ALTO = 11)
GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_PILOTO_GRIS, PARAM_GRIS[6:10], ETIQ_GRIS[6:10], CAL_USO_GRIS),
               file.path(FIGURAS$PILOTO, "cadenas_pixeles_grises.pdf"), ANCHO = 8, ALTO = 11)
GUARDAR_FIGURA(DIBUJAR_RHAT(CURVA_GRIS, ETIQ_GRIS[1:5], CAL_USO_GRIS),
               file.path(FIGURAS$PILOTO, "rhat_grises.pdf"), ANCHO = 6, ALTO = 4)

message("Calentamiento sugerido (grises): ", CAL_GRIS)
print(DIAG_GRIS, digits = 4)
message("Piloto grises listo")
