#===== 3.2.P PILOTO DEL MODELO DE ISING =====
#REQUIERE: 03.2 ISING.R
#ESCENARIO rho_0 = 0.10; UNA CORRIDA DE N_CADENAS CADENAS POR CADA INICIO AUXILIAR Y CADA K.
#LAS CORRIDAS "ACTUAL" CONSERVAN EL NOMBRE piloto_ising_K* DEL PRIMER PILOTO (SE CARGAN, NO SE REPITEN)

Y_PILOTO_ISING   <- Y_ISING[[2]]
INI_PILOTO_ISING <- VALORES_INICIALES_ISING(Y_PILOTO_ISING, SEMILLA + 1000)

PARAM_ISING <- c("BETA", "RHO", "LOGVER")
ETIQ_ISING  <- list(quote(beta), quote(rho), "Log-verosimilitud")
TEX_ISING   <- c("$\\beta$", "$\\rho$", "Log-verosimilitud")

CONFIG_PILOTO_ISING <- expand.grid(K = K_PILOTO, INICIO_AUX = INICIOS_AUX, stringsAsFactors = FALSE)
CONFIG_PILOTO_ISING <- subset(CONFIG_PILOTO_ISING, INICIO_AUX != "ACTUAL" | K %in% K_ACTUAL)
CONFIG_PILOTO_ISING$NOMBRE <- with(CONFIG_PILOTO_ISING,
  ifelse(INICIO_AUX == "ACTUAL", paste0("piloto_ising_K", K), paste0("piloto_ising_tablero_K", K)))
CONFIG_PILOTO_ISING$ETIQUETA <- with(CONFIG_PILOTO_ISING, paste0(tolower(INICIO_AUX), "_K", K))

##==== CORRIDAS ====
RES_PILOTO_ISING <- lapply(seq_len(nrow(CONFIG_PILOTO_ISING)), function(i) {
  C <- CONFIG_PILOTO_ISING[i, ]
  CORRER_CADENAS(C$NOMBRE, MCMC_ISING, INI_PILOTO_ISING,
                 SEMILLAS = SEMILLA + 1000 + 100 * match(C$K, K_PILOTO) + 1:N_CADENAS,
                 ARGS = list(Y = Y_PILOTO_ISING, H = H_ISING, N_ITER = N_ITER_PILOTO,
                             N_CAL = N_ADAPT, K = C$K, INICIO_AUX = C$INICIO_AUX))
})
names(RES_PILOTO_ISING) <- CONFIG_PILOTO_ISING$ETIQUETA

##==== DIAGNOSTICOS POR CORRIDA ====
#SI NINGUN CORTE CUMPLE R-HAT < 1.01, SE USA LA MITAD DEL PILOTO PARA LAS TABLAS
DIAG_PILOTO_ISING <- lapply(RES_PILOTO_ISING, function(RES) {
  CURVA <- RHAT_POR_CORTE(RES, PARAM_ISING)
  CAL   <- CALENTAMIENTO_SUGERIDO(CURVA)
  CAL_USO <- if (is.na(CAL)) N_ITER_PILOTO / 2 else CAL
  list(CURVA = CURVA, CAL = CAL, CAL_USO = CAL_USO, TABLA = DIAGNOSTICAR(RES, PARAM_ISING, CAL_USO))
})

for (i in seq_len(nrow(CONFIG_PILOTO_ISING))) {
  C <- CONFIG_PILOTO_ISING[i, ]
  GUARDAR_DIAGNOSTICO(DIAG_PILOTO_ISING[[i]]$TABLA, TEX_ISING,
                      file.path(TABLAS$PILOTO, paste0("diagnostico_ising_", C$ETIQUETA)),
                      TITULO = paste0("Diagnósticos del piloto del modelo de Ising: inicio auxiliar ",
                                      tolower(C$INICIO_AUX), ", $K = ", C$K, "$ ($\\rho_0 = 0.10$, ",
                                      N_CADENAS, " cadenas)."),
                      ETIQUETA = paste0("diag-ising-", C$ETIQUETA))
}

##==== COMPARACION DE K E INICIO AUXILIAR ====
TABLA_K_ISING <- do.call(rbind, lapply(seq_len(nrow(CONFIG_PILOTO_ISING)), function(i) {
  D   <- DIAG_PILOTO_ISING[[i]]
  B   <- D$TABLA[D$TABLA$Parámetro == "BETA", ]
  R   <- D$TABLA[D$TABLA$Parámetro == "RHO", ]
  RES <- RES_PILOTO_ISING[[i]]
  SEG <- mean(sapply(RES, `[[`, "TIEMPO")) / N_ITER_PILOTO
  data.frame(`Inicio aux.`            = tolower(CONFIG_PILOTO_ISING$INICIO_AUX[i]),
             `$K$`                    = CONFIG_PILOTO_ISING$K[i],
             `Calent.`                = D$CAL,
             `$\\hat\\beta$`          = B$Media,
             `$Q_{2.5}$`              = B$Q2.5,
             `$Q_{97.5}$`             = B$Q97.5,
             `$\\hat\\rho$`           = R$Media,
             `$n_{\\text{eff}}(\\beta)$` = B$n_eff,
             `$\\hat R(\\beta)$`      = B$Rhat,
             `$r_1(\\beta)$` = B$ACF1,
             `Acept.`                 = mean(sapply(RES, `[[`, "TASA")),
             `$\\delta$`              = mean(sapply(RES, `[[`, "DELTA")),
             `s/iter.`                = SEG,
             `Iter./cadena`           = B$Iter_necesarias,
             `Horas final`            = (D$CAL_USO + B$Iter_necesarias) * SEG / 3600,
             check.names = FALSE)
}))

GUARDAR_TABLA(TABLA_K_ISING, file.path(TABLAS$PILOTO, "tabla_K_ising"),
              TITULO = paste0("Sensibilidad al número de barridos $K$ y al inicio de la imagen auxiliar ",
                              "(piloto, $\\rho_0 = 0.10$, ", N_CADENAS, " cadenas de ", N_ITER_PILOTO,
                              " iteraciones). Iter./cadena: iteraciones por cadena para $n_{\\text{eff}} = ",
                              ESS_OBJETIVO, "$; Horas final: tiempo estimado por cadena."),
              ETIQUETA = "piloto-K-ising", DEC = 3, ESCAPAR = FALSE)

##==== FIGURAS ====
for (i in seq_len(nrow(CONFIG_PILOTO_ISING))) {
  E <- CONFIG_PILOTO_ISING$ETIQUETA[i]
  GUARDAR_FIGURA(DIBUJAR_CADENAS(RES_PILOTO_ISING[[i]], PARAM_ISING, ETIQ_ISING, DIAG_PILOTO_ISING[[i]]$CAL_USO),
                 file.path(FIGURAS$PILOTO, paste0("cadenas_ising_", E, ".pdf")), ANCHO = 8, ALTO = 7)
  GUARDAR_FIGURA(DIBUJAR_RHAT(DIAG_PILOTO_ISING[[i]]$CURVA, ETIQ_ISING, DIAG_PILOTO_ISING[[i]]$CAL_USO),
                 file.path(FIGURAS$PILOTO, paste0("rhat_ising_", E, ".pdf")), ANCHO = 6, ALTO = 4)
}

#DENSIDAD POSTERIOR DE beta POR K: UN PANEL POR INICIO AUXILIAR, CADA UNO CON SU PROPIO EJE Y SOLO SUS K.
#COLOR Y TIPO DE LINEA DISTINTOS PARA QUE SE VEAN LAS CURVAS AUNQUE SE SUPERPONGAN
DIBUJAR_BETA_K <- function() {
  par(mfrow = c(1, length(INICIOS_AUX)), mar = c(4, 4.5, 2, 1))
  COL <- brewer.pal(max(3, length(K_PILOTO)), "Set1")[seq_along(K_PILOTO)]
  LTY <- c(1, 2, 4, 3, 5)[seq_along(K_PILOTO)]
  DENS <- lapply(seq_len(nrow(CONFIG_PILOTO_ISING)), function(i)
    density(as.matrix(A_MCMC(RES_PILOTO_ISING[[i]], "BETA", DIAG_PILOTO_ISING[[i]]$CAL_USO))[, 1]))
  for (INI in INICIOS_AUX) {
    IDX <- which(CONFIG_PILOTO_ISING$INICIO_AUX == INI)
    POS <- match(CONFIG_PILOTO_ISING$K[IDX], K_PILOTO)
    plot(NA, xlim = range(sapply(DENS[IDX], function(d) range(d$x))),
         ylim = c(0, max(sapply(DENS[IDX], function(d) max(d$y)))), las = 1,
         xlab = quote(beta), ylab = "Densidad posterior", main = paste("Inicio auxiliar:", tolower(INI)))
    for (j in seq_along(IDX)) lines(DENS[[IDX[j]]], col = COL[POS[j]], lty = LTY[POS[j]], lwd = 2)
    legend("topright", legend = paste("K =", K_PILOTO[POS]), col = COL[POS], lty = LTY[POS], lwd = 2, bty = "n")
  }
}
DIBUJAR_BETA_K()
GUARDAR_FIGURA(DIBUJAR_BETA_K(), file.path(FIGURAS$PILOTO, "beta_por_K_ising.pdf"), ANCHO = 9, ALTO = 4)

##==== ESTUDIO DE LA CADENA AUXILIAR CON beta FIJO (SIN DATOS) ====
#TRAYECTORIAS DE S(x*) Y |m| = |MEDIA DE x*| DURANTE LOS BARRIDOS, PARA TRES INICIOS
BETAS_AUX   <- c(0.40, 0.47, 0.55)                 #DEBAJO, CERCA Y ENCIMA DEL VALOR CRITICO
N_BARRIDOS  <- if (MODO_PRUEBA) 50 else 500
N_REPLICAS  <- 3
INICIOS_EST <- list(Contaminada = Y_PILOTO_ISING, Aleatoria = NULL, Tablero = X_TABLERO)

set.seed(SEMILLA + 1500)
ESTUDIO_AUX <- do.call(rbind, lapply(BETAS_AUX, function(B) do.call(rbind, lapply(names(INICIOS_EST), function(INI)
  do.call(rbind, lapply(1:N_REPLICAS, function(r) {
    X <- if (INI == "Aleatoria") 2 * (runif(P) < 0.5) - 1 else INICIOS_EST[[INI]]
    S <- M_ABS <- numeric(N_BARRIDOS)
    for (k in 1:N_BARRIDOS) { X <- BARRIDO_ISING(X, B); S[k] <- S_ISING(X); M_ABS[k] <- abs(mean(X)) }
    data.frame(BETA = B, INICIO = INI, REPLICA = r, BARRIDO = 1:N_BARRIDOS, S = S, M_ABS = M_ABS)
  }))))))

#RESUMEN DEL ULTIMO 20 % DE LOS BARRIDOS (EQUILIBRIO APROXIMADO)
TABLA_AUX_ISING <- ESTUDIO_AUX |>
  filter(BARRIDO > 0.8 * N_BARRIDOS) |>
  group_by(`$\\beta$` = BETA, Inicio = INICIO) |>
  summarise(`$\\bar S$` = mean(S), `DE de $S$` = sd(S), `$\\overline{|m|}$` = mean(M_ABS), .groups = "drop") |>
  as.data.frame(check.names = FALSE)

GUARDAR_TABLA(TABLA_AUX_ISING, file.path(TABLAS$PILOTO, "tabla_aux_ising"),
              TITULO = paste0("Cadena auxiliar sin datos con $\\beta$ fijo: promedios de $S(\\mathbf{x}^*)$ y de ",
                              "$|m|$ en los barridos ", 0.8 * N_BARRIDOS + 1, " a ", N_BARRIDOS, " (",
                              N_REPLICAS, " réplicas por inicio)."),
              ETIQUETA = "aux-ising", DEC = 3, ESCAPAR = FALSE)

DIBUJAR_AUX_ISING <- function() {
  par(mfrow = c(2, length(BETAS_AUX)), mar = c(4, 4.5, 2, 1))
  COL <- setNames(brewer.pal(3, "Dark2"), names(INICIOS_EST))
  for (VAR in c("S", "M_ABS")) for (B in BETAS_AUX) {
    D <- ESTUDIO_AUX[ESTUDIO_AUX$BETA == B, ]
    plot(NA, xlim = c(1, N_BARRIDOS), ylim = range(ESTUDIO_AUX[[VAR]]), log = "x", las = 1,
         xlab = "Barrido", ylab = if (VAR == "S") quote(S(x^"*")) else quote("|m|"),
         main = bquote(beta == .(B)))
    for (INI in names(INICIOS_EST)) for (r in 1:N_REPLICAS) {
      Dr <- D[D$INICIO == INI & D$REPLICA == r, ]
      lines(Dr$BARRIDO, Dr[[VAR]], col = COL[INI])
    }
    if (B == BETAS_AUX[1]) legend("topleft", legend = names(COL), col = COL, lty = 1, bty = "n", cex = 0.8)
  }
}
GUARDAR_FIGURA(DIBUJAR_AUX_ISING(), file.path(FIGURAS$PILOTO, "cadena_auxiliar_ising.pdf"), ANCHO = 9, ALTO = 6)

print(TABLA_K_ISING, digits = 3)
print(TABLA_AUX_ISING, digits = 4)
message("Piloto Ising listo")
