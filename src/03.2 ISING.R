#===== 3.2 IMAGEN BINARIA: MODELO DE ISING =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR_DATOS.R, 02_GRAFO.R

X0_ISING <- CABALLO_ISING_VECTOR   #IMAGEN VERDADERA (+1 NEGRO, -1 BLANCO)

#PASAR UN VECTOR +1/-1 A [0, 1] PARA GRAFICAR: +1 (NEGRO) -> 0 Y -1 (BLANCO) -> 1
A_GRIS_ISING <- function(X) (1 - X) / 2

#S(x): SUMA DE x_i x_j SOBRE LAS ARISTAS (CADA PAREJA UNA VEZ)
S_ISING <- function(X) sum(X[PIXEL_i] * X[VECINO_j])

##==== 3.2.1 CONTAMINACION ====
CONTAMINAR_BINARIA <- function(X, RHO_0, SEMILLA_ESCENARIO) {
  set.seed(SEMILLA_ESCENARIO)
  CAMBIA <- runif(length(X)) < RHO_0
  ifelse(CAMBIA, -X, X)
}

ESCENARIOS_ISING <- data.frame(RHO_0   = c(0.05, 0.10, 0.20),
                               SEMILLA = SEMILLA + c(1, 0, 2))

Y_ISING <- lapply(1:3, function(k)
  CONTAMINAR_BINARIA(X0_ISING, ESCENARIOS_ISING$RHO_0[k], ESCENARIOS_ISING$SEMILLA[k]))

DIBUJAR_CONTAMINACION_CABALLO <- function() {
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
  DIBUJAR_GRIS(A_GRIS_ISING(X0_ISING), "Original")
  DIBUJAR_GRIS(A_GRIS_ISING(Y_ISING[[2]]), expression("Contaminada (" * rho[0] == 0.10 * ")"))
}
GUARDAR_FIGURA(DIBUJAR_CONTAMINACION_CABALLO(),
               file.path(FIGURAS$S3_2, "contaminacion_caballo.pdf"), ANCHO = 6, ALTO = 3.3)

##==== 3.2.3 HIPERPARAMETROS ====
#beta ~ Gamma(5, 10.6): MEDIA 0.47, CERCA DEL VALOR CRITICO DEL ISING (~0.44)
#rho ~ Beta(1, 1) TRUNCADA EN (0, 1/2) = UNIFORME(0, 1/2)
H_ISING <- list(A_BETA = 5, B_BETA = 10.6, A_RHO = 1, B_RHO = 1,
                DELTA = 0.05)    #DE INICIAL DE LA PROPUESTA DE beta (SE AJUSTA EN N_ADAPT)

GUARDAR_TABLA(data.frame(
  Parámetro = c("$a_\\beta$", "$b_\\beta$", "$a_\\rho$", "$b_\\rho$"),
  Valor     = as.character(c(H_ISING$A_BETA, H_ISING$B_BETA, H_ISING$A_RHO, H_ISING$B_RHO)),
  Justificación = c("Media previa de $\\beta$: 5/10.6 = 0.47",
                    "Cerca del valor crítico 0.44 del modelo de Ising",
                    "Beta(1,1) truncada = Uniforme(0, 1/2)",
                    "Todo nivel de ruido menor a 50 \\% igual de plausible")),
  file.path(TABLAS$S3_2, "tabla_hiperparametros_ising"),
  TITULO = "Hiperparámetros del modelo de Ising.",
  ETIQUETA = "hiper-ising", ESCAPAR = FALSE)

##==== 3.2.3 ALGORITMO MCMC ====
#UN BARRIDO DE GIBBS SOBRE X (DOS MITADES DEL TABLERO).
#LOGIT_DATO = y_i log((1 - rho) / rho); SIN DATOS (IMAGEN AUXILIAR) VALE 0
BARRIDO_ISING <- function(X, BETA, LOGIT_DATO = numeric(P)) {
  for (C in TABLERO) {
    S <- SUMA_VECINOS(X)[C]                                    #s_i
    PROB <- plogis(2 * BETA * S + LOGIT_DATO[C])               #Pr(X_i = +1 | ...) = 1/(1 + e^{-2h_i})
    X[C] <- 2 * (runif(length(C)) < PROB) - 1
  }
  X
}

#IMAGEN AUXILIAR: "TABLERO" (TRAS UN BARRIDO QUEDA CASI HOMOGENEA, CERCA DEL EQUILIBRIO SI beta > 0.44)
#O "ACTUAL" (LA x DE LA ITERACION; SE USA SOLO COMO COMPARACION EN EL PILOTO)
X_TABLERO <- ifelse(CLASE_TABLERO == 0, 1, -1)

#SE GUARDAN EN CADA ITERACION: beta, rho, LA LOG-VEROSIMILITUD Y LOS ESTADISTICOS SUFICIENTES S(x) Y n_d
MCMC_ISING <- function(Y, H, INI, SEMILLA_CADENA, CADENA, N_ITER, N_CAL, K, INICIO_AUX = "TABLERO") {
  set.seed(SEMILLA_CADENA)
  X <- INI$X; BETA <- INI$BETA; RHO <- INI$RHO; DELTA <- H$DELTA

  CAD <- matrix(NA_real_, N_ITER, 5, dimnames = list(NULL, c("BETA", "RHO", "LOGVER", "S", "N_D")))
  SUMA_POS <- numeric(P)
  ACEPTA <- 0; LOTE <- 0
  INICIO <- Sys.time()

  for (t in 1:N_ITER) {
    #1. X | ... : GIBBS POR BLOQUES
    X <- BARRIDO_ISING(X, BETA, Y * log((1 - RHO) / RHO))

    #2. rho | ... ~ Beta(a + n_d, b + P - n_d) TRUNCADA EN (0, 1/2) (METODO DE LA INVERSA)
    N_D <- sum(Y != X)
    A_P <- H$A_RHO + N_D
    B_P <- H$B_RHO + P - N_D
    RHO <- qbeta(runif(1) * pbeta(0.5, A_P, B_P), A_P, B_P)

    #3. beta | ... : ALGORITMO DE INTERCAMBIO APROXIMADO CON K BARRIDOS
    S_X <- S_ISING(X)
    BETA_P <- BETA + rnorm(1, 0, DELTA)
    if (BETA_P > 0) {
      X_AUX <- if (INICIO_AUX == "TABLERO") X_TABLERO else X
      for (k in seq_len(K)) X_AUX <- BARRIDO_ISING(X_AUX, BETA_P)
      LOG_ALFA <- dgamma(BETA_P, H$A_BETA, H$B_BETA, log = TRUE) -
                  dgamma(BETA,   H$A_BETA, H$B_BETA, log = TRUE) +
                  (BETA_P - BETA) * (S_X - S_ISING(X_AUX))
      if (log(runif(1)) < LOG_ALFA) {
        BETA <- BETA_P
        LOTE <- LOTE + 1
        if (t > N_ADAPT) ACEPTA <- ACEPTA + 1
      }
    }

    #AJUSTE DE delta SOLO EN LAS PRIMERAS N_ADAPT ITERACIONES
    if (t <= N_ADAPT && t %% 50 == 0) { DELTA <- ADAPTAR(DELTA, LOTE / 50); LOTE <- 0 }

    CAD[t, ] <- c(BETA, RHO, N_D * log(RHO) + (P - N_D) * log(1 - RHO), S_X, N_D)
    if (t > N_CAL) SUMA_POS <- SUMA_POS + (X == 1)
    AVANCE(t, N_ITER, INICIO, paste0("Ising ", INICIO_AUX, " K=", K, " cadena ", CADENA))
  }

  list(CAD = CAD, SUMA_POS = SUMA_POS, N_SUMA = N_ITER - N_CAL,
       TASA = ACEPTA / (N_ITER - N_ADAPT), DELTA = DELTA,
       TIEMPO = as.numeric(difftime(Sys.time(), INICIO, units = "secs")))
}

##==== 3.2.3 VALORES INICIALES DISPERSOS ====
#beta: CUANTILES 5 % A 95 % DE LA PREVIA; rho: REPARTIDO EN (0, 1/2);
#X: CONTAMINADA, ALEATORIA, TABLERO Y CONTAMINADA CON 25 % MAS DE RUIDO
VALORES_INICIALES_ISING <- function(Y, SEMILLA_INI) {
  set.seed(SEMILLA_INI)
  X_INI <- list(Y,
                2 * (runif(P) < 0.5) - 1,
                ifelse(CLASE_TABLERO == 0, 1, -1),
                ifelse(runif(P) < 0.25, -Y, Y))
  BETA_INI <- qgamma(seq(0.05, 0.95, length.out = N_CADENAS), H_ISING$A_BETA, H_ISING$B_BETA)
  RHO_INI  <- seq(0.05, 0.45, length.out = N_CADENAS)
  lapply(1:N_CADENAS, function(j)
    list(X = X_INI[[(j - 1) %% length(X_INI) + 1]], BETA = BETA_INI[j], RHO = RHO_INI[N_CADENAS + 1 - j]))
}

message("Modelo de Ising definido")
