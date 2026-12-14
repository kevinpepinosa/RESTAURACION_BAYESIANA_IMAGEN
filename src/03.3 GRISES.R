#===== 3.3 ESCALA DE GRISES: MODELO GAUSSIANO ESPACIAL (GMRF) =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR_DATOS.R, 02_GRAFO.R

X0_GRIS <- CAMARA_VECTOR   #IMAGEN VERDADERA EN [0, 1]

##==== 3.3.1 CONTAMINACION ====
#y_i = x_i + e_i, e_i ~ N(0, sigma_0^2). NO SE RECORTA A [0, 1] (SOLO AL GRAFICAR)
CONTAMINAR_GRIS <- function(X, SIGMA_0, SEMILLA_ESCENARIO) {
  set.seed(SEMILLA_ESCENARIO)
  X + rnorm(length(X), 0, SIGMA_0)
}

ESCENARIOS_GRIS <- data.frame(SIGMA_0 = c(0.05, 0.10, 0.20),
                              SEMILLA = SEMILLA + c(11, 10, 12))

Y_GRIS <- lapply(1:3, function(k)
  CONTAMINAR_GRIS(X0_GRIS, ESCENARIOS_GRIS$SIGMA_0[k], ESCENARIOS_GRIS$SEMILLA[k]))

DIBUJAR_CONTAMINACION_CAMARA <- function() {
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
  DIBUJAR_GRIS(X0_GRIS, "Original")
  DIBUJAR_GRIS(Y_GRIS[[2]], expression("Contaminada (" * sigma[0] == 0.10 * ")"))
}
DIBUJAR_CONTAMINACION_CAMARA()
GUARDAR_FIGURA(DIBUJAR_CONTAMINACION_CAMARA(),
               file.path(FIGURAS$S3_3, "contaminacion_camara.pdf"), ANCHO = 6, ALTO = 3.3)

##==== 3.3.2 LOG-DETERMINANTE DE Q = tau I + lambda L ====
#"CHOLESKY": FACTORIZACION DE CHOLESKY DISPERSA (determinant DE Matrix), SIN INVERTIR Q
#"VALORES_PROPIOS": log|Q| = SUM log(tau + lambda e_jk), CON LOS VALORES PROPIOS DE L (2.9)
I_P <- Diagonal(P)
LOG_DET_Q <- function(TAU, LAMBDA, METODO = "CHOLESKY") {
  if (METODO == "CHOLESKY") as.numeric(determinant(TAU * I_P + LAMBDA * L_SIM, logarithm = TRUE)$modulus)
  else sum(log(TAU + LAMBDA * VALORES_PROPIOS_L))
}
stopifnot(isTRUE(all.equal(LOG_DET_Q(2, 3, "CHOLESKY"), LOG_DET_Q(2, 3, "VALORES_PROPIOS"))))

##==== 3.3.3 HIPERPARAMETROS ====
#PREVIAS POCO INFORMATIVAS: CON P = 16384 PIXELES, LOS DATOS DOMINAN LA POSTERIOR
H_GRIS <- list(M_MU = 0.5, S2_MU = 1,           #mu ~ N(0.5, 1): CENTRO DE [0, 1], MUY DISPERSA
               A_TAU = 1, B_TAU = 0.01,         #tau ~ G(1, 0.01): MEDIA 100, MUY DISPERSA
               A_LAMBDA = 1, B_LAMBDA = 0.01,   #lambda ~ G(1, 0.01)
               A_SIGMA = 0.01, B_SIGMA = 0.01,  #sigma^2 ~ GI(0.01, 0.01): VAGA
               DELTA_TAU = 0.1, DELTA_LAMBDA = 0.1)   #DE INICIALES DE LAS PROPUESTAS EN ESCALA LOG

GUARDAR_TABLA(data.frame(
  Parámetro = c("$m_\\mu$", "$s^2_\\mu$", "$a_\\tau$", "$b_\\tau$", "$a_\\lambda$", "$b_\\lambda$",
                "$a_\\sigma$", "$b_\\sigma$"),
  Valor = as.character(c(H_GRIS$M_MU, H_GRIS$S2_MU, H_GRIS$A_TAU, H_GRIS$B_TAU, H_GRIS$A_LAMBDA,
                         H_GRIS$B_LAMBDA, H_GRIS$A_SIGMA, H_GRIS$B_SIGMA)),
  Justificación = c("Centro del intervalo $[0,1]$", "Previa muy dispersa para $\\mu$",
                    "Previa exponencial", "Muy dispersa (media 100)",
                    "Previa exponencial", "Muy dispersa (media 100)",
                    "Previa vaga para $\\sigma^2$", "Previa vaga para $\\sigma^2$")),
  file.path(TABLAS$S3_3, "tabla_hiperparametros_grises"),
  TITULO = "Hiperparámetros del modelo gaussiano espacial.",
  ETIQUETA = "hiper-grises", ESCAPAR = FALSE)

##==== 3.3.3 ALGORITMO MCMC ====
#PIXELES SELECCIONADOS PARA LOS INTERVALOS DE CREDIBILIDAD (FILA, COLUMNA)
COORD_SEL <- cbind(FILA = c(20, 64, 100, 40, 110), COLUMNA = c(20, 64, 100, 90, 30))
PIX_SEL   <- MATRIZ_POSICIONES[COORD_SEL]

#SE GUARDAN EN CADA ITERACION: PARAMETROS, LOG-VEROSIMILITUD, ESTADISTICOS SUFICIENTES Y PIXELES SELECCIONADOS
NOMBRES_GRIS <- c("MU", "TAU", "LAMBDA", "SIGMA2", "LOGVER", "SS_RES", "SC", "XLX",
                  paste0("X", seq_along(PIX_SEL)))

MCMC_GRISES <- function(Y, H, INI, SEMILLA_CADENA, CADENA, N_ITER, N_CAL, METODO_DET = "CHOLESKY") {
  set.seed(SEMILLA_CADENA)
  X <- INI$X; MU <- INI$MU; SIGMA2 <- INI$SIGMA2; TAU <- INI$TAU; LAMBDA <- INI$LAMBDA
  LD <- LOG_DET_Q(TAU, LAMBDA, METODO_DET)
  D_TAU <- H$DELTA_TAU; D_LAMBDA <- H$DELTA_LAMBDA

  CAD <- matrix(NA_real_, N_ITER, length(NOMBRES_GRIS), dimnames = list(NULL, NOMBRES_GRIS))
  SUMA_X <- SUMA_X2 <- numeric(P)
  ACEPTA <- c(TAU = 0, LAMBDA = 0); LOTE <- c(TAU = 0, LAMBDA = 0)
  INICIO <- Sys.time()

  for (t in 1:N_ITER) {
    #1. X_i | ... ~ N( (y_i/s2 + tau mu + lambda s_i) / prec_i , 1/prec_i ), prec_i = 1/s2 + tau + lambda d_i
    for (C in TABLERO) {
      S    <- SUMA_VECINOS(X)[C]
      PREC <- 1 / SIGMA2 + TAU + LAMBDA * d_i[C]
      X[C] <- rnorm(length(C), (Y[C] / SIGMA2 + TAU * MU + LAMBDA * S) / PREC, 1 / sqrt(PREC))
    }

    #2. sigma^2 | ... ~ GI(a + P/2, b + sum (y - x)^2 / 2)
    SS_RES <- sum((Y - X)^2)
    SIGMA2 <- 1 / rgamma(1, H$A_SIGMA + P / 2, H$B_SIGMA + SS_RES / 2)

    #3. mu | ... ~ N( (m/s2 + tau sum x) / prec, 1/prec ), prec = 1/s2 + tau P
    PREC_MU <- 1 / H$S2_MU + TAU * P
    MU <- rnorm(1, (H$M_MU / H$S2_MU + TAU * sum(X)) / PREC_MU, 1 / sqrt(PREC_MU))

    SC  <- sum((X - MU)^2)                       #sum (x_i - mu)^2
    XLX <- sum((X[PIXEL_i] - X[VECINO_j])^2)     #x' L x

    #4. tau | ... : METROPOLIS-HASTINGS EN ESCALA LOG (INCLUYE EL JACOBIANO)
    TAU_P <- TAU * exp(rnorm(1, 0, D_TAU))
    LD_P  <- LOG_DET_Q(TAU_P, LAMBDA, METODO_DET)
    LOG_ALFA <- 0.5 * (LD_P - LD) - (TAU_P - TAU) * SC / 2 +
                H$A_TAU * log(TAU_P / TAU) - H$B_TAU * (TAU_P - TAU)
    if (log(runif(1)) < LOG_ALFA) {
      TAU <- TAU_P; LD <- LD_P; LOTE["TAU"] <- LOTE["TAU"] + 1
      if (t > N_ADAPT) ACEPTA["TAU"] <- ACEPTA["TAU"] + 1
    }

    #5. lambda | ... : METROPOLIS-HASTINGS EN ESCALA LOG
    LAMBDA_P <- LAMBDA * exp(rnorm(1, 0, D_LAMBDA))
    LD_P     <- LOG_DET_Q(TAU, LAMBDA_P, METODO_DET)
    LOG_ALFA <- 0.5 * (LD_P - LD) - (LAMBDA_P - LAMBDA) * XLX / 2 +
                H$A_LAMBDA * log(LAMBDA_P / LAMBDA) - H$B_LAMBDA * (LAMBDA_P - LAMBDA)
    if (log(runif(1)) < LOG_ALFA) {
      LAMBDA <- LAMBDA_P; LD <- LD_P; LOTE["LAMBDA"] <- LOTE["LAMBDA"] + 1
      if (t > N_ADAPT) ACEPTA["LAMBDA"] <- ACEPTA["LAMBDA"] + 1
    }

    #AJUSTE DE LAS PROPUESTAS SOLO EN LAS PRIMERAS N_ADAPT ITERACIONES
    if (t <= N_ADAPT && t %% 50 == 0) {
      D_TAU    <- ADAPTAR(D_TAU, LOTE[["TAU"]] / 50)
      D_LAMBDA <- ADAPTAR(D_LAMBDA, LOTE[["LAMBDA"]] / 50)
      LOTE[] <- 0
    }

    LOGVER <- -P / 2 * log(2 * pi * SIGMA2) - SS_RES / (2 * SIGMA2)
    CAD[t, ] <- c(MU, TAU, LAMBDA, SIGMA2, LOGVER, SS_RES, SC, XLX, X[PIX_SEL])
    if (t > N_CAL) { SUMA_X <- SUMA_X + X; SUMA_X2 <- SUMA_X2 + X^2 }
    AVANCE(t, N_ITER, INICIO, paste0("Grises ", METODO_DET, " cadena ", CADENA))
  }

  list(CAD = CAD, SUMA_X = SUMA_X, SUMA_X2 = SUMA_X2, N_SUMA = N_ITER - N_CAL,
       TASA = ACEPTA / (N_ITER - N_ADAPT), DELTA = c(TAU = D_TAU, LAMBDA = D_LAMBDA),
       TIEMPO = as.numeric(difftime(Sys.time(), INICIO, units = "secs")))
}

##==== 3.3.3 VALORES INICIALES DISPERSOS ====
#VALORES DE REFERENCIA CALCULADOS CON y (NUNCA CON LA IMAGEN ORIGINAL), MULTIPLICADOS POR
#FACTORES ENTRE 0.1 Y 10 EN ORDEN DISTINTO PARA CADA PARAMETRO
VALORES_INICIALES_GRISES <- function(Y) {
  F <- 10^seq(-1, 1, length.out = N_CADENAS)
  ROTAR <- function(k) F[(seq_len(N_CADENAS) + k - 1) %% N_CADENAS + 1]
  TAU0 <- 1 / var(Y); LAMBDA0 <- P / sum((Y[PIXEL_i] - Y[VECINO_j])^2); SIGMA20 <- var(Y) / 10
  lapply(1:N_CADENAS, function(j)
    list(X = Y, MU = seq(0.2, 0.8, length.out = N_CADENAS)[j],
         TAU = TAU0 * F[j], LAMBDA = LAMBDA0 * rev(F)[j], SIGMA2 = SIGMA20 * ROTAR(3)[j]))
}

message("Modelo de grises definido")
