#===== 3.4 IMAGEN RGB: MODELO GAUSSIANO MULTIVARIADO =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR_DATOS.R, 02_GRAFO.R, 03.3 GRISES.R (PIX_SEL)

#IMAGEN VERDADERA COMO MATRIZ P x 3: FILA i = (R_i, G_i, B_i).
#TRABAJAR POR FILAS EQUIVALE AL ORDEN POR PIXEL DE Q = (I_P + lambda L) (x) Omega
X0_RGB <- cbind(c(ASTRONAUTA[, , 1]), c(ASTRONAUTA[, , 2]), c(ASTRONAUTA[, , 3]))
CANALES <- c("Rojo", "Verde", "Azul")

##==== 3.4.1 CONTAMINACION ====
#y_i = x_i + e_i, e_i ~ N3(0, sigma_0^2 I3). NO SE RECORTA A [0, 1]
CONTAMINAR_RGB <- function(X, SIGMA_0, SEMILLA_ESCENARIO) {
  set.seed(SEMILLA_ESCENARIO)
  X + matrix(rnorm(length(X), 0, SIGMA_0), nrow(X), 3)
}

ESCENARIOS_RGB <- data.frame(SIGMA_0 = c(0.05, 0.10, 0.20),
                             SEMILLA = SEMILLA + c(21, 20, 22))

Y_RGB <- lapply(1:3, function(k)
  CONTAMINAR_RGB(X0_RGB, ESCENARIOS_RGB$SIGMA_0[k], ESCENARIOS_RGB$SEMILLA[k]))

DIBUJAR_CONTAMINACION_RGB <- function() {
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
  DIBUJAR_RGB(X0_RGB, "Original")
  DIBUJAR_RGB(Y_RGB[[2]], expression("Contaminada (" * sigma[0] == 0.10 * ")"))
}
DIBUJAR_CONTAMINACION_RGB()
GUARDAR_FIGURA(DIBUJAR_CONTAMINACION_RGB(),
               file.path(FIGURAS$S3_4, "contaminacion_rgb.pdf"), ANCHO = 6, ALTO = 3.3)

##==== 3.4.2 LOG-DETERMINANTE DE I_P + lambda L ====
#|Q| = |I_P + lambda L|^3 |Omega|^P: SOLO EL PRIMER FACTOR NECESITA LA MATRIZ DISPERSA.
#CHOLESKY DISPERSA O VALORES PROPIOS: log|I_P + lambda L| = SUM log(1 + lambda e_jk)
LOG_DET_IL <- function(LAMBDA, METODO = "CHOLESKY") {
  if (METODO == "CHOLESKY") as.numeric(determinant(I_P + LAMBDA * L_SIM, logarithm = TRUE)$modulus)
  else sum(log1p(LAMBDA * VALORES_PROPIOS_L))
}
stopifnot(isTRUE(all.equal(LOG_DET_IL(3, "CHOLESKY"), LOG_DET_IL(3, "VALORES_PROPIOS"))))

##==== 3.4.3 HIPERPARAMETROS ====
#PREVIAS PROPIAS Y POCO INFORMATIVAS; CON P = 16384 PIXELES LOS DATOS DOMINAN
H_RGB <- list(NU_E = 5,  S_E = diag(0.1, 3),      #Sigma ~ IW3(5, 0.1 I): MEDIA 0.1 I (nu - p - 1 = 1)
              M_MU = rep(0.5, 3), V_MU = diag(3),  #mu ~ N3(0.5 1, I)
              NU_O = 4,  S_O = diag(3),            #Omega ~ W3(4, I): MINIMOS GRADOS DE LIBERTAD (p + 1)
              A_LAMBDA = 1, B_LAMBDA = 0.01,       #lambda ~ G(1, 0.01)
              DELTA_LAMBDA = 0.1, DELTA_CRESTA = 0.1)

GUARDAR_TABLA(data.frame(
  Parámetro = c("$\\nu_\\varepsilon$", "$\\mathbf{S}_\\varepsilon$", "$\\mathbf{m}_\\mu$",
                "$\\mathbf{V}_\\mu$", "$\\nu_\\Omega$", "$\\mathbf{S}_\\Omega$",
                "$a_\\lambda$", "$b_\\lambda$"),
  Valor = c("5", "$0.1\\,\\mathbf{I}_3$", "$(0.5, 0.5, 0.5)^\\top$", "$\\mathbf{I}_3$", "4",
            "$\\mathbf{I}_3$", "1", "0.01"),
  Justificación = c("Menor valor entero con media finita ($\\nu > p + 1$)",
                    "Media previa $0.1\\,\\mathbf{I}_3$, amplia frente a la escala $[0,1]$",
                    "Centro del cubo $[0,1]^3$", "Previa dispersa para $\\boldsymbol{\\mu}$",
                    "Mínimo $p + 1$: previa poco informativa", "Escala identidad",
                    "Previa exponencial", "Muy dispersa (media 100)")),
  file.path(TABLAS$S3_4, "tabla_hiperparametros_rgb"),
  TITULO = "Hiperparámetros del modelo gaussiano multivariado.",
  ETIQUETA = "hiper-rgb", ESCAPAR = FALSE)

##==== 3.4.3 ALGORITMO MCMC ====
#PIXELES DE CADA COLOR DEL TABLERO SEPARADOS POR GRADO (d = 2, 3, 4): LA MATRIZ W_i SOLO DEPENDE DE d_i
GRUPOS <- lapply(TABLERO, function(C) split(C, d_i[C]))

ELEMENTOS <- function(MAT) MAT[upper.tri(MAT, diag = TRUE)]   #11, 12, 22, 13, 23, 33

ELEM_NOMBRES <- c("11", "12", "22", "13", "23", "33")
NOMBRES_RGB <- c("LAMBDA", paste0("MU", 1:3), paste0("SIGMA", ELEM_NOMBRES), paste0("OMEGA", ELEM_NOMBRES),
                 "LOGVER", "TR", paste0("X", rep(seq_along(PIX_SEL), each = 3), c("R", "G", "B")))

#SE GUARDAN EN CADA ITERACION: PARAMETROS, LOG-VEROSIMILITUD, ESTADISTICO SUFICIENTE DE lambda
#Y LOS PIXELES SELECCIONADOS EN LOS TRES CANALES
#PASO DE REESCALAMIENTO: CON lambda GRANDE, Q ~ lambda (L x Omega) Y LOS DATOS SOLO INFORMAN lambda Omega.
#(lambda, Omega) -> (c lambda, Omega / c) CONSERVA ESE PRODUCTO Y RECORRE ESA DIRECCION DE LA POSTERIOR
MCMC_RGB <- function(Y, H, INI, SEMILLA_CADENA, CADENA, N_ITER, N_CAL, METODO_DET = "CHOLESKY", CRESTA = TRUE) {
  set.seed(SEMILLA_CADENA)
  X <- INI$X; MU <- INI$MU; SIGMA <- INI$SIGMA; OMEGA <- INI$OMEGA; LAMBDA <- INI$LAMBDA
  LD <- LOG_DET_IL(LAMBDA, METODO_DET)
  D_LAMBDA <- H$DELTA_LAMBDA; D_CRESTA <- H$DELTA_CRESTA
  V_MU_INV <- solve(H$V_MU); S_O_INV <- solve(H$S_O)

  CAD <- matrix(NA_real_, N_ITER, length(NOMBRES_RGB), dimnames = list(NULL, NOMBRES_RGB))
  SUMA_X <- SUMA_X2 <- matrix(0, P, 3)
  ACEPTA <- c(LAMBDA = 0, CRESTA = 0); LOTE <- c(LAMBDA = 0, CRESTA = 0)
  INICIO <- Sys.time()

  for (t in 1:N_ITER) {
    SIG_INV <- solve(SIGMA)

    #1. x_i | ... ~ N3(W_i^{-1} z_i, W_i^{-1}), W_i = Sigma^{-1} + (1 + lambda d_i) Omega,
    #   z_i = Sigma^{-1} y_i + Omega mu + lambda Omega sum_{j en N_i} x_j
    for (b in 1:2) {
      S <- cbind(SUMA_VECINOS(X[, 1]), SUMA_VECINOS(X[, 2]), SUMA_VECINOS(X[, 3]))
      for (G in GRUPOS[[b]]) {
        d <- d_i[G[1]]
        V <- solve(SIG_INV + (1 + LAMBDA * d) * OMEGA)
        Z <- Y[G, , drop = FALSE] %*% SIG_INV +
             matrix(OMEGA %*% MU, length(G), 3, byrow = TRUE) +
             LAMBDA * S[G, , drop = FALSE] %*% OMEGA
        X[G, ] <- Z %*% V + matrix(rnorm(3 * length(G)), length(G), 3) %*% chol(V)
      }
    }

    #2. Sigma | ... ~ IW3(nu_e + P, S_e + sum (y_i - x_i)(y_i - x_i)')
    RES2  <- crossprod(Y - X)
    SIGMA <- solve(rWishart(1, H$NU_E + P, solve(H$S_E + RES2))[, , 1])

    #3. mu | ... ~ N3(W^{-1} z, W^{-1}), W = V_mu^{-1} + P Omega, z = V_mu^{-1} m + Omega sum x_i
    V  <- solve(V_MU_INV + P * OMEGA)
    MU <- as.vector(V %*% (V_MU_INV %*% H$M_MU + OMEGA %*% colSums(X)) + t(chol(V)) %*% rnorm(3))

    #4. Omega | ... ~ W3(nu_O + P, B^{-1}),
    #   B = S_O^{-1} + sum (x_i - mu)(x_i - mu)' + lambda sum_{i~j} (x_i - x_j)(x_i - x_j)'
    DIF  <- X[PIXEL_i, ] - X[VECINO_j, ]
    CENT <- sweep(X, 2, MU)
    OMEGA <- rWishart(1, H$NU_O + P,
                      solve(S_O_INV + crossprod(CENT) + LAMBDA * crossprod(DIF)))[, , 1]

    #5. lambda | ... : METROPOLIS-HASTINGS EN ESCALA LOG
    TR <- sum((DIF %*% OMEGA) * DIF)
    LAMBDA_P <- LAMBDA * exp(rnorm(1, 0, D_LAMBDA))
    LD_P <- LOG_DET_IL(LAMBDA_P, METODO_DET)
    LOG_ALFA <- 1.5 * (LD_P - LD) - (LAMBDA_P - LAMBDA) * TR / 2 +
                H$A_LAMBDA * log(LAMBDA_P / LAMBDA) - H$B_LAMBDA * (LAMBDA_P - LAMBDA)
    if (log(runif(1)) < LOG_ALFA) {
      LAMBDA <- LAMBDA_P; LD <- LD_P; LOTE["LAMBDA"] <- LOTE["LAMBDA"] + 1
      if (t > N_ADAPT) ACEPTA["LAMBDA"] <- ACEPTA["LAMBDA"] + 1
    }

    #6. (lambda, Omega) | ... : PASO DE REESCALAMIENTO, MH CON log c ~ N(0, delta^2) Y JACOBIANO c^(1 - 6).
    #   p(lambda, Omega | .) ~ |I + lambda L|^(3/2) |Omega|^((P + nu_O - 4)/2)
    #                          exp{-tr(Omega [C + lambda D + S_O^{-1}]) / 2} lambda^(a - 1) e^(-b lambda);
    #   EL TERMINO lambda tr(Omega D) NO CAMBIA PORQUE lambda Omega SE CONSERVA
    if (CRESTA) {
      U <- rnorm(1, 0, D_CRESTA); C_U <- exp(U)
      LAMBDA_P <- LAMBDA * C_U
      LD_P <- LOG_DET_IL(LAMBDA_P, METODO_DET)
      TR_C <- sum(OMEGA * (crossprod(CENT) + S_O_INV))         #tr(Omega C) + tr(S_O^{-1} Omega)
      LOG_ALFA <- 1.5 * (LD_P - LD) - 1.5 * (P + H$NU_O - 4) * U - 0.5 * (1 / C_U - 1) * TR_C +
                  (H$A_LAMBDA - 6) * U - H$B_LAMBDA * LAMBDA * (C_U - 1)
      if (log(runif(1)) < LOG_ALFA) {
        LAMBDA <- LAMBDA_P; OMEGA <- OMEGA / C_U; LD <- LD_P; LOTE["CRESTA"] <- LOTE["CRESTA"] + 1
        if (t > N_ADAPT) ACEPTA["CRESTA"] <- ACEPTA["CRESTA"] + 1
      }
    }

    if (t <= N_ADAPT && t %% 50 == 0) {
      D_LAMBDA <- ADAPTAR(D_LAMBDA, LOTE[["LAMBDA"]] / 50)
      D_CRESTA <- ADAPTAR(D_CRESTA, LOTE[["CRESTA"]] / 50)
      LOTE[] <- 0
    }

    #LOG-VEROSIMILITUD: -P/2 (3 log 2pi + log|Sigma|) - tr(Sigma^{-1} RES2) / 2
    LOGVER <- -P / 2 * (3 * log(2 * pi) + as.numeric(determinant(SIGMA)$modulus)) -
              sum(solve(SIGMA) * RES2) / 2
    CAD[t, ] <- c(LAMBDA, MU, ELEMENTOS(SIGMA), ELEMENTOS(OMEGA), LOGVER, TR, t(X[PIX_SEL, ]))
    if (t > N_CAL) { SUMA_X <- SUMA_X + X; SUMA_X2 <- SUMA_X2 + X^2 }
    AVANCE(t, N_ITER, INICIO, paste0("RGB ", METODO_DET, if (CRESTA) " CRESTA" else "", " cadena ", CADENA))
  }

  list(CAD = CAD, SUMA_X = SUMA_X, SUMA_X2 = SUMA_X2, N_SUMA = N_ITER - N_CAL,
       TASA = ACEPTA / (N_ITER - N_ADAPT), DELTA = c(LAMBDA = D_LAMBDA, CRESTA = D_CRESTA),
       TIEMPO = as.numeric(difftime(Sys.time(), INICIO, units = "secs")))
}

##==== 3.4.3 VALORES INICIALES DISPERSOS ====
#REFERENCIAS CALCULADAS CON y, MULTIPLICADAS POR FACTORES ENTRE 0.1 Y 10
VALORES_INICIALES_RGB <- function(Y) {
  F <- 10^seq(-1, 1, length.out = N_CADENAS)
  ROTAR <- function(k) F[(seq_len(N_CADENAS) + k - 1) %% N_CADENAS + 1]
  LAMBDA0 <- 3 * P / sum((Y[PIXEL_i, ] - Y[VECINO_j, ])^2)
  lapply(1:N_CADENAS, function(j)
    list(X = Y, MU = rep(seq(0.2, 0.8, length.out = N_CADENAS)[j], 3),
         SIGMA = cov(Y) / 10 * F[j], OMEGA = solve(cov(Y)) * rev(F)[j],
         LAMBDA = LAMBDA0 * ROTAR(3)[j]))
}

message("Modelo RGB definido")
