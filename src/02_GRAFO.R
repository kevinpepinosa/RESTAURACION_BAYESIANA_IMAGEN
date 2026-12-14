#===== 2 GRAFO Y REPRESENTACION DE LAS IMAGENES =====
#REQUIERE: 00_CONFIGURACION.R, 01_CARGAR DATOS.R

##==== 2.1 PAREJAS DE VECINOS ====
#CADA CASILLA TIENE EL NUMERO DE SU PIXEL (ORDEN POR COLUMNAS)
MATRIZ_POSICIONES <- matrix(1:P, nrow = M, ncol = N)

#QUITAR UNA FILA O COLUMNA DESPLAZA LA MATRIZ: CADA CASILLA QUEDA FRENTE A SU VECINO
PAREJA_PIXEL_VECINO_ABAJO     <- cbind(PIXEL = c(MATRIZ_POSICIONES[-M, ]), VECINO = c(MATRIZ_POSICIONES[-1, ]))
PAREJA_PIXEL_VECINO_ARRIBA    <- cbind(PIXEL = c(MATRIZ_POSICIONES[-1, ]), VECINO = c(MATRIZ_POSICIONES[-M, ]))
PAREJA_PIXEL_VECINO_DERECHA   <- cbind(PIXEL = c(MATRIZ_POSICIONES[, -N]), VECINO = c(MATRIZ_POSICIONES[, -1]))
PAREJA_PIXEL_VECINO_IZQUIERDA <- cbind(PIXEL = c(MATRIZ_POSICIONES[, -1]), VECINO = c(MATRIZ_POSICIONES[, -N]))

#TODAS LAS PAREJAS (CADA PAREJA APARECE DOS VECES: (i, j) Y (j, i))
PAREJAS_VECINOS <- rbind(PAREJA_PIXEL_VECINO_ABAJO, PAREJA_PIXEL_VECINO_ARRIBA,
                         PAREJA_PIXEL_VECINO_DERECHA, PAREJA_PIXEL_VECINO_IZQUIERDA)

stopifnot(nrow(PAREJAS_VECINOS) == 4 * (M - 1) * N)   #65024

##==== 2.2 MATRIZ DE ADYACENCIA A ====
A <- sparseMatrix(i = PAREJAS_VECINOS[, "PIXEL"],
                  j = PAREJAS_VECINOS[, "VECINO"],
                  x = 1, dims = c(P, P))

stopifnot(dim(A) == c(P, P),
          nnzero(A) == 4 * (M - 1) * N,
          isSymmetric(A),
          sum(diag(A)) == 0)            #NINGUN PIXEL ES SU PROPIO VECINO

##==== 2.3 MATRIZ DE GRADOS D ====
d_i <- rowSums(A)                       #NUMERO DE VECINOS DE CADA PIXEL
D   <- Diagonal(x = d_i)

##==== 2.4 MATRIZ LAPLACIANA L = D - A ====
L <- D - A

stopifnot(all(diag(L) == d_i),
          max(abs(rowSums(L))) == 0,    #CADA FILA SUMA 0
          isSymmetric(L),
          nnzero(L) == P + 4 * (M - 1) * N)

##==== 2.5 TABLA: TIPOS DE PIXEL ====
TABLA_TIPO_VECINOS <- data.frame(
  Tipo                = c("Esquina", "Borde", "Interior"),
  `Número de píxeles` = as.numeric(table(d_i)),
  `Número de vecinos` = c(2, 3, 4),
  check.names = FALSE
)

#VERIFICACION CON LAS FORMULAS: 4, 2[(M-2)+(N-2)] Y (M-2)(N-2)
stopifnot(TABLA_TIPO_VECINOS$`Número de píxeles` ==
            c(4, 2 * ((M - 2) + (N - 2)), (M - 2) * (N - 2)))

GUARDAR_TABLA(TABLA_TIPO_VECINOS,
              file.path(TABLAS$S2_2, "tabla_tipo_vecinos"),
              TITULO   = "Distribución de los píxeles según su número de vecinos.",
              ETIQUETA = "tipo-vecinos",
              DEC      = 0)

##==== 2.6 ARISTAS (CADA PAREJA UNA SOLA VEZ) ====
#LAS USAN LAS EXPLORACIONES DE LAS TRES IMAGENES
ARISTAS  <- PAREJAS_VECINOS[PAREJAS_VECINOS[, "PIXEL"] < PAREJAS_VECINOS[, "VECINO"], ]
PIXEL_i  <- ARISTAS[, "PIXEL"]
VECINO_j <- ARISTAS[, "VECINO"]

stopifnot(nrow(ARISTAS) == nnzero(A) / 2)   #32512

##==== 2.7 VECTORIZACION ====
#BINARIA Y GRISES: c() APILA LAS COLUMNAS (LARGO P)
CABALLO_VECTOR       <- c(CABALLO)          #0/1 PARA LA EXPLORACION
CABALLO_ISING_VECTOR <- c(CABALLO_ISING)    #+1/-1 PARA EL ISING
CAMARA_VECTOR        <- c(CAMARA)

#RGB POR PIXEL: (R_1, G_1, B_1, ..., R_P, G_P, B_P) (LARGO 3P)
#aperm PONE EL COLOR EN EL PRIMER EJE, ASI c() RECORRE PRIMERO LOS 3 COLORES DE CADA PIXEL
ASTRONAUTA_VECTOR <- c(aperm(ASTRONAUTA, c(3, 1, 2)))

#VERIFICAR: VOLVER A IMAGEN DEBE DAR LA ORIGINAL
stopifnot(identical(matrix(CABALLO_VECTOR, M, N), CABALLO),
          identical(matrix(CAMARA_VECTOR, M, N), CAMARA),
          identical(aperm(array(ASTRONAUTA_VECTOR, c(3, M, N)), c(2, 3, 1)), ASTRONAUTA),
          ASTRONAUTA_VECTOR[1:3] == ASTRONAUTA[1, 1, ])   #PIXEL 1 = (R_1, G_1, B_1)

message("Grafo listo: ", nrow(ARISTAS), " aristas")

##==== 2.8 CLASES DEL TABLERO (GIBBS POR BLOQUES) ====
#COMO EN UN TABLERO DE AJEDREZ, LOS VECINOS DE UN PIXEL SIEMPRE SON DEL OTRO COLOR.
#DADOS LOS DEL OTRO COLOR, LOS PIXELES DE UN COLOR SON CONDICIONALMENTE INDEPENDIENTES:
#SE PUEDEN ACTUALIZAR TODOS A LA VEZ CON SUS CONDICIONALES COMPLETAS
CLASE_TABLERO <- (c(row(MATRIZ_POSICIONES)) + c(col(MATRIZ_POSICIONES))) %% 2
TABLERO <- list(which(CLASE_TABLERO == 0), which(CLASE_TABLERO == 1))
stopifnot(all(CLASE_TABLERO[PIXEL_i] != CLASE_TABLERO[VECINO_j]))

#L SIMETRICA (PARA LOS DETERMINANTES DISPERSOS DE 3.3 Y 3.4)
L_SIM <- forceSymmetric(L)

##==== 2.9 OPERACIONES RAPIDAS SOBRE LA CUADRICULA ====
#SUMA DE LOS VECINOS: s = A x (EL PRODUCTO DISPERSO FUE MAS RAPIDO QUE DESPLAZAR LA IMAGEN)
SUMA_VECINOS <- function(X) as.vector(A %*% X)

#VALORES PROPIOS DE L EN LA CUADRICULA: e_jk = (2 - 2cos(pi j/M)) + (2 - 2cos(pi k/N))
#ASI log|tau I + lambda L| = SUM log(tau + lambda e_jk), SIN FACTORIZAR MATRICES
VALORES_PROPIOS_L <- c(outer(2 - 2 * cos(pi * (0:(M - 1)) / M),
                             2 - 2 * cos(pi * (0:(N - 1)) / N), "+"))

#VERIFICACIONES: MISMO RESULTADO QUE A %*% x Y QUE CHOLESKY
X_PRUEBA <- rnorm(P)
stopifnot(isTRUE(all.equal(SUMA_VECINOS(X_PRUEBA), as.vector(A %*% X_PRUEBA))),
          isTRUE(all.equal(sum(VALORES_PROPIOS_L), sum(d_i))),
          isTRUE(all.equal(sum(log(2 + 3 * VALORES_PROPIOS_L)),
                           as.numeric(determinant(2 * Diagonal(P) + 3 * L_SIM)$modulus))))

#COMPARACION DE TIEMPOS (500 REPETICIONES)
DESPLAZAR <- function(X) {
  Z <- matrix(X, M, N); S <- matrix(0, M, N)
  S[-1, ] <- Z[-M, ]; S[-M, ] <- S[-M, ] + Z[-1, ]
  S[, -1] <- S[, -1] + Z[, -N]; S[, -N] <- S[, -N] + Z[, -1]
  c(S)
}
stopifnot(isTRUE(all.equal(DESPLAZAR(X_PRUEBA), SUMA_VECINOS(X_PRUEBA))))
TIEMPOS_GRAFO <- c(
  `A %*% x`      = system.time(for (r in 1:500) SUMA_VECINOS(X_PRUEBA))[["elapsed"]],
  `Desplazando`  = system.time(for (r in 1:500) DESPLAZAR(X_PRUEBA))[["elapsed"]],
  `Cholesky`     = system.time(for (r in 1:20) determinant(2 * Diagonal(P) + 3 * L_SIM))[["elapsed"]] * 25,
  `Valores prop.`= system.time(for (r in 1:500) sum(log(2 + 3 * VALORES_PROPIOS_L)))[["elapsed"]])
print(TIEMPOS_GRAFO)
rm(X_PRUEBA)
