#===== EJECUTAR_TODO: REPRODUCE TABLAS Y FIGURAS DEL INFORME A PARTIR DE LAS CADENAS GUARDADAS =====
#USO: ABRIR "BAYESIANA PROYECTO.Rproj" EN RSTUDIO Y CORRER ESTE ARCHIVO (source). DEMORA UNOS 15 MINUTOS.
#LAS CADENAS YA CORRIDAS ESTAN EN resultados/cadenas; NO SE VUELVEN A SIMULAR.
#SI SE QUIERE SIMULAR DE NUEVO TODO (VARIAS HORAS), PONER REGENERAR_CADENAS <- TRUE.

REGENERAR_CADENAS <- FALSE

if (!require("here")) install.packages("here")
library(here)

##==== 1 VERIFICA QUE ESTEN LAS CADENAS FINALES ====
CADENAS_FINALES <- c(
  sprintf("final_ising_rho_%s.rds",     c("0.05", "0.1", "0.2")),
  sprintf("final_ising_beta_fijo_%d.rds", 1:5),
  sprintf("final_grises_sigma_%s.rds",  c("0.05", "0.1", "0.2")),
  sprintf("final_rgb_sigma_%s.rds",     c("0.05", "0.1", "0.2")))
FALTAN <- CADENAS_FINALES[!file.exists(here("resultados", "cadenas", CADENAS_FINALES))]

if (length(FALTAN) > 0 && !REGENERAR_CADENAS)
  stop("Faltan cadenas en resultados/cadenas: ", paste(FALTAN, collapse = ", "),
       "\nCopiarlas desde la carpeta CADENAS_PESADAS, o poner REGENERAR_CADENAS <- TRUE (varias horas).")

##==== 2 CORRE LA FASE PILOTO Y LA FINAL (SIN SOBREESCRIBIR LAS CADENAS GUARDADAS) ====
SOBREESCRIBIR <- REGENERAR_CADENAS
MODO_PRUEBA   <- FALSE

for (FASE_ACTUAL in c("PILOTO", "FINAL")) {
  LOG <- here("resultados", paste0("consola_", FASE_ACTUAL, ".txt"))
  if (file.exists(LOG) && !file.exists(sub("\\.txt$", "_original.txt", LOG)))
    file.copy(LOG, sub("\\.txt$", "_original.txt", LOG))   #CONSERVA EL REGISTRO DE LA CORRIDA ORIGINAL
  FASE <- FASE_ACTUAL
  message("\n===== FASE ", FASE, " =====")
  source(here("src", "MAIN.R"), encoding = "UTF-8")
}

message("\nListo. Tablas en resultados/tablas, figuras en resultados/figuras.")