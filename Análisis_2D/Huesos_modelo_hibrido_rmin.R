library(spatstat.geom)
library(spatstat.explore)
library(spatstat.random)
library(GET)

setwd("~/Desktop/Huesos")
set.seed(1661)

num_hueso <- 306

nombre_hueso <- paste0("hueso", num_hueso)
version_analisis <- "v5_rmin_escalas_conjuntas_condN_marcado"

cx <- 510
cy <- 511
radio_ventana <- 475

# Pseudoverosimilitud
ndummy_pl <- 12000
seed_cuadratura <- 1661

# Selección de escalas
# Todos los modelos comparados en la selección final usan el mismo borde.
rbord_escalas <- 65

# Grillas conjuntas gruesas. La grilla fina se centra automáticamente
# alrededor del mejor punto de estas grillas.
grilla_R1_joint <- seq(28, 33, by = 0.5)
grilla_Rm_joint <- seq(32, 40, by = 0.5)
grilla_R2_joint <- seq(57, 64, by = 0.5)
paso_fino_joint <- 0.1
semiancho_fino_joint <- 0.7

# Simulación
seed_piloto <- 1662
seed_simulacion <- 1663

burnin_piloto <- 30000
n_guardadas_piloto <- 20
thinning_piloto <- 10000
burnin_final <- 100000

# Validación
nsim_gof <- 199


# =============================================================================
# 1. RUTAS Y CACHÉ
# =============================================================================

archivo_patron <- file.path(
  "Patrón",
  paste0("patron_puntual_", nombre_hueso, ".csv")
)

stopifnot(file.exists(archivo_patron))

dir_rds_raiz <- file.path(
  "rds",
  nombre_hueso,
  "modelo_hibrido_rmin"
)

dir.create(dir_rds_raiz, recursive = TRUE, showWarnings = FALSE)

configuracion_cache <- list(
  num_hueso = num_hueso,
  version = version_analisis,
  md5_patron = unname(tools::md5sum(archivo_patron)),
  centro = c(cx, cy),
  radio_ventana = radio_ventana,
  ndummy_pl = ndummy_pl,
  rbord_escalas = rbord_escalas,
  grilla_R1_joint = grilla_R1_joint,
  grilla_Rm_joint = grilla_Rm_joint,
  grilla_R2_joint = grilla_R2_joint,
  paso_fino_joint = paso_fino_joint,
  semiancho_fino_joint = semiancho_fino_joint,
  nsim_gof = nsim_gof,
  burnin_piloto = burnin_piloto,
  n_guardadas_piloto = n_guardadas_piloto,
  thinning_piloto = thinning_piloto,
  burnin_final = burnin_final
)

tmp <- tempfile(fileext = ".rds")
saveRDS(configuracion_cache, tmp)
clave_cache <- unname(tools::md5sum(tmp))
unlink(tmp)

dir_rds <- file.path(dir_rds_raiz, clave_cache)
dir.create(dir_rds, recursive = TRUE, showWarnings = FALSE)

ruta_rds <- function(nombre) file.path(dir_rds, nombre)

usar_cache <- function(archivo, etiqueta, calcular) {
  if (file.exists(archivo)) {
    message("Cargando ", etiqueta, " desde RDS.")
    return(readRDS(archivo))
  }

  message("Calculando ", etiqueta, ".")
  objeto <- calcular()
  saveRDS(objeto, archivo)
  objeto
}

saveRDS(configuracion_cache, ruta_rds("configuracion.rds"))

cat("\nHueso:", num_hueso, "\n")
cat("Caché:", normalizePath(dir_rds), "\n")


# =============================================================================
# 2. DATOS Y MARCA CONTINUA
# =============================================================================

datos <- read.csv(archivo_patron, sep = ";", dec = ".")

columnas_necesarias <- c("id", "x_R", "y_R", "radio_min")

stopifnot(
  all(columnas_necesarias %in% names(datos)),
  !anyDuplicated(datos$id),
  all(is.finite(datos$x_R)),
  all(is.finite(datos$y_R)),
  all(is.finite(datos$radio_min)),
  all(datos$radio_min >= 0)
)

n <- nrow(datos)

dist_centro <- sqrt((datos$x_R - cx)^2 + (datos$y_R - cy)^2)
stopifnot(all(dist_centro <= radio_ventana))

W <- disc(radius = radio_ventana, centre = c(cx, cy))
area_W <- area.owin(W)

# Patrón sin marcas para K, F, G y J
X <- ppp(
  x = datos$x_R,
  y = datos$y_R,
  window = W
)

# Patrón con marca numérica continua
X_marcado <- X
marks(X_marcado) <- datos$radio_min
marcas_obs <- as.numeric(marks(X_marcado))

stopifnot(
  npoints(X) == n,
  !anyDuplicated(datos[, c("x_R", "y_R")])
)

cat("\nNúmero de poros:", n, "\n")
cat("Resumen de r_min:\n")
print(summary(marcas_obs))


# =============================================================================
# 3. HARD CORE CONTINUO
# =============================================================================
#
# h0    = 0.99 * min d_ij
#
# c_min = 0.99 * min d_ij/(m_i+m_j)
#
# h(m_i,m_j) = max{h0, c_min(m_i+m_j)}
# =============================================================================

D_datos <- pairdist(X)
diag(D_datos) <- Inf

S_marcas <- outer(marcas_obs, marcas_obs, "+")
ind_pares <- upper.tri(D_datos)

dmin <- min(D_datos[ind_pares])
h0 <- 0.99 * dmin

ratio_rmin <- D_datos[ind_pares] / S_marcas[ind_pares]
c_rmin <- 0.99 * min(ratio_rmin)

H_datos <- c_rmin * S_marcas
H_datos[H_datos < h0] <- h0
diag(H_datos) <- 0

violaciones_observadas <- D_datos[ind_pares] < H_datos[ind_pares]
stopifnot(!any(violaciones_observadas))

margen_minimo <- min(
  D_datos[ind_pares] - H_datos[ind_pares]
)

s_umbral <- h0 / c_rmin

 
cat("HARD CORE CONTINUO\n")
 
cat("dmin =", dmin, "\n")
cat("h0 =", h0, "\n")
cat("c_rmin =", c_rmin, "\n")
cat("Umbral m_i+m_j =", s_umbral, "\n")
cat("Violaciones observadas =", sum(violaciones_observadas), "\n")
cat("Margen mínimo =", margen_minimo, "\n")


# =============================================================================
# 4. CUADRATURA MONTE CARLO EN W x M
# =============================================================================
#
# u ~ Uniforme(W)
# m ~ distribución empírica de r_min
#
# La misma cuadratura se usa para todos los perfiles de radios.
# =============================================================================

archivo_cuadratura <- ruta_rds("cuadratura_marcada.rds")

cuadratura <- usar_cache(
  archivo_cuadratura,
  "cuadratura marcada",
  function() {
    set.seed(seed_cuadratura)

    U <- runifpoint(ndummy_pl, win = W)

    marcas_U <- sample(
      marcas_obs,
      size = ndummy_pl,
      replace = TRUE
    )

    D_UX <- crossdist(U$x, U$y, X$x, X$y)

    H_UX <- pmax(
      h0,
      c_rmin * outer(marcas_U, marcas_obs, "+")
    )

    admisible <- rowSums(D_UX < H_UX) == 0
    rm(H_UX)

    list(
      U = U,
      marcas = marcas_U,
      D_UX = D_UX,
      admisible = admisible,
      bdist = bdist.points(U)
    )
  }
)

bdist_X <- bdist.points(X)

cat(
  "\nProporción de candidatos admisibles:",
  mean(cuadratura$admisible),
  "\n"
)


# =============================================================================
# 5. PSEUDOVEROSIMILITUD MARCADA
# =============================================================================
#
# Para radios R1 < Rm < R2:
#
# log lambda((u,m)|X)
#   = log(beta)
#   + log(gamma1) t_R1
#   + log(gammam) t_Rm
#   + log(gamma2) t_R2,
#
# si (u,m) satisface el hard core, y -Inf en otro caso.
# =============================================================================

# Los perfiles y las búsquedas conjuntas reutilizan muchas veces los mismos radios.
# Se guardan sus conteos en memoria para no recalcular rowSums miles de veces.
cache_conteos_datos <- new.env(parent = emptyenv())
cache_conteos_dummy <- new.env(parent = emptyenv())

clave_radio <- function(R) {
  sprintf("%.4f", as.numeric(R))
}

conteos_datos <- function(R) {

  clave <- clave_radio(R)

  if (!exists(clave, envir = cache_conteos_datos, inherits = FALSE)) {
    assign(
      clave,
      rowSums(D_datos <= R),
      envir = cache_conteos_datos
    )
  }

  get(clave, envir = cache_conteos_datos, inherits = FALSE)
}

conteos_dummy <- function(R) {

  clave <- clave_radio(R)

  if (!exists(clave, envir = cache_conteos_dummy, inherits = FALSE)) {
    assign(
      clave,
      rowSums(cuadratura$D_UX <= R),
      envir = cache_conteos_dummy
    )
  }

  get(clave, envir = cache_conteos_dummy, inherits = FALSE)
}


ajustar_mppl <- function(
  radios,
  rbord,
  theta_inicial = NULL,
  calcular_hessiana = TRUE
) {

  radios <- as.numeric(radios)
  p <- length(radios)

  stopifnot(
    p >= 1,
    p == 1 || all(diff(radios) > 0)
  )

  F_datos <- sapply(radios, conteos_datos)
  F_dummy <- sapply(radios, conteos_dummy)

  if (p == 1) {
    F_datos <- matrix(F_datos, ncol = 1)
    F_dummy <- matrix(F_dummy, ncol = 1)
  }

  interior_datos <- bdist_X >= rbord
  interior_dummy <- cuadratura$bdist >= rbord

  stopifnot(any(interior_datos), any(interior_dummy))

  if (is.null(theta_inicial)) {
    theta_inicial <- c(
      log(n / area_W),
      rep(0, p)
    )
  }

  objetivo <- function(theta) {

    eta_datos <- theta[1] + drop(F_datos %*% theta[-1])
    eta_dummy <- theta[1] + drop(F_dummy %*% theta[-1])

    usar_dummy <- interior_dummy & cuadratura$admisible

    intensidad_dummy <- numeric(length(eta_dummy))
    intensidad_dummy[usar_dummy] <- exp(
      pmin(eta_dummy[usar_dummy], 700)
    )

    contrib_datos <- sum(eta_datos[interior_datos])
    integral_mc <- area_W * mean(intensidad_dummy)

    logPL <- contrib_datos - integral_mc

    if (!is.finite(logPL)) {
      return(1e100)
    }

    -logPL
  }

  ajuste <- optim(
    par = theta_inicial,
    fn = objetivo,
    method = "BFGS",
    control = list(
      maxit = 1000,
      reltol = 1e-10
    ),
    hessian = calcular_hessiana
  )

  names(ajuste$par) <- c(
    "log_beta",
    paste0("log_gamma_", seq_len(p))
  )

  list(
    radios = radios,
    rbord = rbord,
    coef = ajuste$par,
    beta = exp(ajuste$par[1]),
    gamma = exp(ajuste$par[-1]),
    logPL = -ajuste$value,
    convergence = ajuste$convergence,
    hessian = ajuste$hessian
  )
}


# -----------------------------------------------------------------------------
# Función general para perfilar un radio
# -----------------------------------------------------------------------------

perfilar_radio <- function(grilla, construir_radios, rbord) {

  tabla <- data.frame(
    radio = grilla,
    logPL = NA_real_,
    convergence = NA_integer_
  )

  fits <- vector("list", length(grilla))
  theta_actual <- NULL

  for (i in seq_along(grilla)) {

    fit_i <- ajustar_mppl(
      radios = construir_radios(grilla[i]),
      rbord = rbord,
      theta_inicial = theta_actual,
      calcular_hessiana = FALSE
    )

    fits[[i]] <- fit_i
    theta_actual <- fit_i$coef

    tabla$logPL[i] <- fit_i$logPL
    tabla$convergence[i] <- fit_i$convergence
  }

  i_best <- which.max(tabla$logPL)

  list(
    radio = tabla$radio[i_best],
    fit = fits[[i_best]],
    tabla = tabla
  )
}



# =============================================================================
# 6. LOCALIZACIÓN EXPLORATORIA DE LAS ESCALAS
# =============================================================================
#
# Esta sección NO fija todavía los radios definitivos.
# Su objetivo es mostrar, paso a paso, dónde aparecen las escalas relevantes.
#
# Para evitar comparaciones artificiales entre perfiles, se utiliza el mismo
# borde rbord_escalas en todos ellos.
#
# Orden exploratorio:
#
#   1) una escala  -> localizar R1;
#   2) dos escalas -> localizar R2 manteniendo R1 preliminar;
#   3) tres escalas -> localizar Rm manteniendo R1 y R2 preliminares.
#
# Después, en las Secciones 7 y 8, los radios se optimizan CONJUNTAMENTE.
# =============================================================================


# -----------------------------------------------------------------------------
# 6.1. Primera escala preliminar R1
# -----------------------------------------------------------------------------

archivo_R1_prelim <- ruta_rds(
  "perfil_preliminar_R1.rds"
)

ajuste_R1_prelim <- usar_cache(
  archivo_R1_prelim,
  "perfil preliminar R1",
  function() {

    R1_min <- ceiling(h0 + 0.5)
    R1_max <- 50

    grueso <- perfilar_radio(
      grilla = seq(R1_min, R1_max, by = 1),
      construir_radios = function(r) r,
      rbord = rbord_escalas
    )

    grilla_fina <- seq(
      max(R1_min, grueso$radio - 1.5),
      min(R1_max, grueso$radio + 1.5),
      by = 0.1
    )

    fino <- perfilar_radio(
      grilla = grilla_fina,
      construir_radios = function(r) r,
      rbord = rbord_escalas
    )

    list(
      R1 = fino$radio,
      fit = fino$fit,
      perfil_grueso = grueso$tabla,
      perfil_fino = fino$tabla
    )
  }
)

R1_prelim <- ajuste_R1_prelim$R1


cat("ESCALA PRELIMINAR R1\n")
cat("R1 preliminar =", R1_prelim, "\n")
cat("gamma preliminar =", ajuste_R1_prelim$fit$gamma, "\n")

plot(
  ajuste_R1_prelim$perfil_fino$radio,
  ajuste_R1_prelim$perfil_fino$logPL,
  type = "b",
  xlab = "R1",
  ylab = "logPL",
  main = "Perfil preliminar de R1"
)

abline(
  v = R1_prelim,
  lty = 2
)


# -----------------------------------------------------------------------------
# 6.2. Segunda escala preliminar R2
# -----------------------------------------------------------------------------

archivo_R2_prelim <- ruta_rds(
  "perfil_preliminar_R2.rds"
)

ajuste_R2_prelim <- usar_cache(
  archivo_R2_prelim,
  "perfil preliminar R2",
  function() {

    R2_min <- max(45, ceiling(R1_prelim + 5))
    R2_max <- min(64, floor(rbord_escalas - 0.5))

    grueso <- perfilar_radio(
      grilla = seq(R2_min, R2_max, by = 1),
      construir_radios = function(r) c(R1_prelim, r),
      rbord = rbord_escalas
    )

    grilla_fina <- seq(
      max(R1_prelim + 0.5, grueso$radio - 1.5),
      min(R2_max, grueso$radio + 1.5),
      by = 0.1
    )

    fino <- perfilar_radio(
      grilla = grilla_fina,
      construir_radios = function(r) c(R1_prelim, r),
      rbord = rbord_escalas
    )

    list(
      R1 = R1_prelim,
      R2 = fino$radio,
      fit = fino$fit,
      perfil_grueso = grueso$tabla,
      perfil_fino = fino$tabla
    )
  }
)

R2_prelim <- ajuste_R2_prelim$R2

cat("ESCALA PRELIMINAR R2\n")
cat("R1 preliminar =", R1_prelim, "\n")
cat("R2 preliminar =", R2_prelim, "\n")
cat("gammas preliminares:\n")
print(ajuste_R2_prelim$fit$gamma)

plot(
  ajuste_R2_prelim$perfil_fino$radio,
  ajuste_R2_prelim$perfil_fino$logPL,
  type = "b",
  xlab = "R2",
  ylab = "logPL",
  main = "Perfil preliminar de R2"
)

abline(
  v = R2_prelim,
  lty = 2
)


# -----------------------------------------------------------------------------
# 6.3. Escala intermedia preliminar Rm
# -----------------------------------------------------------------------------

archivo_Rm_prelim <- ruta_rds(
  "perfil_preliminar_Rm.rds"
)

ajuste_Rm_prelim <- usar_cache(
  archivo_Rm_prelim,
  "perfil preliminar Rm",
  function() {

    grilla_gruesa <- seq(
      R1_prelim + 0.5,
      R2_prelim - 0.5,
      by = 1
    )

    grueso <- perfilar_radio(
      grilla = grilla_gruesa,
      construir_radios = function(r) c(R1_prelim, r, R2_prelim),
      rbord = rbord_escalas
    )

    grilla_fina <- seq(
      max(R1_prelim + 0.2, grueso$radio - 2),
      min(R2_prelim - 0.2, grueso$radio + 2),
      by = 0.1
    )

    fino <- perfilar_radio(
      grilla = grilla_fina,
      construir_radios = function(r) c(R1_prelim, r, R2_prelim),
      rbord = rbord_escalas
    )

    list(
      R1 = R1_prelim,
      Rm = fino$radio,
      R2 = R2_prelim,
      fit = fino$fit,
      perfil_grueso = grueso$tabla,
      perfil_fino = fino$tabla
    )
  }
)

Rm_prelim <- ajuste_Rm_prelim$Rm


cat("ESCALA PRELIMINAR Rm\n")
cat("R1 preliminar =", R1_prelim, "\n")
cat("Rm preliminar =", Rm_prelim, "\n")
cat("R2 preliminar =", R2_prelim, "\n")
cat("gammas preliminares:\n")
print(ajuste_Rm_prelim$fit$gamma)

plot(
  ajuste_Rm_prelim$perfil_fino$radio,
  ajuste_Rm_prelim$perfil_fino$logPL,
  type = "b",
  xlab = "Rm",
  ylab = "logPL",
  main = "Perfil preliminar de Rm"
)

abline(
  v = Rm_prelim,
  lty = 2
)


# =============================================================================
# 7. FUNCIÓN PARA BÚSQUEDA CONJUNTA DE RADIOS
# =============================================================================
#
# Los perfiles anteriores sirven para localizar escalas, pero una selección
# secuencial R1 -> R2 -> Rm no garantiza que el triple resultante maximice
# conjuntamente la pseudoverosimilitud.
#
# A partir de aquí todos los candidatos se comparan con EXACTAMENTE el mismo
# rbord = rbord_escalas.
# =============================================================================

buscar_dos_escalas <- function(
  grilla_R1,
  grilla_R2,
  rbord,
  theta_inicial = NULL,
  etiqueta = "dos escalas"
) {

  tabla <- expand.grid(
    R1 = sort(unique(round(grilla_R1, 6))),
    R2 = sort(unique(round(grilla_R2, 6)))
  )

  tabla <- tabla[
    tabla$R1 < tabla$R2,
    ,
    drop = FALSE
  ]

  tabla$logPL <- NA_real_
  tabla$convergence <- NA_integer_

  for (i in seq_len(nrow(tabla))) {

    fit_i <- tryCatch(
      ajustar_mppl(
        radios = c(
          tabla$R1[i],
          tabla$R2[i]
        ),
        rbord = rbord,
        theta_inicial = theta_inicial,
        calcular_hessiana = FALSE
      ),
      error = function(e) NULL
    )

    if (!is.null(fit_i)) {
      tabla$logPL[i] <- fit_i$logPL
      tabla$convergence[i] <- fit_i$convergence
    }

    if (i %% 50 == 0 || i == nrow(tabla)) {
      message(
        etiqueta,
        ": ",
        i,
        "/",
        nrow(tabla)
      )
    }
  }

  tabla <- tabla[
    is.finite(tabla$logPL) &
      tabla$convergence == 0,
    ,
    drop = FALSE
  ]

  tabla[
    order(tabla$logPL, decreasing = TRUE),
    ,
    drop = FALSE
  ]
}


buscar_tres_escalas <- function(
  grilla_R1,
  grilla_Rm,
  grilla_R2,
  rbord,
  theta_inicial = NULL,
  etiqueta = "tres escalas"
) {

  tabla <- expand.grid(
    R1 = sort(unique(round(grilla_R1, 6))),
    Rm = sort(unique(round(grilla_Rm, 6))),
    R2 = sort(unique(round(grilla_R2, 6)))
  )

  tabla <- tabla[
    tabla$R1 < tabla$Rm &
      tabla$Rm < tabla$R2,
    ,
    drop = FALSE
  ]

  tabla$logPL <- NA_real_
  tabla$convergence <- NA_integer_

  for (i in seq_len(nrow(tabla))) {

    fit_i <- tryCatch(
      ajustar_mppl(
        radios = c(
          tabla$R1[i],
          tabla$Rm[i],
          tabla$R2[i]
        ),
        rbord = rbord,
        theta_inicial = theta_inicial,
        calcular_hessiana = FALSE
      ),
      error = function(e) NULL
    )

    if (!is.null(fit_i)) {
      tabla$logPL[i] <- fit_i$logPL
      tabla$convergence[i] <- fit_i$convergence
    }

    if (i %% 100 == 0 || i == nrow(tabla)) {
      message(
        etiqueta,
        ": ",
        i,
        "/",
        nrow(tabla)
      )
    }
  }

  tabla <- tabla[
    is.finite(tabla$logPL) &
      tabla$convergence == 0,
    ,
    drop = FALSE
  ]

  tabla[
    order(tabla$logPL, decreasing = TRUE),
    ,
    drop = FALSE
  ]
}


# =============================================================================
# 8. BÚSQUEDA CONJUNTA: DOS ESCALAS VS. TRES ESCALAS
# =============================================================================
#
# Se realiza:
#
#   A) búsqueda gruesa;
#   B) búsqueda fina centrada automáticamente en el mejor punto grueso.
#
# Tanto el modelo de dos escalas como el de tres escalas usan rbord_escalas.
# Así sus log-pseudoverosimilitudes son comparables entre sí.
# =============================================================================


# -----------------------------------------------------------------------------
# 8.1. Modelo de DOS escalas: búsqueda gruesa
# -----------------------------------------------------------------------------

archivo_joint_2_grueso <- ruta_rds(
  "joint_2_escalas_grueso.rds"
)

joint_2_grueso <- usar_cache(
  archivo_joint_2_grueso,
  "búsqueda conjunta gruesa de dos escalas",
  function() {

    buscar_dos_escalas(
      grilla_R1 = grilla_R1_joint,
      grilla_R2 = grilla_R2_joint,
      rbord = rbord_escalas,
      theta_inicial = ajuste_R2_prelim$fit$coef,
      etiqueta = "2 escalas, gruesa"
    )
  }
)

stopifnot(
  nrow(joint_2_grueso) > 0
)

mejor_2_grueso <- joint_2_grueso[1, ]


# -----------------------------------------------------------------------------
# 8.2. Modelo de DOS escalas: búsqueda fina
# -----------------------------------------------------------------------------

archivo_joint_2_fino <- ruta_rds(
  "joint_2_escalas_fino.rds"
)

joint_2_fino <- usar_cache(
  archivo_joint_2_fino,
  "búsqueda conjunta fina de dos escalas",
  function() {

    g1 <- seq(
      mejor_2_grueso$R1 - semiancho_fino_joint,
      mejor_2_grueso$R1 + semiancho_fino_joint,
      by = paso_fino_joint
    )

    g2 <- seq(
      mejor_2_grueso$R2 - semiancho_fino_joint,
      mejor_2_grueso$R2 + semiancho_fino_joint,
      by = paso_fino_joint
    )

    buscar_dos_escalas(
      grilla_R1 = g1,
      grilla_R2 = g2,
      rbord = rbord_escalas,
      theta_inicial = ajuste_R2_prelim$fit$coef,
      etiqueta = "2 escalas, fina"
    )
  }
)

stopifnot(
  nrow(joint_2_fino) > 0
)

mejor_2 <- joint_2_fino[1, ]


# -----------------------------------------------------------------------------
# 8.3. Modelo de TRES escalas: búsqueda gruesa
# -----------------------------------------------------------------------------

archivo_joint_3_grueso <- ruta_rds(
  "joint_3_escalas_grueso.rds"
)

joint_3_grueso <- usar_cache(
  archivo_joint_3_grueso,
  "búsqueda conjunta gruesa de tres escalas",
  function() {

    buscar_tres_escalas(
      grilla_R1 = grilla_R1_joint,
      grilla_Rm = grilla_Rm_joint,
      grilla_R2 = grilla_R2_joint,
      rbord = rbord_escalas,
      theta_inicial = ajuste_Rm_prelim$fit$coef,
      etiqueta = "3 escalas, gruesa"
    )
  }
)

stopifnot(
  nrow(joint_3_grueso) > 0
)

mejor_3_grueso <- joint_3_grueso[1, ]


# -----------------------------------------------------------------------------
# 8.4. Modelo de TRES escalas: búsqueda fina
# -----------------------------------------------------------------------------

archivo_joint_3_fino <- ruta_rds(
  "joint_3_escalas_fino.rds"
)

joint_3_fino <- usar_cache(
  archivo_joint_3_fino,
  "búsqueda conjunta fina de tres escalas",
  function() {

    g1 <- seq(
      mejor_3_grueso$R1 - semiancho_fino_joint,
      mejor_3_grueso$R1 + semiancho_fino_joint,
      by = paso_fino_joint
    )

    gm <- seq(
      mejor_3_grueso$Rm - semiancho_fino_joint,
      mejor_3_grueso$Rm + semiancho_fino_joint,
      by = paso_fino_joint
    )

    g2 <- seq(
      mejor_3_grueso$R2 - semiancho_fino_joint,
      mejor_3_grueso$R2 + semiancho_fino_joint,
      by = paso_fino_joint
    )

    buscar_tres_escalas(
      grilla_R1 = g1,
      grilla_Rm = gm,
      grilla_R2 = g2,
      rbord = rbord_escalas,
      theta_inicial = ajuste_Rm_prelim$fit$coef,
      etiqueta = "3 escalas, fina"
    )
  }
)

stopifnot(
  nrow(joint_3_fino) > 0
)

mejor_3 <- joint_3_fino[1, ]


# -----------------------------------------------------------------------------
# 8.5. Comparación final de las estructuras de radios
# -----------------------------------------------------------------------------

delta_logPL_3_vs_2 <-
  mejor_3$logPL -
  mejor_2$logPL


cat("COMPARACIÓN DE ESCALAS\n")

cat("\nMejores 10 combinaciones de DOS escalas:\n")
print(head(joint_2_fino, 10))

cat("\nMejores 20 combinaciones de TRES escalas:\n")
print(head(joint_3_fino, 20))

cat("\nMejor modelo de dos escalas:\n")
print(mejor_2)

cat("\nMejor modelo de tres escalas:\n")
print(mejor_3)

cat(
  "\nMejora logPL de 3 frente a 2 escalas =",
  delta_logPL_3_vs_2,
  "\n"
)


# =============================================================================
# 9. MODELO FINAL CON RADIOS OPTIMIZADOS CONJUNTAMENTE
# =============================================================================
#
# Para Hueso 306, el análisis anterior mostró una mejora clara del modelo de
# tres escalas frente al de dos escalas. Por ello el modelo final conserva las
# tres escalas y utiliza directamente el mejor triple de la búsqueda fina.
#
# No se escriben a mano los valores de los radios: se extraen de joint_3_fino.
# =============================================================================

R1_final <- as.numeric(mejor_3$R1)
Rm_final <- as.numeric(mejor_3$Rm)
R2_final <- as.numeric(mejor_3$R2)

archivo_modelo_final <- ruta_rds(
  "modelo_final_radios_conjuntos.rds"
)

ajuste_parametros_final <- usar_cache(
  archivo_modelo_final,
  "ajuste final con radios conjuntos",
  function() {

    ajustar_mppl(
      radios = c(
        R1_final,
        Rm_final,
        R2_final
      ),
      rbord = rbord_escalas,
      theta_inicial = ajuste_Rm_prelim$fit$coef,
      calcular_hessiana = TRUE
    )
  }
)

# Se conserva la estructura ajuste_final$fit utilizada en el resto del script.
ajuste_final <- list(
  R1 = R1_final,
  Rm = Rm_final,
  R2 = R2_final,
  rbord = rbord_escalas,
  fit = ajuste_parametros_final,
  comparacion = list(
    mejor_2 = mejor_2,
    mejor_3 = mejor_3,
    delta_logPL_3_vs_2 = delta_logPL_3_vs_2
  )
)

theta_final <- ajuste_final$fit$coef
beta_final <- ajuste_final$fit$beta
gamma_final <- ajuste_final$fit$gamma

names(gamma_final) <- c(
  "gamma1",
  "gammam",
  "gamma2"
)

# Interacción efectiva por anillos debido a que los conteos son acumulativos.
gamma_anillos <- c(
  hasta_R1 = prod(gamma_final),
  R1_a_Rm = gamma_final["gammam"] * gamma_final["gamma2"],
  Rm_a_R2 = gamma_final["gamma2"]
)


cat("MODELO FINAL\n")
cat("Marca continua: r_min\n")
cat("h0 =", h0, "\n")
cat("c_rmin =", c_rmin, "\n")
cat("rbord común =", rbord_escalas, "\n")
cat("R1 =", R1_final, "\n")
cat("Rm =", Rm_final, "\n")
cat("R2 =", R2_final, "\n")
cat("beta =", beta_final, "\n")
cat("Gammas acumulativos:\n")
print(gamma_final)
cat("Interacción efectiva por anillos:\n")
print(gamma_anillos)
cat("logPL =", ajuste_final$fit$logPL, "\n")
cat("Convergencia optim =", ajuste_final$fit$convergence, "\n")
cat("Mejora logPL 3 vs 2 =", delta_logPL_3_vs_2, "\n")


# =============================================================================
# 10. INTERACCIÓN LOCAL PARA LA VALIDACIÓN CONDICIONADA EN N
# =============================================================================
#
# La estimación de R1, Rm, R2, beta y gamma se conserva tal como fue obtenida
# anteriormente mediante pseudoverosimilitud marcada no condicionada.
#
# Para la validación se condiciona en N(W) = n observado.
# Por ello beta^N es constante y desaparece de la razón de aceptación.
#
# Las marcas r_min siguen siendo aleatorias y se proponen desde su distribución
# empírica observada.
# =============================================================================

log_interaccion_local <- function(
  x,
  y,
  marca,
  puntos,
  marcas
) {

  if (nrow(puntos) == 0) {
    return(0)
  }

  distancias <- sqrt(
    (puntos[, 1] - x)^2 +
      (puntos[, 2] - y)^2
  )

  h_vec <- pmax(
    h0,
    c_rmin * (marca + marcas)
  )

  if (any(distancias < h_vec)) {
    return(-Inf)
  }

  t1 <- sum(distancias <= R1_final)
  tm <- sum(distancias <= Rm_final)
  t2 <- sum(distancias <= R2_final)

  theta_final[2] * t1 +
    theta_final[3] * tm +
    theta_final[4] * t2
}


# =============================================================================
# 11. SIMULADOR MCMC CONDICIONADO EN N
# =============================================================================
#
# N permanece constante.
#
# Dos movimientos:
#   1) mover la posición de un poro manteniendo su marca;
#   2) actualizar su marca manteniendo la posición.
#
# Las posiciones nuevas se proponen uniformemente en W.
# Las marcas nuevas se proponen desde la distribución empírica de r_min.
# =============================================================================

simular_condicionado_N <- function(
  n_guardadas,
  burnin,
  thinning,
  seed,
  guardar_traza = FALSE,
  prob_mover_posicion = 0.8
) {

  stopifnot(
    n_guardadas >= 1,
    burnin >= 0,
    thinning >= 1,
    prob_mover_posicion > 0,
    prob_mover_posicion < 1
  )

  set.seed(seed)

  puntos <- cbind(
    X$x,
    X$y
  )

  marcas <- marcas_obs
  n_fijo <- nrow(puntos)

  stopifnot(
    n_fijo == n,
    length(marcas) == n_fijo
  )

  log_interaccion_total <- function(
    puntos,
    marcas
  ) {

    D <- as.matrix(
      dist(puntos)
    )

    ind <- upper.tri(D)

    H <- c_rmin * outer(
      marcas,
      marcas,
      "+"
    )

    H[H < h0] <- h0

    if (any(D[ind] < H[ind])) {
      return(-Inf)
    }

    s1 <- sum(D[ind] <= R1_final)
    sm <- sum(D[ind] <= Rm_final)
    s2 <- sum(D[ind] <= R2_final)

    theta_final[2] * s1 +
      theta_final[3] * sm +
      theta_final[4] * s2
  }

  energia_actual <- log_interaccion_total(
    puntos,
    marcas
  )

  stopifnot(
    is.finite(energia_actual)
  )

  total_iter <- burnin +
    n_guardadas * thinning

  simulaciones <- vector(
    "list",
    n_guardadas
  )

  traza_energia <- if (guardar_traza) {
    numeric(total_iter)
  } else {
    NULL
  }

  propuestas_pos <- 0L
  aceptadas_pos <- 0L

  propuestas_marca <- 0L
  aceptadas_marca <- 0L

  indice_guardado <- 0L

  for (iter in seq_len(total_iter)) {

    i <- sample.int(
      n_fijo,
      1
    )

    puntos_resto <- puntos[
      -i,
      ,
      drop = FALSE
    ]

    marcas_resto <- marcas[
      -i
    ]

    log_old <- log_interaccion_local(
      x = puntos[i, 1],
      y = puntos[i, 2],
      marca = marcas[i],
      puntos = puntos_resto,
      marcas = marcas_resto
    )

    stopifnot(
      is.finite(log_old)
    )

    if (runif(1) < prob_mover_posicion) {

      propuestas_pos <- propuestas_pos + 1L

      U <- runifpoint(
        1,
        win = W
      )

      x_new <- U$x[1]
      y_new <- U$y[1]
      marca_new <- marcas[i]

      log_new <- log_interaccion_local(
        x = x_new,
        y = y_new,
        marca = marca_new,
        puntos = puntos_resto,
        marcas = marcas_resto
      )

      if (is.finite(log_new)) {

        log_alpha <- log_new - log_old

        if (
          log(runif(1)) <
            min(0, log_alpha)
        ) {

          puntos[i, ] <- c(
            x_new,
            y_new
          )

          energia_actual <- energia_actual +
            log_alpha

          aceptadas_pos <- aceptadas_pos + 1L
        }
      }

    } else {


      propuestas_marca <- propuestas_marca + 1L

      marca_new <- sample(
        marcas_obs,
        size = 1
      )

      log_new <- log_interaccion_local(
        x = puntos[i, 1],
        y = puntos[i, 2],
        marca = marca_new,
        puntos = puntos_resto,
        marcas = marcas_resto
      )

      if (is.finite(log_new)) {

        log_alpha <- log_new - log_old

        if (
          log(runif(1)) <
            min(0, log_alpha)
        ) {

          marcas[i] <- marca_new

          energia_actual <- energia_actual +
            log_alpha

          aceptadas_marca <- aceptadas_marca + 1L
        }
      }
    }

    if (guardar_traza) {
      traza_energia[iter] <- energia_actual
    }

    if (
      iter > burnin &&
      (iter - burnin) %% thinning == 0
    ) {

      indice_guardado <- indice_guardado + 1L

      stopifnot(
        nrow(puntos) == n_fijo,
        length(marcas) == n_fijo,
        all(
          inside.owin(
            puntos[, 1],
            puntos[, 2],
            w = W
          )
        )
      )

      Xsim <- ppp(
        x = puntos[, 1],
        y = puntos[, 2],
        window = W
      )

      marks(Xsim) <- marcas

      stopifnot(
        npoints(Xsim) == n_fijo
      )

      simulaciones[[indice_guardado]] <- Xsim
    }
  }

  list(
    patrones = simulaciones,
    traza_energia = traza_energia,
    aceptacion_posicion = if (propuestas_pos > 0) {
      aceptadas_pos / propuestas_pos
    } else {
      NA_real_
    },
    aceptacion_marca = if (propuestas_marca > 0) {
      aceptadas_marca / propuestas_marca
    } else {
      NA_real_
    },
    N = n_fijo
  )
}


# =============================================================================
# 12. PILOTO CONDICIONADO Y ELECCIÓN DE THINNING
# =============================================================================
#
# Como N es fijo, la mezcla se diagnostica con la traza de la interacción
# logarítmica, no con la traza del número de puntos.
# =============================================================================

archivo_piloto_cond <- ruta_rds(
  "piloto_condicionado_N.rds"
)

piloto_cond <- usar_cache(
  archivo_piloto_cond,
  "piloto condicionado en N",
  function() {

    simular_condicionado_N(
      n_guardadas = n_guardadas_piloto,
      burnin = burnin_piloto,
      thinning = thinning_piloto,
      seed = seed_piloto,
      guardar_traza = TRUE,
      prob_mover_posicion = 0.8
    )
  }
)

stopifnot(
  piloto_cond$N == n
)

traza_energia_post <- piloto_cond$traza_energia[
  (burnin_piloto + 1):
    length(piloto_cond$traza_energia)
]

cat("\n========================================\n")
cat("PILOTO CONDICIONADO EN N\n")
cat("========================================\n")

cat("N fijo =", piloto_cond$N, "\n")
cat("Aceptación posición =", piloto_cond$aceptacion_posicion, "\n")
cat("Aceptación marca =", piloto_cond$aceptacion_marca, "\n")

cat("\nResumen de la traza de interacción:\n")
print(summary(traza_energia_post))

cat(
  "SD de la traza =",
  sd(traza_energia_post),
  "\n"
)

plot(
  traza_energia_post,
  type = "l",
  xlab = "Iteración",
  ylab = "Interacción logarítmica",
  main = ""
)

abline(
  h = mean(traza_energia_post),
  lty = 2
)


# -----------------------------------------------------------------------------
# ACF
# -----------------------------------------------------------------------------

lags_revisar <- c(
  100,
  500,
  1000,
  2000,
  3000,
  5000,
  7500,
  10000,
  15000,
  20000,
  25000,
  30000
)

lags_revisar <- lags_revisar[
  lags_revisar <
    length(traza_energia_post)
]

acf_obj <- acf(
  traza_energia_post,
  lag.max = max(lags_revisar),
  plot = FALSE
)

acf_val <- acf_obj$acf[, , 1]

tabla_acf <- data.frame(
  lag = lags_revisar,
  ACF = acf_val[
    lags_revisar + 1
  ]
)

cat("\nACF de la traza de interacción:\n")
print(tabla_acf)

plot(
  acf_obj,
  main = ""
)


# -----------------------------------------------------------------------------
# Elección automática conservadora del thinning
# -----------------------------------------------------------------------------

cumple <- logical(
  nrow(tabla_acf)
)

for (i in seq_len(nrow(tabla_acf))) {

  cumple[i] <-
    abs(tabla_acf$ACF[i]) <= 0.05 &&
    all(
      abs(
        tabla_acf$ACF[
          i:nrow(tabla_acf)
        ]
      ) <= 0.10
    )
}

if (any(cumple)) {

  thinning_final <- tabla_acf$lag[
    which(cumple)[1]
  ]

} else {

  candidatos_utiles <- which(
    tabla_acf$lag >= 2000
  )

  i_min <- candidatos_utiles[
    which.min(
      abs(
        tabla_acf$ACF[
          candidatos_utiles
        ]
      )
    )
  ]

  thinning_final <- tabla_acf$lag[
    i_min
  ]

  warning(
    "No se encontró un lag que cumpla el criterio completo; ",
    "se usa el candidato con menor |ACF| entre los lags >= 2000."
  )
}

cat(
  "\nthinning final =",
  thinning_final,
  "\n"
)


# =============================================================================
# 13. SIMULACIONES FINALES CONDICIONADAS EN N
# =============================================================================

archivo_simulaciones_cond <- ruta_rds(
  paste0(
    "simulaciones_condicionadas_N",
    n,
    "_",
    nsim_gof,
    "_thin",
    thinning_final,
    ".rds"
  )
)

sim_final <- usar_cache(
  archivo_simulaciones_cond,
  "simulaciones finales condicionadas en N",
  function() {

    simular_condicionado_N(
      n_guardadas = nsim_gof,
      burnin = burnin_final,
      thinning = thinning_final,
      seed = seed_simulacion,
      guardar_traza = FALSE,
      prob_mover_posicion = 0.8
    )
  }
)

stopifnot(
  sim_final$N == n,
  length(sim_final$patrones) == nsim_gof,
  all(
    sapply(
      sim_final$patrones,
      npoints
    ) == n
  )
)

cat("\n========================================\n")
cat("SIMULACIÓN FINAL CONDICIONADA\n")
cat("========================================\n")

cat("N fijo =", sim_final$N, "\n")
cat("Aceptación posición =", sim_final$aceptacion_posicion, "\n")
cat("Aceptación marca =", sim_final$aceptacion_marca, "\n")

# =============================================================================
# 14. VALIDACIÓN PRINCIPAL DEL PROCESO MARCADO
# =============================================================================
#
# La marca del modelo es continua:
#
#     m_i = r_i^min.
#
# Por tanto, la validación principal debe estudiar no solamente las posiciones
# de los centros, sino también la relación entre las marcas y las distancias
# entre puntos.
#
# Se utilizan tres estadísticos para marcas numéricas continuas:
#
#   1) markcorr:
#        correlación de marcas de Stoyan.
#
#   2) markvario:
#        variograma de marcas.
#
#   3) Kmark:
#        función K ponderada por las marcas.
#
# Las tres curvas se calculan sobre las MISMAS simulaciones condicionadas en N
# de la Sección 13.
#
# Para markcorr y Kmark se usa explícitamente:
#
#     f(m_i,m_j) = m_i*m_j.
#
# Para markvario se usa normalise = TRUE, de modo que la referencia bajo
# independencia de marcas sea 1.
# =============================================================================


# -----------------------------------------------------------------------------
# 14.1. Rango de distancias para los estadísticos marcados
# -----------------------------------------------------------------------------

r_marca_max <- min(
  120,
  max(
    80,
    ceiling(
      R2_final + 10
    )
  )
)

r_marca <- seq(
  0,
  r_marca_max,
  by = 0.5
)

r_Kmark <- seq(
  0,
  r_marca_max,
  by = 1
)


# -----------------------------------------------------------------------------
# 14.2. Función de ponderación de las marcas
# -----------------------------------------------------------------------------

f_producto_marcas <- function(
  m1,
  m2
) {

  m1 * m2
}


# -----------------------------------------------------------------------------
# 14.3. Funciones marcadas
# -----------------------------------------------------------------------------

markcorr_fun <- function(
  Y,
  ...
) {

  markcorr(
    Y,
    f = f_producto_marcas,
    r = r_marca,
    correction = "translate",
    method = "density",
    normalise = TRUE
  )
}


markvario_fun <- function(
  Y,
  ...
) {

  markvario(
    Y,
    r = r_marca,
    correction = "translate",
    method = "density",
    normalise = TRUE
  )
}


Kmark_fun <- function(
  Y,
  ...
) {

  Kmark(
    Y,
    f = f_producto_marcas,
    r = r_Kmark,
    correction = "translate",
    normalise = TRUE
  )
}


# -----------------------------------------------------------------------------
# 14.4. Curvas observadas
# -----------------------------------------------------------------------------

markcorr_obs <- markcorr_fun(
  X_marcado
)

markvario_obs <- markvario_fun(
  X_marcado
)

Kmark_obs <- Kmark_fun(
  X_marcado
)


# -----------------------------------------------------------------------------
# 14.5. Envelopes Monte Carlo marcados
# -----------------------------------------------------------------------------

archivo_GOF_marcado <- ruta_rds(
  paste0(
    "GOF_marcado_condicionado_N",
    n,
    "_",
    nsim_gof,
    ".rds"
  )
)


resultado_GOF_marcado <- usar_cache(
  archivo_GOF_marcado,
  "validación marcada condicionada en N",
  function() {

    env_markcorr <- envelope(
      X_marcado,
      fun = markcorr_fun,
      nsim = nsim_gof,
      simulate = sim_final$patrones,
      savefuns = TRUE,
      verbose = FALSE
    )


    env_markvario <- envelope(
      X_marcado,
      fun = markvario_fun,
      nsim = nsim_gof,
      simulate = sim_final$patrones,
      savefuns = TRUE,
      verbose = FALSE
    )


    env_Kmark <- envelope(
      X_marcado,
      fun = Kmark_fun,
      nsim = nsim_gof,
      simulate = sim_final$patrones,
      savefuns = TRUE,
      verbose = FALSE
    )


    envelopes <- list(
      markcorr = env_markcorr,
      markvario = env_markvario,
      Kmark = env_Kmark
    )


    # GET no admite NA/Inf. Se eliminan únicamente los extremos no finitos.
    curvas_GET <- lapply(
      envelopes,
      function(env) {

        crop_curves(
          env,
          allfinite = TRUE
        )
      }
    )


    GET_global <- global_envelope_test(
      curve_sets = curvas_GET,
      type = "erl",
      alpha = 0.05
    )


    GET_individual <- lapply(
      curvas_GET,
      function(curvas) {

        global_envelope_test(
          curve_sets = curvas,
          type = "erl",
          alpha = 0.05
        )
      }
    )


    p_individual <- sapply(
      GET_individual,
      function(obj) {

        attr(
          obj,
          "p"
        )
      }
    )


    list(
      envelopes = envelopes,
      curvas_GET = curvas_GET,
      GET = GET_global,
      GET_individuales = GET_individual,
      p_individuales = p_individual
    )
  }
)


GET_marcado_global <- resultado_GOF_marcado$GET

p_global_marcado <- attr(
  GET_marcado_global,
  "p"
)

p_individual_marcado <-
  resultado_GOF_marcado$p_individuales



cat("VALIDACIÓN DEL PROCESO MARCADO\n")

cat(
  "N condicionado =",
  n,
  "\n"
)

cat(
  "Marca = r_min continua\n"
)

cat(
  "p global marcado =",
  p_global_marcado,
  "\n"
)

cat(
  "p individuales marcados:\n"
)

print(
  p_individual_marcado
)


# -----------------------------------------------------------------------------
# 14.6. Gráficos marcados
# -----------------------------------------------------------------------------

plot(
  resultado_GOF_marcado$envelopes$markcorr,
  main = "Correlación de marcas"
)

plot(
  resultado_GOF_marcado$envelopes$markvario,
  main = "Variograma de marcas"
)

plot(
  resultado_GOF_marcado$envelopes$Kmark,
  main = "K ponderada por marcas"
)

plot(
  GET_marcado_global
)


# =============================================================================
# 15. VALIDACIÓN COMPLEMENTARIA DEL PROCESO DE CENTROS
# =============================================================================
#
# Los estadísticos K, F, G y J se mantienen como diagnóstico complementario.
#
# Aquí las marcas se eliminan mediante unmark(), porque el objetivo es evaluar
# solamente la organización espacial del proceso de centros (ground process).
# =============================================================================

r_K <- seq(
  0,
  200,
  by = 1
)

r_FG <- seq(
  0,
  80,
  by = 0.5
)


K_fun <- function(
  Y,
  ...
) {

  Kest(
    unmark(Y),
    r = r_K,
    correction = "translate"
  )
}


F_fun <- function(
  Y,
  ...
) {

  Fest(
    unmark(Y),
    r = r_FG,
    correction = "km"
  )
}


G_fun <- function(
  Y,
  ...
) {

  Gest(
    unmark(Y),
    r = r_FG,
    correction = "km"
  )
}


F_obs <- F_fun(
  X
)


validos_J <-
  is.finite(
    F_obs$km
  ) &
  F_obs$km <= 0.90


stopifnot(
  any(
    validos_J
  )
)


r_J_max <- max(
  F_obs$r[
    validos_J
  ]
)


r_J <- seq(
  0,
  r_J_max,
  by = 0.5
)


J_fun <- function(
  Y,
  ...
) {

  Jest(
    unmark(Y),
    r = r_J,
    correction = "km"
  )
}


# =============================================================================
# 16. ENVELOPES K, F, G Y J DEL PROCESO DE CENTROS
# =============================================================================
#
# Se utilizan las mismas simulaciones condicionadas en N de la validación
# marcada, pero se eliminan sus marcas antes de calcular K, F, G y J.
# =============================================================================

archivo_GOF_centros <- ruta_rds(
  paste0(
    "GOF_centros_KFGJ_condicionado_N",
    n,
    "_",
    nsim_gof,
    ".rds"
  )
)


resultado_GOF_centros <- usar_cache(
  archivo_GOF_centros,
  "validación K-F-G-J del proceso de centros",
  function() {

    simulaciones_centros <- lapply(
      sim_final$patrones,
      unmark
    )


    env_K <- envelope(
      X,
      fun = K_fun,
      nsim = nsim_gof,
      simulate = simulaciones_centros,
      savefuns = TRUE,
      verbose = FALSE
    )


    env_F <- envelope(
      X,
      fun = F_fun,
      nsim = nsim_gof,
      simulate = simulaciones_centros,
      savefuns = TRUE,
      verbose = FALSE
    )


    env_G <- envelope(
      X,
      fun = G_fun,
      nsim = nsim_gof,
      simulate = simulaciones_centros,
      savefuns = TRUE,
      verbose = FALSE
    )


    env_J <- envelope(
      X,
      fun = J_fun,
      nsim = nsim_gof,
      simulate = simulaciones_centros,
      savefuns = TRUE,
      verbose = FALSE
    )


    envelopes <- list(
      K = env_K,
      F = env_F,
      G = env_G,
      J = env_J
    )


    curvas_GET <- lapply(
      envelopes,
      function(env) {

        crop_curves(
          env,
          allfinite = TRUE
        )
      }
    )


    GET_global <- global_envelope_test(
      curve_sets = curvas_GET,
      type = "erl",
      alpha = 0.05
    )


    GET_individual <- lapply(
      curvas_GET,
      function(curvas) {

        global_envelope_test(
          curve_sets = curvas,
          type = "erl",
          alpha = 0.05
        )
      }
    )


    p_individual <- sapply(
      GET_individual,
      function(obj) {

        attr(
          obj,
          "p"
        )
      }
    )


    list(
      envelopes = envelopes,
      curvas_GET = curvas_GET,
      GET = GET_global,
      GET_individuales = GET_individual,
      p_individuales = p_individual
    )
  }
)


GET_centros_global <- resultado_GOF_centros$GET

p_global_centros <- attr(
  GET_centros_global,
  "p"
)

p_individual_centros <-
  resultado_GOF_centros$p_individuales


cat("\n========================================\n")
cat("VALIDACIÓN COMPLEMENTARIA DE CENTROS\n")
cat("========================================\n")

cat(
  "N condicionado =",
  n,
  "\n"
)

cat(
  "p global K-F-G-J =",
  p_global_centros,
  "\n"
)

cat(
  "p individuales K-F-G-J:\n"
)

print(
  p_individual_centros
)


plot(
  GET_centros_global
)


# =============================================================================
# 17. OBJETO FINAL
# =============================================================================

modelo_final <- list(
  hueso = num_hueso,

  marca = "radio_min",

  hard_core = list(
    h0 = h0,
    c_rmin = c_rmin,
    umbral_suma_marcas = s_umbral,
    formula = "max(h0, c_rmin*(m_i+m_j))"
  ),

  estimacion = list(
    tipo = "pseudoverosimilitud_marcada_no_condicionada",
    seleccion_radios = "busqueda_conjunta_gruesa_y_fina_con_borde_comun",
    rbord_escalas = rbord_escalas,

    radios = c(
      R1 = R1_final,
      Rm = Rm_final,
      R2 = R2_final
    ),

    beta = beta_final,
    gamma = gamma_final,
    gamma_anillos = gamma_anillos,
    theta = theta_final,
    logPL = ajuste_final$fit$logPL,
    mejor_dos_escalas = mejor_2,
    mejor_tres_escalas = mejor_3,
    delta_logPL_3_vs_2 = delta_logPL_3_vs_2
  ),

  simulacion_condicionada = list(
    condicionada_en_N = TRUE,
    N = n,
    marcas_fijas = FALSE,
    referencia_marcas = "distribucion_empirica_radio_min",
    nsim = nsim_gof,
    burnin = burnin_final,
    thinning = thinning_final,
    aceptacion_posicion = sim_final$aceptacion_posicion,
    aceptacion_marca = sim_final$aceptacion_marca
  ),

  validacion_marcada = list(
    estadisticos = c(
      "markcorr",
      "markvario",
      "Kmark"
    ),
    p_global = p_global_marcado,
    p_individuales = p_individual_marcado
  ),

  validacion_centros = list(
    estadisticos = c(
      "K",
      "F",
      "G",
      "J"
    ),
    p_global = p_global_centros,
    p_individuales = p_individual_centros
  )
)


saveRDS(
  modelo_final,
  ruta_rds(
    "modelo_final_rmin_escalas_conjuntas_validacion_marcada_condicionada_N.rds"
  )
)


cat("\n========================================\n")
cat("ANÁLISIS FINALIZADO\n")
cat("========================================\n")

cat(
  "Estimación: pseudoverosimilitud marcada con radios seleccionados conjuntamente\n"
)

cat(
  "Validación: condicionada en N =",
  n,
  "\n"
)

cat(
  "Marca: r_min continua y aleatoria\n"
)

cat(
  "h(m_i,m_j)=max{",
  h0,
  ", ",
  c_rmin,
  "(m_i+m_j)}\n",
  sep = ""
)

cat(
  "R1 =",
  R1_final,
  "\n"
)

cat(
  "Rm =",
  Rm_final,
  "\n"
)

cat(
  "R2 =",
  R2_final,
  "\n"
)

cat(
  "Gammas:\n"
)

print(
  gamma_final
)

cat(
  "p global marcado =",
  p_global_marcado,
  "\n"
)



cat(
  "p global K-F-G-J =",
  p_global_centros,
  "\n"
)

cat(
  "RDS final:\n",
  normalizePath(
    ruta_rds(
      "modelo_final_rmin_escalas_conjuntas_validacion_marcada_condicionada_N.rds"
    )
  ),
  "\n"
)



plot(
  resultado_GOF_marcado$envelopes$markcorr,
  main = "Correlación de marcas"
)

plot(
  resultado_GOF_marcado$envelopes$markvario,
  main = "Variograma de marcas"
)

plot(
  resultado_GOF_marcado$envelopes$Kmark,
  main = expression(K[mark])
)


