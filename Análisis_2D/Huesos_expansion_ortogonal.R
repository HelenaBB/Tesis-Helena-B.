library(spatstat.geom)
library(spatstat.explore)
library(spatstat.model)
library(spatstat.random)
library(GET)

setwd("~/Desktop/Huesos")

set.seed(1661)


# =============================================================================
# CONFIGURACIÓN DEL HUESO
# Cambiar SOLO num_hueso para trabajar con otro hueso
# =============================================================================

num_hueso <- 306

nombre_hueso <- paste0(
  "hueso",
  num_hueso
)

version_analisis <- "v1"


# =============================================================================
# CONFIGURACIÓN DEL MODELO
# =============================================================================

# Elegir: "coseno" o "bessel"
base <- "bessel"

grilla_R_total <- seq(
  61,
  67,
  by = 1
)

Kmax <- 6
nd_ppm <- 128

# Ventana común de observación
cx <- 510
cy <- 511
radio_ventana <- 475

stopifnot(
  base %in% c("coseno", "bessel")
)

nombre_base <- switch(
  base,
  "coseno" = "Coseno",
  "bessel" = "Fourier-Bessel"
)

cat("\nHueso seleccionado:", num_hueso, "\n")
cat("Base seleccionada:", nombre_base, "\n")


# =============================================================================
# RUTAS DE ENTRADA
# =============================================================================

archivo_patron <- file.path(
  "Patrón",
  paste0(
    "patron_puntual_",
    nombre_hueso,
    ".csv"
  )
)

stopifnot(
  file.exists(archivo_patron)
)


# =============================================================================
# CARPETAS DE SALIDA
# =============================================================================

dir_rds_raiz <- file.path(
  "rds",
  nombre_hueso,
  "expansion_ortogonal"
)

dir_resultados <- file.path(
  "Resultados",
  nombre_hueso,
  "expansion_ortogonal"
)

dir.create(
  dir_rds_raiz,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  dir_resultados,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# CACHÉ POR VERSIÓN DE LOS DATOS
# =============================================================================

configuracion_cache <- list(
  num_hueso = num_hueso,
  version_script = paste0(
    nombre_hueso,
    "_expansion_ortogonal_",
    version_analisis
  ),
  md5 = tools::md5sum(archivo_patron),
  centro = c(cx, cy),
  radio = radio_ventana,
  Kmax = Kmax,
  nd_ppm = nd_ppm,
  grilla_R_total = grilla_R_total
)

archivo_temporal_cache <- tempfile(fileext = ".rds")

saveRDS(
  configuracion_cache,
  archivo_temporal_cache
)

clave_cache <- unname(
  tools::md5sum(archivo_temporal_cache)
)

unlink(archivo_temporal_cache)

dir_rds <- file.path(
  dir_rds_raiz,
  clave_cache
)

dir.create(
  dir_rds,
  recursive = TRUE,
  showWarnings = FALSE
)

ruta_rds <- function(nombre) {
  file.path(dir_rds, nombre)
}

ruta_resultado <- function(nombre) {
  file.path(dir_resultados, nombre)
}

saveRDS(
  configuracion_cache,
  ruta_rds("configuracion.rds")
)

message(
  "RDS de ",
  nombre_hueso,
  " / expansión ortogonal: ",
  normalizePath(dir_rds)
)


# =============================================================================
# 1. DATOS
# =============================================================================

datos <- read.csv(
  archivo_patron,
  sep = ";",
  dec = "."
)

n <- nrow(datos)

cat("\nNúmero de cavidades:", n, "\n")


# 2. VENTANA DE OBSERVACIÓN Y PATRÓN PUNTUAL

W <- disc(
  radius = radio_ventana,
  centre = c(cx, cy)
)

dist_centro <- sqrt(
  (datos$x_R - cx)^2 +
    (datos$y_R - cy)^2
)

stopifnot(
  all(is.finite(dist_centro)),
  all(dist_centro <= radio_ventana)
)

X <- ppp(
  x = datos$x_R,
  y = datos$y_R,
  window = W
)

stopifnot(
  npoints(X) == n
)

plot(
  X,
  main = "",
  pch = 20
)


# 3. DIAGNÓSTICO PRELIMINAR DE HOMOGENEIDAD

# Intensidad suavizada: solo diagnóstico exploratorio.
lambda_hat <- density(
  X,
  sigma = bw.diggle(X),
  edge = TRUE
)

plot(lambda_hat, main = "")
plot(X, add = TRUE, pch = 20, cex = 0.5)


# Test condicional por cuadrantes en varias resoluciones.
set.seed(1661)

grillas_homogeneidad <- c(3, 4, 5, 6)

resultados_homogeneidad <- lapply(
  grillas_homogeneidad,
  function(g) {
    quadrat.test(
      X,
      nx = g,
      ny = g,
      method = "MonteCarlo",
      conditional = TRUE,
      nsim = 1999
    )
  }
)

tabla_homogeneidad <- data.frame(
  grilla = paste0(grillas_homogeneidad, "x", grillas_homogeneidad),
  X2 = sapply(resultados_homogeneidad, function(z) unname(z$statistic)),
  p_valor = sapply(resultados_homogeneidad, function(z) z$p.value)
)

print(tabla_homogeneidad)


# 4. HARD CORE

d_nn <- nndist(X)
dmin <- min(d_nn)

delta <- n / (n + 1) * dmin

cat("\ndmin =", dmin, "\n")
cat("delta estimado =", delta, "\n")

hist(
  d_nn,
  breaks = 30,
  main = "Distancias al vecino más cercano",
  xlab = "Distancia"
)

abline(
  v = delta,
  lty = 2,
  lwd = 2
)


# =============================================================================
# 5. RANGO TOTAL EXPLORATORIO MEDIANTE K DE RIPLEY
# =============================================================================

# Este valor se conserva SOLO como diagnóstico exploratorio.
# La selección final del rango total se realizará conjuntamente
# con K mediante cAIC en la Sección 9.

r_K <- seq(
  0,
  200,
  by = 0.5
)

K_border <- Kest(
  X,
  r = r_K,
  correction = "border"
)

K_poisson <- pi * K_border$r^2

desviacion_cuad <- (
  K_border$border -
    K_poisson
)^2

validos <- is.finite(
  desviacion_cuad
)


r_validos <- K_border$r[
  validos
]

desviacion_valida <- desviacion_cuad[
  validos
]

indice_R_exploratorio <- which.max(
  desviacion_valida
)

R_total_exploratorio <- r_validos[
  indice_R_exploratorio
]

R_exploratorio <-
  R_total_exploratorio -
  delta

cat(
  "\nRango total exploratorio obtenido con K de Ripley =",
  R_total_exploratorio,
  "\n"
)


R_total_actual <- R_total_exploratorio
R_actual <- R_exploratorio

plot(
  K_border$r,
  desviacion_cuad,
  type = "l",
  lwd = 2,
  xlab = "Distancia r",
  ylab = expression(
    (hat(K)(r) - pi * r^2)^2
  ),
  main = ""
)

abline(
  v = R_total_exploratorio,
  lty = 2,
  lwd = 2
)


# 6. BASES ORTONORMALES

# 6.1. Base coseno

phi_coseno <- function(k, t, R) {

  stopifnot(
    k >= 1,
    R > 0
  )

  if (k == 1) {
    return(
      rep(
        1 / sqrt(R),
        length(t)
      )
    )
  }

  sqrt(2 / R) *
    cos(
      (k - 1) * pi * t / R
    )
}


# 6.2. Base Fourier-Bessel

cero_J0 <- function(k) {

  stopifnot(k >= 1)

  uniroot(
    function(z) {
      besselJ(z, nu = 0)
    },
    lower = (k - 0.5) * pi,
    upper = k * pi,
    tol = 1e-12
  )$root
}

if (base == "bessel") {

  alpha_J0 <- sapply(
    seq_len(Kmax),
    cero_J0
  )

} else {

  alpha_J0 <- NULL
}

phi_bessel <- function(k, t, R) {

  stopifnot(
    k >= 1,
    R > 0,
    !is.null(alpha_J0),
    k <= length(alpha_J0)
  )

  alpha_k <- alpha_J0[k]

  normalizacion <-
    sqrt(2) /
    (
      R *
        abs(
          besselJ(
            alpha_k,
            nu = 1
          )
        )
    )

  normalizacion *
    besselJ(
      alpha_k * t / R,
      nu = 0
    )
}


# 6.3. Interfaz única

phi_base <- function(k, t, R) {

  switch(
    base,

    "coseno" = phi_coseno(
      k = k,
      t = t,
      R = R
    ),

    "bessel" = phi_bessel(
      k = k,
      t = t,
      R = R
    ),

    stop("Base no reconocida.")
  )
}

peso_base <- function(t) {

  switch(
    base,

    "coseno" = rep(
      1,
      length(t)
    ),

    "bessel" = t,

    stop("Base no reconocida.")
  )
}


# 6.4. Comprobación numérica de ortonormalidad

K_test <- min(
  5,
  Kmax
)

M_ortho <- matrix(
  0,
  nrow = K_test,
  ncol = K_test
)

for (j in seq_len(K_test)) {

  for (k in seq_len(K_test)) {

    M_ortho[j, k] <- integrate(
      function(t) {

        phi_base(
          k = j,
          t = t,
          R = R_actual
        ) *
          phi_base(
            k = k,
            t = t,
            R = R_actual
          ) *
          peso_base(t)
      },
      lower = 0,
      upper = R_actual,
      subdivisions = 1000,
      rel.tol = 1e-10,
      abs.tol = 1e-12
    )$value
  }
}

error_ortho <- max(
  abs(
    M_ortho -
      diag(K_test)
  )
)

cat("\nMatriz de ortonormalidad:\n")
print(round(M_ortho, 6))

cat(
  "\nError máximo de ortonormalidad =",
  error_ortho,
  "\n"
)

stopifnot(
  error_ortho < 1e-5
)


# =============================================================================
# 7. RECONSTRUCCIÓN DE g Y phi
# =============================================================================

g_serie <- function(
  r,
  theta,
  delta,
  R
) {

  K <- length(theta)

  resultado <- numeric(
    length(r)
  )

  dentro <- (
    r > delta &
      r <= delta + R
  )

  if (any(dentro)) {

    t <- r[dentro] - delta

    for (k in seq_len(K)) {

      resultado[dentro] <-
        resultado[dentro] +
        theta[k] *
        phi_base(
          k = k,
          t = t,
          R = R
        )
    }
  }

  resultado[r <= delta] <- -Inf
  resultado[r > delta + R] <- 0

  resultado
}

phi_serie <- function(
  r,
  theta,
  delta,
  R
) {

  exp(
    g_serie(
      r = r,
      theta = theta,
      delta = delta,
      R = R
    )
  )
}


#  INTERACCIÓN PAIRWISE PARA ppm

crear_interaccion_serie <- function(
  K,
  delta,
  R
) {

  potencial <- function(
    d,
    par
  ) {

    K_local <- par$K
    delta_local <- par$delta
    R_local <- par$R

    nr <- nrow(d)
    nc <- ncol(d)

    nombres <- paste0(
      "S",
      seq_len(K_local)
    )

    POT <- array(
      0,
      dim = c(
        nr,
        nc,
        K_local
      ),
      dimnames = list(
        NULL,
        NULL,
        nombres
      )
    )

    dentro <- (
      d > delta_local &
        d <= delta_local + R_local
    )

    hard <- (
      d <= delta_local
    )

    if (any(dentro)) {

      t <- d[dentro] - delta_local

      for (k in seq_len(K_local)) {

        plano <- matrix(
          0,
          nrow = nr,
          ncol = nc
        )

        plano[dentro] <-
          phi_base(
            k = k,
            t = t,
            R = R_local
          )

        POT[, , k] <- plano
      }
    }

    if (any(hard)) {

      plano_1 <- POT[, , 1]
      plano_1[hard] <- -Inf
      POT[, , 1] <- plano_1
    }

    if (K_local == 1) {

      return(
        matrix(
          POT[, , 1],
          nrow = nr,
          ncol = nc,
          dimnames = dimnames(d)
        )
      )
    }

    POT
  }

  interaccion <- Pairwise(
    pot = potencial,
    name = paste0(
      "Serie ",
      nombre_base,
      " K=",
      K
    ),
    par = list(
      K = K,
      delta = delta,
      R = R
    ),
    parnames = c(
      "Número de términos",
      "Hard core",
      "Longitud del rango"
    )
  )

  interaccion$irange <- function(
    self,
    coeffs = NULL,
    epsilon = 0,
    ...
  ) {

    self$par$delta +
      self$par$R
  }

  interaccion
}


# =============================================================================
# 9. SELECCIÓN CONJUNTA DE R_total Y K MEDIANTE cAIC
# =============================================================================

# Esta etapa puede ser costosa. Se guarda en .RData.
# Al volver a ejecutar el script, primero se busca el archivo correspondiente
# a la base actual. Solo si no existe se recalcula la grilla completa.

grilla_R_total_valida <- grilla_R_total[
  grilla_R_total > delta + 1
]

stopifnot(
  length(
    grilla_R_total_valida
  ) > 0
)

rbord_comparacion <- max(
  grilla_R_total_valida
)

archivo_seleccion_RK <- ruta_rds(
  paste0(
    nombre_hueso,
    "_seleccion_RK_",
    base,
    ".RData"
  )
)

archivo_tabla_RK_legacy <- ruta_resultado(
  paste0(
    nombre_hueso,
    "_cAIC_RK_",
    base,
    ".csv"
  )
)

cat(
  "\nGrilla de R_total:\n"
)

print(
  grilla_R_total_valida
)

cat(
  "\nBorde común para comparación =",
  rbord_comparacion,
  "\n"
)

cat(
  "Kmax =",
  Kmax,
  "\n"
)

cat(
  "nd usado por ppm =",
  nd_ppm,
  "\n"
)


if (
  file.exists(
    archivo_seleccion_RK
  )
) {

  cat(
    "\nCargando selección R_total x K guardada:\n",
    archivo_seleccion_RK,
    "\n"
  )

  load(
    archivo_seleccion_RK
  )

} else if (
  file.exists(
    archivo_tabla_RK_legacy
  )
) {

  cat(
    "\nNo existe todavía el .RData de selección,",
    "\npero se encontró la tabla cAIC_RK en CSV.",
    "\nSe migrará sin volver a ajustar la grilla.\n"
  )


  tabla_RK <- read.csv(
    archivo_tabla_RK_legacy
  )


  if (
    !"Delta_cAIC" %in%
    names(
      tabla_RK
    )
  ) {

    tabla_RK$Delta_cAIC <-
      tabla_RK$cAIC -
      min(
        tabla_RK$cAIC,
        na.rm = TRUE
      )
  }


  indice_mejor_RK <- which.min(
    ifelse(
      is.finite(
        tabla_RK$cAIC
      ),
      tabla_RK$cAIC,
      Inf
    )
  )


  mejor_RK <- tabla_RK[
    indice_mejor_RK,
  ]


  R_total_actual <-
    mejor_RK$R_total

  R_actual <-
    mejor_RK$R

  K_cAIC <-
    mejor_RK$K


  indices_mejor_por_R <- unlist(
    lapply(
      split(
        seq_len(
          nrow(
            tabla_RK
          )
        ),
        tabla_RK$R_total
      ),
      function(ind) {

        ind_validos <- ind[
          is.finite(
            tabla_RK$cAIC[ind]
          )
        ]

        if (
          length(
            ind_validos
          ) == 0
        ) {

          return(
            integer(0)
          )
        }

        ind_validos[
          which.min(
            tabla_RK$cAIC[
              ind_validos
            ]
          )
        ]
      }
    )
  )


  tabla_mejor_por_R <-
    tabla_RK[
      indices_mejor_por_R,
      c(
        "R_total",
        "R",
        "K",
        "logPL",
        "penalizacion",
        "cAIC",
        "Delta_cAIC"
      )
    ]


  tabla_mejor_por_R <-
    tabla_mejor_por_R[
      order(
        tabla_mejor_por_R$R_total
      ),
    ]

  rownames(
    tabla_mejor_por_R
  ) <- NULL


  tabla_ppm <- subset(
    tabla_RK,
    R_total ==
      R_total_actual
  )

  tabla_ppm <- tabla_ppm[
    order(
      tabla_ppm$K
    ),
  ]

  rownames(
    tabla_ppm
  ) <- NULL


  save(
    tabla_RK,
    mejor_RK,
    indice_mejor_RK,
    R_total_actual,
    R_actual,
    K_cAIC,
    indices_mejor_por_R,
    tabla_mejor_por_R,
    tabla_ppm,
    rbord_comparacion,
    grilla_R_total_valida,
    file = archivo_seleccion_RK
  )


  cat(
    "\nSelección migrada y guardada como .RData.\n"
  )

} else {

  cat(
    "\nNo existe una selección R_total x K guardada.",
    "\nSe calculará ahora.\n"
  )


  # ---------------------------------------------------------------------------
  # 9.1. Ajuste de todos los pares (R_total, K)
  # ---------------------------------------------------------------------------

  tabla_RK <- data.frame(
    R_total = numeric(0),
    R = numeric(0),
    K = integer(0),
    logPL = numeric(0),
    penalizacion = numeric(0),
    cAIC = numeric(0),
    ajuste_ok = logical(0)
  )

  contador_modelo <- 0L


  for (
    R_total_i in grilla_R_total_valida
  ) {

    R_i <-
      R_total_i -
      delta

    stopifnot(
      R_i > 0
    )


    for (
      K_i in seq_len(
        Kmax
      )
    ) {

      contador_modelo <-
        contador_modelo + 1L


      cat(
        "\nAjustando modelo ",
        contador_modelo,
        ": R_total = ",
        R_total_i,
        ", K = ",
        K_i,
        "\n",
        sep = ""
      )


      resultado_i <- tryCatch(
        {

          interaccion_i <-
            crear_interaccion_serie(
              K = K_i,
              delta = delta,
              R = R_i
            )


          fit_i <- ppm(
            X ~ 1,
            interaction = interaccion_i,
            correction = "border",
            rbord = rbord_comparacion,
            nd = nd_ppm,
            forcefit = TRUE
          )


          logPL_i <- as.numeric(
            logLik(
              fit_i
            )
          )


          Hinv_i <- vcov(
            fit_i,
            hessian = TRUE,
            verbose = FALSE
          )


          H_i <- solve(
            Hinv_i
          )


          Sigma_i <- vcov(
            fit_i,
            verbose = FALSE
          )


          penalizacion_i <- sum(
            diag(
              H_i %*%
                Sigma_i
            )
          )


          cAIC_i <-
            -2 * logPL_i +
            2 * penalizacion_i


          list(
            ok = TRUE,
            logPL = logPL_i,
            penalizacion = penalizacion_i,
            cAIC = cAIC_i
          )

        },

        error = function(e) {

          message(
            "Modelo fallido para R_total = ",
            R_total_i,
            ", K = ",
            K_i,
            ": ",
            conditionMessage(e)
          )


          list(
            ok = FALSE,
            logPL = NA_real_,
            penalizacion = NA_real_,
            cAIC = NA_real_
          )
        }
      )


      tabla_RK <- rbind(
        tabla_RK,
        data.frame(
          R_total = R_total_i,
          R = R_i,
          K = K_i,
          logPL = resultado_i$logPL,
          penalizacion =
            resultado_i$penalizacion,
          cAIC = resultado_i$cAIC,
          ajuste_ok = resultado_i$ok
        )
      )


      rm(
        resultado_i
      )

      if (
        exists(
          "fit_i"
        )
      ) {
        rm(
          fit_i
        )
      }

      if (
        exists(
          "Hinv_i"
        )
      ) {
        rm(
          Hinv_i
        )
      }

      if (
        exists(
          "H_i"
        )
      ) {
        rm(
          H_i
        )
      }

      if (
        exists(
          "Sigma_i"
        )
      ) {
        rm(
          Sigma_i
        )
      }

      if (
        exists(
          "interaccion_i"
        )
      ) {
        rm(
          interaccion_i
        )
      }

      gc(
        verbose = FALSE
      )
    }
  }


  # ---------------------------------------------------------------------------
  # 9.2. Selección del mínimo global
  # ---------------------------------------------------------------------------

  if (
    !any(
      is.finite(
        tabla_RK$cAIC
      )
    )
  ) {

    stop(
      "Ningún modelo de la grilla produjo un cAIC finito."
    )
  }


  tabla_RK$Delta_cAIC <-
    tabla_RK$cAIC -
    min(
      tabla_RK$cAIC,
      na.rm = TRUE
    )


  indice_mejor_RK <- which.min(
    ifelse(
      is.finite(
        tabla_RK$cAIC
      ),
      tabla_RK$cAIC,
      Inf
    )
  )


  mejor_RK <- tabla_RK[
    indice_mejor_RK,
  ]


  R_total_actual <-
    mejor_RK$R_total

  R_actual <-
    mejor_RK$R

  K_cAIC <-
    mejor_RK$K


  # ---------------------------------------------------------------------------
  # 9.3. Mejor K para cada R_total
  # ---------------------------------------------------------------------------

  indices_mejor_por_R <- unlist(
    lapply(
      split(
        seq_len(
          nrow(
            tabla_RK
          )
        ),
        tabla_RK$R_total
      ),
      function(ind) {

        ind_validos <- ind[
          is.finite(
            tabla_RK$cAIC[ind]
          )
        ]

        if (
          length(
            ind_validos
          ) == 0
        ) {

          return(
            integer(0)
          )
        }

        ind_validos[
          which.min(
            tabla_RK$cAIC[
              ind_validos
            ]
          )
        ]
      }
    )
  )


  tabla_mejor_por_R <-
    tabla_RK[
      indices_mejor_por_R,
      c(
        "R_total",
        "R",
        "K",
        "logPL",
        "penalizacion",
        "cAIC",
        "Delta_cAIC"
      )
    ]


  tabla_mejor_por_R <-
    tabla_mejor_por_R[
      order(
        tabla_mejor_por_R$R_total
      ),
    ]


  rownames(
    tabla_mejor_por_R
  ) <- NULL


  # ---------------------------------------------------------------------------
  # 9.4. Tabla de cAIC para el R_total seleccionado
  # ---------------------------------------------------------------------------

  tabla_ppm <- subset(
    tabla_RK,
    R_total ==
      R_total_actual
  )


  tabla_ppm <- tabla_ppm[
    order(
      tabla_ppm$K
    ),
  ]


  rownames(
    tabla_ppm
  ) <- NULL


  save(
    tabla_RK,
    mejor_RK,
    indice_mejor_RK,
    R_total_actual,
    R_actual,
    K_cAIC,
    indices_mejor_por_R,
    tabla_mejor_por_R,
    tabla_ppm,
    rbord_comparacion,
    grilla_R_total_valida,
    file = archivo_seleccion_RK
  )


  cat(
    "\nSelección R_total x K guardada en:\n",
    archivo_seleccion_RK,
    "\n"
  )
}


cat(
  "\nSELECCIÓN CONJUNTA FINAL\n"
)

cat(
  "R_total seleccionado =",
  R_total_actual,
  "\n"
)

cat(
  "R seleccionado =",
  R_actual,
  "\n"
)

cat(
  "K seleccionado =",
  K_cAIC,
  "\n"
)

cat(
  "cAIC mínimo =",
  min(
    tabla_RK$cAIC,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "\nMejor modelo para cada R_total:\n"
)

print(
  tabla_mejor_por_R
)


# -----------------------------------------------------------------------------
# 9.5. Gráficos de selección
# -----------------------------------------------------------------------------

plot(
  tabla_mejor_por_R$R_total,
  tabla_mejor_por_R$cAIC,
  type = "b",
  pch = 20,
  lwd = 2,
  xlab = expression(R[total]),
  ylab = "cAIC mínimo sobre K",
  main = ""
)

abline(
  v = R_total_actual,
  lty = 2,
  lwd = 2
)

plot(
  tabla_ppm$K,
  tabla_ppm$cAIC,
  type = "b",
  pch = 20,
  lwd = 2,
  xlab = "K",
  ylab = "cAIC",
  main = ""
)

abline(
  v = K_cAIC,
  lty = 2,
  lwd = 2
)


# =============================================================================
# 10. AJUSTE FINAL CON LOS PARÁMETROS SELECCIONADOS
# =============================================================================

# No se fijan manualmente R_total ni K.
# Se utilizan los valores seleccionados en la Sección 9.

nd_ppm_final <- 200

archivo_ajuste_final <- ruta_rds(
  paste0(
    nombre_hueso,
    "_ajuste_final_",
    base,
    "_Rtotal_",
    format(
      R_total_actual,
      trim = TRUE,
      scientific = FALSE
    ),
    "_K_",
    K_cAIC,
    "_nd_",
    nd_ppm_final,
    ".RData"
  )
)

archivo_resultado_final_legacy <- ruta_rds(
  paste0(
    nombre_hueso,
    "_resultado_final_",
    base,
    ".rds"
  )
)


if (
  file.exists(
    archivo_ajuste_final
  )
) {

  cat(
    "\nCargando ajuste final guardado:\n",
    archivo_ajuste_final,
    "\n"
  )

  load(
    archivo_ajuste_final
  )

} else if (
  file.exists(
    archivo_resultado_final_legacy
  )
) {

  resultado_final_legacy <- readRDS(
    archivo_resultado_final_legacy
  )


  puede_migrar_ajuste <-
    all(
      c(
        "R_total",
        "R",
        "K_cAIC",
        "nd_ppm_final",
        "theta0",
        "theta",
        "Sigma"
      ) %in%
      names(
        resultado_final_legacy
      )
    ) &&
    identical(
      as.numeric(
        resultado_final_legacy$R_total
      ),
      as.numeric(
        R_total_actual
      )
    ) &&
    identical(
      as.numeric(
        resultado_final_legacy$K_cAIC
      ),
      as.numeric(
        K_cAIC
      )
    ) &&
    identical(
      as.numeric(
        resultado_final_legacy$nd_ppm_final
      ),
      as.numeric(
        nd_ppm_final
      )
    )


  if (
    puede_migrar_ajuste
  ) {

    theta0_final <-
      resultado_final_legacy$theta0

    theta_final <-
      resultado_final_legacy$theta

    Sigma_final <-
      resultado_final_legacy$Sigma

    coef_final <- c(
      theta0_final,
      theta_final
    )

    interaccion_final <- crear_interaccion_serie(
      K = K_cAIC,
      delta = delta,
      R = R_actual
    )

    fit_final <- NULL


    save(
      interaccion_final,
      fit_final,
      coef_final,
      theta0_final,
      theta_final,
      Sigma_final,
      R_total_actual,
      R_actual,
      K_cAIC,
      nd_ppm_final,
      file = archivo_ajuste_final
    )


    cat(
      "\nAjuste final recuperado desde el RDS anterior",
      " y migrado a .RData.\n"
    )

  } else {

    rm(
      resultado_final_legacy
    )

    cat(
      "\nEl RDS final anterior no coincide con el ajuste final actual.",
      "\nSe recalculará el ppm final.\n"
    )
  }
}


if (
  !file.exists(
    archivo_ajuste_final
  )
) {

  cat(
    "\nNo existe ajuste final compatible guardado.",
    "\nSe ajustará con nd = ",
    nd_ppm_final,
    ".\n",
    sep = ""
  )


  interaccion_final <- crear_interaccion_serie(
    K = K_cAIC,
    delta = delta,
    R = R_actual
  )


  fit_final <- ppm(
    X ~ 1,
    interaction = interaccion_final,
    correction = "border",
    rbord = R_total_actual,
    nd = nd_ppm_final,
    forcefit = TRUE
  )


  coef_final <- coef(
    fit_final
  )


  theta0_final <- unname(
    coef_final[1]
  )


  theta_final <- unname(
    coef_final[-1]
  )


  Sigma_final <- vcov(
    fit_final,
    verbose = FALSE
  )


  save(
    interaccion_final,
    fit_final,
    coef_final,
    theta0_final,
    theta_final,
    Sigma_final,
    R_total_actual,
    R_actual,
    K_cAIC,
    nd_ppm_final,
    file = archivo_ajuste_final
  )


  cat(
    "\nAjuste final guardado en:\n",
    archivo_ajuste_final,
    "\n"
  )
}


cat(
  "\nAJUSTE FINAL\n",
  "delta =", delta, "\n",
  "R_total =", R_total_actual, "\n",
  "R =", R_actual, "\n",
  "K =", K_cAIC, "\n",
  "nd =", nd_ppm_final, "\n"
)

cat(
  "\ntheta0 =",
  theta0_final,
  "\n"
)

cat(
  "\ntheta =\n"
)

print(
  theta_final
)


# 11. RECONSTRUCCIÓN FINAL E INTERVALOS DE CONFIANZA

r_final <- seq(
  delta + 1e-5,
  R_total_actual,
  length.out = 1000
)

g_final <- g_serie(
  r = r_final,
  theta = theta_final,
  delta = delta,
  R = R_actual
)

phi_final <- exp(
  g_final
)

se_g <- numeric(
  length(r_final)
)

for (m in seq_along(r_final)) {

  t_m <- r_final[m] - delta

  base_m <- sapply(
    seq_len(K_cAIC),
    function(k) {

      phi_base(
        k = k,
        t = t_m,
        R = R_actual
      )
    }
  )

  v_m <- c(
    0,
    base_m
  )

  var_m <- as.numeric(
    t(v_m) %*%
      Sigma_final %*%
      v_m
  )

  se_g[m] <- sqrt(
    max(
      var_m,
      0
    )
  )
}

z975 <- qnorm(0.975)

g_inf <- g_final - z975 * se_g
g_sup <- g_final + z975 * se_g

phi_inf <- exp(g_inf)
phi_sup <- exp(g_sup)

ylim_final <- range(
  c(
    phi_inf,
    phi_sup,
    1
  ),
  finite = TRUE
)

plot(
  r_final,
  phi_final,
  type = "n",
  ylim = ylim_final,
  xlab = "r",
  ylab = expression(hat(phi)(r)),
  main = ""
)

polygon(
  c(
    r_final,
    rev(r_final)
  ),
  c(
    phi_inf,
    rev(phi_sup)
  ),
  border = NA,
  col = adjustcolor(
    "grey",
    alpha.f = 0.35
  )
)

lines(
  r_final,
  phi_final,
  lwd = 2
)

abline(
  h = 1,
  lty = 2
)

abline(
  v = delta,
  lty = 3
)

abline(
  v = R_total_actual,
  lty = 3
)


# 12. RESUMEN EXACTO DE LA CURVA FINAL

phi_final_fun <- function(r) {

  phi_serie(
    r = r,
    theta = theta_final,
    delta = delta,
    R = R_actual
  )
}

r_fino <- seq(
  delta + 1e-6,
  R_total_actual - 1e-6,
  length.out = 50000
)

phi_fino <- phi_final_fun(
  r_fino
)

dif_fino <- phi_fino - 1

idx_cruces <- which(
  dif_fino[-length(dif_fino)] *
    dif_fino[-1] < 0
)

cruces_finales <- sapply(
  idx_cruces,
  function(i) {

    uniroot(
      function(r) {
        phi_final_fun(r) - 1
      },
      interval = c(
        r_fino[i],
        r_fino[i + 1]
      ),
      tol = 1e-10
    )$root
  }
)

indice_max_final <- which.max(
  phi_fino
)

r_max_final <- r_fino[
  indice_max_final
]

phi_max_final <- phi_fino[
  indice_max_final
]

cat("\nCruces de phi(r) con 1:\n")
print(cruces_finales)

cat(
  "\nMáximo principal:\n",
  "r_max =", r_max_final, "\n",
  "phi_max =", phi_max_final, "\n"
)



# 13. GUARDAR RESULTADO DE LA BASE ACTUAL

resultado_curva <- data.frame(
  r = r_final,
  g_hat = g_final,
  se_g = se_g,
  phi_hat = phi_final,
  phi_inf = phi_inf,
  phi_sup = phi_sup
)

resultado_final <- list(
  base = base,
  nombre_base = nombre_base,
  n = n,
  delta = delta,
  dmin = dmin,
  
  R_total = R_total_actual,
  R = R_actual,
  
  Kmax = Kmax,
  K_cAIC = K_cAIC,
  
  nd_ppm_seleccion = nd_ppm,
  nd_ppm_final = nd_ppm_final,
  
  tabla_cAIC = tabla_ppm,
  tabla_RK = tabla_RK,
  tabla_mejor_por_R = tabla_mejor_por_R,
  
  R_total_exploratorio =
    R_total_exploratorio,
  
  rbord_comparacion =
    rbord_comparacion,
  
  theta0 = theta0_final,
  theta = theta_final,
  Sigma = Sigma_final,
  
  cruces = cruces_finales,
  r_max = r_max_final,
  phi_max = phi_max_final,
  
  curva = resultado_curva
)

saveRDS(
  resultado_final,
  ruta_rds(
    paste0(
      nombre_hueso,
      "_resultado_final_",
      base,
      ".rds"
    )
  )
)

cat(
  "\nResultado final de la base guardado en:\n",
  ruta_rds(
    paste0(
      nombre_hueso,
      "_resultado_final_",
      base,
      ".rds"
    )
  ),
  "\n"
)

write.csv(
  tabla_ppm,
  ruta_resultado(
    paste0(
      nombre_hueso,
      "_cAIC_",
      base,
      ".csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  tabla_RK,
  ruta_resultado(
    paste0(
      nombre_hueso,
      "_cAIC_RK_",
      base,
      ".csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  tabla_mejor_por_R,
  ruta_resultado(
    paste0(
      nombre_hueso,
      "_mejor_por_R_",
      base,
      ".csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  resultado_curva,
  ruta_resultado(
    paste0(
      nombre_hueso,
      "_curva_final_",
      base,
      ".csv"
    )
  ),
  row.names = FALSE
)


# 15. COMPARACIÓN ENTRE BASES

archivo_coseno <- ruta_rds(
  paste0(
    nombre_hueso,
    "_resultado_final_coseno.rds"
  )
)

archivo_bessel <- ruta_rds(
  paste0(
    nombre_hueso,
    "_resultado_final_bessel.rds"
  )
)

if (
  file.exists(archivo_coseno) &&
  file.exists(archivo_bessel)
) {

  resultado_coseno <- readRDS(
    archivo_coseno
  )

  resultado_bessel <- readRDS(
    archivo_bessel
  )

  curva_coseno <- resultado_coseno$curva
  curva_bessel <- resultado_bessel$curva

  tabla_bases <- data.frame(
    base = c(
      "Coseno",
      "Fourier-Bessel"
    ),
    K = c(
      resultado_coseno$K_cAIC,
      resultado_bessel$K_cAIC
    ),
    cAIC_min = c(
      min(resultado_coseno$tabla_cAIC$cAIC),
      min(resultado_bessel$tabla_cAIC$cAIC)
    )
  )

  print(tabla_bases)

  ylim_bases <- range(
    c(
      curva_coseno$phi_hat,
      curva_bessel$phi_hat,
      1
    ),
    finite = TRUE
  )

  plot(
    curva_coseno$r,
    curva_coseno$phi_hat,
    type = "l",
    lwd = 2,
    xlab = "r",
    ylab = expression(hat(phi)(r)),
    ylim = ylim_bases,
    main = ""
  )

  lines(
    curva_bessel$r,
    curva_bessel$phi_hat,
    lwd = 2,
    lty = 2
  )

  abline(
    h = 1,
    lty = 3
  )

  legend(
    "topright",
    legend = c(
      "Base coseno",
      "Base Fourier-Bessel",
      "Sin interacción"
    ),
    lty = c(
      1,
      2,
      3
    ),
    lwd = c(
      2,
      2,
      1
    ),
    bty = "n"
  )
}




# =============================================================================
# 16. COMPARACIÓN CON EL MODELO MULTISTRAUSS
# =============================================================================

# Los parámetros MultiStrauss se cargan desde los RDS generados por
# Huesos_modelo_hibrido.R para el hueso actualmente seleccionado.

dir_rds_hibrido <- file.path(
  "rds",
  nombre_hueso
)

archivos_tres_escalas <- list.files(
  path = dir_rds_hibrido,
  pattern = "^GOF_modelo_tres_escalas_KFGJ_.*\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(archivos_tres_escalas) > 0) {

  info_archivos_MS <- file.info(archivos_tres_escalas)

  archivo_MS <- archivos_tres_escalas[
    which.max(info_archivos_MS$mtime)
  ]

  cat(
    "\nArchivo MultiStrauss utilizado:\n",
    archivo_MS,
    "\n"
  )

  ajuste_MS <- readRDS(archivo_MS)

  stopifnot(
    all(
      c("R1", "Rm", "R2", "gamma") %in%
        names(ajuste_MS)
    ),
    length(ajuste_MS$gamma) >= 3
  )

  R1_MS <- ajuste_MS$R1
  Rm_MS <- ajuste_MS$Rm
  R2_MS <- ajuste_MS$R2

  gamma_MS <- unname(ajuste_MS$gamma)

  gamma1_MS <- gamma_MS[1]
  gammam_MS <- gamma_MS[2]
  gamma2_MS <- gamma_MS[3]

  phi_multistrauss <- function(r) {

    resultado <- rep(
      1,
      length(r)
    )

    resultado[r <= delta] <- 0

    resultado[
      r > delta &
        r <= R1_MS
    ] <-
      gamma1_MS *
      gammam_MS *
      gamma2_MS

    resultado[
      r > R1_MS &
        r <= Rm_MS
    ] <-
      gammam_MS *
      gamma2_MS

    resultado[
      r > Rm_MS &
        r <= R2_MS
    ] <- gamma2_MS

    resultado[r > R2_MS] <- 1

    resultado
  }

  r_comp <- seq(
    0,
    R_total_actual,
    length.out = 2000
  )

  phi_MS_comp <- phi_multistrauss(r_comp)
  phi_serie_comp <- phi_final_fun(r_comp)

  plot(
    r_comp,
    phi_serie_comp,
    type = "l",
    lwd = 2,
    xlab = "r",
    ylab = expression(phi(r)),
    main = "",
    ylim = range(
      c(
        phi_MS_comp,
        phi_serie_comp,
        1
      ),
      finite = TRUE
    )
  )

  lines(
    r_comp,
    phi_MS_comp,
    type = "s",
    lwd = 2,
    lty = 2
  )

  abline(h = 1, lty = 3)

  abline(
    v = c(
      R1_MS,
      Rm_MS,
      R2_MS
    ),
    lty = 3
  )

  legend(
    "topleft",
    legend = c(
      paste0("Expansión ", nombre_base),
      "MultiStrauss",
      "Sin interacción"
    ),
    lty = c(1, 2, 3),
    lwd = c(2, 2, 1),
    bty = "n",
    cex = 0.8
  )

  phi_en_radios_MS <- phi_final_fun(
    c(
      R1_MS,
      Rm_MS,
      R2_MS
    )
  )

  tabla_comparacion_MS <- data.frame(
    radio = c("R1", "Rm", "R2"),
    r = c(R1_MS, Rm_MS, R2_MS),
    phi_expansion = phi_en_radios_MS,
    phi_multistrauss = c(
      gamma1_MS * gammam_MS * gamma2_MS,
      gammam_MS * gamma2_MS,
      gamma2_MS
    )
  )

  print(tabla_comparacion_MS)

  cat("\nCruces de la expansión:\n")
  print(cruces_finales)

  cat(
    "\nMáximo principal de la expansión:\n",
    "r =", r_max_final, "\n",
    "phi =", phi_max_final, "\n"
  )

} else {

  message(
    "No se encontró un RDS del modelo MultiStrauss de tres escalas para ",
    nombre_hueso,
    ". Se omite esta comparación."
  )
}


# =============================================================================
# 18. SIMULACIÓN GIBBS BIRTH-DEATH NO CONDICIONADA
# =============================================================================

# La validación por simulación se realiza para el modelo Fourier-Bessel final.

stopifnot(
  base == "bessel"
)


# =============================================================================
# 18.1. ELEMENTOS NECESARIOS PARA EL SIMULADOR
# =============================================================================

area_W <- area.owin(W)


punto_uniforme_W <- function() {

  p <- runifpoint(
    n = 1,
    win = W
  )

  c(
    p$x,
    p$y
  )
}


# Intensidad condicional de Papangelou en escala logarítmica.

log_lambda_modelo <- function(
  u,
  puntos
) {

  if (
    is.null(puntos) ||
    nrow(puntos) == 0
  ) {

    return(
      theta0_final
    )
  }


  distancias <- sqrt(
    (puntos[, 1] - u[1])^2 +
      (puntos[, 2] - u[2])^2
  )


  # Hard core

  if (
    any(
      distancias <= delta
    )
  ) {

    return(
      -Inf
    )
  }


  # Solo contribuyen los puntos dentro del rango total de interacción.

  dentro <- (
    distancias <= R_total_actual
  )


  if (
    !any(dentro)
  ) {

    return(
      theta0_final
    )
  }


  t <- distancias[dentro] - delta


  S <- sapply(
    seq_len(K_cAIC),
    function(k) {

      sum(
        phi_base(
          k = k,
          t = t,
          R = R_actual
        )
      )
    }
  )


  theta0_final +
    sum(
      theta_final * S
    )
}


# =============================================================================
# 18.2. SIMULADOR GIBBS BIRTH-DEATH
# =============================================================================

simular_gibbs_birthdeath <- function(
  n_guardadas,
  burnin,
  thinning,
  X_inicial = X,
  guardar_traza = TRUE
) {

  puntos <- cbind(
    X_inicial$x,
    X_inicial$y
  )


  iter_total <-
    burnin +
    n_guardadas * thinning


  simulaciones <- vector(
    "list",
    n_guardadas
  )


  if (
    guardar_traza
  ) {

    traza_n <- integer(
      iter_total
    )

  } else {

    traza_n <- NULL
  }


  acept_birth <- 0L
  prop_birth <- 0L

  acept_death <- 0L
  prop_death <- 0L

  indice_guardado <- 0L


  for (
    iter in seq_len(
      iter_total
    )
  ) {

    n_actual <- nrow(
      puntos
    )


    # -------------------------------------------------------------------------
    # Movimiento birth
    # -------------------------------------------------------------------------

    if (
      runif(1) < 0.5
    ) {

      prop_birth <-
        prop_birth + 1L


      u <- punto_uniforme_W()


      log_lambda <-
        log_lambda_modelo(
          u = u,
          puntos = puntos
        )


      if (
        is.finite(
          log_lambda
        )
      ) {

        log_alpha <-
          log_lambda +
          log(area_W) -
          log(n_actual + 1)


        if (
          log(runif(1)) <
          min(
            0,
            log_alpha
          )
        ) {

          puntos <- rbind(
            puntos,
            u
          )


          acept_birth <-
            acept_birth + 1L
        }
      }


    # -------------------------------------------------------------------------
    # Movimiento death
    # -------------------------------------------------------------------------

    } else if (
      n_actual > 0
    ) {

      prop_death <-
        prop_death + 1L


      i <- sample.int(
        n_actual,
        1
      )


      u <- puntos[
        i,
        ,
        drop = FALSE
      ]


      if (
        n_actual == 1
      ) {

        puntos_sin_i <- matrix(
          numeric(0),
          nrow = 0,
          ncol = 2
        )

      } else {

        puntos_sin_i <- puntos[
          -i,
          ,
          drop = FALSE
        ]
      }


      log_lambda <-
        log_lambda_modelo(
          u = as.numeric(u),
          puntos = puntos_sin_i
        )


      log_alpha <-
        log(n_actual) -
        log(area_W) -
        log_lambda


      if (
        log(runif(1)) <
        min(
          0,
          log_alpha
        )
      ) {

        puntos <-
          puntos_sin_i


        acept_death <-
          acept_death + 1L
      }
    }


    if (
      guardar_traza
    ) {

      traza_n[iter] <-
        nrow(puntos)
    }


    if (
      iter > burnin &&
      (iter - burnin) %% thinning == 0
    ) {

      indice_guardado <-
        indice_guardado + 1L


      simulaciones[[
        indice_guardado
      ]] <- ppp(
        x = puntos[, 1],
        y = puntos[, 2],
        window = W
      )
    }
  }


  list(

    simulaciones =
      simulaciones,

    traza_n =
      traza_n,

    aceptacion_birth =
      acept_birth /
      max(
        prop_birth,
        1
      ),

    aceptacion_death =
      acept_death /
      max(
        prop_death,
        1
      )
  )
}


# =============================================================================
# 18.3. CORRIDA PILOTO Y ELECCIÓN DEL THINNING
# =============================================================================

burnin_piloto <- 100000
thinning_piloto <- 10000
n_guardadas_piloto <- 100
lag_max_acf <- 30000

archivo_piloto <- ruta_rds(
  paste0(
    nombre_hueso,
    "_piloto_FB.RData"
  )
)


archivo_validacion_legacy <- ruta_rds(
  paste0(
    nombre_hueso,
    "_validacion_FB_final.rds"
  )
)


if (
  file.exists(
    archivo_piloto
  )
) {

  cat(
    "\nCargando corrida piloto guardada:\n",
    archivo_piloto,
    "\n"
  )

  load(
    archivo_piloto
  )

} else if (
  file.exists(
    archivo_validacion_legacy
  )
) {

  cat(
    "\nNo existe todavía el .RData del piloto,",
    "\npero se encontró una validación RDS anterior.",
    "\nSe intentará migrar sin recalcular.\n"
  )


  validacion_legacy <- readRDS(
    archivo_validacion_legacy
  )


  if (
    all(
      c(
        "sim_piloto",
        "tabla_acf",
        "lag_estable",
        "thinning"
      ) %in%
      names(
        validacion_legacy
      )
    )
  ) {

    sim_piloto <-
      validacion_legacy$sim_piloto

    tabla_acf <-
      validacion_legacy$tabla_acf

    lag_estable <-
      validacion_legacy$lag_estable

    thinning_final <-
      validacion_legacy$thinning


    traza_post <- sim_piloto$traza_n[
      (burnin_piloto + 1):
        length(
          sim_piloto$traza_n
        )
    ]


    acf_obj <- acf(
      traza_post,
      lag.max = lag_max_acf,
      plot = FALSE
    )


    save(
      sim_piloto,
      traza_post,
      acf_obj,
      tabla_acf,
      lag_estable,
      thinning_final,
      burnin_piloto,
      thinning_piloto,
      n_guardadas_piloto,
      lag_max_acf,
      file = archivo_piloto
    )


    cat(
      "\nPiloto migrado y guardado como .RData.\n"
    )

  } else {

    rm(
      validacion_legacy
    )

    cat(
      "\nEl RDS anterior no contiene toda la información del piloto.",
      "\nSe calculará el piloto.\n"
    )
  }
}


if (
  !file.exists(
    archivo_piloto
  )
) {

  set.seed(1661)


  sim_piloto <- simular_gibbs_birthdeath(

    n_guardadas =
      n_guardadas_piloto,

    burnin =
      burnin_piloto,

    thinning =
      thinning_piloto,

    guardar_traza =
      TRUE
  )


  traza_post <- sim_piloto$traza_n[
    (burnin_piloto + 1):
      length(
        sim_piloto$traza_n
      )
  ]


  acf_obj <- acf(
    traza_post,
    lag.max = lag_max_acf,
    plot = FALSE
  )


  acf_valores <- as.numeric(
    acf_obj$acf
  )


  lags_candidatos <- c(
    100,
    500,
    1000,
    2000,
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  )


  tabla_acf <- data.frame(

    lag =
      lags_candidatos,

    acf =
      acf_valores[
        lags_candidatos + 1
      ]
  )


  umbral_acf <- 0.05
  ventana_estabilidad <- 500
  lag_estable <- NA_integer_


  for (
    lag_i in seq(
      1,
      lag_max_acf -
        ventana_estabilidad
    )
  ) {

    indices_tramo <- (
      lag_i + 1
    ):(
      lag_i +
      ventana_estabilidad +
      1
    )


    tramo_acf <-
      acf_valores[
        indices_tramo
      ]


    if (
      all(
        abs(
          tramo_acf
        ) < umbral_acf
      )
    ) {

      lag_estable <- lag_i

      break
    }
  }


  if (
    is.na(
      lag_estable
    )
  ) {

    stop(
      paste(
        "No se encontró un lag estable",
        "con |ACF| < 0.05 hasta",
        lag_max_acf
      )
    )
  }


  thinning_final <-
    ceiling(
      lag_estable / 500
    ) * 500


  save(
    sim_piloto,
    traza_post,
    acf_obj,
    tabla_acf,
    lag_estable,
    thinning_final,
    burnin_piloto,
    thinning_piloto,
    n_guardadas_piloto,
    lag_max_acf,
    file = archivo_piloto
  )


  cat(
    "\nCorrida piloto guardada en:\n",
    archivo_piloto,
    "\n"
  )
}


# Mostrar resultados tanto si fueron calculados como si fueron cargados.

plot(
  traza_post,
  type = "l",
  xlab = "Iteración post burn-in",
  ylab = "Número de puntos",
  main = ""
)

plot(
  acf_obj,
  main = ""
)

cat(
  "\nACF CORRIDA PILOTO\n"
)

print(
  tabla_acf
)

cat(
  "\nPrimer lag estable =",
  lag_estable,
  "\n"
)

cat(
  "Thinning seleccionado =",
  thinning_final,
  "\n"
)

cat(
  "Aceptación birth =",
  sim_piloto$aceptacion_birth,
  "\n"
)

cat(
  "Aceptación death =",
  sim_piloto$aceptacion_death,
  "\n"
)


# =============================================================================
# 18.4. SIMULACIÓN FINAL
# =============================================================================

burnin_final <- 100000
nsim_final <- 1999

archivo_simulacion_final <- ruta_rds(
  paste0(
    nombre_hueso,
    "_simulaciones_FB_",
    nsim_final,
    "_thin_",
    thinning_final,
    ".RData"
  )
)

archivo_simulacion_legacy <- ruta_rds(
  paste0(
    nombre_hueso,
    "_simulaciones_FB_final_",
    nsim_final,
    ".rds"
  )
)


if (
  file.exists(
    archivo_simulacion_final
  )
) {

  cat(
    "\nCargando simulaciones finales guardadas:\n",
    archivo_simulacion_final,
    "\n"
  )

  load(
    archivo_simulacion_final
  )

} else {

  simulacion_migrada <- FALSE


  # Primero intentamos recuperar la simulación desde una validación anterior,
  # porque esa estructura sí conserva el thinning utilizado.

  if (
    file.exists(
      archivo_validacion_legacy
    )
  ) {

    validacion_legacy <- readRDS(
      archivo_validacion_legacy
    )


    if (
      all(
        c(
          "sim_FB_final",
          "thinning",
          "nsim"
        ) %in%
        names(
          validacion_legacy
        )
      ) &&
      identical(
        as.numeric(
          validacion_legacy$thinning
        ),
        as.numeric(
          thinning_final
        )
      ) &&
      identical(
        as.numeric(
          validacion_legacy$nsim
        ),
        as.numeric(
          nsim_final
        )
      )
    ) {

      sim_FB_final <-
        validacion_legacy$sim_FB_final

      simulacion_migrada <- TRUE

      cat(
        "\nSimulaciones recuperadas desde la validación RDS anterior.\n"
      )
    }
  }


  if (
    !simulacion_migrada &&
    file.exists(
      archivo_simulacion_legacy
    )
  ) {

    cat(
      "\nSe encontró un RDS antiguo de simulaciones,",
      "\npero no contiene metadatos suficientes para certificar el thinning.",
      "\nNo se reutilizará automáticamente.\n"
    )
  }


  if (
    !simulacion_migrada
  ) {

    cat(
      "\nNo existen simulaciones finales compatibles guardadas.",
      "\nSe generarán ahora.\n"
    )


    set.seed(1662)


    sim_FB_final <- simular_gibbs_birthdeath(

      n_guardadas =
        nsim_final,

      burnin =
        burnin_final,

      thinning =
        thinning_final,

      guardar_traza =
        FALSE
    )
  }


  save(
    sim_FB_final,
    burnin_final,
    thinning_final,
    nsim_final,
    file = archivo_simulacion_final
  )


  cat(
    "\nSimulaciones finales guardadas en:\n",
    archivo_simulacion_final,
    "\n"
  )
}


sims_FB_final <-
  sim_FB_final$simulaciones


stopifnot(
  length(
    sims_FB_final
  ) == nsim_final
)


cat(
  "\nSIMULACIÓN FINAL\n",
  "Número de simulaciones =",
  length(
    sims_FB_final
  ),
  "\nBurn-in =",
  burnin_final,
  "\nThinning =",
  thinning_final,
  "\nAceptación birth =",
  sim_FB_final$aceptacion_birth,
  "\nAceptación death =",
  sim_FB_final$aceptacion_death,
  "\n"
)


# =============================================================================
# 19. ENVOLVENTES PUNTUALES K, G Y J
# 20. ENVOLVENTES GLOBALES
# =============================================================================

archivo_validacion <- ruta_rds(
  paste0(
    nombre_hueso,
    "_validacion_FB_",
    nsim_final,
    "_thin_",
    thinning_final,
    ".RData"
  )
)


if (
  file.exists(
    archivo_validacion
  )
) {

  cat(
    "\nCargando validación guardada:\n",
    archivo_validacion,
    "\n"
  )

  load(
    archivo_validacion
  )

} else {

  validacion_migrada <- FALSE


  if (
    file.exists(
      archivo_validacion_legacy
    )
  ) {

    validacion_legacy <- readRDS(
      archivo_validacion_legacy
    )


    campos_validacion <- c(
      "env_K",
      "env_G",
      "env_J",
      "global_K",
      "global_G",
      "global_J",
      "validacion_global"
    )


    if (
      all(
        campos_validacion %in%
        names(
          validacion_legacy
        )
      ) &&
      "thinning" %in%
      names(
        validacion_legacy
      ) &&
      identical(
        as.numeric(
          validacion_legacy$thinning
        ),
        as.numeric(
          thinning_final
        )
      )
    ) {

      env_K_final <-
        validacion_legacy$env_K

      env_G_final <-
        validacion_legacy$env_G

      env_J_final <-
        validacion_legacy$env_J

      global_K <-
        validacion_legacy$global_K

      global_G <-
        validacion_legacy$global_G

      global_J <-
        validacion_legacy$global_J

      validacion_global <-
        validacion_legacy$validacion_global


      if (
        all(
          c(
            "curvas_K_GET",
            "curvas_G_GET",
            "curvas_J_GET"
          ) %in%
          names(
            validacion_legacy
          )
        )
      ) {

        curvas_K_GET <-
          validacion_legacy$curvas_K_GET

        curvas_G_GET <-
          validacion_legacy$curvas_G_GET

        curvas_J_GET <-
          validacion_legacy$curvas_J_GET

      } else {

        curvas_K_GET <- crop_curves(
          env_K_final,
          allfinite = TRUE
        )

        curvas_G_GET <- crop_curves(
          env_G_final,
          allfinite = TRUE
        )

        curvas_J_GET <- crop_curves(
          env_J_final,
          allfinite = TRUE
        )
      }


      nsim_env <- length(
        sims_FB_final
      )

      nrank_env <- 50

      alpha_env <-
        2 * nrank_env /
        (nsim_env + 1)


      validacion_migrada <- TRUE

      cat(
        "\nValidación recuperada desde el RDS anterior.\n"
      )
    }
  }


  if (
    !validacion_migrada
  ) {

    cat(
      "\nNo existe una validación compatible guardada.",
      "\nSe calcularán K, G, J y las envolventes globales.\n"
    )


    nsim_env <- length(
      sims_FB_final
    )

    nrank_env <- 50

    alpha_env <-
      2 * nrank_env /
      (nsim_env + 1)


    # -------------------------------------------------------------------------
    # 19.1. K de Ripley
    # -------------------------------------------------------------------------

    env_K_final <- envelope(

      X,

      fun = Kest,

      simulate =
        sims_FB_final,

      nsim =
        nsim_env,

      nrank =
        nrank_env,

      correction =
        "border",

      savefuns =
        TRUE,

      verbose =
        FALSE
    )


    # -------------------------------------------------------------------------
    # 19.2. G de vecino más cercano
    # -------------------------------------------------------------------------

    env_G_final <- envelope(

      X,

      fun = Gest,

      simulate =
        sims_FB_final,

      nsim =
        nsim_env,

      nrank =
        nrank_env,

      correction =
        "km",

      savefuns =
        TRUE,

      verbose =
        FALSE
    )


    # -------------------------------------------------------------------------
    # 19.3. J
    # -------------------------------------------------------------------------

    env_J_final <- envelope(

      X,

      fun = Jest,

      simulate =
        sims_FB_final,

      nsim =
        nsim_env,

      nrank =
        nrank_env,

      correction =
        "km",

      savefuns =
        TRUE,

      verbose =
        FALSE
    )


    # -------------------------------------------------------------------------
    # 20.1. Preparar curvas para GET
    # -------------------------------------------------------------------------

    curvas_K_GET <- crop_curves(
      env_K_final,
      allfinite = TRUE
    )


    curvas_G_GET <- crop_curves(
      env_G_final,
      allfinite = TRUE
    )


    curvas_J_GET <- crop_curves(
      env_J_final,
      allfinite = TRUE
    )


    # -------------------------------------------------------------------------
    # 20.2. K global
    # -------------------------------------------------------------------------

    global_K <- global_envelope_test(

      curve_sets =
        curvas_K_GET,

      alpha =
        0.05,

      type =
        "erl"
    )


    # -------------------------------------------------------------------------
    # 20.3. G global
    # -------------------------------------------------------------------------

    global_G <- global_envelope_test(

      curve_sets =
        curvas_G_GET,

      alpha =
        0.05,

      type =
        "erl"
    )


    # -------------------------------------------------------------------------
    # 20.4. J global
    # -------------------------------------------------------------------------

    global_J <- global_envelope_test(

      curve_sets =
        curvas_J_GET,

      alpha =
        0.05,

      type =
        "erl"
    )


    # -------------------------------------------------------------------------
    # 20.5. Prueba global conjunta K + G + J
    # -------------------------------------------------------------------------

    validacion_global <- global_envelope_test(

      curve_sets = list(

        K =
          curvas_K_GET,

        G =
          curvas_G_GET,

        J =
          curvas_J_GET
      ),

      alpha =
        0.05,

      type =
        "erl"
    )
  }


  save(
    nsim_env,
    nrank_env,
    alpha_env,
    env_K_final,
    env_G_final,
    env_J_final,
    curvas_K_GET,
    curvas_G_GET,
    curvas_J_GET,
    global_K,
    global_G,
    global_J,
    validacion_global,
    file = archivo_validacion
  )


  cat(
    "\nValidación guardada en:\n",
    archivo_validacion,
    "\n"
  )
}


# Mostrar resultados tanto si fueron calculados como si fueron cargados.

cat(
  "\nNivel de significancia puntual =",
  alpha_env,
  "\n"
)

cat(
  "\nRango utilizado para K:\n"
)

print(
  range(
    curvas_K_GET$r
  )
)

cat(
  "\nRango utilizado para G:\n"
)

print(
  range(
    curvas_G_GET$r
  )
)

cat(
  "\nRango utilizado para J:\n"
)

print(
  range(
    curvas_J_GET$r
  )
)


plot(
  env_K_final,
  main = ""
)

plot(
  env_G_final,
  main = ""
)

plot(
  env_J_final,
  main = ""
)


print(
  global_K
)

plot(
  global_K
)


print(
  global_G
)

plot(
  global_G
)


print(
  global_J
)

plot(
  global_J
)


print(
  validacion_global
)

plot(
  validacion_global,
  labels = c(
    "K(r)",
    "G(r)",
    "J(r)"
  )
)


# =============================================================================
# 21. DISTRIBUCIÓN DEL NÚMERO DE PUNTOS
# =============================================================================

archivo_resumen_N <- ruta_rds(
  paste0(
    nombre_hueso,
    "_resumen_N_FB_",
    nsim_final,
    "_thin_",
    thinning_final,
    ".RData"
  )
)


if (
  file.exists(
    archivo_resumen_N
  )
) {

  load(
    archivo_resumen_N
  )

} else {

  n_sim <- sapply(
    sims_FB_final,
    npoints
  )


  resumen_N <- list(

    observado =
      npoints(X),

    media =
      mean(n_sim),

    sd =
      sd(n_sim),

    cuantiles =
      quantile(
        n_sim,
        probs = c(
          0.025,
          0.5,
          0.975
        )
      ),

    proporcion_menor_igual_observado =
      mean(
        n_sim <= npoints(X)
      )
  )


  save(
    n_sim,
    resumen_N,
    file = archivo_resumen_N
  )
}


cat(
  "\nDISTRIBUCIÓN DEL NÚMERO DE PUNTOS\n"
)

print(
  resumen_N
)


hist(
  n_sim,
  breaks = 30,
  main = "",
  xlab = "Número de puntos simulados",
  ylab = "Frecuencia"
)

abline(
  v = npoints(X),
  lty = 2,
  lwd = 2
)

abline(
  v = mean(n_sim),
  lty = 3,
  lwd = 2
)

legend(
  "topleft",
  cex= 0.7,
  legend = c(
    paste0(
      "Observado = ",
      npoints(X)
    ),
    paste0(
      "Media simulada = ",
      round(
        mean(n_sim),
        2
      )
    )
  ),
  lty = c(
    2,
    3
  ),
  lwd = 2,
  bty = "n"
)


# =============================================================================
# 22. RESUMEN DE ARCHIVOS DE CACHÉ
# =============================================================================

cat(
  "\nARCHIVOS DE CACHÉ DEL ANÁLISIS\n",
  "Selección R-K: ", archivo_seleccion_RK, "\n",
  "Ajuste final: ", archivo_ajuste_final, "\n",
  "Piloto: ", archivo_piloto, "\n",
  "Simulaciones: ", archivo_simulacion_final, "\n",
  "Validación: ", archivo_validacion, "\n",
  "Resumen N: ", archivo_resumen_N, "\n",
  sep = ""
)

