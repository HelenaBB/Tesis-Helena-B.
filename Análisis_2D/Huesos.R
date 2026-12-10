library(spatstat.geom)
library(spatstat.explore)
library(spatstat.model)
library(GET)
library(sf)
library(quantreg)

setwd("~/Desktop/Huesos")


set.seed(1661)

dir_rds <- "rds"

if (!dir.exists(dir_rds)) {
  dir.create(dir_rds)
}

ruta_rds <- function(nombre) {
  file.path(dir_rds, nombre)
}


nsim_diag <- 199
nsim_final <- 9996 


# Cambiar a TRUE únicamente si se quiere recalcular un objeto ya guardado.
recalcular_modelos <- FALSE
recalcular_diagnosticos <- FALSE
recalcular_final_9996 <- FALSE


# 1. DATOS HUESOS 306, 322, 338 Y 354

# HUESO306
datos_hueso306 <- read.csv(
  "Patrón/patron_puntual_hueso306.csv",
  sep = ";",
  dec = "."
)

datos_figuras306 <- read.csv(
  "Contornos/contornos_figuras_hueso306.csv",
  sep = ";",
  dec = "."
)

datos_hueso306$rmedio <- (
  datos_hueso306$radio_min +
    datos_hueso306$radio_max
) / 2

datos_hueso306$req <- sqrt(
  datos_hueso306$area / pi
)

datos_hueso306$elongacion <-
  datos_hueso306$semi_may_elipse /
  datos_hueso306$semi_min_elipse

summary(
  datos_hueso306[, c(
    "rmedio",
    "req",
    "elongacion",
    "solidity"
  )]
)


# 2. VENTANA Y PATRÓN

dist <- sqrt(
  (datos_hueso306$x_R-500)^2+
    (datos_hueso306$y_R-512)^2
)

max(dist)

cx <- 510
cy <- 511
R <- 476

W <- disc(
  radius = R,
  centre = c(
    cx,
    cy
  )
)

X_306 <- ppp(
  x = datos_hueso306$x_R,
  y = datos_hueso306$y_R,
  window = W
)

marks(X_306) <- data.frame(
  rmin = datos_hueso306$radio_min,
  rmax = datos_hueso306$radio_max,
  rmedio = datos_hueso306$rmedio,
  area = datos_hueso306$area,
  req = datos_hueso306$req,
  elongacion = datos_hueso306$elongacion,
  solidity = datos_hueso306$solidity
)

X0_306 <- unmark(X_306)

plot(
  X0_306,
  main = "",
  pch = 20
)

intensidad <- intensity(X0_306)

d_nn <- nndist(X0_306)
dmin <- min(d_nn)

intensidad
summary(d_nn)
dmin

hist(
  d_nn,
  main = "",
  xlab = "Distancia al vecino más cercano"
)



# 3. FUNCIONES RESUMEN K, F, G Y J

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

K_sin_marcas <- function(Y, ...) {
  
  Kest(
    unmark(Y),
    r = r_K,
    correction = "translate"
  )
}

F_sin_marcas <- function(Y, ...) {
  
  Fest(
    unmark(Y),
    r = r_FG,
    correction = "km"
  )
}

G_sin_marcas <- function(Y, ...) {
  
  Gest(
    unmark(Y),
    r = r_FG,
    correction = "km"
  )
}

K_obs <- K_sin_marcas(X0_306)
F_obs <- F_sin_marcas(X0_306)
G_obs <- G_sin_marcas(X0_306)

r_J_max <- max(
  F_obs$r[
    is.finite(F_obs$km) &
      F_obs$km <= 0.90
  ],
  na.rm = TRUE
)

r_J <- seq(
  0,
  r_J_max,
  by = 0.5
)

J_sin_marcas <- function(Y, ...) {
  
  Jest(
    unmark(Y),
    r = r_J,
    correction = "km"
  )
}

J_obs <- J_sin_marcas(X0_306)

r_J_max

par(
  mfrow = c(2, 2)
)

plot(K_obs, main = "")
plot(F_obs, main = "")
plot(G_obs, main = "")
plot(J_obs, main = "")

par(
  mfrow = c(1, 1)
)


# 4. FUNCIÓN AUXILIAR PARA UN TEST GLOBAL K-F-G-J

calcular_KFGJ <- function(
    patron,
    simulaciones,
    env_K
) {
  
  nsim_local <- length(
    simulaciones
  )
  
  env_F <- envelope(
    patron,
    fun = F_sin_marcas,
    nsim = nsim_local,
    simulate = simulaciones,
    savefuns = TRUE,
    verbose = FALSE
  )
  
  env_G <- envelope(
    patron,
    fun = G_sin_marcas,
    nsim = nsim_local,
    simulate = simulaciones,
    savefuns = TRUE,
    verbose = FALSE
  )
  
  env_J <- envelope(
    patron,
    fun = J_sin_marcas,
    nsim = nsim_local,
    simulate = simulaciones,
    savefuns = TRUE,
    verbose = FALSE
  )
  
  envelopes <- list(
    K = env_K,
    F = env_F,
    G = env_G,
    J = env_J
  )
  
  GET_conjunto <- global_envelope_test(
    curve_sets = envelopes,
    type = "erl",
    alpha = 0.05
  )
  
  GET_individuales <- lapply(
    envelopes,
    function(env) {
      
      global_envelope_test(
        env,
        type = "erl",
        alpha = 0.05
      )
    }
  )
  
  p_individuales <- sapply(
    GET_individuales,
    function(obj) {
      
      attr(
        obj,
        "p"
      )
    }
  )
  
  list(
    envelopes = envelopes,
    GET = GET_conjunto,
    GET_individuales = GET_individuales,
    p_individuales = p_individuales
  )
}

# 5. ESTRUCTURA DE PRIMER ORDEN

r_im <- as.im(
  function(x, y) {
    
    sqrt(
      (x - cx)^2 +
        (y - cy)^2
    ) / R
  },
  W = W
)

rho_r <- rhohat(
  X0_306,
  r_im
)

plot(
  rho_r,
  main = "",
  xlab = "Distancia radial normalizada",
  ylab = "Intensidad estimada"
)

modelo_poisson_hom <- ppm(
  X0_306 ~ 1
)

modelo_poisson_rad <- ppm(
  X0_306 ~ r,
  covariates = list(
    r = r_im
  )
)

comparacion_poisson <- anova(
  modelo_poisson_hom,
  modelo_poisson_rad,
  test = "LRT"
)

resultado_AIC_poisson <- data.frame(
  modelo = c(
    "Poisson homogéneo",
    "Poisson radial"
  ),
  AIC = c(
    AIC(modelo_poisson_hom),
    AIC(modelo_poisson_rad)
  )
)

resultado_AIC_poisson$Delta_AIC <-
  resultado_AIC_poisson$AIC -
  min(
    resultado_AIC_poisson$AIC
  )

summary(modelo_poisson_rad)
comparacion_poisson
resultado_AIC_poisson



# 6. CSR: TEST CONJUNTO K, F, G Y J

archivo_CSR <- ruta_rds(
  paste0(
    "CSR_KFGJ_Jestable_306",
    nsim_diag,
    ".rds"
  )
)

if (
  recalcular_diagnosticos ||
  !file.exists(archivo_CSR)
) {
  
  set.seed(1661)
  
  env_K_CSR <- envelope(
    X0_306,
    fun = K_sin_marcas,
    nsim = nsim_diag,
    simulate = expression(
      runifpoint(ex = X0_306)
    ),
    savefuns = TRUE,
    savepatterns = TRUE,
    verbose = TRUE
  )
  
  sim_CSR <- attr(
    env_K_CSR,
    "simpatterns"
  )
  
  resultado_CSR <- calcular_KFGJ(
    patron = X0_306,
    simulaciones = sim_CSR,
    env_K = env_K_CSR
  )
  
  saveRDS(
    list(
      simulaciones = sim_CSR,
      resultado = resultado_CSR
    ),
    archivo_CSR
  )
  
} else {
  
  CSR_guardado <- readRDS(
    archivo_CSR
  )
  
  sim_CSR <- CSR_guardado$simulaciones
  resultado_CSR <- CSR_guardado$resultado
}

GET_CSR_KFGJ <- resultado_CSR$GET

plot(
  GET_CSR_KFGJ
)

attr(
  GET_CSR_KFGJ,
  "p"
)

resultado_CSR$p_individuales


# 7. PRIMER MODELO DE INTERACCIÓN: STRAUSS-HARDCORE CONSTANTE

archivo_modelo_constante <- ruta_rds(
  "modelo_strausshard_constante_306.rds"
)

if (
  !recalcular_modelos &&
  file.exists(archivo_modelo_constante)
) {
  
  ajuste_constante <- readRDS(
    archivo_modelo_constante
  )
  
  h <- ajuste_constante$h
  R_opt <- ajuste_constante$R_opt
  modelo_constante <- ajuste_constante$modelo
  parametros_strauss <- ajuste_constante$parametros
  
} else {
  
  h <- 0.99 * dmin
  
  SH_constante <- function(r) {
    
    StraussHard(
      r = r,
      hc = h
    )
  }
  
  R_grid <- seq(
    from = h * 1.05,
    to = 50,
    by = 0.1
  )
  
  perfil_R_constante <- profilepl(
    data.frame(
      r = R_grid
    ),
    SH_constante,
    X0_306 ~ 1
  )
  
  R_opt <- perfil_R_constante$param$r[
    which.max(
      perfil_R_constante$prof
    )
  ]
  
  modelo_constante <- ppm(
    X0_306,
    ~1,
    interaction = StraussHard(
      r = R_opt,
      hc = h
    )
  )
  
  coefs_constante <- coef(
    modelo_constante
  )
  
  parametros_strauss <- data.frame(
    parametro = c(
      "h",
      "R de interacción",
      "beta",
      "gamma"
    ),
    estimacion = c(
      h,
      R_opt,
      exp(
        coefs_constante["(Intercept)"]
      ),
      exp(
        coefs_constante["Interaction"]
      )
    )
  )
  
  saveRDS(
    list(
      h = h,
      R_opt = R_opt,
      modelo = modelo_constante,
      parametros = parametros_strauss
    ),
    archivo_modelo_constante
  )
}

summary(
  modelo_constante
)

parametros_strauss


# 8. GOF DEL STRAUSS-HARDCORE CONSTANTE

archivo_GOF_constante <- ruta_rds(
  paste0(
    "GOF_constante_KFGJ_Jestable_306",
    nsim_diag,
    ".rds"
  )
)

if (
  recalcular_diagnosticos ||
  !file.exists(archivo_GOF_constante)
) {
  
  set.seed(1661)
  
  env_K_constante <- envelope(
    modelo_constante,
    fun = K_sin_marcas,
    nsim = nsim_diag,
    savefuns = TRUE,
    savepatterns = TRUE,
    verbose = TRUE
  )
  
  sim_constante <- attr(
    env_K_constante,
    "simpatterns"
  )
  
  resultado_constante <- calcular_KFGJ(
    patron = X0_306,
    simulaciones = sim_constante,
    env_K = env_K_constante
  )
  
  saveRDS(
    list(
      simulaciones = sim_constante,
      resultado = resultado_constante
    ),
    archivo_GOF_constante
  )
  
} else {
  
  constante_guardado <- readRDS(
    archivo_GOF_constante
  )
  
  sim_constante <- constante_guardado$simulaciones
  resultado_constante <- constante_guardado$resultado
}

GET_constante_KFGJ <- resultado_constante$GET

plot(
  GET_constante_KFGJ
)

attr(
  GET_constante_KFGJ,
  "p"
)

resultado_constante$p_individuales



# 9. MORFOLOGÍA, POSICIÓN RADIAL Y MARCA DE TAMAÑO

datos_hueso306$dcentro <- sqrt(
  (datos_hueso306$x_R - cx)^2 +
    (datos_hueso306$y_R - cy)^2
)

variables_morfologia <- c(
  "area",
  "req",
  "elongacion",
  "solidity"
)

resultado_radial <- data.frame(
  variable = variables_morfologia,
  rho = NA_real_,
  p_value = NA_real_
)

for (i in seq_along(variables_morfologia)) {
  
  prueba <- cor.test(
    datos_hueso306$dcentro,
    datos_hueso306[[variables_morfologia[i]]],
    method = "spearman",
    exact = FALSE
  )
  
  resultado_radial$rho[i] <-
    unname(
      prueba$estimate
    )
  
  resultado_radial$p_value[i] <-
    prueba$p.value
}

resultado_radial$p_ajustado <- p.adjust(
  resultado_radial$p_value,
  method = "BH"
)

resultado_radial


# Dependencia espacial de la marca continua req

X_req <- X0_306

marks(
  X_req
) <- datos_hueso306$req

mc_req <- markcorr(
  X_req
)

plot(
  mc_req,
  main = "",
  xlab = "Distancia r",
  ylab = expression(k[mm](r))
)

abline(
  h = 1,
  lty = 2
)

archivo_random_label <- ruta_rds(
  paste0(
    "GET_random_label_req_306",
    nsim_diag,
    ".rds"
  )
)

if (
  recalcular_diagnosticos ||
  !file.exists(archivo_random_label)
) {
  
  set.seed(1661)
  
  env_req <- envelope(
    X_req,
    fun = markcorr,
    nsim = nsim_diag,
    simulate = expression(
      rlabel(X_req)
    ),
    savefuns = TRUE,
    verbose = TRUE
  )
  
  GET_req <- global_envelope_test(
    env_req,
    type = "erl",
    alpha = 0.05
  )
  
  saveRDS(
    GET_req,
    archivo_random_label
  )
  
} else {
  
  GET_req <- readRDS(
    archivo_random_label
  )
}

plot(
  GET_req
)

attr(
  GET_req,
  "p"
)


# 10. CONTORNOS REALES Y GEOMETRÍA DE LAS CAVIDADES

poligonos <- lapply(
  split(
    datos_figuras306,
    datos_figuras306$id
  ),
  function(df) {
    
    coords_contorno <- cbind(
      df$x_contorno,
      1024 - df$y_contorno
    )
    
    if (
      !all(
        coords_contorno[1, ] ==
        coords_contorno[nrow(coords_contorno), ]
      )
    ) {
      
      coords_contorno <- rbind(
        coords_contorno,
        coords_contorno[1, ]
      )
    }
    
    st_polygon(
      list(coords_contorno)
    )
  }
)

figuras_sf <- st_sf(
  id = as.integer(
    names(poligonos)
  ),
  geometry = st_sfc(
    poligonos
  )
)

figuras_sf <- st_make_valid(
  figuras_sf
)

ids_sin_contorno <- setdiff(
  datos_figuras306$id,
  figuras_sf$id
)

ids_sin_contorno

centros_contorno <- datos_hueso306[
  match(
    figuras_sf$id,
    datos_figuras306$id
  ),
  c(
    "id",
    "x_R",
    "y_R",
    "req",
    "elongacion",
    "solidity"
  )
]

D_centros <- as.matrix(
  dist(
    cbind(
      centros_contorno$x_R,
      centros_contorno$y_R
    )
  )
)

D_bordes <- st_distance(
  figuras_sf
)

if (
  inherits(
    D_bordes,
    "units"
  )
) {
  
  D_bordes <- units::drop_units(
    D_bordes
  )
}

D_bordes <- as.matrix(
  D_bordes
)

indices_pares <- which(
  upper.tri(D_centros),
  arr.ind = TRUE
)

pares_formas <- data.frame(
  id_i = centros_contorno$id[
    indices_pares[, 1]
  ],
  id_j = centros_contorno$id[
    indices_pares[, 2]
  ],
  x_i = centros_contorno$x_R[
    indices_pares[, 1]
  ],
  y_i = centros_contorno$y_R[
    indices_pares[, 1]
  ],
  x_j = centros_contorno$x_R[
    indices_pares[, 2]
  ],
  y_j = centros_contorno$y_R[
    indices_pares[, 2]
  ],
  distancia_centros = D_centros[
    indices_pares
  ],
  distancia_bordes = D_bordes[
    indices_pares
  ],
  req_i = centros_contorno$req[
    indices_pares[, 1]
  ],
  req_j = centros_contorno$req[
    indices_pares[, 2]
  ]
)

pares_formas$suma_req <-
  pares_formas$req_i +
  pares_formas$req_j

pares_formas_cerca <- subset(
  pares_formas,
  distancia_centros <= 60
)

nrow(pares_formas)
nrow(pares_formas_cerca)

summary(
  pares_formas_cerca$distancia_bordes
)


# =============================================================================
# 11. EXTENSIÓN DIRECCIONAL DE LOS CONTORNOS
# =============================================================================

extension_direccional <- function(
    id,
    ux,
    uy
) {
  
  df <- datos_figuras[
    datos_figuras$id == id,
  ]
  
  x <- df$x_contorno
  y <- 1024 - df$y_contorno
  
  cx_i <- df$x_R[1]
  cy_i <- df$y_R[1]
  
  dx <- x - cx_i
  dy <- y - cy_i
  
  max(
    dx * ux +
      dy * uy,
    na.rm = TRUE
  )
}

n_pares_cerca <- nrow(
  pares_formas_cerca
)

ext_i <- numeric(
  n_pares_cerca
)

ext_j <- numeric(
  n_pares_cerca
)

for (
  k in seq_len(
    n_pares_cerca
  )
) {
  
  dx <-
    pares_formas_cerca$x_j[k] -
    pares_formas_cerca$x_i[k]
  
  dy <-
    pares_formas_cerca$y_j[k] -
    pares_formas_cerca$y_i[k]
  
  d <- sqrt(
    dx^2 +
      dy^2
  )
  
  ux <- dx / d
  uy <- dy / d
  
  ext_i[k] <- extension_direccional(
    pares_formas_cerca$id_i[k],
    ux,
    uy
  )
  
  ext_j[k] <- extension_direccional(
    pares_formas_cerca$id_j[k],
    -ux,
    -uy
  )
}

pares_formas_cerca$extension_direccional <-
  ext_i +
  ext_j

pares_formas_cerca$error_direccional <-
  pares_formas_cerca$extension_direccional -
  pares_formas_cerca$suma_req

pares_formas_cerca$gap_direccional <-
  pares_formas_cerca$distancia_centros -
  pares_formas_cerca$extension_direccional

pares_formas_cerca$dist_relativa_req <-
  pares_formas_cerca$distancia_centros /
  pares_formas_cerca$suma_req

summary(
  pares_formas_cerca$extension_direccional
)

summary(
  pares_formas_cerca$error_direccional
)

summary(
  pares_formas_cerca$gap_direccional
)

summary(
  pares_formas_cerca$dist_relativa_req
)

cor(
  pares_formas_cerca$suma_req,
  pares_formas_cerca$extension_direccional,
  method = "spearman"
)

cor(
  pares_formas_cerca$gap_direccional,
  pares_formas_cerca$distancia_bordes,
  method = "spearman"
)


