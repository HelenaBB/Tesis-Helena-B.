library(spatstat.geom)
library(spatstat.explore)
library(spatstat.model)
library(GET)
library(sf)
library(quantreg)



# Ventana común de observación
cx <- 510
cy <- 511
R <- 475

# En imágenes de 1024 píxeles de alto, las coordenadas de imagen
# van de 0 a 1023. Por eso:
#
# y_R = 1023 - y_imagen
#
y_ref <- 1023


# =============================================================================
# RUTAS
# =============================================================================
setwd("~/Desktop/Huesos")

num_hueso <- 306

nombre_hueso <- paste0(
  "hueso",
  num_hueso
)

archivo_contornos <- file.path(
  "Contornos",
  paste0(
    "contornos_figuras_",
    nombre_hueso,
    ".csv"
  )
)


dir_resultados <- file.path(
  "Resultados",
  nombre_hueso,
  "geometria_contornos"
)

dir.create(
  dir_resultados,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(
    archivo_contornos
  )
)


# =============================================================================
# 1. DATOS
# =============================================================================

datos_figuras <- read.csv(
  archivo_contornos,
  sep = ";",
  dec = "."
)

cat(
  "\nHueso seleccionado:",
  num_hueso,
  "\n"
)

cat(
  "Número de cavidades:",
  length(
    unique(
      datos_figuras$id
    )
  ),
  "\n"
)


# =============================================================================
# 2. VENTANA DE OBSERVACIÓN
# =============================================================================

W <- disc(
  radius = R,
  centre = c(
    cx,
    cy
  )
)

par(
  mar = c(
    0,
    0,
    0,
    0
  )
)

plot(
  W,
  main = "",
  asp = 1
)

centros_unicos <- datos_figuras[
  !duplicated(
    datos_figuras$id
  ),
  c(
    "id",
    "x_R",
    "y_R"
  )
]

points(
  centros_unicos$x_R,
  centros_unicos$y_R,
  pch = 20,
  col = "black"
)


# =============================================================================
# 3. CONSTRUCCIÓN DE LOS POLÍGONOS EN SU POSICIÓN ORIGINAL
# =============================================================================

poligonos <- lapply(
  split(
    datos_figuras,
    datos_figuras$id
  ),
  function(df) {

    coords <- cbind(
      df$x_contorno,
      y_ref - df$y_contorno
    )

    if (
      !all(
        coords[1, ] ==
          coords[nrow(coords), ]
      )
    ) {

      coords <- rbind(
        coords,
        coords[1, ]
      )
    }

    st_polygon(
      list(coords)
    )
  }
)

figuras_sf <- st_sf(
  id = as.integer(
    names(
      poligonos
    )
  ),
  geometry = st_sfc(
    poligonos
  )
)

figuras_sf <- st_make_valid(
  figuras_sf
)

figuras_sf <- st_buffer(
  figuras_sf,
  0
)

cat(
  "\nValidez de geometrías:\n"
)

print(
  table(
    st_is_valid(
      figuras_sf
    )
  )
)

cat(
  "\nTipos geométricos:\n"
)

print(
  table(
    st_geometry_type(
      figuras_sf
    )
  )
)


# =============================================================================
# 4. VISUALIZACIÓN DE LOS CONTORNOS EN SU POSICIÓN ORIGINAL
# =============================================================================

par(
  mar = c(
    0,
    0,
    0,
    0
  )
)

plot(
  W,
  asp = 1,
  main = "",
  axes = FALSE,
  ann = FALSE,
  frame.plot = FALSE
)

for (
  i in seq_along(
    figuras_sf$geometry
  )
) {

  coords <- st_coordinates(
    figuras_sf$geometry[i]
  )

  polygon(
    coords[, 1],
    coords[, 2],
    border = "black",
    col = NA
  )
}

points(
  centros_unicos$x_R,
  centros_unicos$y_R,
  pch = 20,
  col = "hotpink"
)


# =============================================================================
# 5. FIGURAS CENTRADAS EN EL ORIGEN
# =============================================================================

figuras_centradas <- lapply(
  split(
    datos_figuras,
    datos_figuras$id
  ),
  function(df) {

    x_R <- df$x_R[1]
    y_R <- df$y_R[1]

    coords <- cbind(
      df$x_contorno,
      y_ref - df$y_contorno
    )

    coords[, 1] <-
      coords[, 1] -
      x_R

    coords[, 2] <-
      coords[, 2] -
      y_R

    if (
      !all(
        coords[1, ] ==
          coords[nrow(coords), ]
      )
    ) {

      coords <- rbind(
        coords,
        coords[1, ]
      )
    }

    st_polygon(
      list(coords)
    )
  }
)

figuras_centradas <- st_sf(
  id = as.integer(
    names(
      figuras_centradas
    )
  ),
  geometry = st_sfc(
    figuras_centradas
  )
)

figuras_centradas <- st_make_valid(
  figuras_centradas
)

figuras_centradas <- st_buffer(
  figuras_centradas,
  0
)

par(
  mar = c(
    0,
    0,
    0,
    0
  )
)

plot(
  0,
  0,
  asp = 1,
  xlim = c(
    -50,
    50
  ),
  ylim = c(
    -50,
    50
  ),
  axes = FALSE,
  xlab = "",
  ylab = ""
)

for (
  i in seq_along(
    figuras_centradas$geometry
  )
) {

  coords <- st_coordinates(
    figuras_centradas$geometry[i]
  )

  polygon(
    coords[, 1],
    coords[, 2],
    border = "black"
  )
}

points(
  0,
  0,
  col = "hotpink",
  pch = 19
)


# =============================================================================
# 6. ESTUDIO GEOMÉTRICO DEL HARD CORE A PARTIR DE LOS CONTORNOS
# =============================================================================

# La idea es comparar, para cada par de cavidades:
#
#   d_ij = distancia centro-centro
#
# con:
#
#   d_borde_ij = distancia mínima real entre sus contornos
#
# y con una distancia de contacto basada en la extensión de cada
# cavidad en la dirección de la otra:
#
#   h_ij = e_i(u_ij) + e_j(-u_ij)
#
# Finalmente:
#
#   g_ij = d_ij - h_ij
#
# donde g_ij mide aproximadamente el espacio libre entre ambas
# cavidades en la dirección que une sus centros.


# -----------------------------------------------------------------------------
# 6.1. Centros ordenados según los polígonos
# -----------------------------------------------------------------------------

centros <- centros_unicos[
  match(
    figuras_sf$id,
    centros_unicos$id
  ),
]

stopifnot(
  !anyNA(
    centros
  ),
  all(
    centros$id ==
      figuras_sf$id
  )
)


# =============================================================================
# 6.2. DISTANCIAS CENTRO-CENTRO
# =============================================================================

D_centros <- as.matrix(
  dist(
    cbind(
      centros$x_R,
      centros$y_R
    )
  )
)


# =============================================================================
# 6.3. DISTANCIAS MÍNIMAS ENTRE CONTORNOS
# =============================================================================

D_bordes <- st_distance(
  figuras_sf
)

# Según la versión/configuración de sf, st_distance puede devolver
# una matriz numérica o una matriz con clase "units".
if (inherits(D_bordes, "units")) {
  
  D_bordes <- units::drop_units(
    D_bordes
  )
}

D_bordes <- as.matrix(
  D_bordes
)


# =============================================================================
# 6.4. TABLA DE TODOS LOS PARES
# =============================================================================

indices_pares <- which(
  upper.tri(
    D_centros
  ),
  arr.ind = TRUE
)

pares <- data.frame(
  
  id_i = centros$id[
    indices_pares[, 1]
  ],
  
  id_j = centros$id[
    indices_pares[, 2]
  ],
  
  distancia_centros =
    D_centros[
      indices_pares
    ],
  
  distancia_bordes =
    D_bordes[
      indices_pares
    ]
)

head(
  pares
)
# -----------------------------------------------------------------------------
# 6.5. Extensión direccional de cada contorno
# -----------------------------------------------------------------------------

extension_direccional <- function(
  id,
  ux,
  uy
) {

  df <- datos_figuras[
    datos_figuras$id == id,
  ]

  x <- df$x_contorno
  y <- y_ref - df$y_contorno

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


# -----------------------------------------------------------------------------
# 6.6. Distancia geométrica de contacto y separación libre
# -----------------------------------------------------------------------------

pares$h_contacto <- NA_real_
pares$separacion_direccional <- NA_real_

for (
  k in seq_len(
    nrow(
      pares
    )
  )
) {

  id_i <- pares$id_i[k]
  id_j <- pares$id_j[k]

  fila_i <- match(
    id_i,
    centros$id
  )

  fila_j <- match(
    id_j,
    centros$id
  )

  dx <- centros$x_R[fila_j] -
    centros$x_R[fila_i]

  dy <- centros$y_R[fila_j] -
    centros$y_R[fila_i]

  d_ij <- sqrt(
    dx^2 +
      dy^2
  )

  ux <- dx / d_ij
  uy <- dy / d_ij

  e_i <- extension_direccional(
    id = id_i,
    ux = ux,
    uy = uy
  )

  e_j <- extension_direccional(
    id = id_j,
    ux = -ux,
    uy = -uy
  )

  h_ij <- e_i + e_j

  pares$h_contacto[k] <- h_ij

  pares$separacion_direccional[k] <-
    d_ij -
    h_ij
}


# -----------------------------------------------------------------------------
# 6.7. Resumen de pares más cercanos
# -----------------------------------------------------------------------------

pares_por_centros <- pares[
  order(
    pares$distancia_centros
  ),
]

pares_por_bordes <- pares[
  order(
    pares$distancia_bordes
  ),
]

cat(
  "\n20 pares más cercanos según distancia entre centros:\n"
)

print(
  head(
    pares_por_centros,
    20
  )
)

cat(
  "\n20 pares más cercanos según distancia entre contornos:\n"
)

print(
  head(
    pares_por_bordes,
    20
  )
)


# -----------------------------------------------------------------------------
# 6.8. Resúmenes numéricos
# -----------------------------------------------------------------------------

cat(
  "\nResumen de distancia centro-centro:\n"
)

print(
  summary(
    pares$distancia_centros
  )
)

cat(
  "\nResumen de distancia mínima entre contornos:\n"
)

print(
  summary(
    pares$distancia_bordes
  )
)

cat(
  "\nResumen de distancia de contacto h_ij:\n"
)

print(
  summary(
    pares$h_contacto
  )
)

cat(
  "\nResumen de separación direccional g_ij:\n"
)

print(
  summary(
    pares$separacion_direccional
  )
)


# -----------------------------------------------------------------------------
# 6.9. Análisis de pares cercanos
# -----------------------------------------------------------------------------

# Este umbral NO define todavía el hard core.
# Solo restringe el diagnóstico a pares espacialmente cercanos.

umbral_pares_cercanos <- 80

pares_cercanos <- subset(
  pares,
  distancia_centros <=
    umbral_pares_cercanos
)

cat(
  "\nNúmero de pares con distancia centro-centro <=",
  umbral_pares_cercanos,
  ":",
  nrow(
    pares_cercanos
  ),
  "\n"
)

cat(
  "\nResumen de h_ij para pares cercanos:\n"
)

print(
  summary(
    pares_cercanos$h_contacto
  )
)

cat(
  "\nCuantiles de h_ij para pares cercanos:\n"
)

print(
  quantile(
    pares_cercanos$h_contacto,
    probs = c(
      0,
      0.01,
      0.025,
      0.05,
      0.10,
      0.25,
      0.50,
      0.75,
      0.90,
      0.95,
      0.975,
      0.99,
      1
    ),
    na.rm = TRUE
  )
)

cat(
  "\nResumen de separación direccional para pares cercanos:\n"
)

print(
  summary(
    pares_cercanos$separacion_direccional
  )
)


# -----------------------------------------------------------------------------
# 6.10. Gráficos diagnósticos
# -----------------------------------------------------------------------------

hist(
  pares_cercanos$h_contacto,
  breaks = 30,
  main = "",
  xlab = expression(h[ij])
)

hist(
  pares_cercanos$separacion_direccional,
  breaks = 30,
  main = "",
  xlab = expression(g[ij])
)

plot(
  pares_cercanos$distancia_centros,
  pares_cercanos$h_contacto,
  pch = 20,
  xlab = "Distancia centro-centro",
  ylab = expression(h[ij]),
  main = ""
)

abline(
  0,
  1,
  lty = 2
)

plot(
  pares_cercanos$distancia_centros,
  pares_cercanos$distancia_bordes,
  pch = 20,
  xlab = "Distancia centro-centro",
  ylab = "Distancia mínima entre contornos",
  main = ""
)


pares$componente_geometrica <-
  pares$distancia_centros -
  pares$distancia_bordes

pares_cercanos <- subset(
  pares,
  distancia_centros <= 80
)

summary(
  pares_cercanos$componente_geometrica
)

quantile(
  pares_cercanos$componente_geometrica,
  probs = c(
    0,
    0.01,
    0.025,
    0.05,
    0.10,
    0.25,
    0.50,
    0.75,
    0.90,
    0.95,
    0.975,
    0.99,
    1
  )
)

plot(
  pares_cercanos$distancia_centros,
  pares_cercanos$distancia_bordes,
  pch = 20,
  xlab = "Distancia centro-centro",
  ylab = "Distancia entre contornos",
  main = ""
)

abline(
  h = 0,
  lty = 2
)

head(
  pares[
    order(
      pares$distancia_centros
    ),
    c(
      "id_i",
      "id_j",
      "distancia_centros",
      "distancia_bordes",
      "componente_geometrica"
    )
  ],
  30
)



# =============================================================================
# 7. INFORMACIÓN GEOMÉTRICA DEL PATRÓN PUNTUAL
# =============================================================================
#
# A partir de aquí comienza el análisis que conduce a la elección de una
# marca continua para el hard core.
#
# Pregunta central:
#
#   ¿hay fundamento para discretizar una variable geométrica continua
#   en clases (por ejemplo, cuartiles), o es más natural mantener una
#   marca continua?
#
# La referencia geométrica utilizada será
#
#   C_ij = d_ij - d_ij^borde,
#
# ya calculada en la sección anterior.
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
  file.exists(
    archivo_patron
  )
)

datos_patron <- read.csv(
  archivo_patron,
  sep = ";",
  dec = "."
)

columnas_necesarias <- c(
  "id",
  "x_R",
  "y_R",
  "area",
  "radio_min",
  "radio_max",
  "semi_min_elipse",
  "semi_may_elipse",
  "solidity"
)

stopifnot(
  all(
    columnas_necesarias %in%
      names(
        datos_patron
      )
  ),
  !anyDuplicated(
    datos_patron$id
  )
)

# Variables geométricas continuas.
datos_patron$req <- sqrt(
  datos_patron$area /
    pi
)

datos_patron$rmedio <- (
  datos_patron$radio_min +
    datos_patron$radio_max
) / 2

datos_patron$elongacion <-
  datos_patron$semi_may_elipse /
  datos_patron$semi_min_elipse


# -----------------------------------------------------------------------------
# 7.1. Agregar variables geométricas a cada par
# -----------------------------------------------------------------------------

obtener_variable_par <- function(variable) {

  valor_i <- datos_patron[[variable]][
    match(
      pares$id_i,
      datos_patron$id
    )
  ]

  valor_j <- datos_patron[[variable]][
    match(
      pares$id_j,
      datos_patron$id
    )
  ]

  stopifnot(
    !anyNA(valor_i),
    !anyNA(valor_j)
  )

  list(
    i = valor_i,
    j = valor_j,
    suma = valor_i + valor_j
  )
}


v_req <- obtener_variable_par("req")
v_area <- obtener_variable_par("area")
v_rmedio <- obtener_variable_par("rmedio")
v_rmax <- obtener_variable_par("radio_max")
v_rmin <- obtener_variable_par("radio_min")
v_amayor <- obtener_variable_par("semi_may_elipse")
v_amenor <- obtener_variable_par("semi_min_elipse")


pares$req_i <- v_req$i
pares$req_j <- v_req$j
pares$suma_req <- v_req$suma

pares$area_i <- v_area$i
pares$area_j <- v_area$j
pares$suma_area <- v_area$suma

pares$rmedio_i <- v_rmedio$i
pares$rmedio_j <- v_rmedio$j
pares$suma_rmedio <- v_rmedio$suma

pares$rmax_i <- v_rmax$i
pares$rmax_j <- v_rmax$j
pares$suma_rmax <- v_rmax$suma

pares$rmin_i <- v_rmin$i
pares$rmin_j <- v_rmin$j
pares$suma_rmin <- v_rmin$suma

pares$amayor_i <- v_amayor$i
pares$amayor_j <- v_amayor$j
pares$suma_amayor <- v_amayor$suma

pares$amenor_i <- v_amenor$i
pares$amenor_j <- v_amenor$j
pares$suma_amenor <- v_amenor$suma


# Hard core escalar de referencia.
dmin <- min(
  pares$distancia_centros
)

h0 <- 0.99 * dmin


cat(
  "\n========================================\n",
  "REFERENCIAS GEOMÉTRICAS\n",
  "========================================\n"
)

cat(
  "Número de poros:",
  nrow(
    datos_patron
  ),
  "\n"
)

cat(
  "dmin =",
  dmin,
  "\n"
)

cat(
  "h0 = 0.99*dmin =",
  h0,
  "\n"
)


# =============================================================================
# 8. CUESTIONAMIENTO DE LA DISCRETIZACIÓN POR CUARTILES
# =============================================================================
#
# El radio equivalente
#
#   r_i^eq = sqrt(A_i/pi)
#
# es una variable continua. Antes de convertirlo en tipos T1,...,T4 se estudia
# si los datos muestran separaciones naturales que justifiquen esa decisión.
#
# Se revisan:
#   - distribución de r^eq;
#   - deciles;
#   - mayores gaps entre valores consecutivos;
#   - particiciones balanceadas en 3, 4 y 5 clases;
#   - matrices de hard core que resultarían de esas discretizaciones.
#
# Estas clases son SOLO un diagnóstico. No se adoptan como modelo final.
# =============================================================================

req <- datos_patron$req


cat(
  "\n========================================\n",
  "DISTRIBUCIÓN DEL RADIO EQUIVALENTE\n",
  "========================================\n"
)

print(
  summary(
    req
  )
)

cat(
  "\nDeciles de r^eq:\n"
)

print(
  quantile(
    req,
    probs = seq(
      0,
      1,
      by = 0.1
    )
  )
)


# -----------------------------------------------------------------------------
# 8.1. Mayores gaps
# -----------------------------------------------------------------------------

req_ord <- sort(
  req
)

tabla_gaps <- data.frame(
  r_izq = req_ord[
    -length(req_ord)
  ],
  r_der = req_ord[
    -1
  ],
  gap = diff(
    req_ord
  )
)

tabla_gaps <- tabla_gaps[
  order(
    tabla_gaps$gap,
    decreasing = TRUE
  ),
]

cat(
  "\n15 mayores gaps entre radios equivalentes consecutivos:\n"
)

print(
  head(
    tabla_gaps,
    15
  )
)


# -----------------------------------------------------------------------------
# 8.2. Histograma y densidad
# -----------------------------------------------------------------------------

hist(
  req,
  breaks = 30,
  probability = TRUE,
  main = "",
  xlab = "Radio equivalente"
)

lines(
  density(
    req
  ),
  lwd = 2
)

rug(
  req
)


# -----------------------------------------------------------------------------
# 8.3. Particiones en 3, 4 y 5 clases
# -----------------------------------------------------------------------------

crear_clases <- function(
  k,
  x
) {

  cortes <- quantile(
    x,
    probs = seq(
      0,
      1,
      length.out = k + 1
    ),
    na.rm = TRUE
  )

  if (
    anyDuplicated(
      cortes
    )
  ) {

    stop(
      paste0(
        "Hay cortes repetidos para k = ",
        k
      )
    )
  }

  etiquetas <- paste0(
    "T",
    seq_len(
      k
    )
  )

  tipos <- cut(
    x,
    breaks = cortes,
    include.lowest = TRUE,
    labels = etiquetas
  )

  tipos <- factor(
    tipos,
    levels = etiquetas
  )

  list(
    k = k,
    cortes = cortes,
    tipos = tipos,
    frecuencias = table(
      tipos
    )
  )
}


clases_3 <- crear_clases(
  3,
  req
)

clases_4 <- crear_clases(
  4,
  req
)

clases_5 <- crear_clases(
  5,
  req
)


cat(
  "\n3 clases:\n"
)

print(
  clases_3$cortes
)

print(
  clases_3$frecuencias
)


cat(
  "\n4 clases (cuartiles):\n"
)

print(
  clases_4$cortes
)

print(
  clases_4$frecuencias
)


cat(
  "\n5 clases:\n"
)

print(
  clases_5$cortes
)

print(
  clases_5$frecuencias
)


# -----------------------------------------------------------------------------
# 8.4. Matrices hard core inducidas por 3, 4 y 5 clases
# -----------------------------------------------------------------------------

construir_H_clases <- function(
  tipos
) {

  niveles <- levels(
    tipos
  )

  coords <- cbind(
    datos_patron$x_R,
    datos_patron$y_R
  )

  D <- as.matrix(
    dist(
      coords
    )
  )

  S_req <- outer(
    datos_patron$req,
    datos_patron$req,
    "+"
  )

  ind_H <- which(
    upper.tri(
      D
    ),
    arr.ind = TRUE
  )

  c_h <- 0.99 * min(
    D[ind_H] /
      S_req[ind_H]
  )

  tabla_H <- data.frame(
    suma_req = S_req[ind_H],
    tipo_i = tipos[
      ind_H[, 1]
    ],
    tipo_j = tipos[
      ind_H[, 2]
    ]
  )

  H <- matrix(
    NA_real_,
    nrow = length(
      niveles
    ),
    ncol = length(
      niveles
    ),
    dimnames = list(
      niveles,
      niveles
    )
  )

  for (
    a in seq_along(
      niveles
    )
  ) {

    for (
      b in a:length(
        niveles
      )
    ) {

      ta <- niveles[a]
      tb <- niveles[b]

      usar <- (
        tabla_H$tipo_i == ta &
          tabla_H$tipo_j == tb
      ) |
        (
          tabla_H$tipo_i == tb &
            tabla_H$tipo_j == ta
        )

      H[a, b] <-
        c_h *
        min(
          tabla_H$suma_req[
            usar
          ]
        )

      H[b, a] <-
        H[a, b]
    }
  }

  pmax(
    H,
    h0
  )
}


H3 <- construir_H_clases(
  clases_3$tipos
)

H4 <- construir_H_clases(
  clases_4$tipos
)

H5 <- construir_H_clases(
  clases_5$tipos
)


cat(
  "\nHard core con 3 clases:\n"
)

print(
  round(
    H3,
    3
  )
)


cat(
  "\nHard core con 4 clases:\n"
)

print(
  round(
    H4,
    3
  )
)


cat(
  "\nHard core con 5 clases:\n"
)

print(
  round(
    H5,
    3
  )
)


# =============================================================================
# 9. PRIMERA ALTERNATIVA CONTINUA: RADIO EQUIVALENTE
# =============================================================================
#
# Al no observarse una separación natural en cuatro grupos, se mantiene
# inicialmente r^eq como marca continua.
#
# Se estudian dos aspectos distintos:
#
#   1) asociación global con la geometría;
#   2) comportamiento de la frontera inferior, que es lo relevante
#      para un hard core.
# =============================================================================

pares_hc <- subset(
  pares,
  distancia_centros <= 80
)


# -----------------------------------------------------------------------------
# 9.1. Asociación global
# -----------------------------------------------------------------------------

rho_req_d <- cor(
  pares_hc$suma_req,
  pares_hc$distancia_centros,
  method = "spearman"
)

rho_req_C <- cor(
  pares_hc$suma_req,
  pares_hc$componente_geometrica,
  method = "spearman"
)


cat(
  "\n========================================\n",
  "RADIO EQUIVALENTE COMO MARCA CONTINUA\n",
  "========================================\n"
)

cat(
  "Spearman suma r^eq vs d_ij =",
  rho_req_d,
  "\n"
)

cat(
  "Spearman suma r^eq vs C_ij =",
  rho_req_C,
  "\n"
)


# -----------------------------------------------------------------------------
# 9.2. Frontera inferior mediante regresión cuantil
# -----------------------------------------------------------------------------

modelo_req_q05 <- rq(
  componente_geometrica ~ suma_req,
  tau = 0.05,
  data = pares_hc
)

cat(
  "\nRegresión cuantil de C_ij sobre suma r^eq (tau=0.05):\n"
)

print(
  summary(
    modelo_req_q05
  )
)


# -----------------------------------------------------------------------------
# 9.3. Gráficos
# -----------------------------------------------------------------------------

plot(
  pares_hc$suma_req,
  pares_hc$distancia_centros,
  pch = 20,
  cex = 0.6,
  xlab = expression(
    r[i]^eq + r[j]^eq
  ),
  ylab = expression(
    d[ij]
  ),
  main = ""
)

plot(
  pares_hc$suma_req,
  pares_hc$distancia_bordes,
  pch = 20,
  cex = 0.6,
  xlab = expression(
    r[i]^eq + r[j]^eq
  ),
  ylab = "Distancia mínima entre contornos",
  main = ""
)

plot(
  pares_hc$suma_req,
  pares_hc$componente_geometrica,
  pch = 20,
  cex = 0.6,
  xlab = expression(
    r[i]^eq + r[j]^eq
  ),
  ylab = expression(
    C[ij]
  ),
  main = ""
)

abline(
  modelo_req_q05,
  lwd = 2
)


# =============================================================================
# 10. ESTABILIDAD DE UN HARD CORE BASADO EN RADIO EQUIVALENTE
# =============================================================================
#
# Para un candidato proporcional
#
#   h_ij = c (r_i^eq + r_j^eq),
#
# se examina
#
#   d_ij / (r_i^eq + r_j^eq).
#
# Si el mínimo está dominado por uno o dos pares extremos, la frontera no
# es estable y no conviene usar r^eq como única variable del hard core.
# =============================================================================

pares$ratio_req <-
  pares$distancia_centros /
  pares$suma_req


pares_req_ordenados <- pares[
  order(
    pares$ratio_req
  ),
  c(
    "id_i",
    "id_j",
    "distancia_centros",
    "distancia_bordes",
    "req_i",
    "req_j",
    "suma_req",
    "ratio_req",
    "componente_geometrica"
  )
]


cat(
  "\n========================================\n",
  "ESTABILIDAD DE LA FRONTERA CON r^eq\n",
  "========================================\n"
)

print(
  quantile(
    pares$ratio_req,
    probs = c(
      0,
      0.001,
      0.005,
      0.01,
      0.025,
      0.05,
      0.10
    )
  )
)

cat(
  "\n20 cocientes mínimos:\n"
)

print(
  head(
    pares_req_ordenados,
    20
  )
)


ratio_req_ord <- sort(
  pares$ratio_req
)

plot(
  1:20,
  ratio_req_ord[1:20],
  type = "b",
  pch = 20,
  xlab = "Orden del cociente",
  ylab = expression(
    d[ij] /
      (r[i]^eq + r[j]^eq)
  ),
  main = ""
)


# -----------------------------------------------------------------------------
# 10.1. Inspección opcional de pares extremos
# -----------------------------------------------------------------------------

graficar_par <- function(
  ids
) {

  ids <- as.integer(
    ids
  )

  sub_figuras <- figuras_sf[
    figuras_sf$id %in% ids,
  ]

  sub_centros <- centros[
    centros$id %in% ids,
  ]

  bb <- st_bbox(
    sub_figuras
  )

  margen <- 10

  plot(
    st_geometry(
      sub_figuras
    ),
    xlim = c(
      bb["xmin"] - margen,
      bb["xmax"] + margen
    ),
    ylim = c(
      bb["ymin"] - margen,
      bb["ymax"] + margen
    ),
    asp = 1,
    main = paste(
      "Poros",
      ids[1],
      "y",
      ids[2]
    )
  )

  points(
    sub_centros$x_R,
    sub_centros$y_R,
    pch = 19
  )

  text(
    sub_centros$x_R,
    sub_centros$y_R,
    labels = sub_centros$id,
    pos = 3
  )

  segments(
    sub_centros$x_R[1],
    sub_centros$y_R[1],
    sub_centros$x_R[2],
    sub_centros$y_R[2],
    lty = 2
  )

  fila <- pares[
    (
      pares$id_i == ids[1] &
        pares$id_j == ids[2]
    ) |
      (
        pares$id_i == ids[2] &
          pares$id_j == ids[1]
      ),
  ]

  print(
    fila[
      ,
      c(
        "id_i",
        "id_j",
        "distancia_centros",
        "distancia_bordes",
        "req_i",
        "req_j",
        "suma_req",
        "ratio_req",
        "componente_geometrica"
      )
    ]
  )
}


# Ejemplos que resultaron extremos para Hueso 306.
# Si se cambia de hueso, comentar estas líneas.
if (
  num_hueso == 306
) {

  graficar_par(
    c(
      388,
      393
    )
  )

  graficar_par(
    c(
      41,
      43
    )
  )

  graficar_par(
    c(
      393,
      398
    )
  )

  graficar_par(
    c(
      86,
      88
    )
  )
}


# =============================================================================
# 11. COMPARACIÓN DE MARCAS CONTINUAS
# =============================================================================
#
# Como r^eq describe bien el tamaño global pero su frontera inferior resulta
# sensible a pares extremos, se comparan otras características continuas:
#
#   - radio equivalente;
#   - área;
#   - radio medio;
#   - radio máximo;
#   - radio mínimo;
#   - semieje mayor;
#   - semieje menor.
#
# Para cada una se calcula:
#
#   A) Spearman con C_ij:
#      asociación geométrica general;
#
#   B) regresión cuantil al 5 %:
#      comportamiento de la frontera inferior;
#
#   C) pérdida cuantílica:
#      menor valor = mejor representación de esa frontera.
#
# Se repite con pares cuya distancia entre bordes es <=5 y <=10 para
# comprobar que la conclusión no dependa de un único umbral.
# =============================================================================

comparar_marcas <- function(
  umbral_borde
) {

  df <- subset(
    pares,
    distancia_bordes <= umbral_borde
  )

  variables <- c(
    "suma_req",
    "suma_area",
    "suma_rmedio",
    "suma_rmax",
    "suma_rmin",
    "suma_amayor",
    "suma_amenor"
  )

  nombres <- c(
    "Radio equivalente",
    "Área",
    "Radio medio",
    "Radio máximo",
    "Radio mínimo",
    "Semieje mayor",
    "Semieje menor"
  )

  resultado <- data.frame(
    variable = nombres,
    Spearman = NA_real_,
    pendiente_q05 = NA_real_,
    intercepto_q05 = NA_real_,
    perdida_q05 = NA_real_
  )

  for (
    k in seq_along(
      variables
    )
  ) {

    x <- df[[variables[k]]]

    y <- df$componente_geometrica

    resultado$Spearman[k] <- cor(
      x,
      y,
      method = "spearman",
      use = "complete.obs"
    )

    ajuste <- rq(
      y ~ x,
      tau = 0.05
    )

    resultado$intercepto_q05[k] <- coef(ajuste)[1]

    resultado$pendiente_q05[k] <- coef(ajuste)[2]

    pred <- predict(ajuste)

    residuo <- y - pred

    tau <- 0.05

    resultado$perdida_q05[k] <- mean(
      residuo *
        (
          tau -
            (residuo < 0)
        )
    )
  }

  resultado$umbral_borde <- umbral_borde

  resultado
}


resultado_marcas_5 <- comparar_marcas(
  5
)

resultado_marcas_10 <- comparar_marcas(
  10
)


cat(
  "\n========================================\n",
  "COMPARACIÓN DE MARCAS: BORDE <= 5\n",
  "========================================\n"
)

print(
  resultado_marcas_5[
    order(
      resultado_marcas_5$perdida_q05
    ),
  ]
)


cat(
  "\n========================================\n",
  "COMPARACIÓN DE MARCAS: BORDE <= 10\n",
  "========================================\n"
)

print(
  resultado_marcas_10[
    order(
      resultado_marcas_10$perdida_q05
    ),
  ]
)


# -----------------------------------------------------------------------------
# 11.1. Panel gráfico
# -----------------------------------------------------------------------------

pares_contacto_5 <- subset(
  pares,
  distancia_bordes <= 5
)

par(
  mfrow = c(
    2,
    3
  )
)

plot(
  pares_contacto_5$suma_req,
  pares_contacto_5$componente_geometrica,
  pch = 20,
  xlab = expression(
    r[i]^eq + r[j]^eq
  ),
  ylab = expression(
    C[ij]
  ),
  main = "Radio equivalente"
)

plot(
  pares_contacto_5$suma_area,
  pares_contacto_5$componente_geometrica,
  pch = 20,
  xlab = expression(
    A[i] + A[j]
  ),
  ylab = expression(
    C[ij]
  ),
  main = "Área"
)

plot(
  pares_contacto_5$suma_rmedio,
  pares_contacto_5$componente_geometrica,
  pch = 20,
  xlab = expression(
    r[i]^medio + r[j]^medio
  ),
  ylab = expression(
    C[ij]
  ),
  main = "Radio medio"
)

plot(
  pares_contacto_5$suma_rmax,
  pares_contacto_5$componente_geometrica,
  pch = 20,
  xlab = expression(
    r[i]^max + r[j]^max
  ),
  ylab = expression(
    C[ij]
  ),
  main = "Radio máximo"
)

plot(
  pares_contacto_5$suma_amayor,
  pares_contacto_5$componente_geometrica,
  pch = 20,
  xlab = expression(
    a[i] + a[j]
  ),
  ylab = expression(
    C[ij]
  ),
  main = "Semieje mayor"
)

plot(
  pares_contacto_5$suma_amenor,
  pares_contacto_5$componente_geometrica,
  pch = 20,
  xlab = expression(
    b[i] + b[j]
  ),
  ylab = expression(
    C[ij]
  ),
  main = "Semieje menor"
)

par(
  mfrow = c(
    1,
    1
  )
)


# =============================================================================
# 12. RESULTADO DE LA COMPARACIÓN: RADIO MÍNIMO
# =============================================================================
#
# Para Hueso 306, el radio mínimo mostró:
#
#   - la menor pérdida cuantílica para borde <=5;
#   - la menor pérdida cuantílica para borde <=10;
#   - una interpretación geométrica continua;
#   - una frontera inferior que debe estudiarse ahora por estabilidad.
#
# No se adopta todavía por el solo hecho de ganar el ranking:
# se revisa la secuencia de cocientes mínimos.
# =============================================================================

pares$ratio_rmin <-
  pares$distancia_centros /
  pares$suma_rmin


pares_rmin_ordenados <- pares[
  order(
    pares$ratio_rmin
  ),
  c(
    "id_i",
    "id_j",
    "distancia_centros",
    "distancia_bordes",
    "rmin_i",
    "rmin_j",
    "suma_rmin",
    "ratio_rmin"
  )
]


cat(
  "\n========================================\n",
  "ESTABILIDAD DE LA FRONTERA CON r_min\n",
  "========================================\n"
)

print(
  quantile(
    pares$ratio_rmin,
    probs = c(
      0,
      0.001,
      0.005,
      0.01,
      0.025,
      0.05,
      0.10
    )
  )
)

cat(
  "\n20 cocientes mínimos:\n"
)

print(
  head(
    pares_rmin_ordenados,
    20
  )
)


ratio_rmin_ord <- sort(
  pares$ratio_rmin
)

plot(
  1:20,
  ratio_rmin_ord[1:20],
  type = "b",
  pch = 20,
  xlab = "Orden del cociente",
  ylab = expression(
    d[ij] /
      (r[i]^min + r[j]^min)
  ),
  main = ""
)


# =============================================================================
# 13. CANDIDATO FINAL DE HARD CORE CONTINUO BASADO EN r_min
# =============================================================================
#
# Se propone estudiar en el modelo de Gibbs la función:
#
#   h(r_i^min,r_j^min)
#
#     = max{
#         h0,
#         c_min (r_i^min+r_j^min)
#       },
#
# con
#
#   h0    = 0.99*dmin
#
# y
#
#   c_min = 0.99 *
#           min_{i<j} d_ij/(r_i^min+r_j^min).
#
# El factor 0.99 deja un pequeño margen para que el patrón observado sea
# admisible. Esta construcción es un CANDIDATO geométrico: no demuestra que
# esta sea la única ni la verdadera forma del hard core.
# =============================================================================

c_rmin <- 0.99 * min(
  pares$ratio_rmin
)

pares$h_rmin <- pmax(
  h0,
  c_rmin *
    pares$suma_rmin
)

s_umbral_rmin <-
  h0 /
  c_rmin


n_violaciones_rmin <- sum(
  pares$distancia_centros <
    pares$h_rmin
)


margen_min_rmin <- min(
  pares$distancia_centros -
    pares$h_rmin
)


cat(
  "\n========================================\n",
  "CANDIDATO FINAL: HARD CORE CON r_min\n",
  "========================================\n"
)

cat(
  "h0 =",
  h0,
  "\n"
)

cat(
  "c_rmin =",
  c_rmin,
  "\n"
)

cat(
  "El término continuo domina cuando ",
  "r_i^min + r_j^min > ",
  s_umbral_rmin,
  "\n",
  sep = ""
)

cat(
  "Número de pares observados que violan h_ij:",
  n_violaciones_rmin,
  "\n"
)

cat(
  "Margen mínimo d_ij - h_ij:",
  margen_min_rmin,
  "\n"
)


# -----------------------------------------------------------------------------
# 13.1. Visualización del candidato final
# -----------------------------------------------------------------------------

pares_cercanos_rmin <- subset(
  pares,
  distancia_centros <= 80
)


plot(
  pares_cercanos_rmin$suma_rmin,
  pares_cercanos_rmin$distancia_centros,
  pch = 20,
  cex = 0.55,
  xlab = expression(
    r[i]^min + r[j]^min
  ),
  ylab = expression(
    d[ij]
  ),
  main = ""
)

abline(
  h = h0,
  lty = 2,
  lwd = 2
)


s_grid <- seq(
  min(
    pares_cercanos_rmin$suma_rmin
  ),
  max(
    pares_cercanos_rmin$suma_rmin
  ),
  length.out = 300
)


lines(
  s_grid,
  pmax(
    h0,
    c_rmin *
      s_grid
  ),
  lwd = 3
)


legend(
  "topleft",
  legend = c(
    "Hard core constante",
    "Hard core continuo con radio mínimo"
  ),
  lty = c(
    2,
    1
  ),
  lwd = c(
    2,
    3
  ),
  bty = "n"
)


# =============================================================================
# 14. RESUMEN DEL FLUJO METODOLÓGICO
# =============================================================================
#
# 1. Se reconstruyeron y visualizaron los contornos reales.
#
# 2. Para cada par se calcularon:
#
#      d_ij          = distancia centro-centro,
#      d_ij^borde    = distancia mínima entre contornos,
#      C_ij          = d_ij - d_ij^borde.
#
# 3. Se cuestionó la clasificación por cuartiles de r^eq:
#
#      - r^eq es continuo;
#      - no aparecen cuatro grupos naturales;
#      - cambiar 3/4/5 clases modifica una discretización, no descubre tipos.
#
# 4. Se estudió r^eq como marca continua:
#
#      - describe bien la geometría global;
#      - sin embargo, la frontera de
#
#            d_ij/(r_i^eq+r_j^eq)
#
#        queda condicionada por unos pocos pares extremos.
#
# 5. Se compararon varias marcas continuas usando la geometría observada:
#
#      r^eq, área, radio medio, radio máximo, radio mínimo,
#      semieje mayor y semieje menor.
#
# 6. Se distinguieron dos criterios:
#
#      - Spearman: relación geométrica global;
#      - pérdida cuantílica al 5 %: representación de la frontera inferior.
#
# 7. El radio mínimo resultó especialmente adecuado para la frontera inferior.
#
# 8. Además, la secuencia de menores cocientes
#
#      d_ij/(r_i^min+r_j^min)
#
#    fue mucho más gradual que la obtenida con r^eq.
#
# 9. Por ello se propone estudiar en el modelo Gibbs:
#
#      h(r_i^min,r_j^min)
#
#        = max{
#            h0,
#            c_min(r_i^min+r_j^min)
#          }.
#
# IMPORTANTE:
#
# - No se afirma que este sea el hard core verdadero.
# - Las regresiones cuantiles son diagnósticos geométricos; los pares no son
#   observaciones independientes.
# - El paso siguiente es implementar este candidato dentro del modelo Gibbs
#   y compararlo con un hard core constante.
# =============================================================================

pares_cercanos_rmin <- subset(
  pares,
  distancia_centros <= 80
)

plot(
  pares_cercanos_rmin$suma_rmin,
  pares_cercanos_rmin$distancia_centros,
  pch = 20,
  cex = 0.55,
  xlab = expression(
    r[i]^min + r[j]^min
  ),
  ylab = expression(
    d[ij]
  ),
  main = ""
)

abline(
  h = h0,
  lty = 2,
  lwd = 2
)

s_grid <- seq(
  min(pares_cercanos_rmin$suma_rmin),
  max(pares_cercanos_rmin$suma_rmin),
  length.out = 300
)

lines(
  s_grid,
  pmax(
    h0,
    c_rmin * s_grid
  ),
  lwd = 3
)

legend(
  x = par("usr")[2],
  y = par("usr")[3] + 0.1 * diff(par("usr")[3:4]),
  legend = c(
    "Hard core constante",
    "Hard core continuo con radio mínimo"
  ),
  lty = c(3, 1),
  lwd = c(2, 6),
  cex = 0.8,
  xjust = 1,
  yjust = 0,
  bty = "n"
)

