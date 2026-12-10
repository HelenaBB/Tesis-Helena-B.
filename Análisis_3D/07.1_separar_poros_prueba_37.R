library(imager)
library(plotly)
library(misc3d)


# RUTA

ruta_mascaras_D1 <-
  "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/D1_mascaras_3D"


# SUBVOLUMEN DE PRUEBA

recons_test <- 380:443

filas <- 350:699
columnas <- 350:699

voxel_xy_um <- 7.69

id_objetivo <- 37


# PARÁMETROS PARA DETECTAR CUERPOS DE PORO

sigma_dist <- 1.5

ventana_max <- 21

radio_min_px <- 3

separacion_min_px <- 24

margen_z_semillas <- 4


# ARCHIVOS

archivos_test <- file.path(
  ruta_mascaras_D1,
  sprintf(
    "D1_recon%04d.rds",
    recons_test
  )
)

if (!all(file.exists(archivos_test))) {
  stop("Faltan máscaras en el rango seleccionado.")
}


# CREAR SUBVOLUMEN

nx <- length(columnas)
ny <- length(filas)
nz <- length(recons_test)

volumen_test <- array(
  FALSE,
  dim = c(
    ny,
    nx,
    nz
  )
)

z_test_um <- numeric(
  nz
)


# LEER MÁSCARAS

for (j in seq_along(recons_test)) {
  
  recon_j <- recons_test[j]
  
  cat(
    "\rLeyendo recon",
    recon_j,
    "-",
    j,
    "de",
    nz,
    "   "
  )
  
  objeto_j <- readRDS(
    archivos_test[j]
  )
  
  volumen_test[, , j] <- (
    objeto_j$poros[
      filas,
      columnas
    ] != as.raw(0)
  )
  
  z_test_um[j] <- objeto_j$z_um
}


# PASAR A x-y-z

volumen_xyz <- aperm(
  volumen_test,
  c(2, 1, 3)
)


# COMPONENTES CONEXAS

lab_cimg <- imager::label(
  imager::as.cimg(
    volumen_xyz * 1
  ),
  high_connectivity = FALSE
)

lab <- array(
  as.numeric(lab_cimg),
  dim = dim(lab_cimg)
)

lab <- lab[, , , 1]

lab[
  !volumen_xyz
] <- 0


# COMPROBAR COMPONENTE

if (!(id_objetivo %in% lab)) {
  stop("El ID objetivo no existe en este volumen.")
}

cat(
  "Componente seleccionada:",
  id_objetivo,
  "\n"
)


# EXTRAER COMPONENTE 37

coords <- which(
  lab == id_objetivo,
  arr.ind = TRUE
)

xmin <- min(coords[, 1])
xmax <- max(coords[, 1])

ymin <- min(coords[, 2])
ymax <- max(coords[, 2])

zmin <- min(coords[, 3])
zmax <- max(coords[, 3])

componente <- (
  lab[
    xmin:xmax,
    ymin:ymax,
    zmin:zmax,
    drop = FALSE
  ] == id_objetivo
)

cat(
  "Vóxeles de la componente:",
  sum(componente),
  "\n"
)

cat(
  "Dimensiones locales:",
  paste(
    dim(componente),
    collapse = " x "
  ),
  "\n"
)


# PADDING

d <- dim(
  componente
)

componente_pad <- array(
  FALSE,
  dim = d + 2
)

componente_pad[
  2:(d[1] + 1),
  2:(d[2] + 1),
  2:(d[3] + 1)
] <- componente


# TRANSFORMADA DE DISTANCIA 3D

distancia_cimg <- imager::distance_transform(
  imager::as.cimg(
    componente_pad * 1
  ),
  value = 0,
  metric = 2
)


# SUAVIZAR MAPA DE DISTANCIA

distancia_suave_cimg <- imager::isoblur(
  distancia_cimg,
  sigma = sigma_dist
)


# MÁXIMO LOCAL

maximo_cimg <- imager::dilate_rect(
  distancia_suave_cimg,
  sx = ventana_max,
  sy = ventana_max,
  sz = ventana_max
)


# PASAR A ARRAYS

distancia <- array(
  as.numeric(distancia_cimg),
  dim = dim(distancia_cimg)
)

distancia <- distancia[, , , 1]


distancia_suave <- array(
  as.numeric(distancia_suave_cimg),
  dim = dim(distancia_suave_cimg)
)

distancia_suave <- distancia_suave[, , , 1]


maximo_local <- array(
  as.numeric(maximo_cimg),
  dim = dim(maximo_cimg)
)

maximo_local <- maximo_local[, , , 1]


# MÁXIMOS CANDIDATOS

tol <- 1e-10

candidatos <- (
  componente_pad &
    distancia_suave >=
    maximo_local - tol &
    distancia >=
    radio_min_px
)


# EVITAR EXTREMOS ARTIFICIALES EN z

if (
  dim(candidatos)[3] >
  2 * margen_z_semillas
) {
  
  candidatos[
    ,
    ,
    1:margen_z_semillas
  ] <- FALSE
  
  candidatos[
    ,
    ,
    (
      dim(candidatos)[3] -
        margen_z_semillas + 1
    ):
      dim(candidatos)[3]
  ] <- FALSE
}


# AGRUPAR MESETAS DE MÁXIMOS

lab_max_cimg <- imager::label(
  imager::as.cimg(
    candidatos * 1
  ),
  high_connectivity = TRUE
)

lab_max <- array(
  as.numeric(lab_max_cimg),
  dim = dim(lab_max_cimg)
)

lab_max <- lab_max[, , , 1]


ids_max <- sort(
  unique(
    lab_max[
      lab_max > 0
    ]
  )
)


# ELEGIR UN VOXEL POR MÁXIMO

picos <- data.frame(
  x = integer(),
  y = integer(),
  z = integer(),
  distancia = numeric()
)

for (id in ids_max) {
  
  mascara_id <- (
    lab_max == id
  )
  
  coords_id <- which(
    mascara_id,
    arr.ind = TRUE
  )
  
  valores <- distancia[
    mascara_id
  ]
  
  elegido <- coords_id[
    which.max(valores),
    ,
    drop = FALSE
  ]
  
  picos <- rbind(
    picos,
    data.frame(
      x = elegido[1, 1],
      y = elegido[1, 2],
      z = elegido[1, 3],
      distancia = max(valores)
    )
  )
}


# ORDENAR DE MAYOR A MENOR

picos <- picos[
  order(
    picos$distancia,
    decreasing = TRUE
  ),
]

rownames(
  picos
) <- NULL


# ELIMINAR MÁXIMOS MUY CERCANOS

escala_z <- median(
  diff(z_test_um)
) / voxel_xy_um

aceptados <- integer()

for (i in seq_len(nrow(picos))) {
  
  if (length(aceptados) == 0) {
    
    aceptados <- i
    
  } else {
    
    dx <- (
      picos$x[i] -
        picos$x[aceptados]
    )
    
    dy <- (
      picos$y[i] -
        picos$y[aceptados]
    )
    
    dz <- (
      picos$z[i] -
        picos$z[aceptados]
    ) * escala_z
    
    distancias <- sqrt(
      dx^2 +
        dy^2 +
        dz^2
    )
    
    if (
      all(
        distancias >=
        separacion_min_px
      )
    ) {
      
      aceptados <- c(
        aceptados,
        i
      )
    }
  }
}


picos_finales <- picos[
  aceptados,
  ,
  drop = FALSE
]


cat(
  "Máximos iniciales:",
  nrow(picos),
  "\n"
)

cat(
  "Marcadores finales:",
  nrow(picos_finales),
  "\n"
)

print(
  picos_finales
)


# COORDENADAS FÍSICAS DE LA COMPONENTE

x_original <- (
  columnas[
    xmin:xmax
  ] - 1
) * voxel_xy_um

y_original <- (
  filas[
    ymin:ymax
  ] - 1
) * voxel_xy_um

z_original <- z_test_um[
  zmin:zmax
]

dz_um <- median(
  diff(
    z_test_um
  )
)


# COORDENADAS CON PADDING

x_local <- c(
  x_original[1] - voxel_xy_um,
  x_original,
  x_original[length(x_original)] + voxel_xy_um
)

y_local <- c(
  y_original[1] - voxel_xy_um,
  y_original,
  y_original[length(y_original)] + voxel_xy_um
)

z_local <- c(
  z_original[1] - dz_um,
  z_original,
  z_original[length(z_original)] + dz_um
)


# SUPERFICIE 3D

tri <- misc3d::computeContour3d(
  vol = componente_pad * 1,
  maxvol = 1,
  level = 0.5,
  x = x_local,
  y = y_local,
  z = z_local
)

n_vertices <- nrow(
  tri
)

n_tri <- floor(
  n_vertices / 3
)

ii <- seq(
  0,
  by = 3,
  length.out = n_tri
)

jj <- ii + 1
kk <- ii + 2


# COORDENADAS FÍSICAS DE LOS MARCADORES

x_picos_um <- x_local[
  picos_finales$x
]

y_picos_um <- y_local[
  picos_finales$y
]

z_picos_um <- z_local[
  picos_finales$z
]


# GRAFICAR COMPONENTE

fig <- plotly::plot_ly(
  type = "mesh3d",
  x = tri[, 1],
  y = tri[, 2],
  z = tri[, 3],
  i = ii,
  j = jj,
  k = kk,
  intensity = rep(
    1,
    n_vertices
  ),
  colorscale = list(
    c(0, "#BD6C99"),
    c(1, "#BD6C99")
  ),
  showscale = FALSE,
  opacity = 0.65,
  hoverinfo = "skip",
  name = "Componente"
)


# AGREGAR MARCADORES

fig <- plotly::add_trace(
  fig,
  type = "scatter3d",
  mode = "markers",
  x = x_picos_um,
  y = y_picos_um,
  z = z_picos_um,
  marker = list(
    size = 6,
    color = "black"
  ),
  name = "Marcadores",
  inherit = FALSE
)


# FORMATO

fig <- plotly::layout(
  fig,
  scene = list(
    xaxis = list(
      title = "X (µm)"
    ),
    yaxis = list(
      title = "Y (µm)"
    ),
    zaxis = list(
      title = "Z (µm)"
    ),
    aspectmode = "data"
  ),
  title = paste0(
    "Componente ",
    id_objetivo,
    " - marcadores de cuerpos"
  )
)

fig




# WATERSHED 3D PARA SEPARAR LOS POROS


# CREAR IMAGEN DE MARCADORES

marcadores <- array(
  0L,
  dim = dim(componente_pad)
)

for (i in seq_len(nrow(picos_finales))) {
  
  marcadores[
    picos_finales$x[i],
    picos_finales$y[i],
    picos_finales$z[i]
  ] <- i
}


# COMPROBAR MARCADORES

cat(
  "Número de marcadores:",
  max(marcadores),
  "\n"
)


# PASAR MARCADORES A CIMG

marcadores_cimg <- imager::as.cimg(
  marcadores
)


# MAPA DE PRIORIDAD

prioridad <- distancia_suave

prioridad[
  !componente_pad
] <- 0

prioridad_cimg <- imager::as.cimg(
  prioridad
)


# WATERSHED 3D

ws_cimg <- imager::watershed(
  marcadores_cimg,
  prioridad_cimg,
  fill_lines = TRUE
)


# PASAR RESULTADO A ARRAY

poros_separados <- array(
  as.numeric(ws_cimg),
  dim = dim(ws_cimg)
)

poros_separados <-
  poros_separados[, , , 1]


# CONSERVAR SOLO LA COMPONENTE ORIGINAL

poros_separados[
  !componente_pad
] <- 0


# IDS DE LOS POROS RESULTANTES

ids_poros <- sort(
  unique(
    poros_separados[
      poros_separados > 0
    ]
  )
)

cat(
  "Poros separados:",
  length(ids_poros),
  "\n"
)


# COMPROBAR QUE NO PERDEMOS VOXELES

reconstruccion_correcta <- all(
  (poros_separados > 0) ==
    componente_pad
)

cat(
  "La unión reconstruye la componente original:",
  reconstruccion_correcta,
  "\n"
)


# VOXELES SIN ASIGNAR

voxeles_sin_asignar <- sum(
  componente_pad &
    poros_separados == 0
)

cat(
  "Vóxeles sin asignar:",
  voxeles_sin_asignar,
  "\n"
)


# TAMAÑO DE CADA PORO

conteos_poros <- tabulate(
  as.integer(
    poros_separados[
      poros_separados > 0
    ]
  )
)

tabla_poros_separados <- data.frame(
  id = ids_poros,
  n_voxeles = conteos_poros[ids_poros]
)

tabla_poros_separados <- tabla_poros_separados[
  order(
    tabla_poros_separados$n_voxeles,
    decreasing = TRUE
  ),
]

rownames(
  tabla_poros_separados
) <- NULL

print(
  tabla_poros_separados
)


# COLORES

n_poros <- length(
  ids_poros
)

colores_poros <- grDevices::hcl.colors(
  n_poros,
  palette = "Dark 3"
)


# FIGURA VACÍA

fig_sep <- plotly::plot_ly()


# GRAFICAR CADA PORO

for (q in seq_along(ids_poros)) {
  
  id <- ids_poros[q]
  
  coords_i <- which(
    poros_separados == id,
    arr.ind = TRUE
  )
  
  
  # CAJA DEL PORO
  
  xmin_i <- min(coords_i[, 1])
  xmax_i <- max(coords_i[, 1])
  
  ymin_i <- min(coords_i[, 2])
  ymax_i <- max(coords_i[, 2])
  
  zmin_i <- min(coords_i[, 3])
  zmax_i <- max(coords_i[, 3])
  
  
  # MÁSCARA LOCAL
  
  poro_i <- (
    poros_separados[
      xmin_i:xmax_i,
      ymin_i:ymax_i,
      zmin_i:zmax_i,
      drop = FALSE
    ] == id
  )
  
  
  # PADDING
  
  d_i <- dim(
    poro_i
  )
  
  poro_i_pad <- array(
    FALSE,
    dim = d_i + 2
  )
  
  poro_i_pad[
    2:(d_i[1] + 1),
    2:(d_i[2] + 1),
    2:(d_i[3] + 1)
  ] <- poro_i
  
  
  # COORDENADAS FÍSICAS
  
  x_i <- x_local[
    xmin_i:xmax_i
  ]
  
  y_i <- y_local[
    ymin_i:ymax_i
  ]
  
  z_i <- z_local[
    zmin_i:zmax_i
  ]
  
  
  x_i_pad <- c(
    x_i[1] - voxel_xy_um,
    x_i,
    x_i[length(x_i)] + voxel_xy_um
  )
  
  y_i_pad <- c(
    y_i[1] - voxel_xy_um,
    y_i,
    y_i[length(y_i)] + voxel_xy_um
  )
  
  z_i_pad <- c(
    z_i[1] - dz_um,
    z_i,
    z_i[length(z_i)] + dz_um
  )
  
  
  # SUPERFICIE
  
  tri_i <- misc3d::computeContour3d(
    vol = poro_i_pad * 1,
    maxvol = 1,
    level = 0.5,
    x = x_i_pad,
    y = y_i_pad,
    z = z_i_pad
  )
  
  
  n_vertices_i <- nrow(
    tri_i
  )
  
  n_tri_i <- floor(
    n_vertices_i / 3
  )
  
  ii_i <- seq(
    0,
    by = 3,
    length.out = n_tri_i
  )
  
  jj_i <- ii_i + 1
  kk_i <- ii_i + 2
  
  
  # AGREGAR PORO
  
  fig_sep <- plotly::add_trace(
    fig_sep,
    type = "mesh3d",
    x = tri_i[, 1],
    y = tri_i[, 2],
    z = tri_i[, 3],
    i = ii_i,
    j = jj_i,
    k = kk_i,
    intensity = rep(
      1,
      n_vertices_i
    ),
    colorscale = list(
      c(0, colores_poros[q]),
      c(1, colores_poros[q])
    ),
    showscale = FALSE,
    opacity = 0.9,
    flatshading = FALSE,
    hoverinfo = "skip",
    name = paste0(
      "Poro ",
      id
    ),
    inherit = FALSE
  )
}


# MARCADORES

fig_sep <- plotly::add_trace(
  fig_sep,
  type = "scatter3d",
  mode = "markers",
  x = x_picos_um,
  y = y_picos_um,
  z = z_picos_um,
  marker = list(
    size = 5,
    color = "black"
  ),
  name = "Marcadores",
  inherit = FALSE
)


# FORMATO

fig_sep <- plotly::layout(
  fig_sep,
  
  scene = list(
    
    xaxis = list(
      title = "X (µm)"
    ),
    
    yaxis = list(
      title = "Y (µm)"
    ),
    
    zaxis = list(
      title = "Z (µm)"
    ),
    
    aspectmode = "data"
  ),
  
  title = paste0(
    "Componente ",
    id_objetivo,
    " separada en ",
    length(ids_poros),
    " poros"
  )
)


# MOSTRAR

fig_sep

