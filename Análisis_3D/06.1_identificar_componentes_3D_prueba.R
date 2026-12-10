library(imager)
library(plotly)
library(misc3d)


# RUTA DE LAS MÁSCARAS

ruta_mascaras_D1 <-
  "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/D1_mascaras_3D"


# PARÁMETROS

recons_test <- 400:423

filas <- 350:699
columnas <- 350:699

voxel_xy_um <- 7.69

color_componente <- "#BD6C99"


# COMPROBAR ARCHIVOS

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


# DIMENSIONES DEL SUBVOLUMEN

nx <- length(columnas)
ny <- length(filas)
nz <- length(recons_test)

cat(
  "Subvolumen:",
  nx,
  "x",
  ny,
  "x",
  nz,
  "\n"
)


# CREAR VOLUMEN 3D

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


# LEER Y APILAR MÁSCARAS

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


# PASAR A COORDENADAS x-y-z

volumen_xyz <- aperm(
  volumen_test,
  c(2, 1, 3)
)

cat(
  "Dimensiones x-y-z:",
  paste(
    dim(volumen_xyz),
    collapse = " x "
  ),
  "\n"
)


# IDENTIFICAR COMPONENTES CONEXAS 3D

volumen_cimg <- imager::as.cimg(
  volumen_xyz * 1
)

lab_cimg <- imager::label(
  volumen_cimg,
  high_connectivity = FALSE
)


# PASAR ETIQUETAS A ARRAY

lab <- array(
  as.numeric(lab_cimg),
  dim = dim(lab_cimg)
)

lab <- lab[, , , 1]


# CONSERVAR SOLO EL ESPACIO POROSO

lab[
  !volumen_xyz
] <- 0


# COMPROBAR QUE LAS COMPONENTES RECONSTRUYEN LA MÁSCARA

reconstruccion_correcta <- all(
  (lab > 0) ==
    volumen_xyz
)

cat(
  "Reconstrucción exacta de la máscara:",
  reconstruccion_correcta,
  "\n"
)

if (!reconstruccion_correcta) {
  stop("Las etiquetas no reconstruyen correctamente la máscara.")
}


# CONTAR VOXELES POR COMPONENTE

labels_poro <- as.integer(
  lab[
    lab > 0
  ]
)

conteos <- tabulate(
  labels_poro
)

ids_componentes <- which(
  conteos > 0
)

cat(
  "Número de componentes 3D:",
  length(ids_componentes),
  "\n"
)


# ESPACIADO EN z

dz_um <- median(
  diff(
    z_test_um
  )
)

volumen_voxel_um3 <-
  voxel_xy_um^2 *
  dz_um


# IDENTIFICAR COMPONENTES QUE TOCAN EL BORDE DEL SUBVOLUMEN

ids_borde <- unique(
  c(
    lab[1, , ],
    lab[dim(lab)[1], , ],
    lab[, 1, ],
    lab[, dim(lab)[2], ],
    lab[, , 1],
    lab[, , dim(lab)[3]]
  )
)

ids_borde <- ids_borde[
  ids_borde > 0
]


# TABLA DE COMPONENTES

tabla_componentes <- data.frame(
  id = ids_componentes,
  n_voxeles = conteos[ids_componentes],
  volumen_um3 =
    conteos[ids_componentes] *
    volumen_voxel_um3,
  toca_borde =
    ids_componentes %in%
    ids_borde
)


# ORDENAR DE MAYOR A MENOR

tabla_componentes <- tabla_componentes[
  order(
    tabla_componentes$n_voxeles,
    decreasing = TRUE
  ),
]

rownames(
  tabla_componentes
) <- NULL


# MOSTRAR RESUMEN

cat(
  "\nComponentes que NO tocan el borde:",
  sum(!tabla_componentes$toca_borde),
  "\n"
)

cat(
  "Componentes que tocan el borde:",
  sum(tabla_componentes$toca_borde),
  "\n\n"
)

print(
  head(
    tabla_componentes,
    20
  )
)


# EXTRAER UNA COMPONENTE

extraer_componente <- function(
    id
) {
  
  if (!(id %in% ids_componentes)) {
    stop("Ese ID no existe.")
  }
  
  coords <- which(
    lab == id,
    arr.ind = TRUE
  )
  
  xmin <- min(coords[, 1])
  xmax <- max(coords[, 1])
  
  ymin <- min(coords[, 2])
  ymax <- max(coords[, 2])
  
  zmin <- min(coords[, 3])
  zmax <- max(coords[, 3])
  
  mascara_local <- (
    lab[
      xmin:xmax,
      ymin:ymax,
      zmin:zmax,
      drop = FALSE
    ] == id
  )
  
  return(
    list(
      id = id,
      mascara = mascara_local,
      coords = coords,
      n_voxeles = nrow(coords),
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      zmin = zmin,
      zmax = zmax,
      recon_inicio = recons_test[zmin],
      recon_fin = recons_test[zmax],
      z_inicio_um = z_test_um[zmin],
      z_fin_um = z_test_um[zmax]
    )
  )
}


# VISUALIZAR UNA COMPONENTE 3D

ver_componente <- function(
    id,
    color = "#BD6C99"
) {
  
  resultado <- extraer_componente(
    id
  )
  
  componente <- resultado$mascara
  
  d <- dim(
    componente
  )
  
  
  # PADDING PARA CERRAR LA SUPERFICIE
  
  componente_pad <- array(
    FALSE,
    dim = d + 2
  )
  
  componente_pad[
    2:(d[1] + 1),
    2:(d[2] + 1),
    2:(d[3] + 1)
  ] <- componente
  
  
  # COORDENADAS FÍSICAS
  
  x_original <- (
    columnas[
      resultado$xmin:resultado$xmax
    ] - 1
  ) * voxel_xy_um
  
  y_original <- (
    filas[
      resultado$ymin:resultado$ymax
    ] - 1
  ) * voxel_xy_um
  
  z_original <- z_test_um[
    resultado$zmin:resultado$zmax
  ]
  
  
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
  
  if (nrow(tri) == 0) {
    stop("No se pudo construir la superficie.")
  }
  
  
  # TRIÁNGULOS
  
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
  
  
  # COLOR
  
  intensidad <- rep(
    1,
    n_vertices
  )
  
  escala_color <- list(
    c(0, color),
    c(1, color)
  )
  
  
  # PLOTLY
  
  fig <- plotly::plot_ly(
    type = "mesh3d",
    x = tri[, 1],
    y = tri[, 2],
    z = tri[, 3],
    i = ii,
    j = jj,
    k = kk,
    intensity = intensidad,
    colorscale = escala_color,
    showscale = FALSE,
    opacity = 0.9,
    flatshading = FALSE,
    hoverinfo = "skip"
  )
  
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
      id,
      " | ",
      resultado$n_voxeles,
      " vóxeles"
    )
  )
  
  return(
    fig
  )
}


# VER LA COMPONENTE MÁS GRANDE

ver_componente(
  tabla_componentes$id[1],
  color = color_componente
)


# PARA VER OTRAS:
#
# ver_componente(tabla_componentes$id[2])
# ver_componente(tabla_componentes$id[3])
# ver_componente(tabla_componentes$id[4])
#
# PARA VER UN ID ESPECÍFICO:
#
# ver_componente(12)





# BORDES QUE TOCA CADA COMPONENTE

ids_xmin <- unique(
  lab[1, , ]
)

ids_xmax <- unique(
  lab[dim(lab)[1], , ]
)

ids_ymin <- unique(
  lab[, 1, ]
)

ids_ymax <- unique(
  lab[, dim(lab)[2], ]
)

ids_zmin <- unique(
  lab[, , 1]
)

ids_zmax <- unique(
  lab[, , dim(lab)[3]]
)


tabla_componentes$toca_xmin <-
  tabla_componentes$id %in% ids_xmin

tabla_componentes$toca_xmax <-
  tabla_componentes$id %in% ids_xmax

tabla_componentes$toca_ymin <-
  tabla_componentes$id %in% ids_ymin

tabla_componentes$toca_ymax <-
  tabla_componentes$id %in% ids_ymax

tabla_componentes$toca_zmin <-
  tabla_componentes$id %in% ids_zmin

tabla_componentes$toca_zmax <-
  tabla_componentes$id %in% ids_zmax



# COMPONENTE GRANDE DE REFERENCIA

id_referencia <- 12

coords_ref <- which(
  lab == id_referencia,
  arr.ind = TRUE
)

# ELEGIR UN VOXEL INTERIOR DE REFERENCIA

voxel_ref <- coords_ref[
  round(nrow(coords_ref) / 2),
  ,
  drop = FALSE
]

voxel_ref

# COORDENADAS GLOBALES DEL VOXEL DE REFERENCIA

x_global_ref <- columnas[
  voxel_ref[1, 1]
]

y_global_ref <- filas[
  voxel_ref[1, 2]
]

recon_ref <- recons_test[
  voxel_ref[1, 3]
]

cat(
  "Referencia global:\n",
  "columna =", x_global_ref, "\n",
  "fila =", y_global_ref, "\n",
  "recon =", recon_ref, "\n"
)


# NUEVO RANGO EN z

recons_ampliado <- 380:443

length(
  recons_ampliado
)

# CREAR VOLUMEN AMPLIADO

nx <- length(columnas)
ny <- length(filas)
nz_ampliado <- length(recons_ampliado)

volumen_ampliado <- array(
  FALSE,
  dim = c(
    ny,
    nx,
    nz_ampliado
  )
)

z_ampliado_um <- numeric(
  nz_ampliado
)


# LEER CORTES

for (j in seq_along(recons_ampliado)) {
  
  recon_j <- recons_ampliado[j]
  
  cat(
    "\rRecon",
    recon_j,
    "-",
    j,
    "de",
    nz_ampliado,
    "   "
  )
  
  archivo_j <- file.path(
    ruta_mascaras_D1,
    sprintf(
      "D1_recon%04d.rds",
      recon_j
    )
  )
  
  objeto_j <- readRDS(
    archivo_j
  )
  
  volumen_ampliado[, , j] <- (
    objeto_j$poros[
      filas,
      columnas
    ] != as.raw(0)
  )
  
  z_ampliado_um[j] <- objeto_j$z_um
}


# PASAR A x-y-z

volumen_ampliado_xyz <- aperm(
  volumen_ampliado,
  c(2, 1, 3)
)


# COMPONENTES CONEXAS DEL VOLUMEN AMPLIADO

lab_ampliado_cimg <- imager::label(
  imager::as.cimg(
    volumen_ampliado_xyz * 1
  ),
  high_connectivity = FALSE
)

lab_ampliado <- array(
  as.numeric(lab_ampliado_cimg),
  dim = dim(lab_ampliado_cimg)
)

lab_ampliado <- lab_ampliado[, , , 1]

lab_ampliado[
  !volumen_ampliado_xyz
] <- 0


# POSICIÓN LOCAL DEL VOXEL DE REFERENCIA

x_local_ref <- match(
  x_global_ref,
  columnas
)

y_local_ref <- match(
  y_global_ref,
  filas
)

z_local_ref <- match(
  recon_ref,
  recons_ampliado
)


# NUEVO ID DE ESA MISMA COMPONENTE

id_ampliado <- lab_ampliado[
  x_local_ref,
  y_local_ref,
  z_local_ref
]

cat(
  "Nuevo ID de la componente:",
  id_ampliado,
  "\n"
)

# VOXELES DE LA COMPONENTE AMPLIADA

coords_ampliado <- which(
  lab_ampliado == id_ampliado,
  arr.ind = TRUE
)


# COMPROBAR BORDES

toca_xmin <- any(
  coords_ampliado[, 1] == 1
)

toca_xmax <- any(
  coords_ampliado[, 1] == dim(lab_ampliado)[1]
)

toca_ymin <- any(
  coords_ampliado[, 2] == 1
)

toca_ymax <- any(
  coords_ampliado[, 2] == dim(lab_ampliado)[2]
)

toca_zmin <- any(
  coords_ampliado[, 3] == 1
)

toca_zmax <- any(
  coords_ampliado[, 3] == dim(lab_ampliado)[3]
)


data.frame(
  id = id_ampliado,
  n_voxeles = nrow(coords_ampliado),
  toca_xmin = toca_xmin,
  toca_xmax = toca_xmax,
  toca_ymin = toca_ymin,
  toca_ymax = toca_ymax,
  toca_zmin = toca_zmin,
  toca_zmax = toca_zmax
)

