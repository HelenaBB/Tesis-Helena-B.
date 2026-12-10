library(plotly)
library(misc3d)

# RUTA

ruta_mascaras_D1 <-
  "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/D1_mascaras_3D"

ruta_poros <- file.path(
  ruta_mascaras_D1,
  "D1_subvolumen_poros_separados.rds"
)


# COMPROBAR ARCHIVO

if (!file.exists(ruta_poros)) {
  stop(
    "No existe D1_subvolumen_poros_separados.rds. Ejecuta primero 07_separar_poros.R."
  )
}


# CARGAR RESULTADO DEL CÓDIGO 07

resultado <- readRDS(
  ruta_poros
)


# EXTRAER INFORMACIÓN

lab_poros <- resultado$lab_poros

recons <- resultado$recons

filas <- resultado$filas

columnas <- resultado$columnas

z_um <- resultado$z_um

voxel_xy_um <- resultado$voxel_xy_um

voxel_z_um <- resultado$voxel_z_um

resumen_separacion <- resultado$resumen_separacion


# COMPROBAR DIMENSIONES

dim_esperada <- c(
  length(columnas),
  length(filas),
  length(z_um)
)

if (!all(dim(lab_poros) == dim_esperada)) {
  stop(
    paste0(
      "Las dimensiones de lab_poros no coinciden con x-y-z. ",
      "Encontrado: ",
      paste(dim(lab_poros), collapse = " x "),
      " | Esperado: ",
      paste(dim_esperada, collapse = " x ")
    )
  )
}


cat(
  "Dimensiones del volumen etiquetado:",
  paste(
    dim(lab_poros),
    collapse = " x "
  ),
  "\n"
)


# IDS DE POROS

ids_poros <- sort(
  unique(
    lab_poros[
      lab_poros > 0
    ]
  )
)

n_poros <- length(
  ids_poros
)

cat(
  "Número de poros:",
  n_poros,
  "\n"
)


# COORDENADAS FÍSICAS

# Primera dimensión = x = columnas

x_axis_um <- (
  columnas - 1
) * voxel_xy_um


# Segunda dimensión = y = filas

y_axis_um <- (
  filas - 1
) * voxel_xy_um


# Tercera dimensión = z

z_axis_um <- z_um


# VOLUMEN DE UN VÓXEL

volumen_voxel_um3 <- (
  voxel_xy_um *
    voxel_xy_um *
    voxel_z_um
)

cat(
  "Volumen de un vóxel:",
  volumen_voxel_um3,
  "µm³\n"
)


# ACUMULADORES

max_id <- max(
  ids_poros
)

n_voxeles <- numeric(
  max_id
)

suma_x <- numeric(
  max_id
)

suma_y <- numeric(
  max_id
)

suma_z <- numeric(
  max_id
)


# RECORRER EL VOLUMEN CORTE A CORTE

for (k in seq_len(dim(lab_poros)[3])) {
  
  cat(
    "\rCaracterizando corte",
    k,
    "de",
    dim(lab_poros)[3],
    "   "
  )
  
  
  corte <- lab_poros[
    ,
    ,
    k
  ]
  
  
  posiciones <- which(
    corte > 0,
    arr.ind = TRUE
  )
  
  
  if (nrow(posiciones) == 0) {
    next
  }
  
  
  etiquetas <- as.integer(
    corte[
      corte > 0
    ]
  )
  
  
  # CONTAR VÓXELES
  
  conteos <- tabulate(
    etiquetas,
    nbins = max_id
  )
  
  
  n_voxeles <- (
    n_voxeles +
      conteos
  )
  
  
  # SUMAR COORDENADAS x-y
  
  coordenadas_xy <- cbind(
    
    x =
      x_axis_um[
        posiciones[, 1]
      ],
    
    y =
      y_axis_um[
        posiciones[, 2]
      ]
  )
  
  
  sumas_xy <- rowsum(
    coordenadas_xy,
    group = etiquetas,
    reorder = FALSE
  )
  
  
  ids_presentes <- as.integer(
    rownames(
      sumas_xy
    )
  )
  
  
  suma_x[
    ids_presentes
  ] <- (
    suma_x[
      ids_presentes
    ] +
      sumas_xy[, 1]
  )
  
  
  suma_y[
    ids_presentes
  ] <- (
    suma_y[
      ids_presentes
    ] +
      sumas_xy[, 2]
  )
  
  
  # SUMAR COORDENADA z
  
  suma_z <- (
    suma_z +
      conteos *
      z_axis_um[k]
  )
}

cat("\n")


# CONSTRUIR TABLA

caracteristicas_poros <- data.frame(
  
  id_poro =
    ids_poros,
  
  n_voxeles =
    n_voxeles[
      ids_poros
    ],
  
  volumen_um3 =
    n_voxeles[
      ids_poros
    ] *
    volumen_voxel_um3,
  
  x_centroide_um =
    suma_x[
      ids_poros
    ] /
    n_voxeles[
      ids_poros
    ],
  
  y_centroide_um =
    suma_y[
      ids_poros
    ] /
    n_voxeles[
      ids_poros
    ],
  
  z_centroide_um =
    suma_z[
      ids_poros
    ] /
    n_voxeles[
      ids_poros
    ]
)


# DIÁMETRO ESFÉRICO EQUIVALENTE

caracteristicas_poros$diametro_equiv_um <- (
  2 *
    (
      3 *
        caracteristicas_poros$volumen_um3 /
        (
          4 * pi
        )
    )^(1 / 3)
)


# IDENTIFICAR POROS QUE TOCAN EL BORDE

ids_xmin <- unique(
  lab_poros[
    1,
    ,
  ]
)

ids_xmax <- unique(
  lab_poros[
    dim(lab_poros)[1],
    ,
  ]
)

ids_ymin <- unique(
  lab_poros[
    ,
    1,
  ]
)

ids_ymax <- unique(
  lab_poros[
    ,
    dim(lab_poros)[2],
  ]
)

ids_zmin <- unique(
  lab_poros[
    ,
    ,
    1
  ]
)

ids_zmax <- unique(
  lab_poros[
    ,
    ,
    dim(lab_poros)[3]
  ]
)


ids_xmin <- ids_xmin[
  ids_xmin > 0
]

ids_xmax <- ids_xmax[
  ids_xmax > 0
]

ids_ymin <- ids_ymin[
  ids_ymin > 0
]

ids_ymax <- ids_ymax[
  ids_ymax > 0
]

ids_zmin <- ids_zmin[
  ids_zmin > 0
]

ids_zmax <- ids_zmax[
  ids_zmax > 0
]


caracteristicas_poros$toca_xmin <-
  caracteristicas_poros$id_poro %in%
  ids_xmin

caracteristicas_poros$toca_xmax <-
  caracteristicas_poros$id_poro %in%
  ids_xmax

caracteristicas_poros$toca_ymin <-
  caracteristicas_poros$id_poro %in%
  ids_ymin

caracteristicas_poros$toca_ymax <-
  caracteristicas_poros$id_poro %in%
  ids_ymax

caracteristicas_poros$toca_zmin <-
  caracteristicas_poros$id_poro %in%
  ids_zmin

caracteristicas_poros$toca_zmax <-
  caracteristicas_poros$id_poro %in%
  ids_zmax


caracteristicas_poros$toca_borde <- (
  caracteristicas_poros$toca_xmin |
    caracteristicas_poros$toca_xmax |
    caracteristicas_poros$toca_ymin |
    caracteristicas_poros$toca_ymax |
    caracteristicas_poros$toca_zmin |
    caracteristicas_poros$toca_zmax
)


# RELACIONAR CADA PORO CON SU COMPONENTE ORIGINAL

mapa_componentes <- data.frame(
  id_poro = integer(),
  id_componente = integer(),
  n_poros_componente = integer()
)


for (i in seq_len(nrow(resumen_separacion))) {
  
  ids_i <- seq(
    resumen_separacion$primer_id_poro[i],
    resumen_separacion$ultimo_id_poro[i]
  )
  
  
  mapa_componentes <- rbind(
    mapa_componentes,
    data.frame(
      
      id_poro =
        ids_i,
      
      id_componente =
        resumen_separacion$id_componente[i],
      
      n_poros_componente =
        resumen_separacion$n_poros[i]
    )
  )
}


caracteristicas_poros <- merge(
  caracteristicas_poros,
  mapa_componentes,
  by = "id_poro",
  all.x = TRUE,
  sort = FALSE
)


caracteristicas_poros <- caracteristicas_poros[
  order(
    caracteristicas_poros$id_poro
  ),
]

rownames(
  caracteristicas_poros
) <- NULL


# COMPROBAR SI EL CENTROIDE CAE DENTRO DEL PORO

caracteristicas_poros$centroide_dentro <-
  FALSE


for (i in seq_len(nrow(caracteristicas_poros))) {
  
  id <- caracteristicas_poros$id_poro[i]
  
  
  cx <- caracteristicas_poros$x_centroide_um[i]
  
  cy <- caracteristicas_poros$y_centroide_um[i]
  
  cz <- caracteristicas_poros$z_centroide_um[i]
  
  
  # Índice del vóxel más cercano al centroide
  
  ix <- which.min(
    abs(
      x_axis_um - cx
    )
  )
  
  iy <- which.min(
    abs(
      y_axis_um - cy
    )
  )
  
  iz <- which.min(
    abs(
      z_axis_um - cz
    )
  )
  
  
  caracteristicas_poros$centroide_dentro[i] <- (
    lab_poros[
      ix,
      iy,
      iz
    ] == id
  )
}


# VALIDACIONES

cat(
  "\nNúmero total de poros:",
  nrow(caracteristicas_poros),
  "\n"
)


cat(
  "Vóxeles según lab_poros:",
  sum(lab_poros > 0),
  "\n"
)


cat(
  "Vóxeles según tabla:",
  sum(caracteristicas_poros$n_voxeles),
  "\n"
)


voxeles_conservados <- (
  sum(lab_poros > 0) ==
    sum(
      caracteristicas_poros$n_voxeles
    )
)


cat(
  "Conteo de vóxeles conservado:",
  voxeles_conservados,
  "\n"
)


if (!voxeles_conservados) {
  stop(
    "El conteo de vóxeles no coincide."
  )
}


cat(
  "\nCentroides dentro/fuera:\n"
)

print(
  table(
    caracteristicas_poros$centroide_dentro
  )
)


cat(
  "\nPoros que tocan borde:\n"
)

print(
  table(
    caracteristicas_poros$toca_borde
  )
)


# RESUMEN

print(
  head(
    caracteristicas_poros,
    20
  )
)


summary(
  caracteristicas_poros$volumen_um3
)


summary(
  caracteristicas_poros$diametro_equiv_um
)


# EXTRAER UN PORO INDIVIDUAL

extraer_poro <- function(
    id
) {
  
  if (!(id %in% ids_poros)) {
    stop(
      "Ese ID de poro no existe."
    )
  }
  
  
  coords <- which(
    lab_poros == id,
    arr.ind = TRUE
  )
  
  
  xmin <- min(
    coords[, 1]
  )
  
  xmax <- max(
    coords[, 1]
  )
  
  ymin <- min(
    coords[, 2]
  )
  
  ymax <- max(
    coords[, 2]
  )
  
  zmin <- min(
    coords[, 3]
  )
  
  zmax <- max(
    coords[, 3]
  )
  
  
  mascara_local <- (
    lab_poros[
      xmin:xmax,
      ymin:ymax,
      zmin:zmax,
      drop = FALSE
    ] == id
  )
  
  
  return(
    list(
      
      id = id,
      
      mascara =
        mascara_local,
      
      coords =
        coords,
      
      xmin = xmin,
      xmax = xmax,
      
      ymin = ymin,
      ymax = ymax,
      
      zmin = zmin,
      zmax = zmax,
      
      n_voxeles =
        nrow(coords)
    )
  )
}


# CONSTRUIR SUPERFICIE 3D DE UN PORO

superficie_poro <- function(
    id
) {
  
  info <- extraer_poro(
    id
  )
  
  
  poro <- info$mascara
  
  
  d <- dim(
    poro
  )
  
  
  # Padding para cerrar completamente la superficie
  
  poro_pad <- array(
    FALSE,
    dim = d + 2
  )
  
  
  poro_pad[
    2:(d[1] + 1),
    2:(d[2] + 1),
    2:(d[3] + 1)
  ] <- poro
  
  
  # Coordenadas físicas
  
  x_original <- x_axis_um[
    info$xmin:info$xmax
  ]
  
  y_original <- y_axis_um[
    info$ymin:info$ymax
  ]
  
  z_original <- z_axis_um[
    info$zmin:info$zmax
  ]
  
  
  # Padding físico
  
  x_local <- c(
    x_original[1] -
      voxel_xy_um,
    x_original,
    x_original[
      length(x_original)
    ] +
      voxel_xy_um
  )
  
  
  y_local <- c(
    y_original[1] -
      voxel_xy_um,
    y_original,
    y_original[
      length(y_original)
    ] +
      voxel_xy_um
  )
  
  
  z_local <- c(
    z_original[1] -
      voxel_z_um,
    z_original,
    z_original[
      length(z_original)
    ] +
      voxel_z_um
  )
  
  
  tri <- misc3d::computeContour3d(
    vol = poro_pad * 1,
    maxvol = 1,
    level = 0.5,
    x = x_local,
    y = y_local,
    z = z_local
  )
  
  
  return(
    tri
  )
}


# VISUALIZAR UN PORO Y SU CENTROIDE

ver_poro <- function(
    id,
    color = "#BD6C99"
) {
  
  if (!(id %in% ids_poros)) {
    stop(
      "Ese ID de poro no existe."
    )
  }
  
  
  tri <- superficie_poro(
    id
  )
  
  
  if (
    is.null(tri) ||
    nrow(tri) == 0
  ) {
    
    stop(
      "No se pudo construir la superficie."
    )
  }
  
  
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
  
  
  # Información del poro
  
  centro <- caracteristicas_poros[
    caracteristicas_poros$id_poro == id,
    ,
    drop = FALSE
  ]
  
  
  # Superficie
  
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
      c(
        0,
        color
      ),
      c(
        1,
        color
      )
    ),
    
    showscale = FALSE,
    
    opacity = 0.85,
    
    flatshading = FALSE,
    
    hoverinfo = "skip",
    
    name = "Poro"
  )
  
  
  # Centroide
  
  fig <- plotly::add_trace(
    
    fig,
    
    type = "scatter3d",
    
    mode = "markers",
    
    x =
      centro$x_centroide_um,
    
    y =
      centro$y_centroide_um,
    
    z =
      centro$z_centroide_um,
    
    marker = list(
      size = 7,
      color = "black"
    ),
    
    name = "Centroide",
    
    inherit = FALSE
  )
  
  
  # Formato
  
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
      "Poro ",
      id,
      " | V = ",
      round(
        centro$volumen_um3,
        1
      ),
      " µm³",
      " | centroide dentro = ",
      centro$centroide_dentro
    )
  )
  
  
  return(
    fig
  )
}


# GUARDAR RESULTADOS

resultado_caracterizacion_D1 <- list(
  
  caracteristicas =
    caracteristicas_poros,
  
  recons =
    recons,
  
  filas =
    filas,
  
  columnas =
    columnas,
  
  z_um =
    z_um,
  
  voxel_xy_um =
    voxel_xy_um,
  
  voxel_z_um =
    voxel_z_um
)


ruta_caracterizacion <- file.path(
  ruta_mascaras_D1,
  "D1_subvolumen_caracteristicas_poros.rds"
)


saveRDS(
  resultado_caracterizacion_D1,
  ruta_caracterizacion
)


# GUARDAR TAMBIÉN TABLA CSV

ruta_csv <- file.path(
  ruta_mascaras_D1,
  "D1_subvolumen_caracteristicas_poros.csv"
)


write.csv(
  caracteristicas_poros,
  ruta_csv,
  row.names = FALSE
)


cat(
  "\nCaracterización guardada en:\n",
  ruta_caracterizacion,
  "\n"
)

cat(
  "\nTabla guardada en:\n",
  ruta_csv,
  "\n"
)


ver_poro(32)



cat(
  "Centroides dentro en poros completos:\n"
)

print(
  table(
    poros_completos$centroide_dentro
  )
)


# INDICAR SI EL PORO ESTÁ TRUNCADO POR EL SUBVOLUMEN

caracteristicas_poros$truncado_subvolumen <- (
  caracteristicas_poros$toca_borde
)


# TODOS LOS POROS DETECTADOS

caracteristicas_poros


# POROS COMPLETOS DENTRO DEL SUBVOLUMEN

poros_completos <- caracteristicas_poros[
  !caracteristicas_poros$truncado_subvolumen,
  ,
  drop = FALSE
]


cat(
  "\nPoros completos dentro del subvolumen:",
  nrow(poros_completos),
  "\n"
)

