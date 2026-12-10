library(plotly)
library(misc3d)


# RUTA DE LAS MÁSCARAS

ruta_mascaras_D1 <-
  "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/D1_mascaras_3D"


# PARÁMETROS

recon_inicio <- 69
recon_fin <- 910

voxel_xy_um <- 7.69

# Reducción SOLO para visualización
paso_xy <-15
paso_z <- 10

# Color de los poros
color_poros <- "#BD6C99"


# COMPROBAR QUE ESTÁN LAS 842 MÁSCARAS

archivos_D1 <- list.files(
  ruta_mascaras_D1,
  pattern = "^D1_recon[0-9]+\\.rds$",
  full.names = TRUE
)

cat(
  "Número de máscaras encontradas:",
  length(archivos_D1),
  "\n"
)

if (length(archivos_D1) != 842) {
  warning("No se encontraron exactamente 842 máscaras.")
}


# CORTES QUE SE USARÁN PARA LA VISUALIZACIÓN

recons_vis <- seq(
  recon_inicio,
  recon_fin,
  by = paso_z
)

cat(
  "Número de cortes usados para visualizar:",
  length(recons_vis),
  "\n"
)


# LEER PRIMER CORTE

archivo_primero <- file.path(
  ruta_mascaras_D1,
  sprintf(
    "D1_recon%04d.rds",
    recons_vis[1]
  )
)

if (!file.exists(archivo_primero)) {
  stop("No se encontró el primer archivo.")
}

objeto_primero <- readRDS(
  archivo_primero
)

nr <- nrow(
  objeto_primero$poros
)

nc <- ncol(
  objeto_primero$poros
)

cat(
  "Dimensiones originales:",
  nr,
  "x",
  nc,
  "\n"
)


# ÍNDICES REDUCIDOS SOLO PARA VISUALIZAR

filas_vis <- seq(
  1,
  nr,
  by = paso_xy
)

columnas_vis <- seq(
  1,
  nc,
  by = paso_xy
)


# CREAR VOLUMEN 3D REDUCIDO

volumen_D1_vis <- array(
  FALSE,
  dim = c(
    length(filas_vis),
    length(columnas_vis),
    length(recons_vis)
  )
)

z_D1_vis <- numeric(
  length(recons_vis)
)


# APILAR LOS CORTES

for (j in seq_along(recons_vis)) {
  
  recon_j <- recons_vis[j]
  
  cat(
    "\rProcesando recon",
    recon_j,
    "-",
    j,
    "de",
    length(recons_vis),
    "   "
  )
  
  archivo_j <- file.path(
    ruta_mascaras_D1,
    sprintf(
      "D1_recon%04d.rds",
      recon_j
    )
  )
  
  if (!file.exists(archivo_j)) {
    
    stop(
      paste0(
        "No existe el archivo de recon",
        recon_j
      )
    )
  }
  
  objeto_j <- readRDS(
    archivo_j
  )
  
  volumen_D1_vis[, , j] <- (
    objeto_j$poros[
      filas_vis,
      columnas_vis
    ] != as.raw(0)
  )
  
  z_D1_vis[j] <- objeto_j$z_um
}

cat("\n")


# COMPROBAR VOLUMEN

cat(
  "Dimensiones del volumen para visualizar:",
  paste(
    dim(volumen_D1_vis),
    collapse = " x "
  ),
  "\n"
)


# PASAR DE fila-columna-z A x-y-z

volumen_D1_xyz <- aperm(
  volumen_D1_vis,
  c(2, 1, 3)
)


# COORDENADAS FÍSICAS EN MICRÓMETROS

x_D1_vis <- (
  columnas_vis - 1
) * voxel_xy_um

y_D1_vis <- (
  filas_vis - 1
) * voxel_xy_um


# COMPROBAR RANGOS FÍSICOS

cat(
  "X:",
  range(x_D1_vis),
  "um\n"
)

cat(
  "Y:",
  range(y_D1_vis),
  "um\n"
)

cat(
  "Z:",
  range(z_D1_vis),
  "um\n"
)


# CONSTRUIR SUPERFICIE 3D

cat(
  "Construyendo superficie 3D...\n"
)

triangulos_D1 <- misc3d::computeContour3d(
  vol = volumen_D1_xyz * 1,
  maxvol = 1,
  level = 0.5,
  x = x_D1_vis,
  y = y_D1_vis,
  z = z_D1_vis
)


# COMPROBAR MALLA

cat(
  "Número de vértices:",
  nrow(triangulos_D1),
  "\n"
)


# ÍNDICES DE LOS TRIÁNGULOS

n_vertices_D1 <- nrow(
  triangulos_D1
)

n_triangulos_D1 <- floor(
  n_vertices_D1 / 3
)

i_D1 <- seq(
  0,
  by = 3,
  length.out = n_triangulos_D1
)

j_D1 <- i_D1 + 1

k_D1 <- i_D1 + 2

cat(
  "Número de triángulos:",
  n_triangulos_D1,
  "\n"
)


# COLOR CONSTANTE PARA LA MALLA

intensidad_D1 <- rep(
  1,
  n_vertices_D1
)

escala_color_D1 <- list(
  c(0, color_poros),
  c(1, color_poros)
)


# VISUALIZACIÓN 3D INTERACTIVA

fig_D1 <- plotly::plot_ly(
  type = "mesh3d",
  x = triangulos_D1[, 1],
  y = triangulos_D1[, 2],
  z = triangulos_D1[, 3],
  i = i_D1,
  j = j_D1,
  k = k_D1,
  intensity = intensidad_D1,
  colorscale = escala_color_D1,
  showscale = FALSE,
  opacity = 0.85,
  flatshading = FALSE,
  hoverinfo = "skip"
)


# FORMATO DEL GRÁFICO

fig_D1 <- plotly::layout(
  fig_D1,
  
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
  
  title = ""
)


# MOSTRAR PROBETA 3D

fig_D1


