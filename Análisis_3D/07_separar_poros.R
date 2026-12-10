library(imager)


# RUTA

ruta_mascaras_D1 <-
  "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/D1_mascaras_3D"


# SUBVOLUMEN DE PRUEBA

recons_test <- 380:443

filas <- 350:699
columnas <- 350:699

voxel_xy_um <- 7.69


# PARÁMETROS DE SEPARACIÓN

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


# DIMENSIONES

nx <- length(columnas)
ny <- length(filas)
nz <- length(recons_test)


# CREAR VOLUMEN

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

cat("\n")


# PASAR A x-y-z

volumen_xyz <- aperm(
  volumen_test,
  c(2, 1, 3)
)

cat(
  "Dimensiones:",
  paste(
    dim(volumen_xyz),
    collapse = " x "
  ),
  "\n"
)

# COMPONENTES CONEXAS 3D

lab_cimg <- imager::label(
  imager::as.cimg(
    volumen_xyz * 1
  ),
  high_connectivity = FALSE
)


# ETIQUETAS ORIGINALES DE IMAGER

lab_raw <- array(
  as.numeric(lab_cimg),
  dim = dim(volumen_xyz)
)


# IDENTIFICAR SOLO LAS ETIQUETAS QUE APARECEN EN LOS POROS

ids_raw_poros <- sort(
  unique(
    lab_raw[
      volumen_xyz
    ]
  )
)


# CREAR ETIQUETAS NUEVAS:
# 0 = NO PORO
# 1,2,3,... = COMPONENTES DE PORO

lab <- array(
  0L,
  dim = dim(volumen_xyz)
)

lab[
  volumen_xyz
] <- match(
  lab_raw[
    volumen_xyz
  ],
  ids_raw_poros
)


# COMPROBAR QUE LAS COMPONENTES RECONSTRUYEN LA MÁSCARA

reconstruccion_componentes <- all(
  (lab > 0) ==
    volumen_xyz
)

cat(
  "Componentes reconstruyen la máscara:",
  reconstruccion_componentes,
  "\n"
)


# COMPROBAR VOXELES

voxeles_poro_original <- sum(
  volumen_xyz
)

voxeles_poro_etiquetados <- sum(
  lab > 0
)

cat(
  "Vóxeles de poro originales:",
  voxeles_poro_original,
  "\n"
)

cat(
  "Vóxeles de poro etiquetados:",
  voxeles_poro_etiquetados,
  "\n"
)


if (!reconstruccion_componentes) {
  stop(
    "Las componentes no reconstruyen la máscara."
  )
}

# CONTAR COMPONENTES

labels_componentes <- as.integer(
  lab[
    lab > 0
  ]
)

conteos_componentes <- tabulate(
  labels_componentes
)

ids_componentes <- which(
  conteos_componentes > 0
)

cat(
  "Número de componentes conectadas:",
  length(ids_componentes),
  "\n"
)


# ESPACIADO z

dz_um <- median(
  diff(
    z_test_um
  )
)

escala_z <- dz_um / voxel_xy_um


# TABLA DE COMPONENTES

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


tabla_componentes <- data.frame(
  id = ids_componentes,
  n_voxeles = conteos_componentes[ids_componentes],
  
  toca_xmin =
    ids_componentes %in% ids_xmin,
  
  toca_xmax =
    ids_componentes %in% ids_xmax,
  
  toca_ymin =
    ids_componentes %in% ids_ymin,
  
  toca_ymax =
    ids_componentes %in% ids_ymax,
  
  toca_zmin =
    ids_componentes %in% ids_zmin,
  
  toca_zmax =
    ids_componentes %in% ids_zmax
)


tabla_componentes <- tabla_componentes[
  order(
    tabla_componentes$n_voxeles,
    decreasing = TRUE
  ),
]

rownames(
  tabla_componentes
) <- NULL


print(
  head(
    tabla_componentes,
    20
  )
)


# SEPARAR UNA COMPONENTE 3D

separar_componente_3D <- function(
    id,
    sigma_dist = 1.5,
    ventana_max = 21,
    radio_min_px = 3,
    separacion_min_px = 24,
    margen_z_semillas = 4
) {
  
  coords_global <- which(
    lab == id,
    arr.ind = TRUE
  )
  
  if (nrow(coords_global) == 0) {
    stop("La componente no existe.")
  }
  
  
  # CAJA DE LA COMPONENTE
  
  xmin <- min(
    coords_global[, 1]
  )
  
  xmax <- max(
    coords_global[, 1]
  )
  
  ymin <- min(
    coords_global[, 2]
  )
  
  ymax <- max(
    coords_global[, 2]
  )
  
  zmin <- min(
    coords_global[, 3]
  )
  
  zmax <- max(
    coords_global[, 3]
  )
  
  
  # COMPONENTE LOCAL
  
  componente <- (
    lab[
      xmin:xmax,
      ymin:ymax,
      zmin:zmax,
      drop = FALSE
    ] == id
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
  
  
  dims_local <- dim(
    componente_pad
  )
  
  
  # TRANSFORMADA DE DISTANCIA
  
  distancia_cimg <- imager::distance_transform(
    imager::as.cimg(
      componente_pad * 1
    ),
    value = 0,
    metric = 2
  )
  
  
  # SUAVIZAR DISTANCIA
  
  distancia_suave_cimg <- imager::isoblur(
    distancia_cimg,
    sigma = sigma_dist
  )
  
  
  # MÁXIMOS LOCALES
  
  maximo_cimg <- imager::dilate_rect(
    distancia_suave_cimg,
    sx = ventana_max,
    sy = ventana_max,
    sz = ventana_max
  )
  
  
  # ARRAYS 3D
  
  distancia <- array(
    as.numeric(distancia_cimg),
    dim = dims_local
  )
  
  distancia_suave <- array(
    as.numeric(distancia_suave_cimg),
    dim = dims_local
  )
  
  maximo_local <- array(
    as.numeric(maximo_cimg),
    dim = dims_local
  )
  
  
  # CANDIDATOS A MARCADORES
  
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
    zmin == 1 &&
    dims_local[3] >
    margen_z_semillas
  ) {
    
    limite <- min(
      margen_z_semillas,
      dims_local[3]
    )
    
    candidatos[
      ,
      ,
      1:limite
    ] <- FALSE
  }
  
  
  if (
    zmax == dim(lab)[3] &&
    dims_local[3] >
    margen_z_semillas
  ) {
    
    inicio <- max(
      1,
      dims_local[3] -
        margen_z_semillas + 1
    )
    
    candidatos[
      ,
      ,
      inicio:dims_local[3]
    ] <- FALSE
  }
  
  
  # ETIQUETAR MÁXIMOS
  
  lab_max_cimg <- imager::label(
    imager::as.cimg(
      candidatos * 1
    ),
    high_connectivity = TRUE
  )
  
  
  lab_max <- array(
    as.numeric(lab_max_cimg),
    dim = dims_local
  )
  
  
  ids_max <- sort(
    unique(
      lab_max[
        lab_max > 0
      ]
    )
  )
  
  
  # SIN MARCADORES = UN SOLO PORO
  
  if (length(ids_max) == 0) {
    
    poros_unico <- array(
      0L,
      dim = dims_local
    )
    
    poros_unico[
      componente_pad
    ] <- 1L
    
    
    return(
      list(
        id_componente = id,
        componente = componente_pad,
        poros = poros_unico,
        ids_poros = 1L,
        
        picos = data.frame(
          x = integer(),
          y = integer(),
          z = integer(),
          distancia = numeric()
        ),
        
        n_poros = 1L,
        reconstruccion_correcta = TRUE,
        voxeles_sin_asignar = 0L,
        
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        zmin = zmin,
        zmax = zmax
      )
    )
  }
  
  
  # UN PUNTO POR MÁXIMO
  
  picos <- data.frame(
    x = integer(),
    y = integer(),
    z = integer(),
    distancia = numeric()
  )
  
  
  for (id_max in ids_max) {
    
    mascara_max <- (
      lab_max == id_max
    )
    
    coords_max <- which(
      mascara_max,
      arr.ind = TRUE
    )
    
    valores <- distancia[
      mascara_max
    ]
    
    elegido <- coords_max[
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
  
  
  # ORDENAR PICOS
  
  picos <- picos[
    order(
      picos$distancia,
      decreasing = TRUE
    ),
    ,
    drop = FALSE
  ]
  
  rownames(
    picos
  ) <- NULL
  
  
  # ELIMINAR PICOS CERCANOS
  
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
  
  
  # UN MARCADOR = UN SOLO PORO
  
  if (nrow(picos_finales) <= 1) {
    
    poros_unico <- array(
      0L,
      dim = dims_local
    )
    
    poros_unico[
      componente_pad
    ] <- 1L
    
    
    return(
      list(
        id_componente = id,
        componente = componente_pad,
        poros = poros_unico,
        ids_poros = 1L,
        picos = picos_finales,
        n_poros = 1L,
        reconstruccion_correcta = TRUE,
        voxeles_sin_asignar = 0L,
        
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        zmin = zmin,
        zmax = zmax
      )
    )
  }
  
  
  # MARCADORES PARA WATERSHED
  
  marcadores <- array(
    0L,
    dim = dims_local
  )
  
  
  for (i in seq_len(nrow(picos_finales))) {
    
    marcadores[
      picos_finales$x[i],
      picos_finales$y[i],
      picos_finales$z[i]
    ] <- i
  }
  
  
  # MAPA DE PRIORIDAD
  
  prioridad <- distancia_suave
  
  prioridad[
    !componente_pad
  ] <- 0
  
  
  # WATERSHED
  
  ws_cimg <- imager::watershed(
    imager::as.cimg(
      marcadores
    ),
    imager::as.cimg(
      prioridad
    ),
    fill_lines = TRUE
  )
  
  
  # RESULTADO COMO ARRAY 3D
  
  poros_separados <- array(
    as.numeric(ws_cimg),
    dim = dims_local
  )
  
  
  # CONSERVAR SOLO LA COMPONENTE
  
  poros_separados[
    !componente_pad
  ] <- 0
  
  
  # IDS RESULTANTES
  
  ids_resultado <- sort(
    unique(
      poros_separados[
        poros_separados > 0
      ]
    )
  )
  
  
  # SI ALGO EXTRAÑO OCURRE, CONSERVAR UN SOLO PORO
  
  if (length(ids_resultado) == 0) {
    
    poros_unico <- array(
      0L,
      dim = dims_local
    )
    
    poros_unico[
      componente_pad
    ] <- 1L
    
    
    return(
      list(
        id_componente = id,
        componente = componente_pad,
        poros = poros_unico,
        ids_poros = 1L,
        picos = picos_finales,
        n_poros = 1L,
        reconstruccion_correcta = TRUE,
        voxeles_sin_asignar = 0L,
        
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        zmin = zmin,
        zmax = zmax
      )
    )
  }
  
  
  # VALIDACIÓN
  
  reconstruccion_correcta <- all(
    (poros_separados > 0) ==
      componente_pad
  )
  
  
  voxeles_sin_asignar <- sum(
    componente_pad &
      poros_separados == 0
  )
  
  
  # SALIDA
  
  list(
    id_componente = id,
    componente = componente_pad,
    poros = poros_separados,
    ids_poros = ids_resultado,
    picos = picos_finales,
    
    n_poros =
      length(ids_resultado),
    
    reconstruccion_correcta =
      reconstruccion_correcta,
    
    voxeles_sin_asignar =
      voxeles_sin_asignar,
    
    xmin = xmin,
    xmax = xmax,
    ymin = ymin,
    ymax = ymax,
    zmin = zmin,
    zmax = zmax
  )
}


# VALIDAR NUEVAMENTE LA COMPONENTE 37

if (37 %in% ids_componentes) {
  
  prueba_37 <- separar_componente_3D(
    id = 37
  )
  
  cat(
    "\nComponente 37:",
    prueba_37$n_poros,
    "poros\n"
  )
  
  cat(
    "Reconstrucción:",
    prueba_37$reconstruccion_correcta,
    "\n"
  )
  
  cat(
    "Vóxeles perdidos:",
    prueba_37$voxeles_sin_asignar,
    "\n\n"
  )
}


# CREAR VOLUMEN FINAL DE POROS

lab_poros_final <- array(
  0L,
  dim = dim(lab)
)


# TABLA RESUMEN

resumen_separacion <- data.frame(
  id_componente = integer(),
  n_voxeles_componente = integer(),
  n_poros = integer(),
  primer_id_poro = integer(),
  ultimo_id_poro = integer(),
  reconstruccion_correcta = logical(),
  voxeles_sin_asignar = integer()
)


# ID GLOBAL

id_global <- 0L


# SEPARAR TODAS LAS COMPONENTES

for (k in seq_along(ids_componentes)) {
  
  id_comp <- ids_componentes[k]
  
  
  cat(
    "\rComponente",
    k,
    "de",
    length(ids_componentes),
    "| ID",
    id_comp,
    "   "
  )
  
  
  resultado <- separar_componente_3D(
    id = id_comp,
    sigma_dist = sigma_dist,
    ventana_max = ventana_max,
    radio_min_px = radio_min_px,
    separacion_min_px = separacion_min_px,
    margen_z_semillas = margen_z_semillas
  )
  
  
  if (!resultado$reconstruccion_correcta) {
    
    stop(
      paste0(
        "La componente ",
        id_comp,
        " no fue reconstruida correctamente."
      )
    )
  }
  
  
  # RESULTADO LOCAL
  
  poros_locales <- resultado$poros
  
  ids_locales <- resultado$ids_poros
  
  
  # QUITAR PADDING
  
  poros_sin_pad <- poros_locales[
    2:(dim(poros_locales)[1] - 1),
    2:(dim(poros_locales)[2] - 1),
    2:(dim(poros_locales)[3] - 1),
    drop = FALSE
  ]
  
  
  # POSICIÓN EN EL VOLUMEN GLOBAL
  
  gx <- resultado$xmin:resultado$xmax
  
  gy <- resultado$ymin:resultado$ymax
  
  gz <- resultado$zmin:resultado$zmax
  
  
  # LEER BLOQUE GLOBAL UNA VEZ
  
  bloque_global <- lab_poros_final[
    gx,
    gy,
    gz,
    drop = FALSE
  ]
  
  
  primer_id <- id_global + 1L
  
  
  # ASIGNAR ID ÚNICO A CADA PORO
  
  for (id_local in ids_locales) {
    
    id_global <- id_global + 1L
    
    mascara_local <- (
      poros_sin_pad == id_local
    )
    
    bloque_global[
      mascara_local
    ] <- id_global
  }
  
  
  # DEVOLVER BLOQUE AL VOLUMEN
  
  lab_poros_final[
    gx,
    gy,
    gz
  ] <- bloque_global
  
  
  ultimo_id <- id_global
  
  
  # GUARDAR RESUMEN
  
  resumen_separacion <- rbind(
    resumen_separacion,
    data.frame(
      id_componente =
        id_comp,
      
      n_voxeles_componente =
        conteos_componentes[
          id_comp
        ],
      
      n_poros =
        resultado$n_poros,
      
      primer_id_poro =
        primer_id,
      
      ultimo_id_poro =
        ultimo_id,
      
      reconstruccion_correcta =
        resultado$reconstruccion_correcta,
      
      voxeles_sin_asignar =
        resultado$voxeles_sin_asignar
    )
  )
}



# VALIDACIÓN FINAL

reconstruccion_final_correcta <- all(
  (lab_poros_final > 0) ==
    volumen_xyz
)


voxeles_perdidos <- sum(
  volumen_xyz &
    lab_poros_final == 0
)


voxeles_extra <- sum(
  !volumen_xyz &
    lab_poros_final > 0
)


ids_poros_finales <- sort(
  unique(
    lab_poros_final[
      lab_poros_final > 0
    ]
  )
)


# RESULTADOS


cat(
  "RESULTADOS FINALES DEL SUBVOLUMEN\n"
)



cat(
  "Componentes originales:",
  length(ids_componentes),
  "\n"
)

cat(
  "Poros individuales:",
  length(ids_poros_finales),
  "\n"
)

cat(
  "Reconstrucción exacta:",
  reconstruccion_final_correcta,
  "\n"
)

cat(
  "Vóxeles perdidos:",
  voxeles_perdidos,
  "\n"
)

cat(
  "Vóxeles extra:",
  voxeles_extra,
  "\n\n"
)


# DISTRIBUCIÓN DE SEPARACIONES

print(
  table(
    resumen_separacion$n_poros
  )
)


# COMPONENTES QUE FUERON DIVIDIDAS

componentes_divididas <- resumen_separacion[
  resumen_separacion$n_poros > 1,
]

cat(
  "\nComponentes divididas:",
  nrow(componentes_divididas),
  "\n"
)

print(
  componentes_divididas
)


# COMPROBACIÓN OBLIGATORIA

if (
  !reconstruccion_final_correcta ||
  voxeles_perdidos != 0 ||
  voxeles_extra != 0
) {
  
  stop(
    "La separación final no conserva exactamente la máscara original."
  )
}


# GUARDAR RESULTADO DEL SUBVOLUMEN

resultado_subvolumen_D1 <- list(
  
  recons = recons_test,
  
  filas = filas,
  
  columnas = columnas,
  
  z_um = z_test_um,
  
  voxel_xy_um = voxel_xy_um,
  
  voxel_z_um = dz_um,
  
  lab_componentes = lab,
  
  lab_poros = lab_poros_final,
  
  tabla_componentes = tabla_componentes,
  
  resumen_separacion = resumen_separacion,
  
  parametros = list(
    sigma_dist = sigma_dist,
    ventana_max = ventana_max,
    radio_min_px = radio_min_px,
    separacion_min_px = separacion_min_px,
    margen_z_semillas = margen_z_semillas
  )
)


saveRDS(
  resultado_subvolumen_D1,
  file.path(
    ruta_mascaras_D1,
    "D1_subvolumen_poros_separados.rds"
  )
)


cat(
  "\nResultado guardado en:\n",
  file.path(
    ruta_mascaras_D1,
    "D1_subvolumen_poros_separados.rds"
  ),
  "\n"
)



# COMPONENTES QUE FUERON SEPARADAS

componentes_divididas <- resumen_separacion[
  resumen_separacion$n_poros > 1,
]

componentes_divididas


# LAS MÁS DIVIDIDAS

componentes_divididas[
  order(
    componentes_divididas$n_poros,
    decreasing = TRUE
  ),
]


