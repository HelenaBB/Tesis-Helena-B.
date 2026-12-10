library(tiff)
library(imager)


# COMPROBAR FUNCIONES PREVIAS

if (!exists("D1")) {
  stop("Primero ejecuta 01_leer_volumen_microct.R")
}

if (!exists("detectar_roi_probeta", mode = "function")) {
  stop("Primero ejecuta 02_detectar_roi_probeta.R")
}

if (!exists("preparar_roi_medicion", mode = "function")) {
  stop("Primero ejecuta 04_preparar_roi_medicion.R")
}

if (!exists("remuestrear_a_grilla", mode = "function")) {
  stop("Primero ejecuta 04_preparar_roi_medicion.R")
}


# PARÁMETROS

objetivo_um <- 7.69

w_sauvola <- 151

k_sauvola <- 0.10

r_sauvola <- 0.5

margen_borde_px <- 2


# RUTA DE SALIDA

ruta_mascaras_D1 <-
  "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/D1_mascaras_3D"

dir.create(
  ruta_mascaras_D1,
  recursive = TRUE,
  showWarnings = FALSE
)


# UMBRAL LOCAL DE SAUVOLA DENTRO DEL ROI

umbral_sauvola <- function(
    img,
    mask_roi,
    w = 151,
    k = 0.10,
    r = 0.5
) {
  
  if (w %% 2 == 0) {
    stop("w debe ser impar.")
  }
  
  if (!all(dim(img) == dim(mask_roi))) {
    stop(
      "img y mask_roi deben tener las mismas dimensiones."
    )
  }
  
  if (!any(mask_roi)) {
    stop(
      "La máscara ROI está vacía."
    )
  }
  
  
  valores_roi <- img[
    mask_roi
  ]
  
  if (
    min(valores_roi, na.rm = TRUE) < -1e-8 ||
    max(valores_roi, na.rm = TRUE) > 1 + 1e-8
  ) {
    
    stop(
      "La imagen debe estar normalizada entre 0 y 1."
    )
  }
  
  
  img_cimg <- imager::as.cimg(
    img
  )
  
  mask_cimg <- imager::as.cimg(
    mask_roi * 1
  )
  
  
  # Peso válido dentro del ROI
  
  peso_local <- as.matrix(
    imager::boxblur(
      mask_cimg,
      w
    )
  )
  
  
  # Media local usando solamente el ROI
  
  media_num <- as.matrix(
    imager::boxblur(
      img_cimg * mask_cimg,
      w
    )
  )
  
  
  # Segundo momento local
  
  media2_num <- as.matrix(
    imager::boxblur(
      img_cimg^2 * mask_cimg,
      w
    )
  )
  
  
  eps <- 1e-12
  
  
  media_local <- (
    media_num /
      pmax(
        peso_local,
        eps
      )
  )
  
  
  media2_local <- (
    media2_num /
      pmax(
        peso_local,
        eps
      )
  )
  
  
  var_local <- (
    media2_local -
      media_local^2
  )
  
  
  var_local[
    var_local < 0
  ] <- 0
  
  
  sd_local <- sqrt(
    var_local
  )
  
  
  # Umbral de Sauvola
  
  umbral <- media_local * (
    1 +
      k * (
        sd_local / r -
          1
      )
  )
  
  
  # Fuera de la probeta no se define el umbral
  
  umbral[
    !mask_roi
  ] <- NA_real_
  
  
  return(
    list(
      umbral = umbral,
      media_local = media_local,
      sd_local = sd_local,
      peso_local = peso_local
    )
  )
}


# BINARIZAR UN CORTE

binarizar_corte_D1 <- function(
    datos,
    recon,
    objetivo_um = 7.69,
    w = 151,
    k = 0.10,
    r = 0.5,
    margen_borde_px = 2
) {
  
  fila <- match(
    recon,
    datos$cortes$indice
  )
  
  
  if (is.na(fila)) {
    
    stop(
      paste0(
        "No existe el recon ",
        recon,
        "."
      )
    )
  }
  
  
  # Leer imagen
  
  img <- tiff::readTIFF(
    datos$cortes$ruta[fila],
    native = FALSE,
    convert = FALSE,
    as.is = TRUE
  )
  
  
  # Remuestrear a grilla física común
  
  img_comun <- remuestrear_a_grilla(
    img = img,
    voxel_um = datos$dx_um,
    objetivo_um = objetivo_um
  )
  
  
  # Detectar ROI de la probeta
  
  roi <- detectar_roi_probeta(
    img = img_comun,
    dx_um = objetivo_um
  )
  
  
  # Normalizar dentro del ROI
  
  prep <- preparar_roi_medicion(
    img = img_comun,
    mask_roi = roi$mask,
    window = w
  )
  
  
  # Sauvola dentro del ROI
  
  sauvola <- umbral_sauvola(
    img = prep$imagen_normalizada,
    mask_roi = roi$mask,
    w = w,
    k = k,
    r = r
  )
  
  
  # Fase titanio
  
  ti <- matrix(
    FALSE,
    nrow = nrow(img_comun),
    ncol = ncol(img_comun)
  )
  
  
  ti[
    roi$mask
  ] <- (
    prep$imagen_normalizada[
      roi$mask
    ] >
      sauvola$umbral[
        roi$mask
      ]
  )
  
  
  # Fase poro dentro del ROI
  
  poros <- (
    !ti &
      roi$mask
  )
  
  
  # Eliminar solamente la corona fina del ROI
  
  elemento_borde <- imager::px.circle(
    margen_borde_px
  )
  
  
  roi_erosionado <- as.matrix(
    imager::erode(
      imager::as.cimg(
        roi$mask * 1
      ),
      elemento_borde
    )
  ) > 0
  
  
  borde_roi <- (
    roi$mask &
      !roi_erosionado
  )
  
  
  poros_sin_borde <- (
    poros &
      !borde_roi
  )
  
  
  # Poros dentro del dominio de medición
  
  poros_medicion <- (
    poros_sin_borde &
      prep$dominio_medicion
  )
  
  
  # Porosidades de control
  
  porosidad_roi <- (
    sum(poros_sin_borde) /
      sum(roi_erosionado)
  )
  
  
  porosidad_medicion <- (
    sum(poros_medicion) /
      sum(prep$dominio_medicion)
  )
  
  
  return(
    list(
      
      recon = recon,
      
      z_um =
        datos$cortes$z_um[fila],
      
      poros =
        poros_sin_borde,
      
      roi =
        roi$mask,
      
      roi_erosionado =
        roi_erosionado,
      
      dominio_medicion =
        prep$dominio_medicion,
      
      imagen_normalizada =
        prep$imagen_normalizada,
      
      umbral =
        sauvola$umbral,
      
      porosidad_roi =
        porosidad_roi,
      
      porosidad_medicion =
        porosidad_medicion,
      
      voxel_xy_um =
        objetivo_um,
      
      voxel_z_um =
        datos$dz_um
    )
  )
}


# PRUEBA EN UN CORTE

recon_prueba <- 570

prueba_D1 <- binarizar_corte_D1(
  datos = D1,
  recon = recon_prueba,
  objetivo_um = objetivo_um,
  w = w_sauvola,
  k = k_sauvola,
  r = r_sauvola,
  margen_borde_px = margen_borde_px
)


cat(
  "Recon:",
  prueba_D1$recon,
  "\n"
)

cat(
  "z:",
  prueba_D1$z_um,
  "µm\n"
)

cat(
  "Dimensiones:",
  paste(
    dim(prueba_D1$poros),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Porosidad ROI:",
  round(
    100 * prueba_D1$porosidad_roi,
    3
  ),
  "%\n"
)

cat(
  "Porosidad dominio:",
  round(
    100 * prueba_D1$porosidad_medicion,
    3
  ),
  "%\n"
)


# VISUALIZAR CORTE DE PRUEBA

par(
  mfrow = c(1, 3),
  mar = c(1, 1, 3, 1)
)


image(
  t(
    prueba_D1$imagen_normalizada[
      nrow(
        prueba_D1$imagen_normalizada
      ):1,
    ]
  ),
  col = gray(
    seq(
      0,
      1,
      length.out = 256
    )
  ),
  axes = FALSE,
  asp = 1,
  useRaster = TRUE,
  main = "Imagen normalizada"
)


image(
  t(
    prueba_D1$poros[
      nrow(
        prueba_D1$poros
      ):1,
    ]
  ),
  col = c(
    "black",
    "white"
  ),
  axes = FALSE,
  asp = 1,
  useRaster = TRUE,
  main = "Poros"
)


image(
  t(
    prueba_D1$roi_erosionado[
      nrow(
        prueba_D1$roi_erosionado
      ):1,
    ]
  ),
  col = c(
    "black",
    "white"
  ),
  axes = FALSE,
  asp = 1,
  useRaster = TRUE,
  main = "ROI sin corona"
)


par(
  mfrow = c(1, 1)
)


# GUARDAR UNA MÁSCARA

guardar_mascara_D1 <- function(
    resultado,
    carpeta_salida,
    sobrescribir = FALSE
) {
  
  archivo_salida <- file.path(
    carpeta_salida,
    sprintf(
      "D1_recon%04d.rds",
      resultado$recon
    )
  )
  
  
  if (
    file.exists(archivo_salida) &&
    !sobrescribir
  ) {
    
    return(
      invisible(
        archivo_salida
      )
    )
  }
  
  
  # Guardamos la máscara como raw para reducir memoria
  
  poros_raw <- matrix(
    as.raw(
      as.integer(
        resultado$poros
      )
    ),
    nrow = nrow(
      resultado$poros
    ),
    ncol = ncol(
      resultado$poros
    )
  )
  
  
  objeto_guardar <- list(
    
    recon =
      resultado$recon,
    
    z_um =
      resultado$z_um,
    
    poros =
      poros_raw,
    
    voxel_xy_um =
      resultado$voxel_xy_um,
    
    voxel_z_um =
      resultado$voxel_z_um,
    
    porosidad_roi =
      resultado$porosidad_roi,
    
    porosidad_medicion =
      resultado$porosidad_medicion,
    
    parametros = list(
      w_sauvola =
        w_sauvola,
      
      k_sauvola =
        k_sauvola,
      
      r_sauvola =
        r_sauvola,
      
      margen_borde_px =
        margen_borde_px
    )
  )
  
  
  saveRDS(
    objeto_guardar,
    archivo_salida
  )
  
  
  invisible(
    archivo_salida
  )
}


# GENERAR TODAS LAS MÁSCARAS DE D1

generar_mascaras_D1 <- function(
    datos,
    recon_inicio = 69,
    recon_fin = 910,
    carpeta_salida,
    objetivo_um = 7.69,
    w = 151,
    k = 0.10,
    r = 0.5,
    margen_borde_px = 2,
    sobrescribir = FALSE
) {
  
  recons <- seq(
    recon_inicio,
    recon_fin
  )
  
  
  if (
    !all(
      recons %in%
      datos$cortes$indice
    )
  ) {
    
    stop(
      "Hay índices recon solicitados que no existen."
    )
  }
  
  
  resumen <- data.frame(
    recon = integer(),
    z_um = numeric(),
    n_voxeles_poro = integer(),
    porosidad_roi = numeric(),
    porosidad_medicion = numeric(),
    archivo = character(),
    stringsAsFactors = FALSE
  )
  
  
  for (j in seq_along(recons)) {
    
    recon_j <- recons[j]
    
    
    archivo_salida <- file.path(
      carpeta_salida,
      sprintf(
        "D1_recon%04d.rds",
        recon_j
      )
    )
    
    
    cat(
      "\rProcesando recon",
      recon_j,
      "-",
      j,
      "de",
      length(recons),
      "   "
    )
    
    
    # Si ya existe y no queremos sobrescribir
    
    if (
      file.exists(archivo_salida) &&
      !sobrescribir
    ) {
      
      objeto_existente <- readRDS(
        archivo_salida
      )
      
      
      resumen <- rbind(
        resumen,
        data.frame(
          recon =
            recon_j,
          
          z_um =
            objeto_existente$z_um,
          
          n_voxeles_poro =
            sum(
              objeto_existente$poros !=
                as.raw(0)
            ),
          
          porosidad_roi =
            if (
              !is.null(
                objeto_existente$porosidad_roi
              )
            ) {
              objeto_existente$porosidad_roi
            } else {
              NA_real_
            },
          
          porosidad_medicion =
            if (
              !is.null(
                objeto_existente$porosidad_medicion
              )
            ) {
              objeto_existente$porosidad_medicion
            } else {
              NA_real_
            },
          
          archivo =
            archivo_salida
        )
      )
      
      
      next
    }
    
    
    # Binarizar
    
    resultado_j <- binarizar_corte_D1(
      datos = datos,
      recon = recon_j,
      objetivo_um = objetivo_um,
      w = w,
      k = k,
      r = r,
      margen_borde_px =
        margen_borde_px
    )
    
    
    # Guardar
    
    guardar_mascara_D1(
      resultado =
        resultado_j,
      
      carpeta_salida =
        carpeta_salida,
      
      sobrescribir =
        sobrescribir
    )
    
    
    # Resumen
    
    resumen <- rbind(
      resumen,
      data.frame(
        
        recon =
          recon_j,
        
        z_um =
          resultado_j$z_um,
        
        n_voxeles_poro =
          sum(
            resultado_j$poros
          ),
        
        porosidad_roi =
          resultado_j$porosidad_roi,
        
        porosidad_medicion =
          resultado_j$porosidad_medicion,
        
        archivo =
          archivo_salida
      )
    )
    
    
    # Liberar memoria
    
    rm(
      resultado_j
    )
    
    gc(
      verbose = FALSE
    )
  }
  
  
  cat("\n")
  
  
  rownames(
    resumen
  ) <- NULL
  
  
  return(
    resumen
  )
}


# EJECUTAR GENERACIÓN COMPLETA

# IMPORTANTE:
# Las máscaras ya existen en tu carpeta.
# Deja FALSE si solamente quieres recuperar el código.
# Cambia a TRUE solo si quieres volver a generarlas.

regenerar_mascaras <- FALSE


if (regenerar_mascaras) {
  
  resumen_mascaras_D1 <-
    generar_mascaras_D1(
      
      datos = D1,
      
      recon_inicio = 69,
      
      recon_fin = 910,
      
      carpeta_salida =
        ruta_mascaras_D1,
      
      objetivo_um =
        objetivo_um,
      
      w =
        w_sauvola,
      
      k =
        k_sauvola,
      
      r =
        r_sauvola,
      
      margen_borde_px =
        margen_borde_px,
      
      sobrescribir =
        TRUE
    )
  
  
  saveRDS(
    resumen_mascaras_D1,
    file.path(
      ruta_mascaras_D1,
      "D1_resumen_mascaras.rds"
    )
  )
}


# COMPROBAR MÁSCARAS EXISTENTES

archivos_D1 <- list.files(
  ruta_mascaras_D1,
  pattern = "^D1_recon[0-9]+\\.rds$",
  full.names = TRUE
)


cat(
  "\nNúmero de máscaras D1 encontradas:",
  length(archivos_D1),
  "\n"
)


if (length(archivos_D1) == 842) {
  
  cat(
    "Correcto: están las 842 máscaras de recon 69 a 910.\n"
  )
  
} else {
  
  warning(
    paste0(
      "Se esperaban 842 máscaras y se encontraron ",
      length(archivos_D1),
      "."
    )
  )
}


# COMPROBAR PRIMERA Y ÚLTIMA MÁSCARA

archivo_inicio <- file.path(
  ruta_mascaras_D1,
  "D1_recon0069.rds"
)

archivo_fin <- file.path(
  ruta_mascaras_D1,
  "D1_recon0910.rds"
)


cat(
  "Existe recon0069:",
  file.exists(
    archivo_inicio
  ),
  "\n"
)

cat(
  "Existe recon0910:",
  file.exists(
    archivo_fin
  ),
  "\n"
)


