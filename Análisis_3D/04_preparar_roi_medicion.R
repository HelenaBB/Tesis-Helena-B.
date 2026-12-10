library(tiff)
library(imager)

# NORMALIZAR INTENSIDADES DENTRO DEL ROI

normalizar_roi <- function(
    img,
    mask_roi
) {
  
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
  
  
  # Intensidades únicamente dentro de la probeta
  valores_roi <- as.numeric(
    img[mask_roi]
  )
  
  
  # Mínimo y máximo dentro del ROI
  val_min <- min(
    valores_roi,
    na.rm = TRUE
  )
  
  val_max <- max(
    valores_roi,
    na.rm = TRUE
  )
  
  if (val_max <= val_min) {
    stop(
      "No es posible normalizar: val_max <= val_min."
    )
  }
  
  
  img_rellena <- matrix(
    as.numeric(img),
    nrow = nrow(img),
    ncol = ncol(img)
  )
  
  img_rellena[
    !mask_roi
  ] <- val_min
  
  

  img_normalizada <- (
    img_rellena - val_min
  ) / (
    val_max - val_min
  )
  
  
  return(
    list(
      imagen = img_normalizada,
      val_min = val_min,
      val_max = val_max
    )
  )
}




# CREAR DOMINIO DE MEDICIÓN

crear_dominio_medicion <- function(
    mask_roi,
    window = 151
) {
  
  if (!any(mask_roi)) {
    stop(
      "La máscara ROI está vacía."
    )
  }
  
  if (window %% 2 == 0) {
    stop(
      "window debe ser impar."
    )
  }
  
  
  # Mitad de la ventana local
  margen_local_px <- window %/% 2
 
  # Distancia euclidiana de cada píxel interior al exterior

  mask_cimg <- imager::as.cimg(
    mask_roi * 1
  )
  
  distancia_cimg <- imager::distance_transform(
    mask_cimg,
    value = 0,
    metric = 2
  )
  
  distancia <- as.matrix(
    distancia_cimg
  )
  

  # Solo conservar puntos suficientemente alejados del borde

  dominio_medicion <- (
    mask_roi &
      distancia >= margen_local_px
  )
  
  
  return(
    list(
      mask = dominio_medicion,
      distancia_borde_px = distancia,
      margen_local_px = margen_local_px,
      window = window
    )
  )
}



# PREPARAR ROI DE MEDICIÓN

preparar_roi_medicion <- function(
    img,
    mask_roi,
    window = 151
) {
  
  normalizacion <- normalizar_roi(
    img = img,
    mask_roi = mask_roi
  )
  
  dominio <- crear_dominio_medicion(
    mask_roi = mask_roi,
    window = window
  )
  
  
  return(
    list(
      
      imagen_normalizada =
        normalizacion$imagen,
      
      dominio_medicion =
        dominio$mask,
      
      distancia_borde_px =
        dominio$distancia_borde_px,
      
      val_min =
        normalizacion$val_min,
      
      val_max =
        normalizacion$val_max,
      
      window =
        window,
      
      margen_local_px =
        dominio$margen_local_px
    )
  )
}



# REMUESTREAR A GRILLA FÍSICA COMÚN

remuestrear_a_grilla <- function(
    img,
    voxel_um,
    objetivo_um = 7.69
) {
  
  if (voxel_um <= objetivo_um + 1e-12) {
    return(img)
  }
  
  factor <- voxel_um / objetivo_um
  
  nueva_nrow <- round(
    nrow(img) * factor
  )
  
  nueva_ncol <- round(
    ncol(img) * factor
  )
  
  img_cimg <- imager::as.cimg(
    img
  )
  
  img_resize <- imager::resize(
    img_cimg,
    size_x = nueva_ncol,
    size_y = nueva_nrow,
    interpolation_type = 3
  )
  
  img_out <- as.matrix(
    img_resize
  )
  
  # imager devuelve x,y; volvemos a fila,columna
  img_out <- t(img_out)
  
  return(img_out)
}




# # RECONSTRUIR METADATA
# 
# archivos_D1 <- list.files(
#   ruta_mascaras_D1,
#   pattern = "^D1_recon[0-9]+\\.rds$",
#   full.names = TRUE
# )
# 
# metadata_D1 <- data.frame(
#   recon = integer(),
#   z_um = numeric(),
#   nrow = integer(),
#   ncol = integer(),
#   n_voxeles_poro = integer(),
#   archivo = character()
# )
# 
# for (i in seq_along(archivos_D1)) {
#   
#   objeto <- readRDS(
#     archivos_D1[i]
#   )
#   
#   metadata_D1 <- rbind(
#     metadata_D1,
#     data.frame(
#       recon = objeto$recon,
#       z_um = objeto$z_um,
#       nrow = nrow(objeto$poros),
#       ncol = ncol(objeto$poros),
#       n_voxeles_poro = sum(
#         objeto$poros != as.raw(0)
#       ),
#       archivo = archivos_D1[i]
#     )
#   )
# }
# 
# metadata_D1 <- metadata_D1[
#   order(metadata_D1$recon),
# ]
# 
# rownames(metadata_D1) <- NULL






