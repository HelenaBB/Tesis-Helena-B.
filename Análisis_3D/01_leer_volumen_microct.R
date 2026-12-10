library(tiff)

leer_info_microct <- function(carpeta) {

  archivos_info <- list.files(
    carpeta,
    pattern = "\\.info$",
    full.names = TRUE
  )
  
  if (length(archivos_info) != 1) {
    stop(
      "Se esperaba exactamente un archivo .info en:\n",
      carpeta,
      "\nSe encontraron: ",
      length(archivos_info)
    )
  }
  
  archivo_info <- archivos_info[1]
  
  cat("Archivo .info encontrado:\n")
  cat(archivo_info, "\n\n")
  

  lineas <- readLines(
    archivo_info,
    warn = FALSE
  )
  
  # Leer pixelsize

  linea_pixel <- grep(
    "^pixelsize\\s+",
    lineas,
    value = TRUE
  )
  
  if (length(linea_pixel) != 1) {
    stop("No se pudo identificar correctamente la línea 'pixelsize'.")
  }
  
  pixel_partes <- strsplit(
    trimws(linea_pixel),
    "\\s+"
  )[[1]]
  
  dx_um <- as.numeric(pixel_partes[2])
  dy_um <- as.numeric(pixel_partes[3])
  
  # Extraer líneas correspondientes a los cortes .tif

  lineas_tif <- grep(
    "\\.tif\"",
    lineas,
    value = TRUE
  )
  
  if (length(lineas_tif) == 0) {
    stop("No se encontraron cortes .tif en el archivo .info.")
  }
  
   # Extraer nombre del archivo

  nombre_tif <- sub(
    '^"([^"]+)".*$',
    "\\1",
    lineas_tif
  )
  
  # Extraer coordenada z

  z_um <- as.numeric(
    sub(
      '^"[^"]+"\\s+',
      "",
      trimws(lineas_tif)
    )
  )
  
  # Crear tabla

  cortes <- data.frame(
    indice = seq_along(nombre_tif) - 1,
    archivo = nombre_tif,
    z_um = z_um,
    stringsAsFactors = FALSE
  )
  
  
  # Ordenar por coordenada z

  cortes <- cortes[
    order(cortes$z_um),
  ]
  
  rownames(cortes) <- NULL
  

  cortes$ruta <- file.path(
    carpeta,
    cortes$archivo
  )
  
 
  cortes$existe <- file.exists(cortes$ruta)
  
  if (!all(cortes$existe)) {
    
    warning(
      "Hay archivos mencionados en el .info que no existen en la carpeta."
    )
    
    print(
      cortes[
        !cortes$existe,
        c("archivo", "z_um")
      ]
    )
  }

  
    # Separación entre cortes

  ajuste_z <- lm(
    z_um ~ indice,
    data = cortes
  )
  
  dz_um <- unname(
    coef(ajuste_z)["indice"]
  )
  
  z_estimado <- predict(
    ajuste_z
  )
  
  residuo_z <- cortes$z_um - z_estimado
  
  tolerancia_z_um <- 0.01
  
  z_regular <- max(
    abs(residuo_z)
  ) < tolerancia_z_um
  
  
  
  resultado <- list(
    
    carpeta = normalizePath(
      carpeta,
      mustWork = FALSE
    ),
    
    archivo_info = archivo_info,
    
    dx_um = dx_um,
    
    dy_um = dy_um,
    
    dz_um = dz_um,
    
    z_regular = z_regular,
    
    max_error_z_um = max(abs(residuo_z)),
    
    n_cortes = nrow(cortes),
    
    z_min_um = min(cortes$z_um),
    
    z_max_um = max(cortes$z_um),
    
    cortes = cortes
  )
  
  return(resultado)
}


ruta_base <- "/Users/helenaber/Desktop/Huesos/Data huesos"

D1 <- leer_info_microct(
  file.path(ruta_base, "Ti_D1")
)

F1 <- leer_info_microct(
  file.path(ruta_base, "Ti_F1")
)

H1 <- leer_info_microct(
  file.path(ruta_base, "Ti_H1")
)

I1 <- leer_info_microct(
  file.path(ruta_base, "Ti_I1")
)



cat(
  "Ti_D1:", D1$n_cortes, "cortes |",
  D1$dx_um, D1$dy_um, D1$dz_um, "um\n"
)

cat(
  "Ti_F1:", F1$n_cortes, "cortes |",
  F1$dx_um, F1$dy_um, F1$dz_um, "um\n"
)

cat(
  "Ti_H1:", H1$n_cortes, "cortes |",
  H1$dx_um, H1$dy_um, H1$dz_um, "um\n"
)

cat(
  "Ti_I1:", I1$n_cortes, "cortes |",
  I1$dx_um, I1$dy_um, I1$dz_um, "um\n"
)





