library(tiff)


#FUNCIÓN AUXILIAR: PROCESAR UN SOLO CORTE
 
diagnosticar_corte <- function(
    datos,
    fila,
    sigma = 12,
    margen_px = 8,
    n_bins = 250
) {

  if (!exists("detectar_roi_probeta", mode = "function")) {
    stop(
      "No existe detectar_roi_probeta(). ",
      "Ejecuta primero 02_detectar_roi_probeta.R."
    )
  }

  img <- tiff::readTIFF(
    datos$cortes$ruta[fila],
    native = FALSE,
    convert = FALSE,
    as.is = TRUE
  )

  roi <- detectar_roi_probeta(
    img = img,
    dx_um = datos$dx_um,
    sigma = sigma,
    margen_px = margen_px,
    n_bins = n_bins
  )

  valores_roi <- as.numeric(
    img[roi$mask]
  )

  data.frame(
    fila_R = fila,
    indice_recon = datos$cortes$indice[fila],
    z_um = datos$cortes$z_um[fila],
    centro_x_px = roi$centro_x_px,
    centro_y_px = roi$centro_y_px,
    radio_refinado_px = roi$radio_refinado_px,
    radio_refinado_um = roi$radio_refinado_um,
    media_roi = mean(valores_roi),
    sd_roi = sd(valores_roi),
    stringsAsFactors = FALSE
  )
}


 
# DIAGNÓSTICO AXIAL GRUESO
 

diagnosticar_protesis <- function(
    datos,
    nombre = "protesis",
    salto = 10,
    sigma = 12,
    margen_px = 8,
    n_bins = 250,
    umbral_mad = 3,
    verbose = TRUE
) {

  campos_necesarios <- c(
    "n_cortes",
    "dx_um",
    "cortes"
  )

  if (!all(campos_necesarios %in% names(datos))) {
    stop(
      "El objeto 'datos' no tiene la estructura esperada ",
      "de leer_info_microct()."
    )
  }

  if (salto < 1 || salto != as.integer(salto)) {
    stop("salto debe ser un entero positivo.")
  }


  # ---------------------------------------------------------------------------
  # Cortes a analizar
  # ---------------------------------------------------------------------------

  filas_diag <- seq(
    1,
    datos$n_cortes,
    by = salto
  )

  if (tail(filas_diag, 1) != datos$n_cortes) {
    filas_diag <- c(
      filas_diag,
      datos$n_cortes
    )
  }


  # ---------------------------------------------------------------------------
  # Procesamiento
  # ---------------------------------------------------------------------------

  resultados <- vector(
    "list",
    length(filas_diag)
  )

  for (j in seq_along(filas_diag)) {

    fila <- filas_diag[j]

    if (verbose) {
      cat(
        "\r",
        nombre,
        ": diagnóstico grueso ",
        j,
        "/",
        length(filas_diag),
        " | fila ",
        fila,
        "/",
        datos$n_cortes,
        "   ",
        sep = ""
      )
    }

    resultados[[j]] <- diagnosticar_corte(
      datos = datos,
      fila = fila,
      sigma = sigma,
      margen_px = margen_px,
      n_bins = n_bins
    )
  }

  if (verbose) {
    cat("\n")
  }

  diag <- do.call(
    rbind,
    resultados
  )

  rownames(diag) <- NULL


  # ---------------------------------------------------------------------------
  # Referencia robusta del 50% axial central
  #
  # Este intervalo se usa SOLO para estimar el comportamiento típico.
  # No define por sí solo la zona estable ni la región porosa.
  # ---------------------------------------------------------------------------

  z_q25 <- as.numeric(
    quantile(
      diag$z_um,
      0.25,
      na.rm = TRUE
    )
  )

  z_q75 <- as.numeric(
    quantile(
      diag$z_um,
      0.75,
      na.rm = TRUE
    )
  )

  idx_central <- (
    diag$z_um >= z_q25 &
    diag$z_um <= z_q75
  )

  central <- diag[
    idx_central,
    ,
    drop = FALSE
  ]

  radio_med <- median(
    central$radio_refinado_px,
    na.rm = TRUE
  )

  radio_mad <- mad(
    central$radio_refinado_px,
    na.rm = TRUE
  )

  sd_med <- median(
    central$sd_roi,
    na.rm = TRUE
  )

  sd_mad <- mad(
    central$sd_roi,
    na.rm = TRUE
  )

  if (!is.finite(radio_mad) || radio_mad <= 0) {
    stop(
      "MAD del radio es cero o no válido en ",
      nombre,
      "."
    )
  }

  if (!is.finite(sd_mad) || sd_mad <= 0) {
    stop(
      "MAD de sd_roi es cero o no válido en ",
      nombre,
      "."
    )
  }


  # ---------------------------------------------------------------------------
  # Compatibilidad con el comportamiento central
  # ---------------------------------------------------------------------------

  diag$desv_radio <- abs(
    diag$radio_refinado_px - radio_med
  ) / radio_mad

  diag$desv_sd <- abs(
    diag$sd_roi - sd_med
  ) / sd_mad

  diag$compatible_central <- (
    diag$desv_radio <= umbral_mad &
    diag$desv_sd <= umbral_mad
  )


  # ---------------------------------------------------------------------------
  # Bloque continuo TRUE más largo del barrido grueso
  # ---------------------------------------------------------------------------

  r <- rle(
    diag$compatible_central
  )

  fin_pos <- cumsum(
    r$lengths
  )

  inicio_pos <- c(
    1,
    head(fin_pos, -1) + 1
  )

  bloques <- data.frame(
    compatible = r$values,
    longitud = r$lengths,
    inicio_pos = inicio_pos,
    fin_pos = fin_pos
  )

  bloques_true <- bloques[
    bloques$compatible,
    ,
    drop = FALSE
  ]

  if (nrow(bloques_true) == 0) {
    stop(
      "No se encontró una zona central compatible en ",
      nombre,
      "."
    )
  }

  bloque_principal <- bloques_true[
    which.max(bloques_true$longitud),
    ,
    drop = FALSE
  ]

  pos_inicio <- bloque_principal$inicio_pos[1]
  pos_fin <- bloque_principal$fin_pos[1]

  limites_aprox <- data.frame(
    fila_inicio_R = diag$fila_R[pos_inicio],
    fila_fin_R = diag$fila_R[pos_fin],
    indice_inicio_recon = diag$indice_recon[pos_inicio],
    indice_fin_recon = diag$indice_recon[pos_fin],
    z_inicio_um = diag$z_um[pos_inicio],
    z_fin_um = diag$z_um[pos_fin],
    stringsAsFactors = FALSE
  )


  # ---------------------------------------------------------------------------
  # Salida
  # ---------------------------------------------------------------------------

  resultado <- list(

    nombre = nombre,

    diag = diag,

    central = central,

    referencias = list(
      z_q25 = z_q25,
      z_q75 = z_q75,
      radio_med = radio_med,
      radio_mad = radio_mad,
      sd_med = sd_med,
      sd_mad = sd_mad,
      umbral_mad = umbral_mad
    ),

    limites_aprox = limites_aprox,

    parametros = list(
      salto = salto,
      sigma = sigma,
      margen_px = margen_px,
      n_bins = n_bins
    )
  )

  class(resultado) <- c(
    "diagnostico_protesis",
    "list"
  )

  return(resultado)
}


 
# FUNCIÓN AUXILIAR: EXTRAER BLOQUES TRUE
 

extraer_bloques_true <- function(tabla) {

  if (nrow(tabla) == 0) {
    return(
      data.frame()
    )
  }

  r <- rle(
    tabla$compatible_central
  )

  fin_pos <- cumsum(
    r$lengths
  )

  inicio_pos <- c(
    1,
    head(fin_pos, -1) + 1
  )

  bloques <- data.frame(
    compatible = r$values,
    inicio_pos = inicio_pos,
    fin_pos = fin_pos,
    longitud = r$lengths
  )

  bloques <- bloques[
    bloques$compatible,
    ,
    drop = FALSE
  ]

  if (nrow(bloques) == 0) {
    return(
      data.frame()
    )
  }

  bloques$fila_inicio <- tabla$fila_R[
    bloques$inicio_pos
  ]

  bloques$fila_fin <- tabla$fila_R[
    bloques$fin_pos
  ]

  bloques
}


 
# FUNCIÓN AUXILIAR: SELECCIONAR BLOQUE CONECTADO AL LÍMITE APROXIMADO
 

seleccionar_bloque_cercano <- function(
    bloques,
    fila_objetivo
) {

  if (nrow(bloques) == 0) {
    stop(
      "No se encontró ningún bloque compatible en el refinamiento."
    )
  }

  bloques$distancia <- sapply(
    seq_len(nrow(bloques)),
    function(j) {

      ini <- bloques$fila_inicio[j]
      fin <- bloques$fila_fin[j]

      if (
        fila_objetivo >= ini &&
        fila_objetivo <= fin
      ) {
        return(0)
      }

      if (fila_objetivo < ini) {
        return(ini - fila_objetivo)
      }

      fila_objetivo - fin
    }
  )

  candidatos <- bloques[
    bloques$distancia ==
      min(bloques$distancia),
    ,
    drop = FALSE
  ]

  # En caso de empate, se conserva el bloque más largo.
  candidatos[
    which.max(candidatos$longitud),
    ,
    drop = FALSE
  ]
}


 
# REFINAMIENTO AUTOMÁTICO DE LA ZONA CENTRAL ESTABLE
 

refinar_zona_estable <- function(
    datos,
    diagnostico,
    ancho = 50,
    verbose = TRUE
) {

  L <- diagnostico$limites_aprox

  fila_aprox_inicio <- L$fila_inicio_R[1]
  fila_aprox_fin <- L$fila_fin_R[1]

  sigma <- diagnostico$parametros$sigma
  margen_px <- diagnostico$parametros$margen_px
  n_bins <- diagnostico$parametros$n_bins

  radio_med <- diagnostico$referencias$radio_med
  radio_mad <- diagnostico$referencias$radio_mad
  sd_med <- diagnostico$referencias$sd_med
  sd_mad <- diagnostico$referencias$sd_mad
  umbral_mad <- diagnostico$referencias$umbral_mad


  # ---------------------------------------------------------------------------
  # Ventanas de refinamiento
  # ---------------------------------------------------------------------------

  filas_inferior <- seq(
    max(1, fila_aprox_inicio - ancho),
    min(datos$n_cortes, fila_aprox_inicio + ancho)
  )

  filas_superior <- seq(
    max(1, fila_aprox_fin - ancho),
    min(datos$n_cortes, fila_aprox_fin + ancho)
  )

  filas_refinar <- sort(
    unique(
      c(
        filas_inferior,
        filas_superior
      )
    )
  )


  # ---------------------------------------------------------------------------
  # Analizar TODOS los cortes dentro de esas ventanas
  # ---------------------------------------------------------------------------

  resultados <- vector(
    "list",
    length(filas_refinar)
  )

  for (j in seq_along(filas_refinar)) {

    fila <- filas_refinar[j]

    if (verbose) {
      cat(
        "\r",
        diagnostico$nombre,
        ": refinamiento ",
        j,
        "/",
        length(filas_refinar),
        " | fila ",
        fila,
        "   ",
        sep = ""
      )
    }

    x <- diagnosticar_corte(
      datos = datos,
      fila = fila,
      sigma = sigma,
      margen_px = margen_px,
      n_bins = n_bins
    )

    x$desv_radio <- abs(
      x$radio_refinado_px - radio_med
    ) / radio_mad

    x$desv_sd <- abs(
      x$sd_roi - sd_med
    ) / sd_mad

    x$compatible_central <- (
      x$desv_radio <= umbral_mad &
      x$desv_sd <= umbral_mad
    )

    resultados[[j]] <- x
  }

  if (verbose) {
    cat("\n")
  }

  tabla <- do.call(
    rbind,
    resultados
  )

  rownames(tabla) <- NULL


  # ---------------------------------------------------------------------------
  # Separar ambos bordes
  # ---------------------------------------------------------------------------

  borde_inferior <- tabla[
    tabla$fila_R %in% filas_inferior,
    ,
    drop = FALSE
  ]

  borde_superior <- tabla[
    tabla$fila_R %in% filas_superior,
    ,
    drop = FALSE
  ]


  # ---------------------------------------------------------------------------
  # Identificar automáticamente el bloque TRUE conectado al bloque central
  # ---------------------------------------------------------------------------

  bloques_inf <- extraer_bloques_true(
    borde_inferior
  )

  bloques_sup <- extraer_bloques_true(
    borde_superior
  )

  bloque_inf <- seleccionar_bloque_cercano(
    bloques = bloques_inf,
    fila_objetivo = fila_aprox_inicio
  )

  bloque_sup <- seleccionar_bloque_cercano(
    bloques = bloques_sup,
    fila_objetivo = fila_aprox_fin
  )


  # ---------------------------------------------------------------------------
  # Límites refinados
  # ---------------------------------------------------------------------------

  fila_inicio <- bloque_inf$fila_inicio[1]
  fila_fin <- bloque_sup$fila_fin[1]

  if (fila_inicio >= fila_fin) {
    stop(
      "Los límites refinados de la zona estable no son coherentes."
    )
  }

  recon_inicio <- datos$cortes$indice[
    fila_inicio
  ]

  recon_fin <- datos$cortes$indice[
    fila_fin
  ]

  z_inicio <- datos$cortes$z_um[
    fila_inicio
  ]

  z_fin <- datos$cortes$z_um[
    fila_fin
  ]

  n_cortes <- (
    fila_fin -
    fila_inicio +
    1
  )

  espesor_um <- (
    z_fin -
    z_inicio
  )


  resumen <- data.frame(
    protesis = diagnostico$nombre,
    fila_inicio_R = fila_inicio,
    fila_fin_R = fila_fin,
    recon_inicio = recon_inicio,
    recon_fin = recon_fin,
    z_inicio_um = z_inicio,
    z_fin_um = z_fin,
    n_cortes = n_cortes,
    espesor_um = espesor_um,
    stringsAsFactors = FALSE
  )


  cortes_estables <- datos$cortes[
    fila_inicio:fila_fin,
    ,
    drop = FALSE
  ]


  list(
    resumen = resumen,
    cortes = cortes_estables,
    tabla_refinamiento = tabla,
    borde_inferior = borde_inferior,
    borde_superior = borde_superior,
    bloque_inferior = bloque_inf,
    bloque_superior = bloque_sup
  )
}


 
# FUNCIÓN PRINCIPAL: TODO EL ANÁLISIS DE LA ZONA ESTABLE
 

analizar_zona_estable <- function(
    datos,
    nombre,
    salto = 10,
    ancho_refinamiento = 50,
    sigma = 12,
    margen_px = 8,
    n_bins = 250,
    umbral_mad = 3,
    verbose = TRUE
) {

  diagnostico <- diagnosticar_protesis(
    datos = datos,
    nombre = nombre,
    salto = salto,
    sigma = sigma,
    margen_px = margen_px,
    n_bins = n_bins,
    umbral_mad = umbral_mad,
    verbose = verbose
  )

  zona_estable <- refinar_zona_estable(
    datos = datos,
    diagnostico = diagnostico,
    ancho = ancho_refinamiento,
    verbose = verbose
  )

  cat(
    "\n============================================\n",
    "ZONA CENTRAL ESTABLE: ",
    nombre,
    "\n",
    "============================================\n",
    sep = ""
  )

  print(
    zona_estable$resumen,
    row.names = FALSE
  )

  invisible(
    list(
      diagnostico = diagnostico,
      zona_estable = zona_estable
    )
  )
}


 
# GRÁFICOS DE CONTROL
 

graficar_diagnostico <- function(
    analisis
) {

  diag <- analisis$diagnostico$diag
  nombre <- analisis$diagnostico$nombre

  L <- analisis$zona_estable$resumen

  op <- par(
    mfrow = c(2, 2),
    mar = c(4, 4, 3, 1)
  )

  on.exit(
    par(op),
    add = TRUE
  )


  plot(
    diag$z_um,
    diag$radio_refinado_px,
    pch = ifelse(
      diag$compatible_central,
      19,
      1
    ),
    xlab = "z [um]",
    ylab = "Radio refinado [px]",
    main = paste("Radio -", nombre)
  )

  abline(
    v = c(
      L$z_inicio_um,
      L$z_fin_um
    ),
    lty = 2
  )


  plot(
    diag$z_um,
    diag$sd_roi,
    pch = ifelse(
      diag$compatible_central,
      19,
      1
    ),
    xlab = "z [um]",
    ylab = "SD intensidad ROI",
    main = paste("Variabilidad interna -", nombre)
  )

  abline(
    v = c(
      L$z_inicio_um,
      L$z_fin_um
    ),
    lty = 2
  )


  plot(
    diag$z_um,
    diag$centro_x_px,
    pch = 19,
    xlab = "z [um]",
    ylab = "Centro x [px]",
    main = paste("Centro x -", nombre)
  )


  plot(
    diag$z_um,
    diag$centro_y_px,
    pch = 19,
    xlab = "z [um]",
    ylab = "Centro y [px]",
    main = paste("Centro y -", nombre)
  )

  invisible(analisis)
}


 
#  MOSTRAR CORTES PARA INSPECCIÓN VISUAL DE POROS
 

mostrar_cortes <- function(
    datos,
    indices_recon,
    nombre = "protesis",
    ncol_panel = 3
) {

  filas <- match(
    indices_recon,
    datos$cortes$indice
  )

  if (any(is.na(filas))) {
    stop(
      "Hay índices recon que no existen: ",
      paste(
        indices_recon[is.na(filas)],
        collapse = ", "
      )
    )
  }

  n <- length(filas)

  nfilas_panel <- ceiling(
    n / ncol_panel
  )

  op <- par(
    mfrow = c(
      nfilas_panel,
      ncol_panel
    ),
    mar = c(1, 1, 3, 1)
  )

  on.exit(
    par(op),
    add = TRUE
  )

  for (j in seq_along(filas)) {

    fila <- filas[j]

    img <- tiff::readTIFF(
      datos$cortes$ruta[fila],
      native = FALSE,
      convert = FALSE,
      as.is = TRUE
    )

    image(
      t(
        img[nrow(img):1, ]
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
      main = paste0(
        nombre,
        "\nrecon",
        sprintf(
          "%04d",
          datos$cortes$indice[fila]
        )
      )
    )
  }

  invisible(filas)
}


 
#  REGISTRAR UNA REGIÓN POROSA DESPUÉS DE LA INSPECCIÓN VISUAL
 

registrar_region_poros <- function(
    datos,
    nombre,
    recon_inicio,
    recon_fin
) {

  fila_inicio <- match(
    recon_inicio,
    datos$cortes$indice
  )

  fila_fin <- match(
    recon_fin,
    datos$cortes$indice
  )

  if (
    is.na(fila_inicio) ||
    is.na(fila_fin)
  ) {
    stop(
      "Uno de los índices recon no existe."
    )
  }

  if (fila_inicio > fila_fin) {
    stop(
      "recon_inicio debe ser anterior a recon_fin."
    )
  }

  z_inicio <- datos$cortes$z_um[
    fila_inicio
  ]

  z_fin <- datos$cortes$z_um[
    fila_fin
  ]

  resumen <- data.frame(
    protesis = nombre,
    fila_inicio_R = fila_inicio,
    fila_fin_R = fila_fin,
    recon_inicio = recon_inicio,
    recon_fin = recon_fin,
    z_inicio_um = z_inicio,
    z_fin_um = z_fin,
    n_cortes = fila_fin - fila_inicio + 1,
    espesor_um = z_fin - z_inicio,
    stringsAsFactors = FALSE
  )

  cortes <- datos$cortes[
    fila_inicio:fila_fin,
    ,
    drop = FALSE
  ]

  cat(
    "\n============================================\n",
    "REGIÓN POROSA: ",
    nombre,
    "\n",
    "============================================\n",
    sep = ""
  )

  print(
    resumen,
    row.names = FALSE
  )

  invisible(
    list(
      resumen = resumen,
      cortes = cortes
    )
  )
}


 
# RESUMEN FINAL DE UNA PRÓTESIS
 

resumir_protesis <- function(
    datos,
    nombre,
    analisis_estable,
    region_poros = NULL
) {

  estable <- analisis_estable$zona_estable$resumen

  salida <- data.frame(
    protesis = nombre,

    n_cortes_total = datos$n_cortes,

    dx_um = datos$dx_um,
    dy_um = datos$dy_um,
    dz_um = datos$dz_um,

    z_min_um = datos$z_min_um,
    z_max_um = datos$z_max_um,

    z_regular = datos$z_regular,
    max_error_z_um = datos$max_error_z_um,

    recon_estable_inicio = estable$recon_inicio,
    recon_estable_fin = estable$recon_fin,
    n_cortes_estables = estable$n_cortes,
    z_estable_inicio_um = estable$z_inicio_um,
    z_estable_fin_um = estable$z_fin_um,
    espesor_estable_um = estable$espesor_um,

    recon_poros_inicio = NA_integer_,
    recon_poros_fin = NA_integer_,
    n_cortes_poros = NA_integer_,
    z_poros_inicio_um = NA_real_,
    z_poros_fin_um = NA_real_,
    espesor_poros_um = NA_real_,

    stringsAsFactors = FALSE
  )

  if (!is.null(region_poros)) {

    poros <- region_poros$resumen

    salida$recon_poros_inicio <- poros$recon_inicio
    salida$recon_poros_fin <- poros$recon_fin
    salida$n_cortes_poros <- poros$n_cortes
    salida$z_poros_inicio_um <- poros$z_inicio_um
    salida$z_poros_fin_um <- poros$z_fin_um
    salida$espesor_poros_um <- poros$espesor_um
  }

  salida
}



ruta_resultados <- "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados/resultados_protesis.RData"
load(ruta_resultados)


# #Análisis de cada probeta
# analisis_D1 <- analizar_zona_estable(
#   datos = D1,
#   nombre = "Ti_D1"
# )
# 
# analisis_F1 <- analizar_zona_estable(
#   datos = F1,
#   nombre = "Ti_F1"
# )
# 
# analisis_H1 <- analizar_zona_estable(
#   datos = H1,
#   nombre = "Ti_H1"
# )
# 
# analisis_I1 <- analizar_zona_estable(
#   datos = I1,
#   nombre = "Ti_I1"
# )
# 
# 
# 
# # REGIÓN POROSA
# 
# poros_D1 <- registrar_region_poros(
#   datos = D1,
#   nombre = "Ti_D1",
#   recon_inicio = 83,      
#   recon_fin = 895         
# )
# 
# poros_F1 <- registrar_region_poros(
#   datos = F1,
#   nombre = "Ti_F1",
#   recon_inicio = 131,      
#   recon_fin = 912          
# )
# 
# poros_H1 <- registrar_region_poros(
#   datos = H1,
#   nombre = "Ti_H1",
#   recon_inicio = 47,      
#   recon_fin = 720          
# )
# 
# poros_I1 <- registrar_region_poros(
#   datos = I1,
#   nombre = "Ti_I1",
#   recon_inicio = 115,      
#   recon_fin = 912          
# )
# 
# 
# # RESUMEN DE CADA PROBETA
# 
# resumen_D1 <- resumir_protesis(
#   datos = D1,
#   nombre = "Ti_D1",
#   analisis_estable = analisis_D1,
#   region_poros = poros_D1
# )
# 
# resumen_F1 <- resumir_protesis(
#   datos = F1,
#   nombre = "Ti_F1",
#   analisis_estable = analisis_F1,
#   region_poros = poros_F1
# )
# 
# resumen_H1 <- resumir_protesis(
#   datos = H1,
#   nombre = "Ti_H1",
#   analisis_estable = analisis_H1,
#   region_poros = poros_H1
# )
# 
# resumen_I1 <- resumir_protesis(
#   datos = I1,
#   nombre = "Ti_I1",
#   analisis_estable = analisis_I1,
#   region_poros = poros_I1
# )
# 
# 
# # TABLA RESUMEN DE LAS 4 PRÓTESIS
# 
# resumen_4_protesis <- rbind(
#   resumen_D1,
#   resumen_F1,
#   resumen_H1,
#   resumen_I1
# )
# 
# print(
#   resumen_4_protesis,
#   row.names = FALSE
# )
# 
# 
# # GUARDAR RESULTADOS COMPLETOS
# 
# resultados_protesis <- list(
#   
#   Ti_D1 = list(
#     analisis_estable = analisis_D1,
#     region_poros = poros_D1
#   ),
#   
#   Ti_F1 = list(
#     analisis_estable = analisis_F1,
#     region_poros = poros_F1
#   ),
#   
#   Ti_H1 = list(
#     analisis_estable = analisis_H1,
#     region_poros = poros_H1
#   ),
#   
#   Ti_I1 = list(
#     analisis_estable = analisis_I1,
#     region_poros = poros_I1
#   )
# )
# 
# # GUARDAR EN ARCHIVO .RData
# 
# ruta_resultados <- "/Users/helenaber/Desktop/Huesos/Códigos_3D/Resultados"
# 
# save(resultados_protesis,
#   resumen_4_protesis,
#   file = file.path(
#     ruta_resultados, "resultados_protesis.RData"
#   ))
