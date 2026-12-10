library(imager)

# UMBRAL GLOBAL DE OTSU

umbral_otsu <- function(img, n_bins = 256) {

  valores <- as.numeric(img)

  if (length(valores) == 0 || all(!is.finite(valores))) {
    stop("La imagen no contiene valores válidos.")
  }

  valores <- valores[is.finite(valores)]

  min_val <- min(valores)
  max_val <- max(valores)

  if (max_val <= min_val) {
    stop("La imagen es constante; no se puede calcular el umbral de Otsu.")
  }

  breaks <- seq(
    min_val,
    max_val,
    length.out = n_bins + 1
  )

  h <- hist(
    valores,
    breaks = breaks,
    plot = FALSE,
    include.lowest = TRUE,
    right = FALSE
  )

  p <- h$counts / sum(h$counts)
  centros <- h$mids

  omega <- cumsum(p)
  mu <- cumsum(p * centros)
  mu_total <- sum(p * centros)

  var_entre <- (
    mu_total * omega - mu
  )^2 / (
    omega * (1 - omega)
  )

  var_entre[!is.finite(var_entre)] <- NA_real_

  indice <- which.max(var_entre)

  if (length(indice) == 0 || is.na(indice)) {
    stop("No se pudo calcular un umbral de Otsu válido.")
  }

  centros[indice]
}


# PERFIL RADIAL DE INTENSIDADES

perfil_radial <- function(
    img,
    cy,
    cx,
    r_max,
    n_bins = 250
) {

  if (!is.finite(r_max) || r_max <= 0) {
    stop("r_max debe ser positivo.")
  }

  yy <- row(img)
  xx <- col(img)

  rad <- sqrt(
    (xx - cx)^2 +
    (yy - cy)^2
  )

  breaks <- seq(
    0,
    r_max,
    length.out = n_bins + 1
  )

  bin <- cut(
    rad,
    breaks = breaks,
    include.lowest = TRUE,
    labels = FALSE
  )

  medias <- tapply(
    as.numeric(img),
    bin,
    mean,
    na.rm = TRUE
  )

  radios <- (
    breaks[-1] +
    breaks[-length(breaks)]
  ) / 2

  perfil <- rep(
    NA_real_,
    n_bins
  )

  if (length(medias) > 0) {
    perfil[as.integer(names(medias))] <- medias
  }

  data.frame(
    radio_px = radios,
    intensidad_media = perfil
  )
}


# DETECCIÓN DEL ROI DE LA PROBETA

detectar_roi_probeta <- function(
    img,
    dx_um = NA_real_,
    sigma = 12,
    margen_px = 8,
    n_bins = 250
) {

  # Preparar imagen

  if (is.null(dim(img)) || length(dim(img)) != 2) {
    stop("img debe ser una matriz 2D.")
  }

  img <- matrix(
    as.numeric(img),
    nrow = nrow(img),
    ncol = ncol(img)
  )


  # Suavizado gaussiano

  img_cimg <- imager::as.cimg(img)

  img_suave_cimg <- imager::isoblur(
    img_cimg,
    sigma = sigma
  )

  img_suave <- as.matrix(
    img_suave_cimg
  )


  # Umbral global de Otsu

  t_otsu <- umbral_otsu(
    img_suave
  )

  mask_otsu <- img_suave > t_otsu

  if (!any(mask_otsu)) {
    stop("Otsu no detectó ninguna región candidata a probeta.")
  }


  # Mayor componente conexa

  mask_cimg <- imager::as.cimg(
    mask_otsu * 1
  )

  lab_cimg <- imager::label(
    mask_cimg,
    high_connectivity = TRUE
  )

  lab <- as.matrix(
    lab_cimg
  )

  ids <- unique(
    lab[mask_otsu]
  )

  ids <- ids[is.finite(ids)]

  if (length(ids) == 0) {
    stop("No se encontraron componentes conexas válidas.")
  }

  areas <- sapply(
    ids,
    function(id) {
      sum(mask_otsu & lab == id)
    }
  )

  id_mayor <- ids[
    which.max(areas)
  ]

  mask_mayor <- mask_otsu &
    lab == id_mayor


  # Rellenar agujeros internos

  fondo <- !mask_mayor

  fondo_cimg <- imager::as.cimg(
    fondo * 1
  )

  lab_fondo_cimg <- imager::label(
    fondo_cimg,
    high_connectivity = FALSE
  )

  lab_fondo <- as.matrix(
    lab_fondo_cimg
  )

  etiquetas_borde <- unique(
    c(
      lab_fondo[1, ],
      lab_fondo[nrow(lab_fondo), ],
      lab_fondo[, 1],
      lab_fondo[, ncol(lab_fondo)]
    )
  )

  fondo_conectado_borde <- matrix(
    lab_fondo %in% etiquetas_borde,
    nrow = nrow(lab_fondo),
    ncol = ncol(lab_fondo)
  )

  agujeros <- fondo &
    !fondo_conectado_borde

  mask_rellena <- mask_mayor |
    agujeros


  # Centroide y radio grueso

  coords <- which(
    mask_rellena,
    arr.ind = TRUE
  )

  if (nrow(coords) == 0) {
    stop("La máscara detectada quedó vacía.")
  }

  cy <- mean(
    coords[, "row"]
  )

  cx <- mean(
    coords[, "col"]
  )

  area_px <- sum(
    mask_rellena
  )

  r_grueso_px <- sqrt(
    area_px / pi
  )


  # Perfil radial

  r_max_px <- min(
    cy,
    cx,
    nrow(img) - cy,
    ncol(img) - cx
  )

  perfil <- perfil_radial(
    img = img_suave,
    cy = cy,
    cx = cx,
    r_max = r_max_px,
    n_bins = n_bins
  )


  # Refinamiento del radio probeta-aire

  idx_interior <-
    perfil$radio_px <
    0.70 * r_grueso_px

  intensidad_interior <- mean(
    perfil$intensidad_media[idx_interior],
    na.rm = TRUE
  )

  limite_aire <- min(
    1.10 * r_grueso_px,
    0.98 * r_max_px
  )

  idx_aire <-
    perfil$radio_px >
    limite_aire

  intensidad_aire <- mean(
    perfil$intensidad_media[idx_aire],
    na.rm = TRUE
  )

  nivel_medio <- 0.5 * (
    intensidad_interior +
    intensidad_aire
  )

  candidatos <- which(
    perfil$radio_px >
      0.70 * r_grueso_px &
      perfil$intensidad_media <
      nivel_medio
  )

  if (length(candidatos) == 0) {

    r_refinado_px <- r_grueso_px

  } else {

    r_refinado_px <-
      perfil$radio_px[
        candidatos[1]
      ]
  }


  # ROI final

  mask_forma_cimg <- imager::as.cimg(
    mask_rellena * 1
  )

  elemento <- imager::px.circle(
    margen_px
  )

  mask_roi_cimg <- imager::erode(
    mask_forma_cimg,
    elemento
  )

  mask_roi <- as.matrix(
    mask_roi_cimg
  ) > 0

  if (!any(mask_roi)) {
    stop("El ROI final quedó vacío después de la erosión.")
  }


  # Centro del ROI final

  coords_roi <- which(
    mask_roi,
    arr.ind = TRUE
  )

  cx_roi <- mean(
    coords_roi[, "col"]
  )

  cy_roi <- mean(
    coords_roi[, "row"]
  )



  resultado <- list(

    # Máscaras
    mask = mask_roi,
    mask_detectada = mask_rellena,
    mask_otsu = mask_otsu,

    # Centros
    centro_x_px = cx,
    centro_y_px = cy,
    centro_roi_x_px = cx_roi,
    centro_roi_y_px = cy_roi,

    # Tamaño
    area_px = area_px,
    radio_grueso_px = r_grueso_px,
    radio_refinado_px = r_refinado_px,

    # Diagnóstico de intensidad
    umbral_otsu = t_otsu,
    intensidad_interior = intensidad_interior,
    intensidad_aire = intensidad_aire,
    nivel_medio = nivel_medio,

    # Diagnóstico morfológico
    n_agujeros_px = sum(agujeros),
    margen_px = margen_px,

    # Perfil radial
    perfil = perfil
  )

  if (!is.na(dx_um)) {

    resultado$radio_grueso_um <-
      r_grueso_px * dx_um

    resultado$radio_refinado_um <-
      r_refinado_px * dx_um

    resultado$margen_um <-
      margen_px * dx_um
  }

  return(resultado)
}


# FUNCIÓN AUXILIAR DE VISUALIZACIÓN

visualizar_roi <- function(
    img,
    roi,
    titulo = "ROI detectado"
) {

  if (is.null(roi$mask)) {
    stop("El objeto roi debe contener roi$mask.")
  }

  img_plot <- t(
    img[nrow(img):1, ]
  )

  image(
    x = 1:ncol(img),
    y = 1:nrow(img),
    z = img_plot,
    col = gray(seq(0, 1, length.out = 256)),
    axes = FALSE,
    asp = 1,
    useRaster = TRUE,
    main = titulo
  )

  cont <- contourLines(
    x = 1:ncol(roi$mask),
    y = 1:nrow(roi$mask),
    z = t(
      roi$mask[nrow(roi$mask):1, ] * 1
    ),
    levels = 0.5
  )

  for (cc in cont) {
    lines(
      cc$x,
      cc$y,
      lwd = 2
    )
  }

  invisible(cont)
}


