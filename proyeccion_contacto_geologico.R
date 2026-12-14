# =============================================================================
# PROYECCION DE CONTACTOS GEOLOGICOS SOBRE UN MDE (version R)
# =============================================================================
#
# Misma logica que el Apendice 9.1 de GMDE (Allmendinger 2025), pero usando
# la convencion DIP / DIP DIRECTION en vez de rumbo con regla de la mano
# derecha.
#
# 1. Se define el plano geologico con un punto de referencia (E, N, U) sobre
#    el contacto, mas su dip direction (azimut, 0-360) y su dip (0-90).
# 2. Se calcula el vector polo (normal) al plano.
# 3. Se genera un raster "altura del plano" (z_plano) evaluando la ecuacion
#    del plano en cada celda (x, y) del MDE.
# 4. Se resta el MDE real: diff = z_plano - z_mde.
# 5. El contacto predicho es la isolinea 0 de "diff". El script extrae esa
#    linea directamente (con as.contour de terra) y la guarda como
#    SHAPEFILE DE LINEAS (contacto_geologico.shp) -- ese es el resultado
#    final que se abre en ArcGIS Pro. El raster de diferencia tambien se
#    guarda aparte, solo como respaldo / control de calidad visual.
#
# Dependencia (instalar una sola vez):
#     install.packages("terra")
#
# =============================================================================

library(terra)


# -----------------------------------------------------------------------
# 1. GEOMETRIA DEL PLANO
# -----------------------------------------------------------------------

#' Vector polo a partir de dip / dip direction
#'
#' @param dip_deg    angulo de buzamiento (0-90), desde la horizontal
#' @param dipdir_deg dip direction (0-360), azimut desde el Norte, en el
#'                    sentido hacia donde buza la capa
#' @return vector con nombres A (Este), B (Norte), C (Up) del vector normal
#'         unitario, apuntando hacia arriba (C >= 0)
vector_polo_desde_dip_dipdir <- function(dip_deg, dipdir_deg) {
  dip    <- dip_deg    * pi / 180
  dipdir <- dipdir_deg * pi / 180

  A <- sin(dip) * sin(dipdir)   # componente Este
  B <- sin(dip) * cos(dipdir)   # componente Norte
  C <- cos(dip)                 # componente Up

  c(A = A, B = B, C = C)
}


#' Vector polo a partir de 3 puntos (E, N, U) sobre el plano
#'
#' Metodo clasico del "three point problem" (igual al Apendice 9.1 de GMDE).
#' Util para contrastar con datos de campo levantados como 3 puntos en vez
#' de una medicion directa de dip/dip direction.
#'
#' @param p1,p2,p3 vectores numericos c(E, N, U)
#' @return lista con: normal (A,B,C), dip equivalente, dipdir equivalente
vector_polo_desde_3_puntos <- function(p1, p2, p3) {
  p1 <- as.numeric(p1); p2 <- as.numeric(p2); p3 <- as.numeric(p3)

  v <- p2 - p1
  u <- p3 - p1

  normal <- c(
    v[2] * u[3] - v[3] * u[2],
    v[3] * u[1] - v[1] * u[3],
    v[1] * u[2] - v[2] * u[1]
  )

  if (normal[3] < 0) normal <- -normal  # asegurar que el polo apunte arriba

  normal_unit <- normal / sqrt(sum(normal^2))
  A <- normal_unit[1]; B <- normal_unit[2]; C <- normal_unit[3]

  dip    <- acos(pmin(pmax(C, -1), 1)) * 180 / pi
  dipdir <- (atan2(A, B) * 180 / pi) %% 360

  list(normal = c(A = A, B = B, C = C), dip = dip, dipdir = dipdir)
}


# -----------------------------------------------------------------------
# 2. PROYECCION SOBRE EL MDE
# -----------------------------------------------------------------------

#' Genera el raster de diferencia (z_plano - z_mde)
#'
#' @param mde_path   ruta al MDE (GeoTIFF)
#' @param punto_ref  c(E0, N0, U0) -> punto conocido sobre el contacto
#' @param normal     c(A, B, C) -> vector polo (de las funciones de arriba)
#' @return lista con los rasters mde, z_plano y diff (objetos SpatRaster)
raster_altura_plano <- function(mde_path, punto_ref, normal) {
  mde <- rast(mde_path)

  A <- normal["A"]; B <- normal["B"]; C <- normal["C"]
  if (abs(C) < 1e-6) {
    stop("El plano es verticalmente imposible de proyectar como z=f(x,y) ",
         "(dip = 90 grados exactos). Revisa el dato de entrada.")
  }

  E0 <- punto_ref[1]; N0 <- punto_ref[2]; U0 <- punto_ref[3]

  # Coordenadas (E, N) de cada celda del MDE, en el mismo orden que values()
  coords <- crds(mde, na.rm = FALSE)
  E <- coords[, 1]
  N <- coords[, 2]

  z_plano_vals <- U0 - (A / C) * (E - E0) - (B / C) * (N - N0)

  z_plano <- rast(mde)          # mismo extent/resolucion/crs que el MDE
  values(z_plano) <- z_plano_vals

  diff <- z_plano - mde

  list(mde = mde, z_plano = z_plano, diff = diff)
}


# -----------------------------------------------------------------------
# 2b. EXTRACCION DE LA LINEA DE CONTACTO (isolinea 0) COMO SHAPEFILE
# -----------------------------------------------------------------------

#' Extrae la linea de contacto predicha a partir del raster de diferencia
#'
#' El contacto geologico corresponde a la isolinea 0 de "diff" (donde el
#' plano proyectado coincide exactamente con la superficie del MDE). Esta
#' funcion extrae esa linea y la guarda directamente como shapefile de
#' lineas (.shp), listo para abrir en ArcGIS Pro sin pasos manuales.
#'
#' @param diff_raster SpatRaster de diferencia (z_plano - z_mde)
#' @param shp_path    ruta de salida del shapefile (.shp)
#' @return objeto SpatVector con la(s) linea(s) de contacto
extraer_contacto <- function(diff_raster, shp_path) {
  contacto <- as.contour(diff_raster, levels = 0)
  writeVector(contacto, shp_path, overwrite = TRUE)
  contacto
}


#' Obtiene la cota (altura) de un punto (E, N) directamente del MDE
#'
#' Util cuando el punto de referencia se tomo con GPS/mapa (E, N conocidos)
#' pero no se midio o no se conoce con precision la cota en campo.
#'
#' @param mde_path ruta al MDE (GeoTIFF)
#' @param E, N     coordenadas del punto
#' @return la cota (numerico) extraida del MDE en esa posicion
obtener_cota_desde_mde <- function(mde_path, E, N) {
  mde <- rast(mde_path)

  # Se construye el punto como objeto espacial explicito (SpatVector), con
  # el mismo CRS del MDE -- esto es mas confiable entre versiones de terra
  # que pasar una matriz de coordenadas suelta.
  pto <- vect(data.frame(x = E, y = N), geom = c("x", "y"), crs = crs(mde))
  valor <- terra::extract(mde, pto)

  if (nrow(valor) == 0 || ncol(valor) < 2) {
    ext_mde <- as.vector(ext(mde))
    stop(
      "No se pudo extraer ningun valor del MDE para el punto (E=", E,
      ", N=", N, ").\n",
      "Extension (extent) del MDE -- xmin, xmax, ymin, ymax: ",
      paste(round(ext_mde, 1), collapse = ", "), "\n",
      "CRS del MDE: ", as.character(crs(mde, describe = TRUE)$name), "\n",
      "Verifica que tu punto E, N este dentro de ese rango de coordenadas ",
      "y en el mismo sistema de referencia."
    )
  }

  cota <- as.numeric(valor[1, 2])
  if (is.na(cota)) {
    stop("El punto (E=", E, ", N=", N, ") cae DENTRO del extent del MDE, ",
         "pero en una celda sin dato (NoData). Revisa las coordenadas.")
  }
  cota
}


# -----------------------------------------------------------------------
# 3. SELECCION DE METODO Y EJECUCION -- EDITA LOS DATOS SEGUN EL METODO
# -----------------------------------------------------------------------

mde_path       <- "C:/DATA/3PUNTOS_QGSURF/3PTS_PYTHON/MDE.tif"     # ruta a tu MDE (GeoTIFF, en UTM)
carpeta_salida <- "C:/DATA/3PUNTOS_QGSURF/3PTS_PYTHON"

cat("Como deseas definir el plano del contacto geologico?\n")
cat("  1) Con 3 puntos (E, N, U) sobre el contacto\n")
cat("  2) Con 1 punto de referencia + dip / dip direction\n")
metodo <- readline(prompt = "Elige una opcion (1 o 2): ")

sugerencia_id <- if (metodo == "1") "3puntos" else "1punto"
id_prueba <- readline(prompt = paste0(
  "Identificador para esta prueba (enter para usar '", sugerencia_id, "'): "
))
if (id_prueba == "") id_prueba <- sugerencia_id

salida_path <- file.path(carpeta_salida, paste0("PRUEBA_CONTACTO_", id_prueba, ".tif"))

if (metodo == "1") {

  cat("Ingresa las coordenadas de los 3 puntos sobre el contacto:\n")
  cat("Punto 1:\n")
  E1 <- as.numeric(readline(prompt = "  Este (E), en UTM: "))
  N1 <- as.numeric(readline(prompt = "  Norte (N), en UTM: "))
  cat("Punto 2:\n")
  E2 <- as.numeric(readline(prompt = "  Este (E), en UTM: "))
  N2 <- as.numeric(readline(prompt = "  Norte (N), en UTM: "))
  cat("Punto 3:\n")
  E3 <- as.numeric(readline(prompt = "  Este (E), en UTM: "))
  N3 <- as.numeric(readline(prompt = "  Norte (N), en UTM: "))

  cat("Conoces las cotas (m.s.n.m.) de los 3 puntos?\n")
  cat("  1) Si, las voy a escribir\n")
  cat("  2) No, extraerlas automaticamente del MDE en esos 3 puntos\n")
  opcion_cotas <- readline(prompt = "Elige una opcion (1 o 2): ")

  if (opcion_cotas == "1") {
    U1 <- as.numeric(readline(prompt = "Cota del punto 1 (m.s.n.m.): "))
    U2 <- as.numeric(readline(prompt = "Cota del punto 2 (m.s.n.m.): "))
    U3 <- as.numeric(readline(prompt = "Cota del punto 3 (m.s.n.m.): "))
  } else if (opcion_cotas == "2") {
    U1 <- obtener_cota_desde_mde(mde_path, E1, N1)
    U2 <- obtener_cota_desde_mde(mde_path, E2, N2)
    U3 <- obtener_cota_desde_mde(mde_path, E3, N3)
    cat("Cotas extraidas del MDE:\n")
    cat("  Punto 1:", round(U1, 2), "m.s.n.m.\n")
    cat("  Punto 2:", round(U2, 2), "m.s.n.m.\n")
    cat("  Punto 3:", round(U3, 2), "m.s.n.m.\n")
  } else {
    stop("Opcion no valida. Elige 1 o 2 y vuelve a correr el script.")
  }

  p1 <- c(E1, N1, U1)
  p2 <- c(E2, N2, U2)
  p3 <- c(E3, N3, U3)

  resultado_polo   <- vector_polo_desde_3_puntos(p1, p2, p3)
  normal           <- resultado_polo$normal
  punto_referencia <- p1  # se usa p1 como punto de referencia para proyectar

  cat("Dip calculado a partir de los 3 puntos:", round(resultado_polo$dip, 1), "grados\n")
  cat("Dip direction calculado:", round(resultado_polo$dipdir, 1), "grados\n")

} else if (metodo == "2") {

  cat("Ingresa las coordenadas del punto de referencia sobre el contacto:\n")
  E_ref <- as.numeric(readline(prompt = "  Este (E), en UTM: "))
  N_ref <- as.numeric(readline(prompt = "  Norte (N), en UTM: "))

  cat("Conoces la cota (altura, m.s.n.m.) del punto de referencia?\n")
  cat("  1) Si, la voy a escribir\n")
  cat("  2) No, extraerla automaticamente del MDE en ese punto\n")
  opcion_cota <- readline(prompt = "Elige una opcion (1 o 2): ")

  if (opcion_cota == "1") {
    U_ref <- as.numeric(readline(prompt = "Escribe la cota (m.s.n.m.): "))
  } else if (opcion_cota == "2") {
    U_ref <- obtener_cota_desde_mde(mde_path, E_ref, N_ref)
    cat("Cota extraida del MDE:", round(U_ref, 2), "m.s.n.m.\n")
  } else {
    stop("Opcion no valida. Elige 1 o 2 y vuelve a correr el script.")
  }

  punto_referencia <- c(E_ref, N_ref, U_ref)

  cat("Ingresa la actitud del plano medida en campo (convencion: direccion/buzamiento):\n")
  dip_direction <- as.numeric(readline(prompt = "  Dip direction (0-360 grados): "))
  dip           <- as.numeric(readline(prompt = "  Dip / buzamiento (0-90 grados): "))

  normal <- vector_polo_desde_dip_dipdir(dip, dip_direction)

} else {
  stop("Opcion no valida. Elige 1 o 2 y vuelve a correr el script.")
}

cat("Vector polo (E,N,U):", normal, "\n")

resultado <- raster_altura_plano(mde_path, punto_referencia, normal)

# Raster de diferencia: se guarda como respaldo / control de calidad,
# util para revisar visualmente donde el plano queda por encima o por
# debajo del terreno, pero YA NO es el resultado final que necesitas.
writeRaster(resultado$diff, salida_path, overwrite = TRUE)
cat("Raster de diferencia (control de calidad) guardado en:", salida_path, "\n")

# Shapefile de lineas: este es el resultado final, el contacto geologico
# predicho, listo para abrir directamente en ArcGIS Pro.
contacto_path <- file.path(carpeta_salida, paste0("contacto_", id_prueba, ".shp"))
contacto <- extraer_contacto(resultado$diff, contacto_path)
cat("Linea de contacto geologico guardada en:", contacto_path, "\n")
cat("Abrela directamente en ArcGIS Pro; ya no necesitas correr Contour",
    "manualmente.\n")
