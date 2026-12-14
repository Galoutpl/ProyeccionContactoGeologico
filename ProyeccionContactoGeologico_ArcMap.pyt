# -*- coding: utf-8 -*-
"""
PROYECCION DE CONTACTOS GEOLOGICOS SOBRE UN MDE
Python Toolbox (.pyt) para ARCMAP 10.x (Python 2.7)

Carrera de Geologia - UTPL
PhD. Galo Guaman Jaramillo

Metodologia basada en las formulas de Richard W. Allmendinger
(Guia GMDE Desktop v.10.3 -- Allmendinger, 2025)

Define un plano geologico por 3 puntos (exacto), por 6 o mas puntos
(ajuste por minimos cuadrados, cargados desde un archivo TXT), o por
1 punto + dip/dip direction, lo proyecta sobre un MDE, y extrae la linea
de contacto predicha (isolinea 0 de la diferencia plano-terreno). El
shapefile de salida incluye el DIP y DIP_DIR del plano como atributos.

FORMATO DEL ARCHIVO TXT PARA EL METODO DE 6 O MAS PUNTOS:
  Archivo de texto delimitado por TABULACIONES, con 4 columnas:
      Nro    X            Y             Z (opcional)
      1      699022.0     9563481.0     2058.91
      2      698634.0     9563860.0     2179.79
      3      698866.27    9563599.15
      ...
  La columna Z se puede dejar vacia (como en la fila 3 del ejemplo) para
  que esa cota se calcule automaticamente a partir del MDE. La primera
  fila puede ser un encabezado de texto (Nro, X, Y, Z) -- se detecta y
  se ignora automaticamente.

COMO CARGARLA EN ARCMAP:
  1. Panel ArcToolbox > clic derecho > Add Toolbox
  2. Selecciona este archivo .pyt
  3. La herramienta "Proyectar Contacto Geologico" aparece lista.

Requiere la extension Spatial Analyst activa (Customize > Extensions).
"""

from __future__ import division

import arcpy
import numpy as np
import math
import tempfile
import os
import uuid


class Toolbox(object):
    def __init__(self):
        self.label = "Proyeccion de Contactos Geologicos - UTPL"
        self.alias = "contactos_geologicos_utpl"
        self.tools = [ProyectarContacto]


class ProyectarContacto(object):

    def __init__(self):
        self.label = "Proyectar Contacto Geologico"
        self.description = (
            "Carrera de Geologia - UTPL. PhD. Galo Guaman Jaramillo. "
            "Proyecta un plano geologico (3 puntos exactos, 6 o mas "
            "puntos por ajuste de minimos cuadrados desde un TXT, o "
            "1 punto + dip/dip direction) sobre un MDE (GeoTIFF), y "
            "extrae la linea de contacto predicha, con el DIP y DIP_DIR "
            "del plano incluidos como atributos. Metodologia basada en "
            "las formulas de Richard W. Allmendinger "
            "(Guia GMDE Desktop v.10.3, 2025)."
        )
        self.canRunInBackground = False

    def getParameterInfo(self):

        p_dem = arcpy.Parameter(
            displayName="MDE de entrada (formato GeoTIFF .tif)",
            name="in_dem", datatype="GPRasterLayer",
            parameterType="Required", direction="Input")

        p_metodo = arcpy.Parameter(
            displayName="Metodo para definir el plano",
            name="metodo", datatype="GPString",
            parameterType="Required", direction="Input")
        p_metodo.filter.type = "ValueList"
        p_metodo.filter.list = ["3 puntos", "6 puntos (ajuste, desde TXT)",
                                 "1 punto + dip/dip direction"]
        p_metodo.value = "1 punto + dip/dip direction"

        # --- Metodo: 3 puntos (campos individuales compactos) ---
        cat_3p = "Metodo: 3 puntos (plano exacto)"

        p_txt_3p = arcpy.Parameter(
            displayName="Cargar los 3 puntos desde archivo TXT (opcional -- 3 lineas: X,Y,Z)",
            name="txt_3p", datatype="DEFile",
            parameterType="Optional", direction="Input", category=cat_3p)
        p_txt_3p.filter.list = ["txt"]

        params_3p = [p_txt_3p]
        for i in (1, 2, 3):
            pe = arcpy.Parameter(displayName="Punto {0} - Este X".format(i),
                                  name="E{0}".format(i), datatype="GPDouble",
                                  parameterType="Optional", direction="Input",
                                  category=cat_3p)
            pn = arcpy.Parameter(displayName="Punto {0} - Norte Y".format(i),
                                  name="N{0}".format(i), datatype="GPDouble",
                                  parameterType="Optional", direction="Input",
                                  category=cat_3p)
            pu = arcpy.Parameter(
                displayName="Punto {0} - Cota Z (vacio = calcular del MDE)".format(i),
                name="U{0}".format(i), datatype="GPDouble",
                parameterType="Optional", direction="Input", category=cat_3p)
            params_3p.extend([pe, pn, pu])

        # --- Metodo: 6 o mas puntos, SOLO por archivo TXT ---
        cat_6p = "Metodo: 6 o mas puntos (ajuste, desde TXT)"

        p_txt_6p = arcpy.Parameter(
            displayName=(
                "Archivo TXT delimitado por TABULACIONES, columnas: "
                "Nro, X, Y, Z (Z opcional -- vacio = calcular del MDE)"
            ),
            name="txt_6p", datatype="DEFile",
            parameterType="Optional", direction="Input", category=cat_6p)
        p_txt_6p.filter.list = ["txt"]

        # --- Metodo: 1 punto + dip/dip direction (campos individuales compactos) ---
        cat_1p = "Metodo: 1 punto + dip/dip direction"

        p_eref = arcpy.Parameter(displayName="Punto de referencia - Este X",
                                  name="E_ref", datatype="GPDouble",
                                  parameterType="Optional", direction="Input",
                                  category=cat_1p)
        p_nref = arcpy.Parameter(displayName="Punto de referencia - Norte Y",
                                  name="N_ref", datatype="GPDouble",
                                  parameterType="Optional", direction="Input",
                                  category=cat_1p)
        p_uref = arcpy.Parameter(displayName="Cota Z (vacio = calcular del MDE)",
                                  name="U_ref", datatype="GPDouble",
                                  parameterType="Optional", direction="Input",
                                  category=cat_1p)
        p_dipdir = arcpy.Parameter(displayName="Dip direction (0-360 grados)",
                                    name="dip_direction", datatype="GPDouble",
                                    parameterType="Optional", direction="Input",
                                    category=cat_1p)
        p_dip = arcpy.Parameter(displayName="Dip / buzamiento (0-90 grados)",
                                 name="dip", datatype="GPDouble",
                                 parameterType="Optional", direction="Input",
                                 category=cat_1p)

        # --- Salidas ---
        p_out_line = arcpy.Parameter(
            displayName="Linea de contacto geologico (salida -- incluye campos DIP y DIP_DIR)",
            name="out_line", datatype="DEFeatureClass",
            parameterType="Required", direction="Output")

        p_out_diff = arcpy.Parameter(
            displayName="Raster de diferencia -- control de calidad (opcional)",
            name="out_diff", datatype="DERasterDataset",
            parameterType="Optional", direction="Output")

        params = [p_dem, p_metodo]
        params.extend(params_3p)                                    # 2-11  (txt + 9 campos)
        params.append(p_txt_6p)                                      # 12
        params.extend([p_eref, p_nref, p_uref, p_dipdir, p_dip])     # 13-17
        params.extend([p_out_line, p_out_diff])                      # 18-19
        return params

    def updateParameters(self, parameters):
        """Activa/desactiva los campos segun el metodo elegido, y llena
        los campos de 3 puntos automaticamente si se selecciono un TXT."""

        metodo = parameters[1].value
        p_txt_3p = parameters[2]
        campos_3p = parameters[3:12]      # E1,N1,U1,...,E3,N3,U3
        p_txt_6p = parameters[12]
        campos_1p = parameters[13:18]     # E_ref..dip

        p_txt_3p.enabled = (metodo == "3 puntos")
        for p in campos_3p:
            p.enabled = (metodo == "3 puntos")
        p_txt_6p.enabled = (metodo == "6 puntos (ajuste, desde TXT)")
        for p in campos_1p:
            p.enabled = (metodo == "1 punto + dip/dip direction")

        self._cargar_3_puntos_desde_txt(p_txt_3p, campos_3p)

        return

    def updateMessages(self, parameters):
        """Exige el archivo TXT cuando se elige el metodo de 6 puntos."""
        metodo = parameters[1].value
        p_txt_6p = parameters[12]
        if metodo == "6 puntos (ajuste, desde TXT)" and not p_txt_6p.valueAsText:
            p_txt_6p.setErrorMessage(
                "Debes seleccionar un archivo TXT con los puntos para este metodo."
            )
        return

    def _cargar_3_puntos_desde_txt(self, p_txt, campos_3p):
        """Lee un archivo TXT (3 lineas: X,Y,Z separados por coma) y
        llena los 9 campos individuales de 3 puntos. Solo relee si el
        archivo cambio."""
        ultimo = getattr(self, "_ultimo_txt_3p", None)
        if p_txt.valueAsText and p_txt.valueAsText != ultimo:
            self._ultimo_txt_3p = p_txt.valueAsText
            try:
                lineas = []
                with open(p_txt.valueAsText, "r") as f:
                    for linea in f:
                        linea = linea.strip()
                        if linea:
                            lineas.append(linea)
                if len(lineas) >= 3:
                    for i in range(3):
                        partes = [x.strip() for x in lineas[i].replace(";", ",").split(",")]
                        if len(partes) >= 2:
                            campos_3p[i * 3].value = float(partes[0])      # E
                            campos_3p[i * 3 + 1].value = float(partes[1])  # N
                            if len(partes) >= 3 and partes[2] != "":
                                campos_3p[i * 3 + 2].value = float(partes[2])  # U
            except Exception:
                pass

    @staticmethod
    def _leer_puntos_desde_txt_tabulado(ruta_txt):
        """Lee el archivo TXT delimitado por tabulaciones del metodo de
        6 o mas puntos. Columnas esperadas: Nro, X, Y, Z (Z opcional).
        Si la primera fila no se puede interpretar como numeros, se
        asume que es un encabezado y se ignora."""
        puntos = []  # cada elemento: (X, Y, Z_o_None)
        with open(ruta_txt, "r") as f:
            for numero_linea, linea in enumerate(f):
                linea = linea.strip()
                if not linea:
                    continue
                columnas = linea.split("\t")
                if len(columnas) < 3:
                    # tolera tambien espacios/comas si el archivo no
                    # quedo perfectamente tabulado
                    columnas = [c for c in linea.replace(",", "\t").split() if c != ""]
                if len(columnas) < 3:
                    continue

                # columnas esperadas: Nro, X, Y, Z(opcional)
                try:
                    x_val = float(columnas[1])
                    y_val = float(columnas[2])
                except ValueError:
                    if numero_linea == 0:
                        continue  # primera fila = encabezado, se ignora
                    else:
                        raise Exception(
                            "No se pudo interpretar la linea {0} del archivo: "
                            "'{1}'".format(numero_linea + 1, linea)
                        )

                z_val = None
                if len(columnas) >= 4 and columnas[3].strip() != "":
                    try:
                        z_val = float(columnas[3])
                    except ValueError:
                        z_val = None

                puntos.append((x_val, y_val, z_val))

        return puntos

    def isLicensed(self):
        return True

    # -------------------------------------------------------------------
    # FUNCIONES DEL MODELO
    # -------------------------------------------------------------------

    @staticmethod
    def normal_desde_dip_dipdir(dip_deg, dipdir_deg):
        dip = math.radians(dip_deg)
        dipdir = math.radians(dipdir_deg)
        A = math.sin(dip) * math.sin(dipdir)   # Este
        B = math.sin(dip) * math.cos(dipdir)   # Norte
        C = math.cos(dip)                       # Up
        return A, B, C

    @staticmethod
    def normal_desde_3_puntos(p1, p2, p3):
        p1 = np.array(p1, dtype=float)
        p2 = np.array(p2, dtype=float)
        p3 = np.array(p3, dtype=float)
        v = p2 - p1
        u = p3 - p1
        normal = np.cross(v, u)
        if normal[2] < 0:
            normal = -normal
        normal_unit = normal / np.linalg.norm(normal)
        A, B, C = normal_unit
        dip = math.degrees(math.acos(min(max(C, -1.0), 1.0)))
        dipdir = math.degrees(math.atan2(A, B)) % 360
        return (A, B, C), dip, dipdir

    @staticmethod
    def normal_por_minimos_cuadrados(puntos):
        """
        Ajusta el mejor plano posible a una nube de puntos (n >= 3) por
        minimos cuadrados (SVD sobre los puntos centrados en su centroide).
        Con exactamente 3 puntos da el mismo resultado que el metodo del
        producto cruz.
        """
        pts = np.array(puntos, dtype=float)
        centroide = pts.mean(axis=0)
        pts_centrados = pts - centroide

        _, _, vt = np.linalg.svd(pts_centrados)
        normal = vt[-1]
        if normal[2] < 0:
            normal = -normal
        normal_unit = normal / np.linalg.norm(normal)
        A, B, C = normal_unit

        dip = math.degrees(math.acos(min(max(C, -1.0), 1.0)))
        dipdir = math.degrees(math.atan2(A, B)) % 360

        distancias = np.dot(pts_centrados, normal_unit)
        rms_residual = float(np.sqrt(np.mean(distancias ** 2)))

        return (A, B, C), dip, dipdir, centroide, rms_residual

    @staticmethod
    def cota_desde_array(dem_arr, mask_nodata, extent, cellsize_x, cellsize_y, E, N):
        nrows, ncols = dem_arr.shape
        col = int((E - extent.XMin) / cellsize_x)
        row = int((extent.YMax - N) / cellsize_y)

        if row < 0 or row >= nrows or col < 0 or col >= ncols:
            raise Exception(
                "El punto (E={0}, N={1}) esta fuera del area del MDE. "
                "Extent del MDE -- xmin:{2:.1f}, xmax:{3:.1f}, "
                "ymin:{4:.1f}, ymax:{5:.1f}".format(
                    E, N, extent.XMin, extent.XMax, extent.YMin, extent.YMax
                )
            )
        if mask_nodata[row, col]:
            raise Exception(
                "El punto (E={0}, N={1}) cae en una celda sin dato "
                "(NoData) del MDE.".format(E, N)
            )
        return float(dem_arr[row, col])

    # -------------------------------------------------------------------
    # EJECUCION
    # -------------------------------------------------------------------

    def execute(self, parameters, messages):

        arcpy.CheckOutExtension("Spatial")
        from arcpy.sa import Contour

        in_dem = parameters[0].valueAsText
        metodo = parameters[1].valueAsText

        dem_raster = arcpy.Raster(in_dem)
        extent = dem_raster.extent
        sr = dem_raster.spatialReference
        cellsize_x = dem_raster.meanCellWidth
        cellsize_y = dem_raster.meanCellHeight

        messages.addMessage("Cargando el MDE en memoria...")
        NODATA_SENTINEL = -9999.0
        dem_arr_raw = arcpy.RasterToNumPyArray(dem_raster, nodata_to_value=NODATA_SENTINEL)
        mask_nodata = (dem_arr_raw == NODATA_SENTINEL)
        dem_arr = dem_arr_raw.astype(np.float64)
        nrows, ncols = dem_arr.shape

        # Coordenadas (E, N) de cada celda, mismo orden que dem_arr
        cols_idx, rows_idx = np.meshgrid(np.arange(ncols), np.arange(nrows))
        E = extent.XMin + (cols_idx + 0.5) * cellsize_x
        N = extent.YMax - (rows_idx + 0.5) * cellsize_y

        # --- Definicion del plano segun el metodo ---
        if metodo == "3 puntos":

            E1, N1, U1 = parameters[3].value, parameters[4].value, parameters[5].value
            E2, N2, U2 = parameters[6].value, parameters[7].value, parameters[8].value
            E3, N3, U3 = parameters[9].value, parameters[10].value, parameters[11].value

            if U1 is None:
                U1 = self.cota_desde_array(dem_arr, mask_nodata, extent, cellsize_x, cellsize_y, E1, N1)
            if U2 is None:
                U2 = self.cota_desde_array(dem_arr, mask_nodata, extent, cellsize_x, cellsize_y, E2, N2)
            if U3 is None:
                U3 = self.cota_desde_array(dem_arr, mask_nodata, extent, cellsize_x, cellsize_y, E3, N3)

            p1, p2, p3 = (E1, N1, U1), (E2, N2, U2), (E3, N3, U3)
            (A, B, C), dip_calc, dipdir_calc = self.normal_desde_3_puntos(p1, p2, p3)
            E0, N0, U0 = p1

            messages.addMessage(
                "Dip calculado a partir de los 3 puntos: {0:.1f} grados".format(dip_calc)
            )
            messages.addMessage(
                "Dip direction calculado: {0:.1f} grados".format(dipdir_calc)
            )

        elif metodo == "6 puntos (ajuste, desde TXT)":

            ruta_txt = parameters[12].valueAsText
            if not ruta_txt:
                raise Exception(
                    "Debes seleccionar un archivo TXT con los puntos para este metodo."
                )

            puntos_txt = self._leer_puntos_desde_txt_tabulado(ruta_txt)
            if len(puntos_txt) < 3:
                raise Exception(
                    "Se necesitan al menos 3 puntos validos en el archivo TXT "
                    "para el ajuste por minimos cuadrados (se encontraron {0})."
                    .format(len(puntos_txt))
                )

            puntos = []
            for (Ei, Ni, Zi) in puntos_txt:
                Ui = Zi
                if Ui is None:
                    Ui = self.cota_desde_array(dem_arr, mask_nodata, extent,
                                                cellsize_x, cellsize_y, Ei, Ni)
                puntos.append((Ei, Ni, Ui))

            (A, B, C), dip_calc, dipdir_calc, centroide, rms = \
                self.normal_por_minimos_cuadrados(puntos)
            E0, N0, U0 = centroide

            messages.addMessage(
                "Numero de puntos usados en el ajuste: {0}".format(len(puntos))
            )
            messages.addMessage(
                "Dip calculado (ajuste por minimos cuadrados): {0:.1f} grados".format(dip_calc)
            )
            messages.addMessage(
                "Dip direction calculado: {0:.1f} grados".format(dipdir_calc)
            )
            messages.addMessage(
                "Calidad del ajuste (RMS residual): {0:.2f} m -- "
                "entre mas cerca de 0, mejor".format(rms)
            )

        else:

            E_ref = parameters[13].value
            N_ref = parameters[14].value
            U_ref = parameters[15].value
            dip_direction_in = parameters[16].value
            dip_in = parameters[17].value

            if U_ref is None:
                U_ref = self.cota_desde_array(dem_arr, mask_nodata, extent, cellsize_x, cellsize_y, E_ref, N_ref)

            A, B, C = self.normal_desde_dip_dipdir(dip_in, dip_direction_in)
            E0, N0, U0 = E_ref, N_ref, U_ref
            dip_calc = dip_in
            dipdir_calc = dip_direction_in

        if abs(C) < 1e-6:
            raise Exception(
                "El plano es verticalmente imposible de proyectar "
                "(dip = 90 grados exactos)."
            )

        # --- Proyeccion sobre el MDE ---
        messages.addMessage("Proyectando el plano sobre el MDE...")
        z_plano = U0 - (A / C) * (E - E0) - (B / C) * (N - N0)
        diff_arr = (z_plano - dem_arr).astype(np.float32)
        diff_arr[mask_nodata] = NODATA_SENTINEL  # celdas sin dato en el MDE original

        lower_left = arcpy.Point(extent.XMin, extent.YMin)
        diff_raster = arcpy.NumPyArrayToRaster(
            diff_arr, lower_left, cellsize_x, cellsize_y,
            value_to_nodata=NODATA_SENTINEL
        )

        # Se guarda PRIMERO en un espacio temporal -- DefineProjection no
        # funciona de forma confiable sobre un raster que aun esta solo en
        # memoria (sin guardar), asi que el orden importa. Se usa la carpeta
        # temporal del sistema operativo directamente, para no depender de
        # que la geodatabase por defecto de ArcMap exista o sea valida.
        messages.addMessage("Guardando raster temporal de control...")
        scratch_diff_path = os.path.join(
            tempfile.gettempdir(),
            "diff_temp_{0}.tif".format(uuid.uuid4().hex[:8])
        )
        diff_raster.save(scratch_diff_path)

        # Ahora si, se define la proyeccion sobre el archivo ya guardado.
        arcpy.DefineProjection_management(scratch_diff_path, sr)
        diff_raster_persistido = arcpy.Raster(scratch_diff_path)

        out_diff = parameters[19].valueAsText
        if out_diff:
            arcpy.CopyRaster_management(scratch_diff_path, out_diff)
            messages.addMessage("Raster de diferencia guardado en: {0}".format(out_diff))

        # --- Extraccion de la linea de contacto (isolinea 0) ---
        messages.addMessage("Extrayendo la linea de contacto...")
        out_line = parameters[18].valueAsText

        valores_validos = diff_arr[diff_arr != NODATA_SENTINEL]
        if valores_validos.size == 0:
            raise Exception("El raster de diferencia no tiene celdas validas.")
        rango = float(np.max(valores_validos) - np.min(valores_validos))
        intervalo_grande = max(rango * 10, 1000)  # asegura que solo salga la isolinea 0

        Contour(diff_raster_persistido, out_line, intervalo_grande, 0)

        # --- Agregar DIP y DIP_DIR como atributos del plano al shapefile ---
        messages.addMessage("Agregando los campos DIP y DIP_DIR al shapefile de salida...")
        arcpy.AddField_management(out_line, "DIP", "DOUBLE")
        arcpy.AddField_management(out_line, "DIP_DIR", "DOUBLE")
        with arcpy.da.UpdateCursor(out_line, ["DIP", "DIP_DIR"]) as cursor:
            for fila in cursor:
                fila[0] = dip_calc
                fila[1] = dipdir_calc
                cursor.updateRow(fila)

        messages.addMessage("Linea de contacto guardada en: {0}".format(out_line))
        messages.addMessage(
            "DIP = {0:.1f} / DIP_DIR = {1:.1f} agregados como atributos.".format(
                dip_calc, dipdir_calc
            )
        )

        arcpy.CheckInExtension("Spatial")
        return
