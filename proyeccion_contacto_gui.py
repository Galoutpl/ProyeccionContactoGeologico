# -*- coding: utf-8 -*-
"""
PROYECCION DE CONTACTOS GEOLOGICOS SOBRE UN MDE
Programa independiente con interfaz grafica (no requiere ArcGIS Pro ni ArcMap)

Misma logica ya validada (contra QGSurf) en las versiones de R y ArcMap.

DEPENDENCIAS (instalar una sola vez):
    pip install rasterio numpy scikit-image pyshp

COMO CONVERTIRLO EN UN .EXE: ver README.md.
"""

import math
import os
import sys

# --- Proteccion para apps empaquetadas con --windowed (sin consola) ---
# Cuando no hay consola, sys.stdout/stderr pueden quedar en None. Algunas
# librerias (rasterio/GDAL) intentan escribir advertencias ahi, y eso
# provoca un cierre inmediato y silencioso del programa al arrancar.
# Se redirige a un "hueco negro" seguro en ese caso.
if sys.stdout is None:
    sys.stdout = open(os.devnull, "w")
if sys.stderr is None:
    sys.stderr = open(os.devnull, "w")

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext

# ---------------------------------------------------------------------------
# PANTALLA DE CARGA (splash screen)
# ---------------------------------------------------------------------------
# rasterio/scikit-image tardan unos segundos en importarse (traen consigo
# GDAL y otras librerias pesadas). Se muestra una ventana simple con una
# barra de progreso indeterminada MIENTRAS esas librerias se cargan, para
# que quede claro que el programa esta iniciando y no que esta "colgado".
_splash = tk.Tk()
_splash.overrideredirect(True)  # sin bordes ni barra de titulo
_splash.configure(bg="white")

_ancho_splash, _alto_splash = 380, 140
_x = (_splash.winfo_screenwidth() - _ancho_splash) // 2
_y = (_splash.winfo_screenheight() - _alto_splash) // 2
_splash.geometry("{}x{}+{}+{}".format(_ancho_splash, _alto_splash, _x, _y))

tk.Label(_splash, text="Proyeccion de Contactos Geologicos",
         font=("Segoe UI", 11, "bold"), bg="white").pack(pady=(20, 4))
tk.Label(_splash, text="Cargando, por favor espere...",
         font=("Segoe UI", 9), bg="white").pack(pady=(0, 12))
_barra_splash = ttk.Progressbar(_splash, mode="indeterminate", length=280)
_barra_splash.pack(pady=4)
_barra_splash.start(12)

_splash.update()  # fuerza a que la ventana se dibuje YA, antes de seguir

# --- Importaciones pesadas (esto es lo que tarda) ---
import numpy as np
import rasterio
from rasterio.transform import xy
from skimage import measure
import shapefile  # pyshp

_barra_splash.stop()
_splash.destroy()


# =============================================================================
# FUNCIONES DEL MODELO (identicas a las versiones ya validadas)
# =============================================================================

def vector_polo_desde_dip_dipdir(dip_deg, dipdir_deg):
    dip = math.radians(dip_deg)
    dipdir = math.radians(dipdir_deg)
    A = math.sin(dip) * math.sin(dipdir)
    B = math.sin(dip) * math.cos(dipdir)
    C = math.cos(dip)
    return A, B, C


def vector_polo_desde_3_puntos(p1, p2, p3):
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


def vector_polo_por_minimos_cuadrados(puntos):
    """
    Ajusta el mejor plano posible a una nube de puntos (n >= 3) por minimos
    cuadrados (metodo estandar: SVD sobre los puntos centrados en su
    centroide -- equivalente a un analisis de componentes principales).
    Con exactamente 3 puntos, da el mismo resultado exacto que el metodo
    de 3 puntos por producto cruz.

    puntos: lista de tuplas (E, N, U), n >= 3
    Retorna: normal (A,B,C), dip, dipdir, centroide (E,N,U), rms_residual
             (rms_residual = que tan bien se ajustan los puntos al plano,
             en las mismas unidades que las cotas; 0 = ajuste perfecto)
    """
    pts = np.array(puntos, dtype=float)
    centroide = pts.mean(axis=0)
    pts_centrados = pts - centroide

    _, _, vt = np.linalg.svd(pts_centrados)
    normal = vt[-1]  # vector asociado al menor valor singular = normal al plano
    if normal[2] < 0:
        normal = -normal
    normal_unit = normal / np.linalg.norm(normal)
    A, B, C = normal_unit

    dip = math.degrees(math.acos(min(max(C, -1.0), 1.0)))
    dipdir = math.degrees(math.atan2(A, B)) % 360

    distancias = pts_centrados @ normal_unit
    rms_residual = float(np.sqrt(np.mean(distancias ** 2)))

    return (A, B, C), dip, dipdir, centroide, rms_residual


def cota_desde_array(arr, transform, nodata, E, N):
    row, col = rasterio.transform.rowcol(transform, E, N)
    nrows, ncols = arr.shape
    if row < 0 or row >= nrows or col < 0 or col >= ncols:
        raise ValueError(
            "El punto (E={}, N={}) esta fuera del area del MDE.".format(E, N)
        )
    val = float(arr[row, col])
    if nodata is not None and val == nodata:
        raise ValueError(
            "El punto (E={}, N={}) cae en una celda sin dato (NoData).".format(E, N)
        )
    return val


def proyectar_contacto(dem_path, metodo, out_shp, log_fn, **kw):

    log_fn("Cargando el MDE...")
    with rasterio.open(dem_path) as ds:
        arr = ds.read(1).astype(np.float64)
        nodata = ds.nodata
        transform = ds.transform
        crs = ds.crs

    mask_nodata = (arr == nodata) if nodata is not None else np.zeros(arr.shape, dtype=bool)
    nrows, ncols = arr.shape

    rows_idx, cols_idx = np.meshgrid(np.arange(nrows), np.arange(ncols), indexing="ij")
    # Coordenadas del centro de cada celda (calculo afin, siempre 2D)
    E = transform.c + transform.a * (cols_idx + 0.5) + transform.b * (rows_idx + 0.5)
    N = transform.f + transform.d * (cols_idx + 0.5) + transform.e * (rows_idx + 0.5)

    if metodo == "3 puntos":
        E1, N1, U1 = kw["E1"], kw["N1"], kw["U1"]
        E2, N2, U2 = kw["E2"], kw["N2"], kw["U2"]
        E3, N3, U3 = kw["E3"], kw["N3"], kw["U3"]

        if U1 is None:
            U1 = cota_desde_array(arr, transform, nodata, E1, N1)
        if U2 is None:
            U2 = cota_desde_array(arr, transform, nodata, E2, N2)
        if U3 is None:
            U3 = cota_desde_array(arr, transform, nodata, E3, N3)

        p1, p2, p3 = (E1, N1, U1), (E2, N2, U2), (E3, N3, U3)
        (A, B, C), dip_calc, dipdir_calc = vector_polo_desde_3_puntos(p1, p2, p3)
        E0, N0, U0 = p1
        log_fn("Dip calculado: {:.1f} grados".format(dip_calc))
        log_fn("Dip direction calculado: {:.1f} grados".format(dipdir_calc))

    elif metodo == "6 puntos":
        puntos = []
        for i in range(1, 7):
            Ei, Ni, Ui = kw["E{}".format(i)], kw["N{}".format(i)], kw["U{}".format(i)]
            if Ui is None:
                Ui = cota_desde_array(arr, transform, nodata, Ei, Ni)
            puntos.append((Ei, Ni, Ui))

        (A, B, C), dip_calc, dipdir_calc, centroide, rms = vector_polo_por_minimos_cuadrados(puntos)
        E0, N0, U0 = centroide
        log_fn("Dip calculado (ajuste de 6 puntos): {:.1f} grados".format(dip_calc))
        log_fn("Dip direction calculado: {:.1f} grados".format(dipdir_calc))
        log_fn("Calidad del ajuste (RMS residual): {:.2f} m -- entre mas cerca de 0, mejor".format(rms))

    else:
        E_ref, N_ref, U_ref = kw["E_ref"], kw["N_ref"], kw["U_ref"]
        dip, dip_direction = kw["dip"], kw["dip_direction"]

        if U_ref is None:
            U_ref = cota_desde_array(arr, transform, nodata, E_ref, N_ref)
            log_fn("Cota extraida del MDE: {:.2f}".format(U_ref))

        A, B, C = vector_polo_desde_dip_dipdir(dip, dip_direction)
        E0, N0, U0 = E_ref, N_ref, U_ref
        dip_calc, dipdir_calc = dip, dip_direction

    if abs(C) < 1e-6:
        raise ValueError("Dip = 90 grados, no se puede proyectar como z=f(x,y).")

    log_fn("Proyectando el plano sobre el MDE...")
    z_plano = U0 - (A / C) * (E - E0) - (B / C) * (N - N0)
    diff = z_plano - arr
    diff[mask_nodata] = np.nan

    log_fn("Extrayendo la linea de contacto...")
    diff_sano = np.where(np.isnan(diff), 1e9, diff)  # aleja el NoData de la isolinea 0
    contornos = measure.find_contours(diff_sano, level=0.0)

    if not contornos:
        raise ValueError(
            "No se encontro ninguna linea de contacto (diff=0) dentro del MDE. "
            "Revisa que el punto/actitud sean razonables para esta zona."
        )

    w = shapefile.Writer(out_shp, shapeType=shapefile.POLYLINE)
    w.field("id", "N")
    w.field("DIP", "N", decimal=2)
    w.field("DIP_DIR", "N", decimal=2)
    for i, contorno in enumerate(contornos):
        puntos = []
        for r, c in contorno:
            x, y = rasterio.transform.xy(transform, r, c)
            puntos.append([x, y])
        if len(puntos) >= 2:
            w.line([puntos])
            w.record(id=i, DIP=round(dip_calc, 2), DIP_DIR=round(dipdir_calc, 2))
    w.close()

    log_fn("DIP = {:.1f} / DIP_DIR = {:.1f} agregados como atributos.".format(dip_calc, dipdir_calc))

    if crs is not None:
        with open(os.path.splitext(out_shp)[0] + ".prj", "w") as f:
            f.write(crs.to_wkt())

    log_fn("Listo: {}".format(out_shp))


# =============================================================================
# INTERFAZ GRAFICA
# =============================================================================

class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Proyeccion de Contactos Geologicos - Carrera de Geologia UTPL")
        self.geometry("640x740")
        self.minsize(600, 650)

        # Icono de la ventana (reemplaza la pluma por defecto de Tkinter)
        try:
            base_dir_icon = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
            icon_png = os.path.join(base_dir_icon, "utpl_logo.png")
            if os.path.exists(icon_png):
                self._icon_img = tk.PhotoImage(file=icon_png)
                self.iconphoto(True, self._icon_img)
        except Exception:
            pass
        self._build_ui()

    def _build_ui(self):
        pad = {"padx": 8, "pady": 4}

        # --- Encabezado institucional ---
        frm_header = ttk.Frame(self)
        frm_header.pack(fill="x", padx=10, pady=(10, 0))

        # Logo de la UTPL (opcional): coloca un archivo llamado "utpl_logo.png"
        # en la misma carpeta que este script, y aparece solo. Si el programa
        # ya fue empaquetado como .exe con PyInstaller (--add-data), el logo
        # se busca en la carpeta temporal donde PyInstaller lo extrae en
        # tiempo de ejecucion (sys._MEIPASS); si no, en la carpeta del script.
        self.logo_img = None
        base_dir = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
        logo_path = os.path.join(base_dir, "utpl_logo.png")
        if os.path.exists(logo_path):
            try:
                self.logo_img = tk.PhotoImage(file=logo_path)
                # Tamano objetivo: ~45 px de ancho (aprox. 1 cm a 96 DPI)
                ancho_objetivo = 45
                factor = max(1, self.logo_img.width() // ancho_objetivo)
                if factor > 1:
                    self.logo_img = self.logo_img.subsample(factor, factor)
                # Se usa tk.Label (no ttk.Label) con el fondo forzado a
                # coincidir con el de la ventana, para que la transparencia
                # del PNG se vea limpia y no aparezca un recuadro de color.
                fondo_ventana = self.cget("bg")
                tk.Label(frm_header, image=self.logo_img,
                         bg=fondo_ventana, borderwidth=0,
                         highlightthickness=0).pack(side="left", padx=(0, 12))
            except Exception:
                pass

        frm_header_text = ttk.Frame(frm_header)
        frm_header_text.pack(side="left", fill="both", expand=True)

        ttk.Label(frm_header_text, text="Carrera de Geologia - UTPL",
                  font=("Segoe UI", 11, "bold"),
                  anchor="center", justify="center").pack(fill="x")
        ttk.Label(frm_header_text, text="Proyeccion de Contactos Geologicos",
                  font=("Segoe UI", 14, "bold"),
                  anchor="center", justify="center").pack(fill="x")
        ttk.Label(frm_header_text, text="PhD. Galo Guaman Jaramillo",
                  font=("Segoe UI", 9),
                  anchor="center", justify="center").pack(fill="x")
        ttk.Label(frm_header_text,
                  text="Metodologia basada en las formulas de Richard W. Allmendinger",
                  font=("Segoe UI", 8, "italic"),
                  anchor="center", justify="center").pack(fill="x", pady=(4, 0))
        ttk.Label(frm_header_text,
                  text="(Guia GMDE Desktop v.10.3 -- Allmendinger, 2025)",
                  font=("Segoe UI", 8, "italic"),
                  anchor="center", justify="center").pack(fill="x")

        ttk.Separator(self, orient="horizontal").pack(fill="x", padx=10, pady=8)

        # --- MDE ---
        frm_dem = ttk.LabelFrame(self, text="MDE de entrada")
        frm_dem.pack(fill="x", **pad)
        ttk.Label(frm_dem,
                  text="El MDE debe estar en formato GeoTIFF (.tif).",
                  font=("Segoe UI", 8, "italic"), foreground="#555555").pack(anchor="w", padx=6, pady=(4, 0))
        row_dem = ttk.Frame(frm_dem)
        row_dem.pack(fill="x")
        self.dem_path = tk.StringVar()
        ttk.Entry(row_dem, textvariable=self.dem_path, width=50).pack(side="left", padx=6, pady=6)
        ttk.Button(row_dem, text="Buscar...", command=self._buscar_dem).pack(side="left")

        # --- Metodo ---
        frm_metodo = ttk.LabelFrame(self, text="Metodo")
        frm_metodo.pack(fill="x", **pad)
        self.metodo = tk.StringVar(value="1 punto")
        ttk.Radiobutton(frm_metodo, text="3 puntos", variable=self.metodo,
                         value="3 puntos", command=self._toggle_metodo).pack(side="left", padx=10)
        ttk.Radiobutton(frm_metodo, text="6 puntos (ajuste)", variable=self.metodo,
                         value="6 puntos", command=self._toggle_metodo).pack(side="left", padx=10)
        ttk.Radiobutton(frm_metodo, text="1 punto + dip/dip direction", variable=self.metodo,
                         value="1 punto", command=self._toggle_metodo).pack(side="left", padx=10)

        # --- 3 puntos ---
        self.frm_3p = ttk.LabelFrame(self, text="3 puntos (E, N, Cota)")
        self.frm_3p.pack(fill="x", **pad)
        ttk.Label(self.frm_3p,
                  text="Si dejas la Cota vacia, el programa la calcula automaticamente a partir del MDE.",
                  font=("Segoe UI", 8, "italic"), foreground="#555555").pack(anchor="w", padx=6, pady=(4, 2))
        self.p_e = {}
        self.p_n = {}
        self.p_u = {}
        for i in (1, 2, 3):
            row = ttk.Frame(self.frm_3p)
            row.pack(fill="x", pady=2)
            ttk.Label(row, text="Punto {}:".format(i), width=8).pack(side="left")
            self.p_e[i] = tk.StringVar()
            self.p_n[i] = tk.StringVar()
            self.p_u[i] = tk.StringVar()
            ttk.Entry(row, textvariable=self.p_e[i], width=12).pack(side="left", padx=2)
            ttk.Entry(row, textvariable=self.p_n[i], width=12).pack(side="left", padx=2)
            ttk.Entry(row, textvariable=self.p_u[i], width=10).pack(side="left", padx=2)

        # --- 6 puntos (ajuste por minimos cuadrados) ---
        self.frm_6p = ttk.LabelFrame(self, text="6 puntos (ajuste por minimos cuadrados)")
        self.frm_6p.pack(fill="x", **pad)
        ttk.Label(self.frm_6p,
                  text="Si dejas la Cota vacia, el programa la calcula automaticamente a partir del MDE.",
                  font=("Segoe UI", 8, "italic"), foreground="#555555").pack(anchor="w", padx=6, pady=(4, 2))

        row_txt = ttk.Frame(self.frm_6p)
        row_txt.pack(fill="x", padx=6, pady=(0, 4))
        self.btn_cargar_txt = ttk.Button(row_txt, text="Cargar desde archivo TXT...",
                                          command=self._cargar_puntos_txt)
        self.btn_cargar_txt.pack(side="left")
        ttk.Label(row_txt,
                  text="  (una linea por punto: E,N,Cota -- Cota vacia = calcular del MDE)",
                  font=("Segoe UI", 8, "italic"), foreground="#555555").pack(side="left")

        self.p6_e = {}
        self.p6_n = {}
        self.p6_u = {}
        grid_puntos = ttk.Frame(self.frm_6p)
        grid_puntos.pack(fill="x", padx=4, pady=(0, 4))
        for i in range(1, 7):
            fila = (i - 1) // 2
            col = (i - 1) % 2
            celda = ttk.Frame(grid_puntos)
            celda.grid(row=fila, column=col, padx=8, pady=3, sticky="w")
            ttk.Label(celda, text="Punto {}:".format(i), width=8).pack(side="left")
            self.p6_e[i] = tk.StringVar()
            self.p6_n[i] = tk.StringVar()
            self.p6_u[i] = tk.StringVar()
            ttk.Entry(celda, textvariable=self.p6_e[i], width=10).pack(side="left", padx=1)
            ttk.Entry(celda, textvariable=self.p6_n[i], width=10).pack(side="left", padx=1)
            ttk.Entry(celda, textvariable=self.p6_u[i], width=8).pack(side="left", padx=1)

        # --- 1 punto ---
        self.frm_1p = ttk.LabelFrame(self, text="1 punto + dip/dip direction")
        self.frm_1p.pack(fill="x", **pad)
        ttk.Label(self.frm_1p,
                  text="Si dejas la Cota vacia, el programa la calcula automaticamente a partir del MDE.",
                  font=("Segoe UI", 8, "italic"), foreground="#555555").pack(anchor="w", padx=6, pady=(4, 2))
        row1 = ttk.Frame(self.frm_1p); row1.pack(fill="x", pady=2)
        ttk.Label(row1, text="E:", width=4).pack(side="left")
        self.eref = tk.StringVar(); ttk.Entry(row1, textvariable=self.eref, width=14).pack(side="left")
        ttk.Label(row1, text="N:", width=4).pack(side="left")
        self.nref = tk.StringVar(); ttk.Entry(row1, textvariable=self.nref, width=14).pack(side="left")
        ttk.Label(row1, text="Cota:", width=6).pack(side="left")
        self.uref = tk.StringVar(); ttk.Entry(row1, textvariable=self.uref, width=10).pack(side="left")

        row2 = ttk.Frame(self.frm_1p); row2.pack(fill="x", pady=2)
        ttk.Label(row2, text="Dip direction (0-360):").pack(side="left")
        self.dipdir = tk.StringVar(); ttk.Entry(row2, textvariable=self.dipdir, width=10).pack(side="left", padx=6)
        ttk.Label(row2, text="Dip (0-90):").pack(side="left")
        self.dip = tk.StringVar(); ttk.Entry(row2, textvariable=self.dip, width=10).pack(side="left", padx=6)

        # --- Salida ---
        frm_out = ttk.LabelFrame(self, text="Shapefile de salida")
        frm_out.pack(fill="x", **pad)
        self.out_path = tk.StringVar()
        ttk.Entry(frm_out, textvariable=self.out_path, width=50).pack(side="left", padx=6, pady=6)
        ttk.Button(frm_out, text="Guardar como...", command=self._guardar_como).pack(side="left")

        # --- Boton y log ---
        ttk.Button(self, text="Proyectar Contacto", command=self._ejecutar).pack(pady=6)
        self.log = scrolledtext.ScrolledText(self, height=7)
        self.log.pack(fill="x", padx=8, pady=(0, 8))

        self._toggle_metodo()

    def _toggle_metodo(self):
        metodo = self.metodo.get()
        self._set_state(self.frm_3p, "normal" if metodo == "3 puntos" else "disabled")
        self._set_state(self.frm_6p, "normal" if metodo == "6 puntos" else "disabled")
        self._set_state(self.frm_1p, "normal" if metodo == "1 punto" else "disabled")

    @staticmethod
    def _set_state(frame, state):
        for child in frame.winfo_children():
            for widget in child.winfo_children() if isinstance(child, ttk.Frame) else [child]:
                try:
                    widget.configure(state=state)
                except tk.TclError:
                    pass

    def _buscar_dem(self):
        path = filedialog.askopenfilename(filetypes=[("GeoTIFF", "*.tif *.tiff")])
        if path:
            self.dem_path.set(path)

    def _guardar_como(self):
        path = filedialog.asksaveasfilename(defaultextension=".shp",
                                             filetypes=[("Shapefile", "*.shp")])
        if path:
            self.out_path.set(path)

    @staticmethod
    def _parsear_puntos_archivo(path):
        """
        Lee un archivo de puntos, tolerante a variaciones comunes:
        - separador: tabulaciones, comas, o espacios
        - con o sin una columna 'Nro' al inicio
        - columnas extra al final (por ejemplo DIP_DIR, DIP) -- se ignoran,
          solo se usan las columnas de X, Y y Z
        - una fila de encabezado opcional (se detecta y se omite sola)
        Devuelve una lista de tuplas (X, Y, Z_o_None).
        """
        with open(path, "r", encoding="utf-8") as f:
            lineas = [l.strip() for l in f if l.strip()]

        puntos = []
        idxs = None  # (indice_X, indice_Y, indice_Z), se fija con la primera fila valida

        for linea in lineas:
            columnas = [c.strip() for c in linea.split("\t")]
            if len(columnas) < 2:
                columnas = [c.strip() for c in linea.replace(";", ",").split(",")]
            if len(columnas) < 2:
                columnas = [c for c in linea.split() if c != ""]

            if idxs is None:
                # 4+ columnas => se asume Nro,X,Y,Z(,...); 2-3 columnas => X,Y(,Z)
                if len(columnas) >= 4:
                    candidato = (1, 2, 3)
                elif len(columnas) >= 2:
                    candidato = (0, 1, 2)
                else:
                    continue
                try:
                    float(columnas[candidato[0]])
                    float(columnas[candidato[1]])
                except ValueError:
                    continue  # fila de encabezado, se ignora
                idxs = candidato

            ix, iy, iz = idxs
            if len(columnas) <= iy:
                continue
            try:
                x_val = float(columnas[ix])
                y_val = float(columnas[iy])
            except ValueError:
                continue  # fila no numerica, se ignora
            z_val = None
            if len(columnas) > iz and columnas[iz] != "":
                try:
                    z_val = float(columnas[iz])
                except ValueError:
                    z_val = None
            puntos.append((x_val, y_val, z_val))

        return puntos

    def _cargar_puntos_txt(self):
        path = filedialog.askopenfilename(filetypes=[("Archivo de texto", "*.txt")])
        if not path:
            return
        try:
            puntos = self._parsear_puntos_archivo(path)

            if len(puntos) < 6:
                messagebox.showerror(
                    "Error",
                    "Se necesitan al menos 6 puntos validos en el archivo "
                    "(se encontraron {}).".format(len(puntos))
                )
                return

            for i in range(1, 7):
                x_val, y_val, z_val = puntos[i - 1]
                self.p6_e[i].set(str(x_val))
                self.p6_n[i].set(str(y_val))
                self.p6_u[i].set(str(z_val) if z_val is not None else "")

            if len(puntos) > 6:
                messagebox.showinfo(
                    "Listo",
                    "El archivo tiene {} puntos; se cargaron los primeros 6.".format(len(puntos))
                )
            else:
                messagebox.showinfo("Listo", "Los 6 puntos se cargaron desde el archivo.")

        except Exception as e:
            messagebox.showerror("Error", "No se pudo leer el archivo:\n{}".format(e))

    def _log(self, texto):
        self.log.insert("end", texto + "\n")
        self.log.see("end")
        self.update_idletasks()

    @staticmethod
    def _to_float_or_none(s):
        s = s.strip()
        return float(s) if s else None

    def _ejecutar(self):
        try:
            dem_path = self.dem_path.get().strip()
            out_shp = self.out_path.get().strip()
            if not dem_path or not out_shp:
                messagebox.showerror("Error", "Selecciona el MDE y el shapefile de salida.")
                return

            metodo = self.metodo.get()
            kw = {}
            if metodo == "3 puntos":
                for i in (1, 2, 3):
                    kw["E{}".format(i)] = float(self.p_e[i].get())
                    kw["N{}".format(i)] = float(self.p_n[i].get())
                    kw["U{}".format(i)] = self._to_float_or_none(self.p_u[i].get())
            elif metodo == "6 puntos":
                for i in range(1, 7):
                    kw["E{}".format(i)] = float(self.p6_e[i].get())
                    kw["N{}".format(i)] = float(self.p6_n[i].get())
                    kw["U{}".format(i)] = self._to_float_or_none(self.p6_u[i].get())
            else:
                kw["E_ref"] = float(self.eref.get())
                kw["N_ref"] = float(self.nref.get())
                kw["U_ref"] = self._to_float_or_none(self.uref.get())
                kw["dip_direction"] = float(self.dipdir.get())
                kw["dip"] = float(self.dip.get())

            proyectar_contacto(dem_path, metodo, out_shp, self._log, **kw)
            messagebox.showinfo("Listo", "Linea de contacto generada correctamente.")

        except Exception as e:
            self._log("ERROR: {}".format(e))
            messagebox.showerror("Error", str(e))


if __name__ == "__main__":
    App().mainloop()
