# Proyección de Contactos Geológicos sobre un MDE

Herramienta para proyectar contactos geológicos (planos de estratificación, fallas planas, etc.) sobre un Modelo Digital de Elevación (MDE), con las fórmulas del problema de los tres puntos de Allmendinger (GMDE v10.3, Apéndice 9.1). Genera un shapefile de líneas con los atributos `DIP` y `DIP_DIR`.

**Autor:** PhD. Galo Guamán Jaramillo — Carrera de Geología, Universidad Técnica Particular de Loja (UTPL), Ecuador.

## Métodos

| Método | Datos de entrada |
|---|---|
| 3 puntos | E, N y cota de 3 puntos sobre el contacto (solución exacta) |
| 6 puntos (ajuste) | 6 o más puntos; plano ajustado por mínimos cuadrados (SVD), con RMS residual |
| 1 punto + dip/dip direction | E, N (y cota) de un punto, más rumbo de buzamiento (0–360) y buzamiento (0–90) |

Si se deja vacía la cota, el programa la extrae del MDE. Las coordenadas deben estar en el mismo sistema (UTM) que el MDE. Los puntos pueden cargarse desde un TXT (columnas `Nro, X, Y, Z` o `X, Y, Z`, separadas por tabulación, coma o espacios; las columnas extra se ignoran).

## Contenido del repositorio

- `proyeccion_contacto_gui.py` — aplicación de escritorio (Python / tkinter). **Versión principal.**
- `proyeccion_contacto_geologico.R` — versión en R (terra), por consola.
- `ProyeccionContactoGeologico_ArcMap.pyt` — caja de herramientas para ArcMap 10.8 (Python 2.7).
- `utpl_logo.png`, `utpl_logo.ico` — logo e ícono de la aplicación.

## Uso rápido (Python)

```bash
pip install numpy rasterio scikit-image pyshp
python proyeccion_contacto_gui.py
```

## Crear el ejecutable (.exe) en Windows

```bash
pip install pyinstaller
pyinstaller --onedir --windowed --icon "utpl_logo.ico" --name ProyeccionContactoGeologico --add-data "utpl_logo.png;." --collect-all rasterio --hidden-import rasterio.sample --hidden-import rasterio.vrt --hidden-import rasterio.crs --hidden-import rasterio._io --hidden-import rasterio._base --hidden-import rasterio.enums proyeccion_contacto_gui.py
```

El resultado queda en `dist/ProyeccionContactoGeologico/`. Se debe copiar la carpeta completa, no solo el `.exe`.

## Limitaciones

- Estratos casi horizontales: el error en el dip direction crece como 1/sen²(dip); con dip menor a ~10° la proyección es muy sensible al error en la cota y puede desplazarse mucho.
- La posición de la línea tiene una incertidumbre de hasta media diagonal de celda del MDE.
- No funciona para planos verticales (dip = 90°).

## Validación

El método fue contrastado con el complemento qgSurf de QGIS y con cartografía geológica de detalle (Subestación Yanacocha, Loja).

## Créditos y referencias

- Allmendinger, R. W. (2025). *Guía GMDE Desktop v.10.3*, Apéndice 9.1 (problema de los tres puntos).
- qgSurf (complemento de QGIS), usado como referencia de validación.


## Licencia y cómo citar

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25734460.svg)](https://doi.org/10.5281/zenodo.25734460)

Licencia MIT (ver `LICENSE`). Si usa esta herramienta en una publicación o tesis, cite:

> Guamán Jaramillo, G. (2026). *ProyeccionContactoGeologico: projection of geological contacts onto a DEM* (versión 1.0.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25734460

GitHub también ofrece la cita en APA y BibTeX con el botón **Cite this repository** (archivo `CITATION.cff`). Autor: Galo Guamán Jaramillo, ORCID [0000-0001-7854-8365](https://orcid.org/0000-0001-7854-8365).
