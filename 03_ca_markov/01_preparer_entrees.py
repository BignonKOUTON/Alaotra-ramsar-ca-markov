# -*- coding: utf-8 -*-
"""
01_preparer_entrees.py
Prépare toutes les couches d'entrée du modèle CA-Markov sur UNE grille commune :
EPSG:32738 (UTM 38S), résolution RES (90 m par défaut), même emprise, même masque.

À lancer avec le Python de QGIS (GDAL + numpy inclus) :
  "C:\\Program Files\\QGIS 3.44.15\\bin\\python-qgis-ltr.bat" 01_preparer_entrees.py <racine_du_projet> 90

Sorties (dans TFE Process\\GEE\\CA_Markov_v2\\<RES>m\\) :
  OCS_2005.tif, OCS_2015.tif, OCS_2025.tif  (Byte, 1..7, NoData = 0, agrégation par classe majoritaire)
  Pente.tif, Dist_Routes.tif, Dist_Eau.tif, Dist_Localites.tif  (Float32, mètres ou degrés, NoData = -9999)
  journal_preparation.txt
Codes de classes : 1 OW, 2 FO, 3 GF, 4 HI, 5 MW, 6 RP, 7 SC
"""
import os
import sys
import numpy as np
from osgeo import gdal, ogr, osr

gdal.UseExceptions()

ROOT = sys.argv[1]
RES = int(sys.argv[2]) if len(sys.argv) > 2 else 90

GEE = os.path.join(ROOT, "TFE Process", "GEE")
SRC_OCS = {y: os.path.join(GEE, str(y), f"Classification_Alaotra_{y}_7Classes_TIF.tif") for y in (2005, 2015, 2025)}
SRC_SLOPE = os.path.join(GEE, "2025", "Slope_SRTM_Alaotra.tif")
SRC_STUDY = os.path.join(ROOT, "TFE Process", "Results", "OS1", "GEE", "Study_area", "SA_buf.shp")
SRC_VECT = {
    "Dist_Routes": os.path.join(GEE, "CA_Markov", "Road.gpkg"),
    "Dist_Eau": os.path.join(GEE, "CA_Markov", "Water.gpkg"),
    "Dist_Localites": os.path.join(GEE, "CA_Markov", "Localities.gpkg"),
}
OUT = os.path.join(GEE, "CA_Markov_v2", f"{RES}m")
os.makedirs(OUT, exist_ok=True)

EPSG = 32738
NODATA_F = -9999.0
log_lines = []


def log(msg):
    print(msg)
    log_lines.append(msg)


# Grille cible calée sur l'origine des cartes RF à 30 m (791490 ; 8138190)
ref = gdal.Open(SRC_OCS[2025])
gt = ref.GetGeoTransform()
xmin, ymax = gt[0], gt[3]
xmax = xmin + ref.RasterXSize * gt[1]
ymin_src = ymax + ref.RasterYSize * gt[5]
ncols = int(round((xmax - xmin) / RES))
nrows = int(np.floor((ymax - ymin_src) / RES))
ymin = ymax - nrows * RES
xmax = xmin + ncols * RES
BOUNDS = (xmin, ymin, xmax, ymax)
log(f"Grille cible : EPSG:{EPSG}, {RES} m, {ncols} x {nrows} cellules, emprise {BOUNDS}")

srs = osr.SpatialReference()
srs.ImportFromEPSG(EPSG)
WKT = srs.ExportToWkt()


def warp(src, dst, alg, out_type, src_nodata, dst_nodata):
    gdal.Warp(dst, src, format="GTiff", dstSRS=f"EPSG:{EPSG}", outputBounds=BOUNDS,
              xRes=RES, yRes=RES, resampleAlg=alg, outputType=out_type,
              srcNodata=src_nodata, dstNodata=dst_nodata,
              cutlineDSName=SRC_STUDY, cropToCutline=False,
              creationOptions=["COMPRESS=DEFLATE", "TILED=YES"])


# 1. Cartes d'occupation du sol : agrégation par classe majoritaire (mode)
ocs = {}
for y, src in SRC_OCS.items():
    dst = os.path.join(OUT, f"OCS_{y}.tif")
    warp(src, dst, "mode", gdal.GDT_Byte, 0, 0)
    ocs[y] = gdal.Open(dst).ReadAsArray()

# Masque commun : une cellule est valide seulement si elle est classée aux trois dates
mask = (ocs[2005] > 0) & (ocs[2015] > 0) & (ocs[2025] > 0)
for y in ocs:
    ds = gdal.Open(os.path.join(OUT, f"OCS_{y}.tif"), gdal.GA_Update)
    a = ds.GetRasterBand(1).ReadAsArray()
    a[~mask] = 0
    ds.GetRasterBand(1).WriteArray(a)
    ds.GetRasterBand(1).SetNoDataValue(0)
    ds = None
cell_ha = RES * RES / 10000.0
log(f"Cellules valides : {int(mask.sum())} ({mask.sum() * cell_ha:,.0f} ha)")


def mask_float(path):
    ds = gdal.Open(path, gdal.GA_Update)
    b = ds.GetRasterBand(1)
    a = b.ReadAsArray().astype(np.float32)
    a[~mask] = NODATA_F
    b.WriteArray(a)
    b.SetNoDataValue(NODATA_F)
    ds = None


# 2. Pente : moyenne des pixels 30 m
dst = os.path.join(OUT, "Pente.tif")
warp(SRC_SLOPE, dst, "average", gdal.GDT_Float32, None, NODATA_F)
mask_float(dst)

# 3. Distances euclidiennes (mètres) aux routes, cours d'eau et localités
for name, src in SRC_VECT.items():
    tmp_vec = f"/vsimem/{name}.gpkg"
    gdal.VectorTranslate(tmp_vec, src, format="GPKG", dstSRS=f"EPSG:{EPSG}", dim="XY")
    drv = gdal.GetDriverByName("MEM")
    burn = drv.Create("", ncols, nrows, 1, gdal.GDT_Byte)
    burn.SetGeoTransform((xmin, RES, 0, ymax, 0, -RES))
    burn.SetProjection(WKT)
    gdal.Rasterize(burn, tmp_vec, burnValues=[1], allTouched=True)
    n_burn = int(burn.ReadAsArray().sum())
    if n_burn == 0:
        raise RuntimeError(f"{name} : aucune cellule rasterisée, vérifier le SCR du vecteur")
    dst = os.path.join(OUT, f"{name}.tif")
    out = gdal.GetDriverByName("GTiff").Create(dst, ncols, nrows, 1, gdal.GDT_Float32,
                                               options=["COMPRESS=DEFLATE", "TILED=YES"])
    out.SetGeoTransform((xmin, RES, 0, ymax, 0, -RES))
    out.SetProjection(WKT)
    gdal.ComputeProximity(burn.GetRasterBand(1), out.GetRasterBand(1),
                          ["VALUES=1", "DISTUNITS=GEO"])
    out = None
    mask_float(dst)
    gdal.Unlink(tmp_vec)
    log(f"{name} : {n_burn} cellules sources rasterisées")

# 4. Contrôle final : toutes les couches doivent avoir la même grille
log("Contrôle des grilles :")
for f in sorted(os.listdir(OUT)):
    if f.endswith(".tif"):
        ds = gdal.Open(os.path.join(OUT, f))
        g = ds.GetGeoTransform()
        log(f"  {f:22s} {ds.RasterXSize} x {ds.RasterYSize}  origine ({g[0]:.0f}, {g[3]:.0f})  pixel {g[1]:.0f} m")

with open(os.path.join(OUT, "journal_preparation.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log_lines) + "\n")
log(f"Terminé : {OUT}")
