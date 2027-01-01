# -*- coding: utf-8 -*-
"""
glc_01_extraire_reclasser.py
À partir de la tuile officielle GLC_FCS30D (Zhang et al., Zenodo 10.5281/zenodo.8239305)
GLC_FCS30D_20002022_E45S15_Annual.tif (23 bandes : 2000..2022, EPSG:4326) :
  1. extrait les années demandées, reprojette en EPSG:32738 à 30 m (plus proche voisin),
     sur la grille exacte des cartes RF du TFE, découpe sur SA_buf.shp ;
  2. reclasse les codes GLC d'origine vers les 7 classes du TFE (table ci-dessous) ;
  3. exporte un shapefile par année (classes d'origine + classe TFE en attributs).

Lancer avec le Python de QGIS :
  python-qgis-ltr.bat glc_01_extraire_reclasser.py <racine_TFE> <chemin_tuile.tif>
"""
import os
import sys
import csv
import numpy as np
from osgeo import gdal, ogr, osr

gdal.UseExceptions()
ROOT = sys.argv[1]
TILE = sys.argv[2]
YEARS = [int(y) for y in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["2002", "2005", "2012", "2015", "2022"])]
SHP_YEARS = {2005, 2015, 2022}
GF_DIST_M = 200   # forêt à moins de 200 m d'un cours d'eau = galerie forestière (paramètre documenté)
# Règles topographiques (calées sur la plaine de l'Alaotra, lac ~750 m ; voir README) :
ALT_MARSH = 760   # "forêt" GLC sous 760 m = végétation haute des marais (papyrus) -> MW
ALT_RICE = 800    # cultures GLC (10, 11, 12) sous 800 m = rizières de plaine -> RP ; au-dessus -> SC

OUT = os.path.join(ROOT, "GLC_FCS30D")
D_ORIG = os.path.join(OUT, "01_rasters_GLC_origine")
D_TFE = os.path.join(OUT, "02_rasters_7classes_TFE")
D_SHP = os.path.join(OUT, "03_shapefiles")
for d in (D_ORIG, D_TFE, D_SHP):
    os.makedirs(d, exist_ok=True)

STUDY = os.path.join(ROOT, "TFE Process", "Results", "OS1", "GEE", "Study_area", "SA_buf.shp")
WATER = os.path.join(ROOT, "TFE Process", "GEE", "CA_Markov", "Water.gpkg")
ELEV = os.path.join(ROOT, "TFE Process", "GEE", "2025", "Elevation_SRTM_Alaotra.tif")   # SRTM 30 m, même grille
TMP = os.environ.get("GLC_TMP", os.path.join(ROOT, "GLC_FCS30D", "_tmp"))   # disque local conseillé
MAKE_SHP = os.environ.get("GLC_SHP", "1") == "1"
EPSG = 32738
BOUNDS = (791490.0, 7958670.0, 923970.0, 8138190.0)   # grille des cartes RF (4416 x 5984 à 30 m)
RES = 30.0

GLC_NAMES = {
    10: "Rainfed cropland", 11: "Herbaceous cover cropland", 12: "Tree or shrub cover (Orchard) cropland",
    20: "Irrigated cropland", 51: "Open evergreen broadleaved forest", 52: "Closed evergreen broadleaved forest",
    61: "Open deciduous broadleaved forest", 62: "Closed deciduous broadleaved forest",
    71: "Open evergreen needle-leaved forest", 72: "Closed evergreen needle-leaved forest",
    81: "Open deciduous needle-leaved forest", 82: "Closed deciduous needle-leaved forest",
    91: "Open mixed leaf forest", 92: "Closed mixed leaf forest", 120: "Shrubland",
    121: "Evergreen shrubland", 122: "Deciduous shrubland", 130: "Grassland", 140: "Lichens and mosses",
    150: "Sparse vegetation", 152: "Sparse shrubland", 153: "Sparse herbaceous", 181: "Swamp", 182: "Marsh",
    183: "Flooded flat", 184: "Saline", 185: "Mangrove", 186: "Salt marsh", 187: "Tidal flat",
    190: "Impervious surfaces", 200: "Bare areas", 201: "Consolidated bare areas",
    202: "Unconsolidated bare areas", 210: "Water body", 220: "Permanent ice and snow",
}
TFE = {1: ("OW", "Eau libre"), 2: ("FO", "Forêt"), 3: ("GF", "Galerie forestière"),
       4: ("HI", "Habitats et infrastructures"), 5: ("MW", "Marais et zones humides"),
       6: ("RP", "Rizières"), 7: ("SC", "Savanes et cultures pluviales")}
FOREST = [51, 52, 61, 62, 71, 72, 81, 82, 91, 92]
MAP = {210: 1, 190: 4, 20: 6}
MAP.update({c: 2 for c in FOREST})                       # FO, ou GF près des cours d'eau (voir plus bas)
MAP.update({c: 5 for c in (181, 182, 183, 184, 185, 186, 187)})
MAP.update({c: 7 for c in (10, 11, 12, 120, 121, 122, 130, 140, 150, 152, 153, 200, 201, 202, 220)})

ncols = int((BOUNDS[2] - BOUNDS[0]) / RES)
nrows = int((BOUNDS[3] - BOUNDS[1]) / RES)
srs = osr.SpatialReference(); srs.ImportFromEPSG(EPSG)
GT = (BOUNDS[0], RES, 0, BOUNDS[3], 0, -RES)


def new_raster(path, dtype, nodata):
    ds = gdal.GetDriverByName("GTiff").Create(path, ncols, nrows, 1, dtype,
                                              options=["COMPRESS=DEFLATE", "TILED=YES"])
    ds.SetGeoTransform(GT); ds.SetProjection(srs.ExportToWkt())
    ds.GetRasterBand(1).SetNoDataValue(nodata)
    return ds


# Distance aux cours d'eau sur la grille 30 m (pour la règle GF)
tmp = "/vsimem/water.gpkg"
gdal.VectorTranslate(tmp, WATER, format="GPKG", dstSRS=f"EPSG:{EPSG}", dim="XY")
burn = gdal.GetDriverByName("MEM").Create("", ncols, nrows, 1, gdal.GDT_Byte)
burn.SetGeoTransform(GT); burn.SetProjection(srs.ExportToWkt())
gdal.Rasterize(burn, tmp, burnValues=[1], allTouched=True)
dist = gdal.GetDriverByName("MEM").Create("", ncols, nrows, 1, gdal.GDT_Float32)
dist.SetGeoTransform(GT); dist.SetProjection(srs.ExportToWkt())
gdal.ComputeProximity(burn.GetRasterBand(1), dist.GetRasterBand(1), ["VALUES=1", "DISTUNITS=GEO"])
near_water = dist.ReadAsArray() <= GF_DIST_M
burn = dist = None
elev = gdal.Warp("", ELEV, format="MEM", dstSRS=f"EPSG:{EPSG}", outputBounds=BOUNDS, xRes=RES, yRes=RES,
                 resampleAlg="bilinear", outputType=gdal.GDT_Float32).ReadAsArray()
elev_ok = elev > 0
CROP = [10, 11, 12]
# Plaine de l'Alaotra = zone basse (< ALT_RICE) d'un seul tenant contenant le lac (plus grand plan d'eau GLC 2005).
# Les terres basses hors bassin (versant est vers la côte) sont exclues des règles topographiques.
from scipy import ndimage
_w = gdal.Warp("", TILE, format="MEM", srcBands=[2005 - 1999], dstSRS=f"EPSG:{EPSG}", outputBounds=BOUNDS,
               xRes=RES, yRes=RES, resampleAlg="near", srcNodata=250, dstNodata=0).ReadAsArray() == 210
_lw, _n = ndimage.label(_w); _lake = _lw == (np.bincount(_lw.ravel())[1:].argmax() + 1)
# Le lac se déverse vers l'est par les gorges de la Maningory : on coupe ce couloir étroit par une
# érosion de ~1,8 km (grille 180 m), on garde le noyau connecté au lac, puis on le redilate de la même distance.
_low = elev_ok & (elev < ALT_RICE)
_f = 6; _h, _wd = (nrows // _f) * _f, (ncols // _f) * _f
_lowc = _low[:_h, :_wd].reshape(_h // _f, _f, _wd // _f, _f).mean((1, 3)) > 0.5
_lakec = _lake[:_h, :_wd].reshape(_h // _f, _f, _wd // _f, _f).any((1, 3))
_r = 10; _yy, _xx = np.mgrid[-_r:_r + 1, -_r:_r + 1]; _disk = _yy ** 2 + _xx ** 2 <= _r ** 2
_er = ndimage.binary_erosion(_lowc, _disk)
_lab, _ = ndimage.label(_er)
_core = np.isin(_lab, np.unique(_lab[_lakec & (_lab > 0)]))
_core = ndimage.binary_dilation(_core, _disk, iterations=2)          # tolérance : 2 x 1,8 km autour du noyau
_full = np.zeros((nrows, ncols), bool)
_full[:_h, :_wd] = np.kron(_core, np.ones((_f, _f), bool))
_lab, _ = ndimage.label(_low & _full)
plain = np.isin(_lab, np.unique(_lab[_lake & (_lab > 0)]))
print(f"Plaine de l'Alaotra (< {ALT_RICE} m, connectée au lac) : {plain.sum() * 0.09:,.0f} ha", flush=True)
del _w, _lw, _lake, _lab

lut = np.zeros(256, dtype=np.uint8)
for k, v in MAP.items():
    lut[k] = v

summary = {}
for y in YEARS:
    band = y - 1999
    o_path = os.path.join(D_ORIG, f"GLC_FCS30D_{y}_origine_30m.tif")
    reuse = os.environ.get("GLC_REUSE") == "1" and os.path.exists(o_path)   # ne refait pas les rasters existants
    if not reuse: gdal.Warp(o_path, TILE, format="GTiff", srcBands=[band], dstSRS=f"EPSG:{EPSG}",
              outputBounds=BOUNDS, xRes=RES, yRes=RES, resampleAlg="near",
              srcNodata=250, dstNodata=0, outputType=gdal.GDT_Byte,
              cutlineDSName=STUDY, cropToCutline=False,
              creationOptions=["COMPRESS=DEFLATE", "TILED=YES"])
    a = gdal.Open(o_path).ReadAsArray()
    t = lut[a]
    forest = np.isin(a, FOREST)
    t[forest & plain & (elev < ALT_MARSH)] = 5
    t[np.isin(a, CROP) & plain] = 6
    t[(t == 2) & near_water] = 3
    t[a == 0] = 0
    if not reuse:
        ds = new_raster(os.path.join(D_TFE, f"GLC_TFE7_{y}_30m.tif"), gdal.GDT_Byte, 0)
        ds.GetRasterBand(1).WriteArray(t); ds = None
    codes, counts = np.unique(a[a > 0], return_counts=True)
    unknown = [int(c) for c in codes if lut[c] == 0]
    if unknown:
        raise SystemExit(f"{y} : codes GLC non prévus dans la table : {unknown}")
    summary[y] = ({int(c): n * 0.09 for c, n in zip(codes, counts)},
                  {k: float((t == k).sum() * 0.09) for k in TFE})
    print(y, "classes TFE (ha) :", {TFE[k][0]: round(v) for k, v in summary[y][1].items()}, flush=True)

    if y in SHP_YEARS and MAKE_SHP:
        # Clé combinée pour que chaque polygone ait un seul code GLC ET une seule classe TFE
        key = (a.astype(np.int32) * 10 + t).astype(np.int32)
        key[a == 0] = 0
        mem = gdal.GetDriverByName("MEM").Create("", ncols, nrows, 1, gdal.GDT_Int32)
        mem.SetGeoTransform(GT); mem.SetProjection(srs.ExportToWkt())
        mem.GetRasterBand(1).WriteArray(key); mem.GetRasterBand(1).SetNoDataValue(0)
        os.makedirs(TMP, exist_ok=True)
        shp = os.path.join(TMP, f"GLC_FCS30D_{y}.shp")   # écrit en local puis copié (Drive est lent)
        drv = ogr.GetDriverByName("ESRI Shapefile")
        if os.path.exists(shp):
            drv.DeleteDataSource(shp)
        vds = ogr.GetDriverByName("Memory").CreateDataSource("m")
        lyr = vds.CreateLayer(f"GLC_FCS30D_{y}", srs, ogr.wkbPolygon)
        for name, typ, w in (("KEY", ogr.OFTInteger, 6), ("GLC_code", ogr.OFTInteger, 4),
                             ("GLC_nom", ogr.OFTString, 45), ("TFE_code", ogr.OFTInteger, 2),
                             ("TFE_cl", ogr.OFTString, 2), ("TFE_nom", ogr.OFTString, 32),
                             ("Annee", ogr.OFTInteger, 4), ("Surf_ha", ogr.OFTReal, 12)):
            fd = ogr.FieldDefn(name, typ); fd.SetWidth(w)
            if typ == ogr.OFTReal: fd.SetPrecision(2)
            lyr.CreateField(fd)
        gdal.Polygonize(mem.GetRasterBand(1), mem.GetRasterBand(1), lyr, 0, ["8CONNECTED=8"])
        lyr.StartTransaction()
        for f in lyr:
            k = f.GetField("KEY"); g, c = k // 10, k % 10
            f.SetField("GLC_code", g); f.SetField("GLC_nom", GLC_NAMES[g])
            f.SetField("TFE_code", c); f.SetField("TFE_cl", TFE[c][0]); f.SetField("TFE_nom", TFE[c][1])
            f.SetField("Annee", y); f.SetField("Surf_ha", f.GetGeometryRef().GetArea() / 1e4)
            lyr.SetFeature(f)
        lyr.CommitTransaction()
        out = drv.CreateDataSource(shp)
        out.CopyLayer(lyr, f"GLC_FCS30D_{y}", ["ENCODING=UTF-8"])
        print(f"  shapefile {y} : {lyr.GetFeatureCount()} polygones", flush=True)
        out = vds = mem = None
        import shutil
        for ext in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
            src = shp[:-4] + ext
            if os.path.exists(src):
                shutil.move(src, os.path.join(D_SHP, os.path.basename(src)))

# Tables de synthèse
with open(os.path.join(OUT, "table_correspondance_GLC_TFE.csv"), "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh, delimiter=";")
    w.writerow(["GLC_code", "GLC_nom", "TFE_cl", "TFE_nom", "Remarque"])
    for g in sorted(GLC_NAMES):
        c = MAP[g]
        if g in FOREST:
            rem = (f"MW si dans la plaine de l'Alaotra et altitude < {ALT_MARSH} m (marais à végétation haute) ; sinon GF si à moins de "
                   f"{GF_DIST_M} m d'un cours d'eau (Water.gpkg) ; sinon FO")
        elif g in CROP:
            rem = f"RP si dans la plaine de l'Alaotra (zone < {ALT_RICE} m connectée au lac) ; sinon SC"
        else:
            rem = ""
        w.writerow([g, GLC_NAMES[g], TFE[c][0], TFE[c][1], rem])
with open(os.path.join(OUT, "surfaces_GLC_origine_ha.csv"), "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh, delimiter=";")
    w.writerow(["GLC_code", "GLC_nom"] + [str(y) for y in YEARS])
    allc = sorted(set().union(*[summary[y][0].keys() for y in YEARS]))
    for g in allc:
        w.writerow([g, GLC_NAMES[g]] + [f"{summary[y][0].get(g, 0):.0f}" for y in YEARS])
with open(os.path.join(OUT, "surfaces_7classes_TFE_ha.csv"), "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh, delimiter=";")
    w.writerow(["Classe", "Nom"] + [str(y) for y in YEARS])
    for k in TFE:
        w.writerow([TFE[k][0], TFE[k][1]] + [f"{summary[y][1][k]:.0f}" for y in YEARS])
    w.writerow(["Total", ""] + [f"{sum(summary[y][1].values()):.0f}" for y in YEARS])
print("Terminé.")
