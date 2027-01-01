# -*- coding: utf-8 -*-
"""
11_bilan_dans_hors_site.py : marais et rizières à l'intérieur du site Ramsar n° 1312 et dans la zone tampon de 20 km.
  (a) historique 2005-2015-2025 (rasters RF, 30 m) ; (b) scénarios 2045 (RF, 90 m) ; (c) scénarios 2042 (GLC_FCS30D, 90 m).
Lancer : python-qgis-ltr.bat 11_bilan_dans_hors_site.py <racine_TFE>   ->  resultats\bilan_dans_hors_site.json
"""
import os
import sys
import json
import numpy as np
from osgeo import gdal

gdal.UseExceptions()
ROOT = sys.argv[1]
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resultats")
TP = os.path.join(ROOT, "TFE Process"); GEE = os.path.join(TP, "GEE"); D90 = os.path.join(GEE, "CA_Markov_v2", "90m")
GLC = os.path.join(ROOT, "GLC_FCS30D")
gdal.VectorTranslate("/vsimem/r.gpkg", os.path.join(TP, "Results", "OS1", "GIS_Data", "Site boundaries", "features_param_idrvis.shp"),
                     format="GPKG", dstSRS="EPSG:32738")


def site(ref):
    m = gdal.GetDriverByName("MEM").Create("", ref.RasterXSize, ref.RasterYSize, 1, gdal.GDT_Byte)
    m.SetGeoTransform(ref.GetGeoTransform()); m.SetProjection(ref.GetProjection())
    gdal.Rasterize(m, "/vsimem/r.gpkg", burnValues=[1]); return m.ReadAsArray() == 1


def area(m, f): return float(m.sum() * f)


res = {}
A = {}
for y in (2005, 2015, 2025):
    r = gdal.Open(os.path.join(GEE, str(y), f"Classification_Alaotra_{y}_7Classes_TIF.tif")); A[y] = r.ReadAsArray()
g = r.GetGeoTransform(); px = abs(g[1] * g[5]) / 1e4; S = site(r)
ok = np.logical_and.reduce([(a >= 1) & (a <= 7) for a in A.values()])
res["RF_30m"] = {n: {c: {y: area(m & (A[y] == k), px) for y in A} for c, k in (("OW", 1), ("MW", 5), ("RP", 6))} | {"total": area(m, px)}
                 for n, m in (("site", ok & S), ("buffer", ok & ~S))}
del A


def scen(ref, obs, sims):
    gt = ref.GetGeoTransform(); ha = abs(gt[1] * gt[5]) / 1e4; S = site(ref); v = next(iter(sims.values())) > 0; d = {}
    for n, m in (("site", v & S), ("buffer", v & ~S)):
        d[n] = {"MW_start": area(m & (obs == 5), ha), "RP_start": area(m & (obs == 6), ha)}
        for s, a in sims.items():
            d[n][s] = {"dMW": area(m & (a == 5), ha) - d[n]["MW_start"], "dRP": area(m & (a == 6), ha) - d[n]["RP_start"],
                       "MW_to_RP": area(m & (obs == 5) & (a == 6), ha), "new_RP": area(m & (obs != 6) & (a == 6), ha)}
    return d


o = gdal.Open(os.path.join(D90, "OCS_2025.tif"))
res["RF_2025_2045"] = scen(o, o.ReadAsArray(), {s: gdal.Open(os.path.join(D90, "ca_markov", f"SIM_2045_{s}.tif")).ReadAsArray() for s in ("BAU", "AIS", "ECS")})
q = gdal.Open(os.path.join(GLC, "04_modelisation", "SIM_2042_BAU.tif")); gt = q.GetGeoTransform()
b = (gt[0], gt[3] + q.RasterYSize * gt[5], gt[0] + q.RasterXSize * gt[1], gt[3])
ob = gdal.Warp("", os.path.join(GLC, "02_rasters_7classes_TFE", "GLC_TFE7_2022_30m.tif"), format="MEM", outputBounds=b, xRes=gt[1], yRes=-gt[5],
               dstSRS=q.GetProjection(), resampleAlg="mode").ReadAsArray()
res["GLC_2022_2042"] = scen(q, ob, {s: gdal.Open(os.path.join(GLC, "04_modelisation", f"SIM_2042_{s}.tif")).ReadAsArray() for s in ("BAU", "AIS", "ECS")})
# contrôle : totaux attendus (scenarios_2042_surfaces_ha.csv : MW 51 006, AIS -5 253)
t = res["GLC_2022_2042"]; print("controle GLC: MW 2022", sum(t[n]["MW_start"] for n in t), "dMW AIS", sum(t[n]["AIS"]["dMW"] for n in t))
json.dump(res, open(os.path.join(OUT, "bilan_dans_hors_site.json"), "w"), indent=1)
for k, d in res.items():
    for n, x in d.items(): print(k, n, json.dumps(x, default=float).replace('"', ""))
