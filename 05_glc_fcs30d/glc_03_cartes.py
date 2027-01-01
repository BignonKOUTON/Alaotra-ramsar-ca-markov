# -*- coding: utf-8 -*-
"""Cartes PNG des états observés (GLC_FCS30D, 7 classes TFE) et des scénarios 2042.
Lancer : python-qgis-ltr.bat glc_03_cartes.py <racine_TFE>"""
import os
import sys
import numpy as np
from osgeo import gdal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

gdal.UseExceptions()
ROOT = sys.argv[1]
G = os.path.join(ROOT, "GLC_FCS30D")
OUT = os.path.join(G, "04_modelisation", "figures")
os.makedirs(OUT, exist_ok=True)
NAMES = ["Open water (OW)", "Forest (FO)", "Gallery forest (GF)", "Habitats & infrastructures (HI)",
         "Marshes & wetlands (MW)", "Rice paddies (RP)", "Savannas & rainfed crops (SC)"]
COLORS = ["#1f5fbf", "#1b6b2a", "#7fb24a", "#c0392b", "#46c7b8", "#f2d35b", "#d9b27c"]
cmap = ListedColormap(["#ffffff"] + COLORS)
norm = BoundaryNorm(np.arange(-0.5, 8.5, 1), cmap.N)


def read(path):
    ds = gdal.Open(path); g = ds.GetGeoTransform()
    ext = (g[0], g[0] + ds.RasterXSize * g[1], g[3] + ds.RasterYSize * g[5], g[3])
    a = ds.ReadAsArray().astype(float); a[a == 0] = np.nan
    return a, ext


def panel(paths, titles, fname, suptitle):
    fig, axes = plt.subplots(1, len(paths), figsize=(4.2 * len(paths), 6.2), constrained_layout=True)
    for ax, p, t in zip(np.atleast_1d(axes), paths, titles):
        a, ext = read(p)
        ax.imshow(a, cmap=cmap, norm=norm, extent=ext, interpolation="nearest")
        ax.set_title(t, fontsize=12); ax.set_xticks([]); ax.set_yticks([])
    fig.legend(handles=[Patch(color=c, label=n) for c, n in zip(COLORS, NAMES)],
               loc="lower center", ncol=4, fontsize=9, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle(suptitle, fontsize=13)
    fig.savefig(os.path.join(OUT, fname), dpi=300, bbox_inches="tight")
    plt.close(fig)


D90 = os.path.join(G, "04_modelisation")
D30 = os.path.join(G, "02_rasters_7classes_TFE")
panel([os.path.join(D30, f"GLC_TFE7_{y}_30m.tif") for y in (2005, 2015, 2022)],
      ["2005", "2015", "2022"], "Fig_GLC_observe_2005_2015_2022.png",
      "Land cover from GLC_FCS30D reclassified to the seven study classes (30 m)")
panel([os.path.join(D30, "GLC_TFE7_2022_30m.tif")] + [os.path.join(D90, f"SIM_2042_{s}.tif") for s in ("BAU", "AIS", "ECS")],
      ["2022 observed", "2042 BAU", "2042 AIS", "2042 ECS"], "Fig_GLC_scenarios_2042.png",
      "CA-Markov projections to 2042 (90 m)")
panel([os.path.join(D30, "GLC_TFE7_2022_30m.tif"), os.path.join(D90, "SIM_2022_calibration.tif")],
      ["2022 observed", "2022 simulated (calibration 2002-2012)"], "Fig_GLC_validation_2022.png",
      "Model validation")
print("Figures :", OUT)
