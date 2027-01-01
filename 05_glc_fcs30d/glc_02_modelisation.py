# -*- coding: utf-8 -*-
"""
glc_02_modelisation.py
Modélisation CA-Markov sur les cartes GLC_FCS30D reclassées en 7 classes TFE.
Méthode (alignée sur la section 2.5 du manuscrit et sur le protocole de relance) :
  - grille commune 90 m, EPSG:32738 (agrégation par classe majoritaire des cartes 30 m) ;
  - quantités : chaînes de Markov (matrices observées) ;
  - potentiels de transition : régression logistique par classe de destination
    (pente, altitude, distances aux routes, cours d'eau et localités, voisinage 5 x 5, classe d'origine) ;
  - allocation : attribution compétitive des cellules les plus aptes, quotas imposés par la matrice ;
  - calibration 2002 -> 2012, simulation 2022, validation contre 2022 observé (figure of merit, modèle nul) ;
  - projection 2022 -> 2042 (pas de 20 ans, matrice 2002 -> 2022) sous BAU, AIS, ECS.
GLC_FCS30D s'arrête en 2022 : la chaîne 2005-2015-2025 / 2045 du manuscrit devient 2002-2012-2022 / 2042.

Lancer : python-qgis-ltr.bat glc_02_modelisation.py <racine_TFE>
"""
import os
import sys
import csv
import json
import numpy as np
from osgeo import gdal
from scipy import ndimage

gdal.UseExceptions()
ROOT = sys.argv[1]
RES = 90
G = os.path.join(ROOT, "GLC_FCS30D")
D30 = os.path.join(G, "02_rasters_7classes_TFE")
OUT = os.path.join(G, "04_modelisation")
os.makedirs(OUT, exist_ok=True)
FACT_DIR = os.path.join(ROOT, "TFE Process", "GEE", "CA_Markov_v2", "90m")
ELEV_SRC = os.path.join(ROOT, "TFE Process", "GEE", "2025", "Elevation_SRTM_Alaotra.tif")   # SRTM 30 m
CLS = ["OW", "FO", "GF", "HI", "MW", "RP", "SC"]
I = {c: i for i, c in enumerate(CLS)}
CELL_HA = RES * RES / 1e4
SEED = 2026
rng = np.random.default_rng(SEED)

SCENARIOS = {
    "BAU": [],
    "AIS": [("MW", "RP", "mult", 1.5), ("SC", "RP", "mult", 1.3)],
    "ECS": [("MW", "RP", "set", 0.0), ("OW", "RP", "set", 0.0)],
}

ref = gdal.Open(os.path.join(FACT_DIR, "OCS_2025.tif"))
GT, PRJ = ref.GetGeoTransform(), ref.GetProjection()
NX, NY = ref.RasterXSize, ref.RasterYSize
BOUNDS = (GT[0], GT[3] + NY * GT[5], GT[0] + NX * GT[1], GT[3])


def to90(path, alg, dtype, nodata):
    ds = gdal.Warp("", path, format="MEM", dstSRS=PRJ, outputBounds=BOUNDS, xRes=RES, yRes=RES,
                   resampleAlg=alg, outputType=dtype, dstNodata=nodata)
    return ds.ReadAsArray()


def save(name, arr, dtype=gdal.GDT_Byte, nodata=0):
    ds = gdal.GetDriverByName("GTiff").Create(os.path.join(OUT, name), NX, NY, 1, dtype,
                                              options=["COMPRESS=DEFLATE", "TILED=YES"])
    ds.SetGeoTransform(GT); ds.SetProjection(PRJ)
    b = ds.GetRasterBand(1); b.WriteArray(arr); b.SetNoDataValue(nodata)
    ds = None


def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";"); w.writerow(header); w.writerows(rows)


# ------------------------------------------------------------------ données
YEARS = (2002, 2005, 2012, 2015, 2022)
M = {y: to90(os.path.join(D30, f"GLC_TFE7_{y}_30m.tif"), "mode", gdal.GDT_Byte, 0) for y in YEARS}
fac = {n: gdal.Open(os.path.join(FACT_DIR, f"{n}.tif")).ReadAsArray().astype(np.float64)
       for n in ("Pente", "Dist_Routes", "Dist_Eau", "Dist_Localites")}
fac["Altitude"] = to90(ELEV_SRC, "average", gdal.GDT_Float32, -9999).astype(np.float64)
valid = np.logical_and.reduce([M[y] > 0 for y in YEARS] + [fac[k] > -9999 for k in fac])
for y in YEARS:
    M[y][~valid] = 0
N = int(valid.sum())
print(f"Grille {NX} x {NY}, cellules valides {N} ({N * CELL_HA:,.0f} ha)", flush=True)


def areas(a):
    return np.bincount(a[a > 0].astype(np.int64), minlength=8)[1:] * CELL_HA


def crosstab(a, b):
    m = (a > 0) & (b > 0)
    return np.bincount((a[m].astype(np.int64) - 1) * 7 + b[m] - 1, minlength=49).reshape(7, 7)


def prob(ct):
    r = ct.sum(1, keepdims=True).astype(float)
    p = np.divide(ct, r, out=np.zeros(ct.shape), where=r > 0)
    for i in range(7):
        if r[i, 0] == 0: p[i, i] = 1
    return p


def rules(p, rl):
    q = p.copy()
    for s, d, mode, v in rl:
        i, j = I[s], I[d]; old = q[i, j]; new = old * v if mode == "mult" else v
        q[i, j] = new; q[i, i] -= new - old
        assert q[i, i] >= 0
    return q


# ------------------------------------------------------------------ potentiels
def features(start):
    cols = [(fac["Pente"]), np.log1p(fac["Dist_Routes"]), np.log1p(fac["Dist_Eau"]),
            np.log1p(fac["Dist_Localites"]), fac["Altitude"]]
    X = [c[valid] for c in cols]
    for k in range(1, 8):
        X.append(ndimage.uniform_filter((start == k).astype(np.float32), size=5)[valid])
    for k in range(1, 7):                                   # classe d'origine (SC = référence)
        X.append((start[valid] == k).astype(np.float64))
    X = np.column_stack(X).astype(np.float64)
    return X


FEAT_NAMES = ["pente", "log_dist_routes", "log_dist_eau", "log_dist_localites", "altitude"] + \
             [f"voisinage_{c}" for c in CLS] + [f"origine_{c}" for c in CLS[:6]]


def logit_fit(X, y, iters=25, lam=1e-3):
    Xb = np.column_stack([np.ones(len(X)), X]); b = np.zeros(Xb.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(Xb @ b, -30, 30)))
        W = p * (1 - p)
        H = (Xb * W[:, None]).T @ Xb + lam * np.eye(len(b))
        step = np.linalg.solve(H, Xb.T @ (y - p)); b += step
        if np.abs(step).max() < 1e-6: break
    return b


def potentials(t0, t1):
    """Probabilité de passer à chaque classe j (pour les cellules qui ne sont pas déjà j)."""
    X = features(t0); mu, sd = X.mean(0), X.std(0); sd[sd == 0] = 1; Z = (X - mu) / sd
    a0, a1 = t0[valid], t1[valid]
    pot, coefs, aucs = np.zeros((len(a0), 7)), {}, {}
    for j in range(1, 8):
        cand = np.where(a0 != j)[0]
        pos = cand[a1[cand] == j]; neg = cand[a1[cand] != j]
        pos_s = rng.choice(pos, min(len(pos), 60000), replace=False) if len(pos) else pos
        neg_s = rng.choice(neg, min(len(neg), 120000), replace=False)
        idx = np.concatenate([pos_s, neg_s]); y = np.concatenate([np.ones(len(pos_s)), np.zeros(len(neg_s))])
        b = logit_fit(Z[idx], y)
        s = 1 / (1 + np.exp(-np.clip(np.column_stack([np.ones(len(Z)), Z]) @ b, -30, 30)))
        pot[:, j - 1] = s
        coefs[CLS[j - 1]] = dict(zip(["constante"] + FEAT_NAMES, np.round(b, 4).tolist()))
        # AUC (Mann-Whitney) sur l'échantillon
        sc = s[idx]; order = sc.argsort(); ranks = np.empty(len(sc)); ranks[order] = np.arange(1, len(sc) + 1)
        npos = y.sum(); aucs[CLS[j - 1]] = float((ranks[y == 1].sum() - npos * (npos + 1) / 2) / (npos * (len(y) - npos))) if npos else float("nan")
    return pot, coefs, aucs


def allocate(t0, P, pot):
    """Quotas Markov par transition i->j, cellules les plus aptes, attribution compétitive."""
    a0 = t0[valid].astype(np.int64); out = a0.copy()
    for i in range(1, 8):
        cells = np.where(a0 == i)[0]; n = len(cells)
        if n == 0: continue
        raw = n * P[i - 1]; q = np.floor(raw).astype(int); rem = n - q.sum()
        q[np.argsort(-(raw - q))[:rem]] += 1                 # restes les plus forts
        q[i - 1] = 0                                         # la persistance est le reste
        if q.sum() == 0: continue
        S = pot[cells].copy(); S[:, i - 1] = -1
        js = np.array([j for j in range(7) if q[j] > 0])
        sub = S[:, js]
        flat = np.argsort(-sub, axis=None)
        ci, cj = np.unravel_index(flat, sub.shape)
        taken = np.zeros(n, bool); left = q[js].copy()
        for r, c in zip(ci, cj):
            if left[c] == 0 or taken[r]: continue
            taken[r] = True; left[c] -= 1; out[cells[r]] = js[c] + 1
            if left.sum() == 0: break
    res = np.zeros_like(t0); res[valid] = out
    return res


def scores(start, obs, sim):
    m = valid
    s, o, p = start[m].astype(int), obs[m].astype(int), sim[m].astype(int)
    oa = (o == p).mean()
    ct = np.bincount((o - 1) * 7 + p - 1, minlength=49).reshape(7, 7) / len(o)
    pe = (ct.sum(1) * ct.sum(0)).sum(); kappa = (oa - pe) / (1 - pe)
    qd = 0.5 * np.abs(ct.sum(1) - ct.sum(0)).sum(); ad = (1 - oa) - qd
    oc, sc = o != s, p != s
    hits = (oc & sc & (o == p)).sum(); wrong = (oc & sc & (o != p)).sum()
    miss = (oc & ~sc).sum(); fa = (~oc & sc).sum()
    return dict(accord_global=oa, kappa=kappa, desaccord_quantite=qd, desaccord_allocation=ad,
                figure_of_merit=hits / (hits + wrong + miss + fa), succes_ha=hits * CELL_HA,
                erreurs_classe_ha=wrong * CELL_HA, rates_ha=miss * CELL_HA, fausses_alertes_ha=fa * CELL_HA,
                changement_observe_pct=100 * oc.mean(), changement_simule_pct=100 * sc.mean())


log = {}
# ------------------------------------------------------------------ 1. dynamique observée (90 m)
A = {y: areas(M[y]) for y in YEARS}
wcsv("surfaces_observees_90m_ha.csv", ["Classe"] + [str(y) for y in YEARS],
     [[c] + [f"{A[y][i]:.0f}" for y in YEARS] for i, c in enumerate(CLS)] +
     [["Total"] + [f"{A[y].sum():.0f}" for y in YEARS]])
for a, b in ((2005, 2015), (2015, 2022), (2005, 2022), (2002, 2012), (2002, 2022)):
    ct = crosstab(M[a], M[b]) * CELL_HA
    wcsv(f"transitions_{a}_{b}_ha.csv", ["De \\ Vers"] + CLS + ["Total"],
         [[c] + [f"{x:.0f}" for x in ct[i]] + [f"{ct[i].sum():.0f}"] for i, c in enumerate(CLS)])

# ------------------------------------------------------------------ 2. calibration 2002 -> 2012 -> 2022
P10 = prob(crosstab(M[2002], M[2012]))
pot, coefs, aucs = potentials(M[2002], M[2012])
log["calibration"] = {"AUC_par_classe": aucs, "coefficients_standardises": coefs}
# Les potentiels calibrés sur 2002->2012 sont recalculés sur la carte de départ 2012 (voisinage, origine)
X12 = features(M[2012]); X02 = features(M[2002]); mu, sd = X02.mean(0), X02.std(0); sd[sd == 0] = 1
Z12 = np.column_stack([np.ones(len(X12)), (X12 - mu) / sd])
pot12 = np.column_stack([1 / (1 + np.exp(-np.clip(Z12 @ np.array(list(coefs[c].values())), -30, 30))) for c in CLS])
sim22 = allocate(M[2012], P10, pot12)
save("SIM_2022_calibration.tif", sim22)
val = scores(M[2012], M[2022], sim22)
nul = scores(M[2012], M[2022], M[2012])
log["validation_2022"] = {"modele": val, "modele_nul_persistance": nul}
wcsv("validation_2022.csv", ["Indicateur", "Modèle CA-Markov", "Modèle nul (persistance)"],
     [[k, f"{val[k]:.4f}", f"{nul[k]:.4f}"] for k in val])
qA = areas(sim22)
wcsv("calibration_surfaces_2022_ha.csv", ["Classe", "2012 obs", "2022 simulé", "2022 obs", "Écart (ha)"],
     [[c, f"{A[2012][i]:.0f}", f"{qA[i]:.0f}", f"{A[2022][i]:.0f}", f"{qA[i] - A[2022][i]:.0f}"] for i, c in enumerate(CLS)])
print("Validation 2022 :", {k: round(v, 4) for k, v in val.items()}, flush=True)
print("Modèle nul     :", {k: round(v, 4) for k, v in nul.items()}, flush=True)

# ------------------------------------------------------------------ 3. projections 2022 -> 2042
P20 = prob(crosstab(M[2002], M[2022]))
potP, coefsP, aucsP = potentials(M[2002], M[2022])
X22 = features(M[2022]); X02 = features(M[2002]); mu, sd = X02.mean(0), X02.std(0); sd[sd == 0] = 1
Z22 = np.column_stack([np.ones(len(X22)), (X22 - mu) / sd])
pot22 = np.column_stack([1 / (1 + np.exp(-np.clip(Z22 @ np.array(list(coefsP[c].values())), -30, 30))) for c in CLS])
log["projection"] = {"AUC_par_classe": aucsP, "coefficients_standardises": coefsP}
proj = {}
for name, rl in SCENARIOS.items():
    Pm = rules(P20, rl)
    wcsv(f"matrice_{name}_2022_2042_prob.csv", ["De \\ Vers"] + CLS,
         [[c] + [f"{x:.4f}" for x in Pm[i]] for i, c in enumerate(CLS)])
    s = allocate(M[2022], Pm, pot22)
    save(f"SIM_2042_{name}.tif", s)
    proj[name] = s
    print(f"{name} 2042 :", {c: round(v) for c, v in zip(CLS, areas(s))}, flush=True)

rows = []
for i, c in enumerate(CLS):
    r = [c, f"{A[2022][i]:.0f}"]
    for n in SCENARIOS:
        v = areas(proj[n])[i]; r += [f"{v:.0f}", f"{v - A[2022][i]:+.0f}", f"{100 * (v - A[2022][i]) / A[2022][i]:+.1f}"]
    rows.append(r)
hdr = ["Classe", "2022 obs"]
for n in SCENARIOS:
    hdr += [f"{n} 2042", f"{n} vs 2022 (ha)", f"{n} vs 2022 (%)"]
wcsv("scenarios_2042_surfaces_ha.csv", hdr, rows)

# Transitions des marais sous chaque scénario
rows = []
for n in SCENARIOS:
    ct = crosstab(M[2022], proj[n])[I["MW"]] * CELL_HA
    rows.append([n] + [f"{x:.0f}" for x in ct])
wcsv("scenarios_2042_devenir_marais_ha.csv", ["Scénario"] + [f"MW -> {c}" for c in CLS], rows)

with open(os.path.join(OUT, "journal_modelisation.json"), "w", encoding="utf-8") as fh:
    json.dump(log, fh, ensure_ascii=False, indent=1, default=float)
print("Terminé :", OUT)
