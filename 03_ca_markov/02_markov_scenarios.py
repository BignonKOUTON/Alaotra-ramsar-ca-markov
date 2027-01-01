# -*- coding: utf-8 -*-
"""
02_markov_scenarios.py
Calcule, à partir des cartes préparées par 01_preparer_entrees.py :
  - les matrices de transition observées (2005-2015, 2015-2025, 2005-2025) en ha et en probabilités ;
  - le test de calibration en quantité : 2015 x P(2005-2015) -> 2025 prédit, comparé à 2025 observé ;
  - les matrices des trois scénarios 2025-2045, avec des règles écrites ici, explicitement ;
  - la demande (surface attendue par classe en 2045) pour chaque scénario.
Ces demandes sont les quantités à imposer dans l'outil d'allocation (Dinamica EGO, TerrSet, etc.)
et la référence pour contrôler les sorties : aucune surface ne doit être saisie à la main.

Lancer :
  "C:\\Program Files\\QGIS 3.44.15\\bin\\python-qgis-ltr.bat" 02_markov_scenarios.py <racine_du_projet> 90
"""
import os
import sys
import csv
import numpy as np
from osgeo import gdal

gdal.UseExceptions()

ROOT = sys.argv[1]
RES = int(sys.argv[2]) if len(sys.argv) > 2 else 90
DIR = os.path.join(ROOT, "TFE Process", "GEE", "CA_Markov_v2", f"{RES}m")
OUT = os.path.join(DIR, "markov")
os.makedirs(OUT, exist_ok=True)

CLS = ["OW", "FO", "GF", "HI", "MW", "RP", "SC"]   # codes 1..7
I = {c: i for i, c in enumerate(CLS)}
CELL_HA = RES * RES / 10000.0

# ---------------------------------------------------------------------------
# RÈGLES DES SCÉNARIOS : à discuter avec les encadrants, puis à recopier telles
# quelles dans la section 2.5 du manuscrit. Chaque règle modifie une probabilité
# de transition ; la différence est reportée sur la persistance de la classe
# d'origine (diagonale), pour ne pas déformer les autres transitions.
# ---------------------------------------------------------------------------
SCENARIOS = {
    "BAU": [],                                   # matrice observée 2005-2025, inchangée
    "AIS": [("MW", "RP", "mult", 1.5),           # pression rizicole accrue sur les marais
            ("SC", "RP", "mult", 1.3)],          # et sur les savanes / cultures pluviales
    "ECS": [("MW", "RP", "set", 0.0),            # aucune conversion marais -> riz
            ("OW", "RP", "set", 0.0)],           # aucune conversion eau libre -> riz
}


def read(year):
    return gdal.Open(os.path.join(DIR, f"OCS_{year}.tif")).ReadAsArray()


def crosstab(a, b):
    m = (a > 0) & (b > 0)
    idx = (a[m].astype(np.int64) - 1) * 7 + (b[m].astype(np.int64) - 1)
    return np.bincount(idx, minlength=49).reshape(7, 7)


def to_prob(ct):
    rows = ct.sum(axis=1, keepdims=True).astype(float)
    p = np.divide(ct, rows, out=np.zeros_like(ct, dtype=float), where=rows > 0)
    for i in range(7):
        if rows[i, 0] == 0:
            p[i, i] = 1.0
    return p


def apply_rules(p, rules):
    q = p.copy()
    for src, dst, mode, val in rules:
        i, j = I[src], I[dst]
        old = q[i, j]
        new = old * val if mode == "mult" else val
        q[i, j] = new
        q[i, i] -= (new - old)                    # compensation sur la persistance
        if q[i, i] < 0:
            raise ValueError(f"Règle {src}->{dst} : persistance négative, règle trop forte")
    assert np.allclose(q.sum(axis=1), 1.0)
    return q


def write_matrix(path, m, fmt):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";")
        w.writerow(["De \\ Vers"] + CLS + ["Total"])
        for i, c in enumerate(CLS):
            w.writerow([c] + [fmt(x) for x in m[i]] + [fmt(m[i].sum())])


def write_table(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";")
        w.writerow(header)
        w.writerows(rows)


ha = lambda x: f"{x:.0f}"
pr = lambda x: f"{x:.4f}"

o = {y: read(y) for y in (2005, 2015, 2025)}
area = {y: np.bincount(o[y][o[y] > 0].astype(np.int64), minlength=8)[1:] * CELL_HA for y in o}

# 1. Matrices observées
P = {}
for a, b in ((2005, 2015), (2015, 2025), (2005, 2025)):
    ct = crosstab(o[a], o[b])
    write_matrix(os.path.join(OUT, f"transitions_{a}_{b}_ha.csv"), ct * CELL_HA, ha)
    P[(a, b)] = to_prob(ct)
    write_matrix(os.path.join(OUT, f"transitions_{a}_{b}_prob.csv"), P[(a, b)], pr)

# 2. Calibration en quantité : 2015 x P(2005-2015) = 2025 prédit
pred25 = area[2015] @ P[(2005, 2015)]
rows = []
for i, c in enumerate(CLS):
    err = pred25[i] - area[2025][i]
    rows.append([c, ha(area[2015][i]), ha(pred25[i]), ha(area[2025][i]), ha(err),
                 f"{100 * err / area[2025][i]:.1f}"])
qdis = 0.5 * np.abs(pred25 - area[2025]).sum() / area[2025].sum()
rows.append(["Désaccord de quantité (%)", "", "", "", "", f"{100 * qdis:.2f}"])
write_table(os.path.join(OUT, "calibration_quantite_2025.csv"),
            ["Classe", "2015 obs (ha)", "2025 prédit (ha)", "2025 obs (ha)", "Écart (ha)", "Écart (%)"], rows)

# 3. Scénarios 2045 (pas de 20 ans, matrice 2005-2025)
base = P[(2005, 2025)]
demand = {}
for name, rules in SCENARIOS.items():
    m = apply_rules(base, rules)
    write_matrix(os.path.join(OUT, f"matrice_{name}_2025_2045_prob.csv"), m, pr)
    demand[name] = area[2025] @ m

# Variante de sensibilité : matrice 2015-2025 (10 ans) appliquée deux fois
demand["BAU_2x10ans"] = area[2025] @ P[(2015, 2025)] @ P[(2015, 2025)]

rows = []
for i, c in enumerate(CLS):
    r = [c, ha(area[2005][i]), ha(area[2015][i]), ha(area[2025][i])]
    for k in demand:
        r += [ha(demand[k][i]), ha(demand[k][i] - area[2025][i])]
    rows.append(r)
tot = ["Total", ha(area[2005].sum()), ha(area[2015].sum()), ha(area[2025].sum())]
for k in demand:
    tot += [ha(demand[k].sum()), ""]
rows.append(tot)
hdr = ["Classe", "2005 obs", "2015 obs", "2025 obs"]
for k in demand:
    hdr += [f"{k} 2045", f"{k} vs 2025"]
write_table(os.path.join(OUT, "demandes_2045_ha.csv"), hdr, rows)

# Résumé console
print(f"Résolution {RES} m — surfaces en ha")
print(f"{'':4}{'2005':>10}{'2015':>10}{'2025':>10}" + "".join(f"{k:>14}" for k in demand))
for i, c in enumerate(CLS):
    print(f"{c:4}{area[2005][i]:10.0f}{area[2015][i]:10.0f}{area[2025][i]:10.0f}" +
          "".join(f"{demand[k][i]:14.0f}" for k in demand))
print(f"Calibration : désaccord de quantité 2025 prédit/observé = {100 * qdis:.2f} %")
print(f"Fichiers écrits dans {OUT}")
