# Alaotra Ramsar CA-Markov

**Occupation du sol (2005-2025) et scénarios à l'horizon 2045 dans le site Ramsar n° 1312 (lac Alaotra, Madagascar) et sa zone tampon de 20 km**

> **Mise à jour de janvier 2027.** La première version de ce dépôt présentait des projections réalisées avec le plugin MOLUSCE (par exemple +148 000 ha de rizières et −41 073 ha de marais en scénario d'intensification). Ces résultats étaient erronés et sont **remplacés** par ceux d'un modèle CA-Markov entièrement scripté en Python. Ne plus utiliser les anciens chiffres.

## Résultats principaux

| Indicateur | Zone d'étude (1 678 700 ha) | Site Ramsar |
|---|---|---|
| Rizières 2005-2025 | +22 540 ha | −20 129 ha |
| Marais 2005-2025 | −6 001 ha | −1 246 ha |
| Marais 2025-2045, tendanciel (BAU) | −230 ha | −586 ha |
| Marais 2025-2045, intensification (AIS) | −4 727 ha | −2 061 ha |
| Marais 2025-2045, conservation (ECS) | +8 763 ha | +408 ha |

Un test indépendant avec GLC_FCS30D (2022-2042) donne −5 185 ha de marais dans le site en scénario AIS.

## Fiabilité : à lire avant d'utiliser les cartes

- Précision globale de la carte 2025 : 95,70 % (Kappa 0,95) sur 302 points vérifiés sur le terrain en avril et mai 2026. Leurs coordonnées ont été perdues dans une panne informatique : ce chiffre ne peut pas être recalculé.
- La même carte ne concorde qu'à 38,4 % avec un second jeu de 357 points étiquetés.
- Validation du modèle sur 2025 : figure de mérite de 23,5 % ; accord global de 67,2 %, inférieur à celui d'un modèle nul de persistance (71,7 %).
- Environ 29 % de la zone change de classe entre deux cartes successives, en partie à cause d'incohérences de classification.

## Contenu

| Dossier | Contenu |
|---|---|
| `01_gee_scripts` | Classifications Random Forest 2005, 2015 et 2025 (Google Earth Engine) |
| `02_r_analysis` | Script R du mémoire (non utilisé pour l'article) |
| `03_ca_markov` | Modèle CA-Markov, tableaux et figures (Python) |
| `04_figures` | Figures 1 à 5 de l'article |
| `05_glc_fcs30d` | Test de robustesse avec GLC_FCS30D |
| `06_maps` | Cartes classées (30 m et 90 m) et projections 2045 (GeoTIFF, EPSG:32738 pour la grille de 90 m) |
| `07_tables` | Tableaux de résultats (CSV, séparateur « ; ») |

Codes des classes : 1 OW eau libre, 2 FO forêt, 3 GF galerie forestière, 4 HI habitations et infrastructures, 5 MW marais, 6 RP rizières, 7 SC savanes et cultures pluviales ; 0 hors zone.

## Citation

Article en préparation : Kouton, B.N., Ozer, P., Gouwakinnou, G.N. *Socio-ecological vulnerability and land-use conflict modelling in a tropical Ramsar wetland: historical diagnosis and prospective scenarios to 2045 for Lake Alaotra, Madagascar.*

Dépôt : https://github.com/BignonKOUTON/Alaotra-ramsar-ca-markov

## Financement

- Académie de Recherche et d'Enseignement Supérieur (ARES, Belgique) : bourse de mobilité, Master GRCA
- Fondation Roi Baudouin, Fonds Elisabeth et Amélie (référence 2026-I4811181-0029606) : mission de terrain à Madagascar

## Licence

Code : MIT (`LICENSE`). Cartes, tableaux, figures et documentation : CC BY 4.0 (`LICENSE-DATA.md`).

## Contact

koutonbignonnicanor@gmail.com
