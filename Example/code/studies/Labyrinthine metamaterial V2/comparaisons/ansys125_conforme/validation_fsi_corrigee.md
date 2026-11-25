## Validation au raccord FSI corrigé (2026-11-06 06:24)

Les références ci-dessous utilisent le raccord aux nœuds MSH effectivement assemblés.
La base GBMS (Craig–Bampton puis L-CC) et la base de pression sont complétées par des champs du calcul couplé complet HomoLib ; aucun paramètre n’est ajusté à ANSYS.

| Cas | Champs d’enrichissement | Fréquences indépendantes | Écart max (dB) | Phase max (°) | Écart complexe max (%) |
|---|---:|---:|---:|---:|---:|
| Fermé | 12 | 36 | 0.04315 | 0.17182 | 0.50854 |
| Ouvert | 10 | 29 | 0.09354 | 0.20496 | 1.13602 |

Critères : 0,1 dB, 1 degré et 2 % sur la transmission complexe. Ils sont satisfaits aux fréquences indépendantes contrôlées, y compris autour des résonances et creux sélectionnés. Cela ne certifie ni la convergence du maillage ni toutes les fréquences intermédiaires.
Les références complètes résolvent 226 445 inconnues (fermé) ou 255 347 (ouvert). Leurs résidus solides et acoustiques sont inférieurs à 1e-7. Le bilan de puissance est vérifié sur tous les champs sauvegardés.

Résultats actuels : `air/ansys125_conforme/air_closed_q2/corrige/transfer.csv` et `air_open_q2/corrige/transfer.csv`. Les détails sont dans `corrige/validation.csv`, `response_metadata.txt` et `comparaisons/ansys125_conforme/validation_fsi_corrigee.json`.
Graphiques de contrôle : `comparaisons/ansys125_conforme/fiabilisation_closed.png` et `fiabilisation_open.png`. Comparaison ANSYS ouverte actualisée : `comparaisons/ansys_fsi_renumerote/comparaison_open.png` (PDF et CSV associés).
Le solide sans air est repris de son résultat GBMS existant et n’est pas revalidé par cette exécution. Les exports ANSYS fermés `CLFRF_IN.txt` et `CLFRF_OUT.txt` sont absents.
