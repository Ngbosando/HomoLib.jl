# Raffinement progressif des cas conformes HomoLib

À lancer depuis un terminal PowerShell, avec Julia 1.12.5 pour réutiliser les caches existants.
Aucun calcul n'a été lancé pour préparer ces commandes.

```powershell
cd "C:\Users\installadm\Desktop\Julia\Dev\HomoLib\Example\code\studies\Labyrinthine metamaterial V2"
$projet = "C:\Users\installadm\Desktop\Julia\Dev\HomoLib"
```

Le cas `ansys125_conforme` déjà résolu sert de référence : hXY = 3,1 mm,
4 couches Z dans le demi-cœur, 2 dans le débord des plaques ; 52 809 nœuds solides.
Il n'est pas nécessaire de le recalculer pour commencer.

## 1. Raffiner Z, en gardant la même taille cible XY et les mêmes cibles d'air

Lancer d'abord ce niveau, puis examiner le résultat avant de passer au suivant :

```powershell
julia --project="$projet" --startup-file=no etude.jl maillage_conforme conforme_z6 h_xy=0.0031 n_core=6 n_plate=3 max_nodes=350000 max_elements=350000
Get-Content "maillages\conforme_z6\mesh_info.txt"
julia --project="$projet" --startup-file=no etude.jl trois_cas conforme_z6
```

Si nécessaire, poursuivre à 8/4 couches :

```powershell
julia --project="$projet" --startup-file=no etude.jl maillage_conforme conforme_z8 h_xy=0.0031 n_core=8 n_plate=4 max_nodes=350000 max_elements=350000
Get-Content "maillages\conforme_z8\mesh_info.txt"
julia --project="$projet" --startup-file=no etude.jl trois_cas conforme_z8
```

## 2. Une fois l'effet de Z stabilisé, raffiner XY

```powershell
julia --project="$projet" --startup-file=no etude.jl maillage_conforme conforme_xy26_z8 h_xy=0.0026 n_core=8 n_plate=4 max_nodes=350000 max_elements=350000
Get-Content "maillages\conforme_xy26_z8\mesh_info.txt"
julia --project="$projet" --startup-file=no etude.jl trois_cas conforme_xy26_z8
```

`max_nodes` et `max_elements` sont des plafonds de travail, pas des nombres de
nœuds visés. Le mailleur vérifie les nœuds uniques solide+air. Ces niveaux peuvent
dépasser le budget du modèle importable dans ANSYS Student ; ils servent ici à HomoLib.
Les nombres réels sont imprimés et enregistrés dans mesh_info.txt, puis dans les titres.

Un nom correspond à un jeu de paramètres immuable. Pour d'autres tailles/couches,
choisir un autre nom : ne pas remplacer les fichiers d'un cas déjà résolu.
Les options `near_size` et `far_size` permettent ensuite de raffiner l'air, mais
les garder fixes pendant la première comparaison XY/Z. La conformité impose que
l'air partage aussi les nouvelles subdivisions des interfaces.

## Ce que fait trois_cas

- Assemblage solide, base GBMS à 320 modes fixes et relèvement des ports.
- Calcul sans air initial.
- Cavité fermée, puis air ouvert, avec les mêmes paramètres physiques.
- Validation des deux réductions couplées contre le calcul complet du même maillage.
- Au plus huit mises à jour de la base couplée par lancement, puis tracé des trois cas.

Le plan de contrôle par défaut est désormais celui du raccord FSI corrigé, avec
les points autour des pics et des creux. Si la tolérance de réduction n'est pas
atteinte, les champs terminés sont conservés ; relancer la même commande reprend
les références compatibles. Un arrêt de validation ne signifie pas convergence du maillage.

La courbe **sans air** de la superposition reste la GBMS initiale : la présente
campagne ne certifie pas sa troncature. Les deux cas **avec air** doivent passer
leurs contrôles indépendants avant d'être utilisés comme courbes corrigées.

## Résultats, pour un cas nommé CAS

- Nœuds solides : `maillages/CAS/mesh_info.txt`.
- Nœuds air/total et éléments : `air/CAS/air_closed_q2/mesh_info.txt` et `air_open_q2/mesh_info.txt`.
- FRF fermée validée : `air/CAS/air_closed_q2/corrige/transfer.csv`.
- FRF ouverte validée : `air/CAS/air_open_q2/corrige/transfer.csv`.
- Erreurs de réduction : `corrige/validation.csv`, `response_metadata.txt`.
- Figure des trois cas : `comparaisons/CAS/transmission_trois_cas_corrige.png`.
- Journaux de calcul : `journaux/`.

Pour les cas avec air, utiliser les CSV du sous-dossier **corrige**, pas le
transfer.csv initial situé un niveau au-dessus.

## Superposer les maillages avec air après calcul

Dans un REPL neuf, activer le projet HomoLib, se placer dans V2, puis :

```julia
include("comparaisons.jl")
cas = ["ansys125_conforme", "conforme_z6", "conforme_z8"]
for mode in ("closed", "open")
    tables = map(cas) do nom
        cfg = solid_case(nom; gbms_nfixed=320)
        acfg = air_case(nom)
        dir = verified_air_directory(cfg, acfg, mode)
        modele = deserialize(joinpath(dir, "model.jls"))
        mesh = deserialize(joinpath(air_directory(acfg, mode), "mesh.jls"))
        n = modele.r.nodes + size(mesh.xyz, 1) - length(mesh.fsi_global)
        (n, read_transfer(joinpath(dir, "transfer.csv")))
    end
    plot_mesh_convergence(;
        tables, stem="conforme_Z_"*mode,
        metrics_name="conforme_Z_"*mode*"_ecarts",
        extrema_name="conforme_Z_"*mode*"_extrema",
        title="Transmission quart guidé (air "*mode*", raffinement Z)",
        node_label="nœuds au total", column_label="total_nodes")
end
```

Les figures, superpositions CSV, écarts entre niveaux et extrema sont écrits
sous comparaisons/. Pour le test XY, remplacer la liste par
`["conforme_z8", "conforme_xy26_z8"]` et adapter le nom des sorties.

Le programme ne déclare pas automatiquement la convergence spatiale. Comparer
notamment la fréquence et la profondeur des creux, les pics et les écarts entre
les deux derniers maillages. Le pas standard de 5 Hz limite la précision de
localisation d'un creux étroit ; les contrôles de réduction et la convergence
spatiale sont deux vérifications distinctes.
