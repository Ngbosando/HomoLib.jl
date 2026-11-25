# Étude du quart — transmission vibratoire

Point d'entrée : `run_study.ps1`. Tous les scripts de ce dossier servent au
quart du spécimen. Les résultats et les maillages existants sont conservés.

Dans un terminal PowerShell ouvert dans ce dossier :

```powershell
.\run_study.ps1
.\run_study.ps1 -CheckPlates -ExportMeshes -ClosedAir
```

Avec `-CheckPlates -ClosedAir`, la cavité utilise le dernier maillage
avec plaques raffinées ; sans `-CheckPlates`, elle utilise le solide à
469 737 nœuds. Le lanceur acoustique accepte aussi `-UsePlateMesh` explicitement.

La première commande calcule/reprend les niveaux solides à 311 368 et
469 737 nœuds, puis compare leurs transmissions à la référence à 174 498
nœuds. La seconde ajoute le contrôle des plaques, les exports ANSYS et
la cavité fermée. Un seul solveur lourd est exécuté à la fois.
Les étapes terminées sont réutilisées, pas recalculées systématiquement.
Julia utilise le projet HomoLib ; les traceurs Python utilisent numpy et matplotlib.

## Révision des pratiques Julia et ajout de comparaisons

Les fichiers Julia peuvent maintenant être chargés avec `include` sans lancer
un calcul, exporter un maillage ou créer les dossiers de résultats. Les
lanceurs PowerShell gardent leur interface ; ENV est lu par des adaptateurs
à l'entrée, puis les fonctions reçoivent une configuration explicite.
`solid_config` et `air_config` renvoient des NamedTuple dont les champs sont
concrets ; il n'y a plus de chemins/paramètres globaux figés à l'inclusion.

Exemple depuis le REPL Julia, avec le projet HomoLib actif :

```julia
include("run_refined_transmission.jl")

cfg = solid_config(
    mesh_file = raw"D:\Logiciels\labyrinth_gbms_work\refinement\mesh_h2_plate2p8\quarter_tet10.msh",
    cache_dir = raw"D:\Logiciels\labyrinth_gbms_work\refinement\solid_plate_refined",
    result_dir = raw"D:\Logiciels\labyrinth_gbms_work\comparaisons\eta_005",
    loss_factor = 0.05,
    frequencies = 20.0:5.0:2000.0,
    save_basis = true,
)
# Action explicite ; include ne déclenche pas cette résolution.
# result = solve_quarter(cfg)
```

Pour simplement comparer les réponses d'un modèle déjà réduit :

```julia
using Serialization
r = deserialize(raw"D:\Logiciels\labyrinth_gbms_work\refinement\guided_plate_refined\reduced.jls")
rows = response(r.Kr, r.Mr, r.fr, r.cir, r.cor;
                loss_factor=0.1, frequencies=20.0:1.0:2000.0)
# rows contient fréquence, parties réelles/imaginaires, TF en dB et phase.
```

Cette dernière fonction n'enrichit pas la base : si l'amortissement ou la
bande changent, il faut vérifier à nouveau sa convergence. Les changements
de matériau, de maillage ou de contraintes exigent un nouvel assemblage et
un nouveau dossier cache. Les contraintes des plaques restent guidées.

Pour des comparaisons ANSYS, `ansys_transmission(frf_in, frf_out)` est séparé
de la lecture et du tracé. `analyse_ansys_frf(; input_path, output_path,
output_dir, make_plot=false)` retourne les résultats calculés. La grille
n'est plus imposée à 20 Hz ; les deux fichiers IN/OUT doivent partager la même.

Les principales corrections de code sont :

- inversion et réorthogonalisation avec buffers réutilisés, `mul!`, `copyto!`
  et broadcasts en place ; mutations signalées par `!` ;
- choix de réordonnancement dans un Vector concret, au lieu de `Any[]` ;
- séparation des noyaux et des données désérialisées ; projection acoustique
  sans closure sur la matrice V réassignée à chaque enrichissement ;
- trace normale de l'interface dans une fonction spécialisée, avec parcours
  des matrices par colonnes et réutilisation de son vecteur temporaire ;
- concaténation finale des blocs de triangles ; volume de tétraèdre calculé
  sans petites matrices temporaires ;
- GC automatique dans les itérations courantes ; libérations explicites
  conservées aux transitions des grosses allocations pour le PC de 8 Go.

Un unique `try/finally` explicite reste dans `with_gmsh`, hors des noyaux
numériques. Il garantit `finalize()` même si le maillage ou l'import échoue.
Une session Gmsh déjà ouverte dans le REPL est refusée et reste intacte.
Remplacer ce mécanisme par un simple appel à `finalize()` en fin de fonction
laisserait la bibliothèque ouverte lors d'une exception. La syntaxe `do`
centralise cette gestion ; elle ne supprime pas le besoin de nettoyage.

Références : [guide de style Julia](https://docs.julialang.org/en/v1/manual/style-guide/),
[performances](https://docs.julialang.org/en/v1/manual/performance-tips/),
[finally et ressources](https://docs.julialang.org/en/v1/manual/control-flow/#finally-Clauses).

Les vérifications effectuées ont contrôlé les types inférés des petits
noyaux, les mutations, la fermeture des ressources sur erreur et les
transmissions enregistrées. Après compilation, sur un système test de
4 000 inconnues, l'inversion corrigée passe d’environ 450 ko à 129 ko
alloués par appel, soit 71,3 % de moins. Ce n'est pas une mesure du gain
sur le calcul complet. Les réponses des trois modèles solides enregistrés
et du modèle de cavité fermée sont reproduites à 0 dB d'écart sur leurs
grilles de référence. La boucle complète de réduction reproduit aussi
l’ancienne version sur le système de contrôle. Sur l’interface du cas réel
à 480 318 nœuds, l’écart relatif de la matrice de couplage vaut 9,03×10⁻¹⁷ ;
les opérateurs acoustiques passent également la comparaison. La version de JuliaFormatter déjà installée est
utilisée pour uniformiser la présentation ; aucune dépendance n'est ajoutée
au projet HomoLib.


Les adaptateurs METIS/CHOLMOD restent liés à l’environnement installé :
METIS_jll est chargé par son UUID car il est une dépendance transitive du
projet ; les statistiques natives CHOLMOD servent à estimer la mémoire sans
matérialiser son énorme facteur L. Ces accès sont isolés et testés ici sous
Julia 1.12.5. Si cette étude devient un paquet autonome, METIS_jll devra être
une dépendance explicite ; un changement de Julia/SuiteSparse demande de
revérifier ces deux adaptateurs. Le projet général HomoLib reste inchangé.

## Modèle physique

Quart X ≥ 0, Z ≤ −36,5 mm ; géométrie STEP `b3d.step` en mètres après
import. Le jeu de 0,1 mm sous le cœur est comblé par prolongement de la
plaque inférieure, conformément au raccordement demandé.
Symétries UX=0 sur X=0 et UZ=0 sur Z=−36,5 mm. Les deux faces extérieures
des plaques sont guidées : UX=UZ=0 et UY libre. Pression harmonique de
1 Pa en +Y à l'entrée. E=1,49 GPa, ν=0,42, ρ=1210 kg/m³,
facteur de perte 0,1. Aucun lien mécanique périodique n'est imposé.
Les accélérations moyennes sont complexes et pondérées par les intégrales
Tri6 ; TF = 20 log10(|a_sortie/a_entrée|), de 20 à 2000 Hz.

Les dimensions du STEP ne sont pas exactement celles de l'article :
plaques 133,4 × 104 mm et longueur totale 166 mm. Un maillage convergé de
ce STEP ne prouve donc pas l'identité avec la courbe publiée.

## Pourquoi le calcul est devenu plus rapide

1. **Réduction adaptée à la transmission.** Les premières tentatives GBMS
   extrayaient de nombreux modes globaux, de frontière puis d'intérieur.
   Le calcul actuel construit une base rationnelle de Krylov dépendante
   du chargement et projette K/M par Galerkin. Les niveaux raffinés ont
   terminé avec 96 coordonnées structurales. Ce solveur n'est donc plus
   une décomposition GBMS modale des frontières et de l'intérieur.
2. **Factorisation réutilisée.** K + (2π·1000)² M est factorisée une fois,
   en réel ; les résolutions complexes de fréquence utilisent les petites
   matrices réduites. Le décalage ne change pas les équations physiques.
3. **Moins de mémoire.** Un triangle de K/M ; facteur Float32, indices
   Int32 ; résidus et corrections itératives Float64 à chaque inversion,
   tolérance relative 10⁻¹⁰. Projection et réponse restent en Float64.
   Le réordonnancement AMD ou METIS est choisi d'après son coût symbolique
   et le budget du facteur numérique. Ce budget n'est pas la RAM totale.
4. **Assemblage et projection bornés.** Blocs de 1500 éléments fusionnés
   en arbre, plutôt que recopier la matrice globale à chaque ajout.
   Projection par 8 colonnes, uniquement pour les nouvelles directions :
   les anciens blocs projetés sont réutilisés. On garde Q sans stocker aussi M·Q.
   Cela évite beaucoup d'allocations et de pagination sur le PC de 8 Go.
5. **Correction d'un ralentissement identifié pendant le raffinement.**
   `diag(CSC)` produisait un `SparseVector`, propagé aux résolutions.
   `Symmetric(CSC)*SparseVector` empruntait ici un chemin presque dense
   dans Julia 1.12. Les conversions explicites en `Vector` suppriment ce
   coût sans changer le produit. Une vérification ponctuelle a reproduit
   le problème. Cela explique les essais de raffinement bloqués observés ;
   les anciens calculs de huit heures n'ont pas tous été profilés.

Pour l’air, la matrice d’interface est projetée directement dans la petite
base du solide. Les pressions réduites sont ensuite éliminées par complément
de Schur, vérifié contre le système couplé réduit. Cela évite de factoriser
le bloc solide/air réduit complet à chaque fréquence.

Sur ce PC, après correction, le niveau 311 368 a pris environ 7 minutes
pour la réduction/réponse ; celui à 469 737 environ 12 minutes, plus
3 minutes d'assemblage. Ces durées incluent la compilation et les écritures
observées dans les journaux, et varient avec la mémoire disponible.

## Convergence : ne pas confondre deux contrôles

La **réduction** exige deux enrichissements successifs changeant TF de
moins de 0,01 dB sur 397 fréquences. Le marqueur `basis_converged.txt`
valide ce contrôle seulement. Le dernier changement vaut 6,46×10⁻⁹ dB
à 311 368 nœuds et 3,80×10⁻⁸ dB à 469 737 nœuds.

Le **maillage** se contrôle ensuite entre niveaux, avec évaluation des
modèles réduits tous les 0,5 Hz :

| Comparaison | Écart maximal | Écart RMS |
|---|---:|---:|
| 174 498 → 311 368 | 4,830 dB | 2,064 dB |
| 311 368 → 469 737 | 2,102 dB | 0,761 dB |
| 469 737 → 480 318 (plaques raffinées) | 0,533 dB | 0,067 dB |

Le même maillage de référence a aussi été recalculé avec le solveur accéléré :
écart maximal de 1,72×10⁻⁷ dB sur les 397 fréquences. Le test de projection
incrémentale vérifie séparément son égalité à la projection complète.

Le cœur est raffiné de 3,4 à 2,5 puis 2,0 mm, les plaques restant à 4 mm.
**La convergence complète du maillage n'est pas encore démontrée.**
La réduction du niveau à 480 318 nœuds se stabilise aussi à 96 coordonnées
(dernier changement 5,71×10⁻⁸ dB). Elle a pris environ 16 minutes, en plus de
4 minutes d’assemblage. Une factorisation du grand système reste nécessaire
pour construire la base : le gain ne supprime pas ce besoin de mémoire.

Le contrôle supplémentaire conserve une taille cible de 2 mm dans le cœur
et raffine les plaques à 2,8 mm : 480 318 nœuds, 248 789 Tet10. Son résultat
est ajouté automatiquement à la comparaison.
Les lignes ±0,5 dB du graphique sont un repère de lecture, pas une
tolérance imposée par l'article ou par l'utilisateur.

## Fichiers utiles conservés

| Fichiers | Rôle |
|---|---|
| `run_study.ps1` | Point d'entrée, étapes successives |
| `run_refinement_solid.ps1`, `run_plate_refinement.ps1` | Reprise des deux niveaux et contrôle des plaques |
| `quarter_mesh.jl`, `mesh_plate_refinement.jl` | Géométrie raccordée et maillage Tet10 |
| `run_refined_transmission.jl`, `study_config.jl` | API paramétrable, assemblage et réduction du quart guidé |
| `refined_factor.jl`, `nodal_dissection.jl`, `prepare_nodal_ordering.jl`, `quarter_utils.jl` | Résolution corrigée, ordre creux, compatibilité caches et sauvegarde |
| `evaluate_solid_convergence.jl`, `plot_mesh_convergence.py` | Comparaison des transmissions, extrema et CSV |
| `run_air_cases.ps1`, `mesh_labyrinth_air.jl`, `labyrinth_air_solver.jl` | Cavité fermée, puis air ouvert sur demande |
| `plot_transmission_air.py` | Transmissions sans air / avec air au niveau choisi (469 737 ou 480 318) |
| `export_refined_ansys.jl`, `export_pressure_meshes.jl` | Vrais maillages solides CDB/MSH et pression MSH |
| `analyse_frf_ansys.jl` | Comparaison avec les données ANSYS de l'utilisateur |

Les anciens lanceurs GBMS/lowmem, reprises modales, diagnostics ponctuels,
tests de plaques libres/guidées et traceurs intermédiaires ont été supprimés.
Leurs matrices, résultats et maillages restent disponibles. Le code général
de HomoLib et les autres études ne sont pas modifiés.

## Emplacement des sorties

Les maillages d'origine et la référence restent sous `results` dans cette
étude. Les nouveaux fichiers volumineux sont sous
`D:\Logiciels\labyrinth_gbms_work\refinement` :

- `guided_311368`, `guided_469737` : CSV, bases et matrices réduites ;
- `guided_plate_refined` et `mesh_h2_plate2p8` : contrôle des plaques ;
- `comparison` : transmissions et rapports de convergence ;
- `ansys_mesh_311368`, `ansys_mesh_469737`, `ansys_mesh_480318` :
  véritables fichiers `.cdb` et `.msh` ;
- `fsi_480318_originalair\air_closed` : cavité fermée sur le maillage avec
  plaques raffinées (ou `fsi_469737_originalair` avec le lanceur sans contrôle des plaques).

Ne pas réutiliser un cache après changement de géométrie, de matériau ou de
conditions aux limites : choisir de nouveaux dossiers `LAB_RESPONSE_CACHE`
et `LAB_RESPONSE_OUT`. Un CSV intermédiaire ne garantit pas la convergence.
Le fichier de maillage à 98 650 nœuds déjà exporté reste dans
`results\ansys_mesh_98650`.

L'air utilise ρ=1,2043 kg/m³, c=343,2 m/s. La cavité fermée garde des parois
latérales rigides. Le contrôle acoustique direct conserve la réduction du
solide ; il ne constitue pas une vérification du modèle solide complet.
Les anciens cas à 174 498 nœuds restent sous `results` ; le raffinement du
maillage d'air et du domaine/PML ouvert est distinct et n'est pas établi ici.

## Résultat de la cavité fermée sur le solide à 480 318 nœuds

Calcul terminé avec 96 coordonnées solides et 577 coordonnées acoustiques.
Dernier enrichissement acoustique : 7,71×10⁻⁶ dB sur les 397 fréquences.
Le contrôle avec tous les 26 862 degrés de liberté acoustiques aux fréquences
775, 920, 1125, 1560 et 1925 Hz donne un écart maximal de 5,28×10⁻¹⁰ dB
et un résidu relatif maximal de 2,09×10⁻¹¹. La base solide reste réduite
dans ce contrôle. Cela vérifie la réduction acoustique, pas la convergence
spatiale du maillage d’air.

Courbe : `refinement/comparison/transmission_solid_air_480318.png`, PDF et CSV.
Les courbes couplées sont échantillonnées tous les 5 Hz ; les fréquences des
résonances étroites ne sont donc pas localisées plus finement par ce tracé.
Le maillage réellement utilisé est conservé sous
`refinement/fsi_480318_originalair/air_closed/air_pressure_only.msh`.


Les scripts de tests ponctuels déjà passés et les copies de développement sur D: ont été supprimés. Les contrôles de résidu, d'orthogonalité et de convergence internes aux solveurs restent actifs. Le code de référence se trouve ici sur C: ; les gros fichiers de calcul restent sur D: pour préserver l'espace du disque système.
