# Labyrinthine metamaterial V2 (maillages conformes du quart guidé)

## Correction de la numérotation FSI (comparaison à la V1 restaurée)

**Les anciens résultats couplés V2 et leurs certificats de réduction sont invalidés
physiquement.** Le MSH2 exporté par Gmsh renumérotait le solide alors que la FSI
utilisait les indices du cache géométrique conforme. Sur `ansys125_conforme`,
52 755 des 52 809 nœuds changent d'indice. K et M étaient cohérents entre eux,
mais B raccordait les pressions à des déplacements correspondant à d'autres positions.
Des résidus et bilans de puissance faibles ne détectaient pas ce mauvais raccord.

La FSI utilise maintenant une bijection de coordonnées vers les nœuds du MSH
réellement assemblé, y compris les milieux Q2. L'export solide préserve aussi
les identifiants avec `Mesh.PreserveNumberingMsh2=1`. Les anciens couplages sont
refusés et la version du noyau de référence invalide leurs anciennes validations.

La comparaison V1/V2 et le test de raccord corrigé sont dans
`comparaisons/v1_v2/comparaison_v1_v2.png` (aussi PDF et CSV).
Les FRF `transmission_open/closed_fsi_renumerote.csv` sont des diagnostics avec
les bases GBMS initiales, sans les compléments de réponse. La validation a été refaite avec le raccord corrigé : utiliser les résultats des dossiers `corrige` présentés ci-dessous.
Pour l'air ouvert, sur les 98 fréquences ANSYS communes, l'écart RMS passe
de 6,402 dB avant raccord à 2,429 dB pour le diagnostic initial après raccord (V1 : 1,104 dB). Le résultat enrichi validé donne désormais 1,765 dB RMS face à ANSYS.
Les matrices solides et les modes d'air existants restent réutilisables.

Pour reconstruire explicitement le cas courant, une fois ses autres calculs terminés :

```text
julia --project=<HomoLib> etude.jl reparer_fsi ansys125_conforme closed
julia --project=<HomoLib> etude.jl reparer_fsi ansys125_conforme open
```

Ces commandes archivent les anciens fichiers dépendant du raccord dans
`air/<cas>/air_<mode>_q2/archives`, puis reconstruisent la FSI et la FRF initiale.
Les nouvelles références complètes se lancent ensuite avec `fiabilisation_air`.
Les données en cours de l'utilisateur n'ont pas été déplacées pendant le diagnostic.
La V1 restaurée reste intacte. La section suivante donne les nouvelles validations ; les autres résultats datés antérieurs sont historiques.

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

## Ancien contrôle numérique de la réduction (avant correction FSI)

La géométrie et les paramètres physiques restent ceux du cas `ansys125_conforme`.
La correction porte sur la réduction : les bases initiales de 320 modes de pression
et de 490 coordonnées solides ne suffisaient pas à représenter toutes les réponses FSI.
Des compléments de réponse couplée sont ajoutés à la GBMS (CB puis L-CC) et à la base
d'air. Ils proviennent de champs **complets HomoLib**, sans ajustement à ANSYS.
Toutes les matrices K, M, B, H et R sont projetées dans les espaces enrichis.
Aucun amortissement supplémentaire n'est introduit.

Les références résolvent toutes les équations du maillage : 255 347 inconnues libres
pour l'air ouvert, 226 445 pour le fermé. La GBMS et les modes acoustiques servent
uniquement de préconditionneur à deux niveaux pour ces références GMRES. Les facteurs
restent réels et positifs pour contenir la mémoire ; les équations résolues sont bien
les équations harmoniques couplées complètes. Chaque champ sauvegardé est vérifié
sur les équilibres solides et acoustiques (format `full_coupled_fields_v2`).

Les références indépendantes n'entrent pas dans la construction des compléments.
Critères : 0,1 dB en amplitude, 1 degré en phase et 2 % sur la transmission complexe.
Le plan s'enrichit si un contrôle échoue, puis ajoute des contrôles voisins indépendants.
Ces critères portent sur les fréquences vérifiées, dans la bande 20-2 000 Hz ; ils
ne certifient pas la convergence de maillage. Les fréquences et erreurs sont consignées
séparément selon leur rôle dans `corrige/validation.csv`.

Contrôles physiques complémentaires : fonctions Pri15 comparées à Gmsh, tube/cavité
comparés à des solutions analytiques, énergies élastiques à déformation constante,
masse et translation rigide du solide, bilan de puissance des champs complets.
Le bilan distingue la puissance injectée, les pertes du solide et le rayonnement.

**Résultats pour les études :** `air/ansys125_conforme/air_open_q2/corrige/transfer.csv`
et `air_closed_q2/corrige/transfer.csv`. Les `transfer.csv` des dossiers parents restent
les résultats modaux initiaux, conservés pour comparaison. Les nouveaux graphiques
vérifiés portent le suffixe `_corrige`; `fiabilisation_open/closed` montre les contrôles.
Le PDF de comparaison à l'article décrit l'état initial avant cette fiabilisation.

Commandes CLI (avec le projet HomoLib actif) :

```text
julia --project=<HomoLib> etude.jl fiabilisation_air ansys125_conforme open
julia --project=<HomoLib> etude.jl fiabilisation_air ansys125_conforme closed
julia --project=<HomoLib> etude.jl trois_cas ansys125_conforme
```

`solve_air_gbms` exige désormais un résultat corrigé validé et actuel. Le calcul initial
reste disponible explicitement via `validation=:initial` ou `solve_air_modal_initial`.
Les signatures des matrices, du maillage et des paramètres empêchent la réutilisation
silencieuse d'une validation périmée. Les FRF compatibles sont reprises depuis le cache ;
le balayage n'est pas refait pour simplement retracer les mêmes résultats.
Le bloc de lancement personnel VS Code d'`etude.jl` est conservé.


## Anciens contrôles couplés du 5 novembre 2026 (raccord FSI incorrect, invalidés)

| Cas | Fréquences indépendantes | Écart max (dB) | Phase max (°) | Écart complexe max (%) |
|---|---:|---:|---:|---:|
| Ouvert | 11 | 0.0616 | 0.3514 | 0.8131 |
| Fermé | 20 | 0.0269 | 0.4169 | 0.7921 |

Ces valeurs comparent le modèle réduit aux équations physiques complètes sur le même maillage.
Les points d’enrichissement sont exclus des maxima ci-dessus. La convergence spatiale reste à étudier.
Les bilans de puissance sont sauvegardés dans `corrige/bilan_puissance.csv`.
Les contrôles analytiques et le résumé numérique sont conservés dans `journaux`.

## Note de comparaison au modèle de l’article (5 novembre 2026)

[Consulter le PDF de comparaison](comparaisons/ansys125_conforme/comparaison_modele_article.pdf).
La géométrie actuelle est conservée pour poursuivre les études. Le document distingue les différences vérifiées, leurs effets possibles et les limites de validation. La comparaison HomoLib - ANSYS est un sujet distinct.

Le cas courant de génération est **ansys125_conforme**. Le bouton VS Code
sur `maillage.jl` appelle `prepare_conformal_ansys125()` ; le lanceur CLI est
`julia --project=<HomoLib> etude.jl maillage_conforme ansys125_conforme`.
Aucun nouveau calcul de FRF n’est lancé par cette commande.

Le solide et l’air partagent leurs faces complètes et les identifiants de
leurs nœuds, y compris les nœuds milieux quadratiques. Les deux cas utilisent
le même solide : **52 809 nœuds, 12 552 prismes Pri15**. La section cible vaut
3,1 mm, avec 4 couches Z dans le cœur et 2 dans les extensions des plaques.
L’air adjacent est aussi prismatique ; l’air inférieur ouvert utilise des
Tet10 raccordés sur les mêmes triangles et nœuds milieux.

| Cas | Nœuds solides | Nœuds air | Nœuds FSI partagés | Total unique | Éléments totaux |
|---|---:|---:|---:|---:|---:|
| Fermé | 52 809 | 78 243 | 34 757 | **96 295** | 33 396 |
| Ouvert | 52 809 | 107 145 | 36 277 | **123 677** | 53 561 |

Les deux totaux restent sous 125 000 nœuds et 125 000 éléments.
Le total unique soustrait les nœuds FSI comptés dans les deux domaines.
Aucune face FSI orpheline ni différence de nœuds milieux n’a été trouvée.
Les exports MSH ont été relus dans Gmsh. Les CDB ont été relus par un contrôle
indépendant des connectivités natives ANSYS, des Jacobiennes, des milieux et
des faces FSI. Les fichiers de commandes SFE correspondent exactement aux
11 724 faces fluides FSI fermées et aux 12 332 faces ouvertes.

Les sorties sont dans `exports_ansys/ansys125_conforme` : les CDB bloqués
contiennent les types natifs SOLID186, FLUID220 et FLUID221 ; les INP contiennent
les mêmes volumes. Importer **un fichier combiné par cas**, en unités SI
(mètres, kg, s), en conservant le regroupement par matériau. Les détails et
les commandes FSI optionnelles figurent dans `README_IMPORT.md`. Ces commandes
permettent de définir les faces FSI au solveur sans sélection géométrique ;
leur emploi exige la renumérotation **Offset**, avec offsets nœuds/éléments 0.

La tentative de lecture dans MAPDL n’a pas pu démarrer, le serveur de licence
local étant inaccessible. L’import effectif dans Mechanical reste donc à
confirmer ; ce n’est pas une validation réalisée dans l’interface ANSYS.

Le noyau acoustique traite maintenant les deux blocs **Pri15 et Tet10**.
Les intégrales des faces **Tri6 et Quad8** utilisent les nœuds partagés ;
aucune projection sur une autre face CAO n'est faite pour ce cas conforme.
Les mesures de référence sont 1 pour le prisme, 1/6 pour le tétraèdre,
1/2 pour le triangle et 4 pour le quadrilatère.

Pour comparer avec la limite de rayonnement ANSYS, le cas ouvert emploie
**∂n p = −iω/c p** sur `RADIATION_OUTER`, convention temporelle exp(iωt).
La matrice de bord donne le terme +iωcR dans le bloc de pression mis à
l'échelle. Les plans de symétrie restent naturels (flux nul). Le cas fermé
emploie des parois rigides ; sa base conserve le mode de pression constant.
Le matériau solide et la GBMS (CB puis L-CC) sont communs aux deux cas.

Le lanceur conserve son bloc personnel VS Code en bas du fichier.
Pour choisir explicitement les deux calculs acoustiques, en CLI : `julia --project=<HomoLib> etude.jl trois_cas ansys125_conforme`.
Les grosses étapes sont successives et sauvegardées ; les caches ne sont
repris que si leurs signatures correspondent au maillage et aux paramètres.
Les matrices acoustiques restent creuses. Leur réduction et la projection
FSI sont faites par blocs, sans construire une grande base solide globale.
La cavité se résout par QZ réduite. Le rayonnement dépend aussi de ω : ses
petits systèmes réduits utilisent LU, sans refactoriser le modèle physique
complet à chaque fréquence.

Les résultats acoustiques sont dans `air/ansys125_conforme/air_open_q2` et
`air_closed_q2` (`transfer.csv`, `response_metadata.txt`). Les figures sont
sous `comparaisons/ansys125_conforme`.
`etude.jl comparaison_air ansys125_conforme open` ou `closed` retrace le
résultat et ajoute ANSYS si `OPFRF_IN/OUT.txt` ou `CLFRF_IN/OUT.txt` existent.
La comparaison utilise leurs fréquences exactes. La différence entre 160
et 320 modes de pression est consignée ; elle ne certifie pas à elle seule
la convergence du système physique complet ni celle du maillage.

Les FRF du cas `ansys125` restent associées à leurs anciens maillages et à
leur ancienne frontière PML. Les anciens cas restent protégés contre
l'écrasement. Toutes les données utiles sont dans V2, avec huit scripts `.jl`.

## Historique du cas ansys125 non conforme

L’ancien cas de maillage/export est **ansys125**, tel qu'il était préparé
avant l'ajout de `b3d_quart.step`. Il reprend `donnees/b3d.step`, avec le
raccord de plaque de 0,1 mm autorisé et la découpe historique au quart.
Les maillages existants sont réutilisés : aucun nouveau maillage du
spécimen entier n'est lancé par défaut.

L’ancien générateur indépendant reste accessible par `prepare_ansys125()`.
Le commenter pour charger uniquement les fonctions. Les réglages conservés
sont : section cible 2,6 mm, 4 couches dans le cœur et 2 dans les plaques.

- Solide : **64 501 nœuds / 15 800 prismes Pri15**.
- Air fermé : **46 597 nœuds / 21 435 tétraèdres Tet10**.
- Air ouvert : **56 759 nœuds / 27 656 tétraèdres Tet10**.
- Total fermé : **111 098 nœuds / 37 235 éléments**.
- Total ouvert : **121 260 nœuds / 43 456 éléments**.

Les dossiers actifs sont `maillages/ansys125`, `air/ansys125` et
`exports_ansys/ansys125`. Les INP volumiques utilisent une seule section
SOLIDE et une section DOMAINE_AIR. Les groupes de frontières sont écrits en
`*SURFACE, TYPE=ELEMENT` ; aucun corps de peau CPS6/CPS8 n'est ajouté.
`Mesh.SaveAll=1` reste appliqué à l'écriture Gmsh intermédiaire.
Importer en mètres avec Body Grouping / Material Number = Yes et
Material Consolidation = No, puis affecter les matériaux dans Mechanical.

Le cas `ansys125_quart` basé sur le fichier fourni `b3d_quart.step`, ainsi
que l'essai `ansys125_complet`, restent des cas distincts, sans lancement
automatique. Les calculs GBMS conservés concernent le quart guidé et utilisent
Craig–Bampton + L-CC/MAC de `PeriodicStructures.jl`.

Toutes les données nécessaires sont dans V2. V1 et les dossiers temporaires
sur D ne sont pas nécessaires ; HomoLib, Julia et leurs dépendances restent
nécessaires.

## Huit scripts

| Fichier | Rôle |
|---|---|
| `parametres.jl` | Paramètres et chemins locaux |
| `maillage.jl` | Maillages Pri15, aperçus/export ANSYS et maillages d'air conservés |
| `assemblage.jl` | Assemblage mécanique/acoustique et intégration creuse de l’interface |
| `gbms.jl` | Partition des faces/intérieur et adaptateur vers la bibliothèque |
| `frf.jl` | Résolution GBMS, couplage avec l’air, transmission et contrôles |
| `comparaisons.jl` | Tracés des maillages, des trois cas et convergence spatiale |
| `analyse_frf_ansys.jl` | Lecture des exports ANSYS et superposition avec la GBMS |
| `etude.jl` | Lanceur des étapes dans des processus séparés |

## Ce que réduit la GBMS

Les faces externes sont à Y = −108 et +58 mm. UX = UZ = 0 sur ces faces ; UY
reste physique avant réduction. Les autres symétries sont UX = 0 sur X = 0 et
UZ = 0 sur Z = −36,5 mm. Les UY des faces sont appariés selon leurs coordonnées
X/Z : 913, 1585 et 2571 nœuds par face pour les trois maillages conservés.

Les déplacements sont représentés dans l'ordre frontière/intérieur par
`uB = L*ηB`, `uI = Γ*L*ηB + ΦI*ηI`, avec `Γ = -KII\KIB`.
`ΦI` contient les vrais modes propres à interfaces fixes. `L` provient de la
réduction de frontière L‑CC/MAC avec orthogonalisation SVD. Les algorithmes
sont appelés via `gbms_reduce_cell(...; cb_mode=:matrix_free_projected)` ; ils
ne sont pas recopiés dans l'étude. La réduction ne dépend pas du chargement.

L'intérieur du spécimen n'a pas besoin d'être périodique pour cette réduction.
Le quart fini conserve ses conditions physiques ; aucune condition de Bloch
n'est imposée entre ses plaques pour calculer cette FRF.

Le chargement et les observations restent les intégrales/moyennes cohérentes
des faces. Leurs projections sont faites dans la même base L. Un chargement
interne est refusé explicitement : il faudrait alors ajouter sa projection
par ΓL, pas ignorer sa composante intérieure.

## Lancer

Dans le REPL, le bloc final interactif d'`etude.jl` conserve le lancement par le
bouton VS Code. Le commenter pour charger uniquement les fonctions.

```julia
include("etude.jl")
solve_study()                             # cas prismes_z, puis graphique
solve_study(;case_name="prismes_z_fin")
solve_mesh_convergence()                  # trois maillages, trois GBMS
run_step("ansys")                         # exports ANSYS existants + GBMS
```

Dans un terminal :

```text
julia --project=<dossier HomoLib> etude.jl reprendre prismes_z
julia --project=<dossier HomoLib> etude.jl plot prismes_z
julia --project=<dossier HomoLib> etude.jl export prismes_z
```

Les sorties courantes sont dans `resultats/<cas>/gbms/`. Le solveur vérifie
les signatures du maillage, de K/M, des opérateurs et des paramètres GBMS.
Un ancien résultat Krylov n'est jamais repris comme résultat GBMS.
`plot=false` diffère le tracé et `compare=true` ajoute la convergence spatiale.
Ne pas lancer simultanément deux étapes qui écrivent dans le même cas.

## Choisir et vérifier l'ordre

Les paramètres initiaux sont `gbms_nfixed=80`, `gbms_fmax=2000`,
`gbms_nbar=1.5`, `gbms_mac_threshold=1.0`, avec 64 modes candidats L‑CC au départ
et un plafond de 256. Le nombre effectif de coordonnées est
`nfixed + 2*boundary_modes_per_face` ; il est écrit dans `metadata.txt`.
La fréquence du dernier mode interne retenu est également indiquée.
À MAC=1, les traces des deux faces sont conservées dans la concaténation ;
la SVD enlève ensuite les dépendances numériques. À MAC=0,6, toutes les traces
droites étaient écartées sur ce quart fini. La corrélation ne garantit pas
qu'elles soient assez redondantes pour conserver une anti-résonance profonde.

```julia
include("frf.jl")
cfg = solid_case("prismes_z"; gbms_nfixed=120)
solve_quarter(cfg)
```

Le nombre 80 est un ordre initial, pas une preuve de convergence. Comparer
plusieurs ordres internes et plusieurs coupures de frontière, à maillage
identique. La coupure L‑CC doit être encadrée par un mode calculé au-dessus ;
si le plafond est atteint trop tôt, le code refuse de déclarer la base complète.
`gbms_ready.txt` signifie « base construite », pas « convergence établie ».

La référence directe déjà calculée sur les 122303 nœuds est conservée dans
`donnees/reference_directe_prismes_z.csv`. Elle contient sept fréquences,
dont 1020, 1025,5 et 1030 Hz. `frf.jl` vérifie le nombre de nœuds, les dates
des matrices, des opérateurs de chargement/observation et l'amortissement
avant de produire `validation_gbms.csv`.
Cette comparaison ne demande aucune nouvelle factorisation du modèle complet.
Elle ne remplace pas une vérification sur toute la bande fréquentielle.

Les courbes de convergence de maillage sont réévaluées depuis les matrices
GBMS à pas de 0,5 Hz, avec contrôle de leur accord au CSV du solveur.

## Pourquoi la mémoire est mieux maîtrisée

Les modifications de `PeriodicStructures.jl` conservent les matrices réelles
pour le solide et utilisent Cholesky pour les décalages définis positifs.
Les cas complexes et non définis positifs gardent leur chemin général.
Le facteur du calcul des modes L‑CC est libéré avant de réserver celui de KII.
La projection calcule directement ΓL, sans construire la matrice Γ pour tous
les nœuds de frontière. La masse CB complète est conservée.

L'adaptateur lit K et M successivement et extrait seulement leurs blocs utiles,
sans construire en plus les grandes matrices globales permutées. Les modes internes sont sauvegardés dès leur calcul dans `cb_modes.jls`,
avant L-CC, et repris si leur signature est compatible. `basis.jls` conserve
la base de face, les correspondances et le lien vers `cb_modes.jls`, sans
recopier ΦI. La base de frontière et ses métadonnées restent dans
`lcc_basis.jls`. Sa signature dépend de K/M, du maillage et des paramètres
L-CC ; changer l'ordre interne CB ne déclenche pas une nouvelle recherche
L-CC. Une grande étape par processus libère les matrices avant le tracé.

L'ordre creux est choisi entre l'ordre automatique et la permutation nodale
METIS déjà sauvegardée, à partir des estimations symboliques. Le paramètre
`gbms_factor_budget=3e9` borne les valeurs numériques du facteur seulement ;
les indices, espaces de travail et matrices occupent aussi de la mémoire.
Le décalage L-CC dépend de la coupure physique demandée : environ 95 Hz pour
une coupure à 3000 Hz. L'ancienne estimation diagonale décalait la recherche
vers 23131 Hz et ralentissait la recherche des premiers modes.

Le lanceur utilise `--heap-size-hint=3G` pour déclencher plus tôt le ramasse-miettes
sur ce PC de 8 Go. Il s'agit d'une indication pour Julia, pas d'une limite de
mémoire totale du processus.

La GBMS demande encore le calcul des modes et une factorisation creuse : sa
construction n'est pas gratuite. Les ordres doivent rester compatibles avec
la mémoire disponible. Les temps des essais légers ne prédisent pas ceux du
maillage de 122303 nœuds.

## Données conservées et nettoyage

Les maillages solides et fluides, le STEP, les assemblages mécaniques K/M,
les opérateurs acoustiques indépendants de l'ancienne base, les CDB et les
références ANSYS sont conservés. Les anciens résultats et bases de Krylov,
les couplages calculés avec cette base, leurs reprises et les scripts de
vérification provisoires sont retirés. Les anciens graphiques de convergence
ne sont pas présentés comme des résultats de cette GBMS.

Les CSV/figures ANSYS déjà réalisés restent des références historiques.
`analyse_frf_ansys.jl` lit `donnees/FRF_IN.txt` et `FRF_OUT.txt` ;
`analyse_ansys_frf(;fine=true)` utilise les deux fichiers `_fine.txt`.
Les nouveaux graphiques portent le suffixe `gbms` pour les distinguer.

Les maillages d'air restent exportables. Leur résolution couplée sera adaptée
à la GBMS dans une étape suivante ; `prepare_air` refuse l'ancien couplage.

## Contrôles du remplacement

123 contrôles passent : projections K/M et forces, FRF complète/GBMS sur un
petit modèle, indices de frontières permutés, coupure L-CC non atteinte,
solveurs propres réels/complexes, partition des trois vrais maillages, lecture
des exports ANSYS réels et contrat public de PeriodicStructures. Ils couvrent
aussi la reprise des modes internes et de la base de frontière, son
invalidation quand la coupure change et son indépendance vis-à-vis de
l'ordre intérieur. L'écart du petit modèle est de 1,59e-13 dB.

Sur le vrai maillage de 122303 nœuds (344398 ddl libres), le premier calcul
à 40 modes internes et 50 fonctions par face donne 140 coordonnées réduites.
La construction, la FRF et le graphique ont pris ensemble 1056,2 s sur ce PC.
Cette base n'est pas convergée : l'écart maximal sur les sept références
directes atteint 22,49 dB près du creux à 1025,5 Hz ; les quatre autres
points testés entre 1700 et 2000 Hz restent à moins de 0,85 dB.
À 80 modes internes et avec les mêmes 50 fonctions par face, l'écart maximal
monte à 32,94 dB. Le calcul complet jusqu'au graphique prend 652,7 s, en
réutilisant L-CC ; la FRF de 397 fréquences seule prend 2,49 s après compilation.
Le sous-modèle des 40 premiers modes reproduit l'ancien calcul à 2,53e-7 dB
près : l'enrichissement interne est cohérent, mais la précision n'est pas
établie.

Le contrôle MAC=1 conserve 85 fonctions de frontière par face, donc 250
coordonnées au total. Le calcul reprend les 80 modes internes et termine
jusqu'au graphique en 375 s. La FRF seule (397 fréquences, après compilation)
prend 3,59 s. Son creux est à environ 999,4 Hz sur un balayage à 0,1 Hz ;
la référence directe vaut −110,93 dB à 1025,5 Hz. L'écart maximal sur les sept
points reste de 32,94 dB. Conserver les traces droites change la transmission
de moins de 0,000147 dB sur la grille à 0,5 Hz : le filtre MAC n'explique pas
l'écart de ce contrôle.

L'implémentation est contrôlée, mais ces ordres ne constituent donc pas une
réduction convergée du vrai modèle. Poursuivre la convergence en ordre
intérieur et en coupure L-CC avant d'attribuer un écart à ANSYS.
`metadata.txt` indique `reduction_convergence=not_established` et l'erreur
directe mesurée. `gbms_ready.txt` indique uniquement une base construite.

Les trois courbes restent dans `comparaisons/gbms_reduction_convergence.csv`.
La colonne `full_direct_dB` ne contient des valeurs qu'aux sept fréquences
calculées directement ; les autres lignes contiennent NaN.
`gbms_reduction_metrics.csv` résume les écarts et les creux de ces essais.

L'ancienne base globale avait déjà été confrontée aux sept mêmes résolutions
directes avec un écart maximal d'environ 5,12e-7 dB. Sur ces points, son type
de réduction ne suffisait donc pas à expliquer la différence ANSYS/HomoLib.
Le remplacement par la GBMS répond au choix de méthode ; sa troncature ajoute
une erreur propre tant qu'elle n'est pas convergée.

## Audit de la lenteur — article Santos, Sales et Ouisse (2025)

L'article fourni, *Improving the computation of forced responses of periodic
structures by the wave-based finite element method via a modified generalized
Bloch mode synthesis*, distingue le coût de construction de la réduction du
coût des réponses après réduction. Son tableau 3 rapporte 4195,28 s pour CB,
236,82 s pour L-CC et 4496,27 s au total sur son exemple solide à 97200 ddl
intérieurs. Ces temps ne constituent pas un benchmark de notre machine.

Notre partition du quart comporte 342572 ddl intérieurs et 1826 ddl physiques
de frontière. Les 320 modes intérieurs calculés couvrent jusqu'à 7283,93 Hz.
La section 4.1.2 de l'article teste plusieurs coupures et retient cinq fois la
fréquence maximale dans ses exemples. Ce facteur est une heuristique à
vérifier ; il ne garantit pas la convergence de notre anti-résonance.

La section 2.3 recommande CB puis L-CC sur le modèle CB. Elle permet également
de calculer la base de frontière à partir du modèle physique complet. C'est
ce second chemin que notre variante `matrix_free_projected` utilise : il
évite de construire toutes les colonnes de Γ, mais nécessite un grand
problème propre supplémentaire pour L-CC. Cette base de frontière reste
indépendante de l'ordre CB et est réutilisée lors des enrichissements.
La projection finale conserve exactement la masse Craig–Bampton dans la
base choisie : T = [L 0; ΓL Φ]. Les produits sont traités par blocs pour
éviter plusieurs grandes matrices temporaires simultanées.

Le calcul porte sur le quart fini entier, sans propagation WFEM entre
cellules répétées. Nous n'obtenons donc pas le gain supplémentaire lié au
réemploi d'une petite cellule sur toute une chaîne périodique. La réduction
Craig–Bampton elle-même reste applicable à ce composant fini.

Les références complètes sont maintenant sauvegardées sur 24 fréquences dans
`resultats/prismes_z/reference_complete/`. Elles résolvent toutes les
344398 équations libres, sans troncature modale, avec contrôle du résidu.
Elles ont ajouté environ 30 minutes au travail de validation et ne doivent
pas être recalculées lors d'un simple changement d'ordre de réduction.

À 320 modes intérieurs, l'écart maximal sur ces 24 points vaut 3,79081 dB,
près de l'anti-résonance. Les coupures de frontière à 3000 et 4000 Hz donnent
pratiquement le même écart ; augmenter seulement la base de frontière ne
résout donc pas l'écart observé. La convergence en ordre reste à établir.
Le tableau `comparaisons/gbms_convergence_to_full_metrics.csv` conserve les
mesures ; les comparaisons ANSYS doivent indiquer explicitement l'ordre
GBMS et sa validation préalable contre le modèle complet au même maillage.


## Seconde formulation disponible dans PeriodicStructures

`gbms_reduce_cell_cb_first(cell; ...)` construit Craig–Bampton puis applique
L-CC au modèle CB. L'ancienne fonction et le lanceur de cette étude gardent
leur comportement ; la migration peut se faire étude par étude. L'exemple
complet et les options sont documentés dans le README de PeriodicStructures.
Avec les dimensions du quart courant et 640 modes intérieurs, L-CC porterait
sur 1826 + 640 = 2466 inconnues, contre 344398 pour la formulation globale.
Les modes intérieurs déjà sauvegardés peuvent être fournis par `fixed_basis`.
Les bases de frontière des deux formulations doivent rester séparées.

Le calcul global à 640 modes a terminé le 26 octobre 2026 : sa fréquence
intérieure maximale vaut 10699,36 Hz et son écart maximal sur les 24 points
complets vaut 3,05480 dB. Il reste donc non convergé près du creux ; ces valeurs
ne constituent pas une validation de la nouvelle formulation CB-first.


## Résultat GBMS enrichi : convergence vers le calcul complet HomoLib

Pour `prismes_z`, `solve_study()` utilise désormais `solve_gbms_convergence()` :
il reprend la GBMS à 640 modes, enrichit son intérieur et trace la comparaison.
Un résultat enrichi compatible et déjà validé est repris sans recalcul physique.
`solve_study(reduction=:modal)` conserve explicitement l'ancien parcours modal.
Les autres maillages gardent leur parcours modal ; leur convergence n'est pas
déduite du contrôle réalisé sur les 122303 nœuds.

L'enrichissement utilise `PeriodicStructures.gbms_residual_step` : le résidu
des équations intérieures est calculé à partir de la réponse GBMS, puis KII⁻¹
lui est appliqué. Les parties réelle et imaginaire sont orthogonalisées en
masse contre les modes CB et les compléments précédents. Les couplages K/M
sont projetés exactement. Les modes CB et les frontières L-CC sont conservés.
C'est une GBMS enrichie par flexibilité résiduelle, distincte de CB-first et
d'une augmentation du nombre de modes propres. Aucune FRF complète ou ANSYS
n'est ajustée pour fabriquer les vecteurs.

Pourquoi cela va plus vite : les 640 modes sont réutilisés ; un seul facteur
KII est partagé ; chaque étape ajoute au plus deux directions ciblant le
résidu, au lieu d'extraire des centaines de vecteurs propres supplémentaires.
Les grandes colonnes Γ ne sont pas stockées. Le balayage fin utilise toutes
les coordonnées du petit système réduit, sans troncature supplémentaire.

Les sorties sont dans `resultats/prismes_z/gbms_enrichi/` :
`reduced.jls`, `enrichment.jls` (compléments et historique), `transfer.csv`,
`validation_gbms.csv`, `convergence.csv`, `metadata.txt`.
`gbms/` conserve le résultat initial et les modes physiques nécessaires à
la reprise ; `reference_complete/` conserve les solutions non réduites.
Ne pas supprimer ces deux dossiers pour tenter de gagner de la place.

Critères : écart <= 0,05 dB face aux références complètes au même maillage,
et variation <= 0,025 dB entre deux enrichissements sur la bande (pas 5 Hz)
et le creux (990–1040 Hz, pas 0,1 Hz). Ces contrôles ne prouvent pas la
convergence du maillage. Revalider si le matériau, les conditions aux limites,
le chargement, les observations, l'amortissement ou la bande changent.


### Validation achevée du résultat enrichi (27 octobre 2026)

640 modes CB + 85 coordonnées par face + 10 compléments intérieurs = 820
coordonnées réduites, pour 122303 nœuds et 344398 ddl physiques libres.
L'écart maximal est 0.00318246 dB sur 28 fréquences complètes.
À 1025,5 Hz : 0.00006556 dB, contre 3,05480 dB initialement.
Les quatre références indépendantes à 1024,5 / 1025,25 / 1025,75 / 1026,5 Hz
n'ont pas participé à la construction : écart maximal 0.00010100 dB.
La dernière variation sur le balayage fin vaut 0,019354 dB.

Le tracé `comparaisons/convergence_gbms_vers_homolib_complet.png` distingue
la GBMS initiale, la GBMS enrichie et les points complets non interpolés.
La comparaison avec ANSYS est également actualisée dans
`comparaisons/comparaison_ansys_homolib_reference_complete.png`.
Les 278 contrôles de bibliothèque passent ; les équations des quatre nouvelles
références complètes ont un résidu relatif inférieur à 6,3e-11.
Cette validation concerne la réduction pour ce chargement et ce maillage,
pas la convergence du maillage ni l'accord avec ANSYS.


## Comparaison des trois cas ansys125

Depuis le REPL après chargement des fonctions du lanceur :

```julia
solve_three_cases(;case_name="ansys125")
```

Ou dans un terminal :

```text
julia --project=<dossier HomoLib> etude.jl trois_cas ansys125
```

Cette commande réutilise les maillages présents. Elle construit une seule
GBMS solide (320 modes CB, frontière L-CC à 3000 Hz), puis traite la cavité
fermée et le domaine ouvert avec PML. La GBMS, le relèvement et chacun des
deux cas acoustiques sont exécutés dans des processus successifs. Les
matrices temporaires sont libérées entre les étapes internes de chaque cas.
Les matrices, modes et couplages sont sauvegardés dans V2.

L’intégrale d’interface B est creuse et indépendante des bases. Sa projection
utilise directement L, ΓL et ΦI, sans construire la grande matrice T complète.
La même matrice et sa transposée portent les deux sens du couplage. L’air
utilise 320 modes propres réels, y compris la pression constante de la
cavité ; les opérateurs PML complexes sont ensuite projetés dans cette base.
La masse volumique par défaut est 1,2043 kg/m³ (article Hermann), la vitesse
reste le paramètre existant de 343 m/s. Ces valeurs sont modifiables dans
`air_config` et enregistrées dans les métadonnées.

Le balayage 20:5:2000 Hz utilise une décomposition de Schur généralisée
(QZ), puis des résolutions triangulaires ; il ne répète pas une factorisation
volumique à chaque fréquence. Un contrôle contre LU et le résidu des
équations réduites vérifient ce calcul. La comparaison des ordres de pression
160/320 est enregistrée séparément : elle ne prouve pas à elle seule la
convergence vers le système physique complet, ni celle du maillage.
Le signe de couplage a aussi été contrôlé sur la raideur analytique de
compression d’une cavité fermée.

Sorties :

- `resultats/ansys125/gbms/transfer.csv` : sans air.
- `air/ansys125/air_closed_q2/transfer.csv` : air fermé.
- `air/ansys125/air_open_q2/transfer.csv` : air ouvert.
- `comparaisons/ansys125/transmission_trois_cas.png` et `.pdf` : superposition.
- `comparaisons/ansys125/transmission_trois_cas.csv` : trois colonnes de transmission sur la même grille.

Les CSV individuels contiennent également les accélérations complexes
entrée/sortie et la phase, pour les comparaisons ANSYS ultérieures.

Le rattachement non conforme des interfaces utilise la provenance CAO de
chaque facette fluide : les points de Gauss sont d’abord ramenés sur leur
propre support courbe, puis interpolés dans le maillage solide. Cela évite
une association avec la paroi opposée lorsque la corde d’un grand triangle
fluide est plus proche de celle-ci. Les coordonnées et connectivités des
maillages exportés restent inchangées. Les normales et l’intégration de B
restent celles des facettes fluides, avec la même transposée dans l’autre
équation. L’écart corde/support (environ 0,94 mm au maximum sur ansys125)
et la distance résiduelle vers les facettes solides sont conservés dans
`coupling_physical.jls` et le journal de calcul.

Les étapes acoustiques peuvent aussi être exécutées ensemble avec
`run_step("calcul_air","ansys125","closed")` puis le mode `"open"`.
Les matrices temporaires sont libérées entre étapes ; un processus par cas
évite de répéter le chargement et la compilation de Julia.

## Résultats du 4 novembre 2026

Les trois CSV et la superposition sont calculés sur 397 fréquences
(20:5:2000 Hz), sans modification des maillages. Les résidus mis à l’échelle
du solveur réduit sont inférieurs à 8e-11 ; l’écart QZ/LU contrôlé est
inférieur à 7e-12 dB. Ce contrôle ne valide pas la troncature des bases.

La comparaison des ordres acoustiques 160/320 donne encore un écart maximal
de 1,9582 dB pour le cas fermé et 6,5756 dB pour le cas ouvert. Les courbes
sont donc une comparaison provisoire des modèles réduits, pas une preuve de
convergence vers le modèle complet. La convergence du nouveau solide
ansys125 vers son calcul complet n’est pas non plus certifiée par cette
exécution. Les calculs complets validés d’un autre maillage ne sont pas
utilisés comme référence pour ce cas.

La projection GBMS a aussi nécessité de remplacer un produit creux-creux
MKL provoquant un plantage natif Windows par le même produit calculé sur les
seules lignes actives. La correction se trouve dans
`PeriodicStructures.jl/src/reduction/boundary/lcc.jl`
(`cms_active_boundary_product`) et conserve le résultat mathématique.

## Tracer les exports ANSYS seuls

`analyse_frf_ansys.jl` calcule et trace désormais la transmission. Le bouton
VS Code lance par défaut le cas `open`, affiche la figure et sauvegarde PNG,
PDF et CSV sous `comparaisons/ansys/OPFRF_transfer_Y.*`.

Les fonctions permettent de choisir le cas :

```julia
analyse_ansys_frf(;mode="open")    # OPFRF_IN.txt / OPFRF_OUT.txt
analyse_ansys_frf(;mode="closed")  # CLFRF_IN.txt / CLFRF_OUT.txt
analyse_ansys_frf(;mode="solid")   # FRF_IN.txt / FRF_OUT.txt
```

`fine=true` utilise les exports suffixés `_fine`. `plot=false` conserve
uniquement la conversion texte ; `show_plot=false` sauvegarde les figures
sans affichage. `nodes=<nombre>` ajoute explicitement le nombre de nœuds du
calcul ANSYS au titre. Il ne faut pas le déduire du dernier maillage créé,
car un export peut provenir d’un ancien calcul.

Le retour de `analyse_ansys_frf` reste le chemin du fichier texte de
transmission, compatible avec les anciennes fonctions de comparaison.
Aucune courbe HomoLib issue d’un autre maillage n’est ajoutée au tracé ANSYS
seul. Les fonctions de comparaison existantes restent disponibles.

## Assemblage et calculs généraux dans les paquets (6 novembre 2026)

L'étude appelle désormais les API de **HomoLib** pour la précomputation et
l'assemblage des volumes acoustiques, des faces Robin et du couplage FSI.
Les éléments affines utilisent des moments de référence et des Jacobiennes
compactes ; les éléments courbes conservent l'intégration isoparamétrique.
Les transformations de bases, projections, compléments et noyaux de réponse
harmonique / référence complète se trouvent dans **PeriodicStructures**.
La géométrie, les conditions limites du quart, les paramètres et les caches
restent dans les huit scripts de cette étude. Le choix de formulation GBMS
n'est pas modifié par cette extraction.

Benchmark à chaud sur 1 500 Pri15, médiane de trois mesures après compilation :
ancien assemblage 0.121100 s ; nouvel assemblage avec précomputation réutilisée
0.022228 s (facteur 5.45). Les allocations cumulées passent de
42.62 à 35.77 Mo ; il ne s'agit pas d'une mesure du pic de RAM.
Le noyau élémentaire affine ne réalise aucune allocation à chaud.
Ce facteur porte sur cet assemblage, pas sur la simulation entière.

Les matrices H/M/B/R fermées et ouvertes concordent avec les fichiers de
production à moins de 1e-11 en relatif. Les FRF des modèles enrichis sont
identiques aux cinq fréquences contrôlées (140, 1000, 1180, 1940, 1945 Hz).
Les données physiques, maillages et résultats sauvegardés n'ont pas été réécrits.
Les mesures et journaux sont dans `journaux/migration_acoustique_packages`.
Le PDF antérieur documente l'état des calculs avant cette réorganisation des sources.

Documentation : [HomoLib acoustique](../../../../docs/src/acoustics.md) ;
[PeriodicStructures couplage/FRF](../../../../../PeriodicStructures.jl/vibro_acoustics.md).
Redémarrer une fois le REPL Julia après la mise à jour pour charger les nouvelles API.
