# Diagnostic V1 / V2 et correction du raccord FSI

La V1 restaurée reproduit ses CSV avec ses matrices sauvegardées. La comparaison
sans air V1/V2 donne 0,497 dB RMS sur les 397 fréquences ; l'allure solide est très proche.
Avec l'air ouvert, sur les 98 fréquences ANSYS communes :

| Modèle | RMS par rapport à ANSYS | Maximum absolu |
|---|---:|---:|
| V1 (174 498 nœuds solides, PML) | 1,104 dB | 4,464 dB |
| V2 avec ancien raccord FSI | 6,402 dB | 17,446 dB |
| V2 avec raccord nodal corrigé (Robin) | 2,429 dB | 12,885 dB |

## Cause identifiée

Le MSH2 solide est renuméroté lors de l'écriture Gmsh. K et M sont assemblés
dans l'ordre du fichier MSH trié par tag. La FSI utilisait les numéros du cache
géométrique conforme comme s'il s'agissait des mêmes nœuds. Il y a une bijection
géométrique exacte, mais 52 755 indices changent parmi 52 809 nœuds.
Les pressions étaient ainsi raccordées à de mauvais déplacements.

Les anciennes références complètes, les faibles résidus et les bilans de puissance
restaient cohérents avec ce système mal raccordé ; ils ne valident donc pas le
modèle physique. Les anciens certificats couplés sont invalidés dans le code.

## Vérification de la correction

La FSI réintégrée avec la numérotation du solveur est exactement égale à la
permutation correcte de l'ancienne matrice : erreur relative 0.
Pour Uy = y et une pression uniforme dans la cavité, le moment de pression vaut
désormais -0,000394928476114391 m³, contre -0,000394928476114395 m³ attendu.
L'ancien raccord donne -0,000022173755109595 m³ avec les coordonnées réelles du solveur.
Un export solide séparé a aussi confirmé la conservation des identifiants MSH2.

`parametres.jl` fournit la lecture des nœuds du MSH et leur bijection exacte.
`assemblage.jl` applique cette bijection aux lignes de B. `maillage.jl` préserve
les identifiants à l'export solide. Les solveurs et traceurs refusent les anciens
raccords/validations lors d'une utilisation normale.
La documentation de l'option d'export figure dans le
[manuel officiel Gmsh](https://gmsh.info/doc/texinfo/gmsh.html#index-Mesh_002ePreserveNumberingMsh2).

## Portée des nouvelles courbes

Les deux CSV `transmission_*_fsi_renumerote.csv` et les modèles JLS associés sont
des diagnostics utilisant les bases GBMS existantes (490 coordonnées solides,
320 modes de pression). Le raccord est corrigé, mais la convergence de cette
réduction doit être revérifiée contre le nouveau calcul complet. La géométrie,
le matériau, les maillages et les conditions aux limites n'ont pas été changés
pour produire les courbes vertes. Les différences PML/Robin et de discrétisation
subsistent et leurs contributions ne sont pas isolées par ce seul test.

La V1 et les fichiers d'entrée/résultats des calculs actuels sont conservés.
La reconstruction explicite du cas courant est décrite dans le README de V2,
via `etude.jl reparer_fsi ansys125_conforme closed` puis `open`.
Elle archive les anciens résultats dépendant de B. Il faut la lancer lorsqu'aucun
autre calcul du même cas n'écrit encore, puis reprendre `fiabilisation_air`.
Les nouveaux maillages utilisent directement le raccord corrigé.
