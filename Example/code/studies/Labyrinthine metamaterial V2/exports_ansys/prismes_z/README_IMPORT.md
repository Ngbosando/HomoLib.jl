# Import des groupes physiques dans ANSYS Mechanical 2026 R1

Format : Abaqus INP, solide C3D15 et air AC3D10, groupes de faces
`*SURFACE, NAME=nom_physique, TYPE=ELEMENT` (élément volumique, S1...S5).
Aucun élément CPS6/CPS8, aucune coque avec épaisseur n'est ajouté.
Les NSET des frontières portent le suffixe `_NODES` ; les sélections
de faces gardent les noms physiques. SOLIDE et FLUIDE sont des ELSET.

Dans External Model, sélectionner le fichier et régler :
- unités en mètres ;
- Process Face Components = Yes, Face Component Key vide ;
- Process Nodal Components = Yes si les groupes de nœuds sont souhaités ;
- Process Element Components = Yes pour les groupes de volumes ;
- Process Model Data activé.
Réimporter via Re-read Input Files puis mettre à jour le modèle.

INTERFACE_FSI désigne les faces du volume d'air au contact du solide.
Choisir cette sélection de faces, pas INTERFACE_FSI_NODES, pour la FSI.
Les nœuds solide/air restent distincts ; définir les régions physiques,
matériaux et le couplage dans Mechanical. L'export n'ajoute pas de liaison.

Maillages d'origine réutilisés sans raffinement ni grossissement :
solide : 122303 nœuds / 31908 éléments ; air open : 299188 nœuds / 179146 éléments.
Les plafonds par domaine vérifiés sont 128000 pour le solide et 1000000
pour l'air. La limite CFD d'un million ne garantit pas l'autorisation
du modèle couplé dans Mechanical Acoustics Student : vérifier la limite
du solveur de cette analyse avant de lancer le calcul couplé.

Ce format ne nécessite pas de plug-in. Il ne change pas les limites de
taille de la licence Student : compatibilité d'import et droit de résoudre
le modèle couplé sont deux vérifications distinctes.

Documentation :
https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/wb2_help/wb2h_ModelLoadapp.html
https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_releasenotes/dsPerfE.html
