# Import ANSYS : solide et air, sans sous-corps artificiels

Format : Abaqus INP, solide C3D15 et air AC3D10.
Mesh.SaveAll=1 est activé dans les deux exports INP Gmsh.
Chaque portion de face CAO possède son propre groupe physique 2D,
identifié par le suffixe _CAO_#### (pas un groupe par triangle).
Les fichiers *_saveall.inp sont les exports intégraux d'essai : ils
gardent les facettes CPS6/CPS8 et les composants nodaux avant filtrage.
Ces facettes 2D peuvent apparaître comme des corps surfaciques dans
Mechanical ; elles ne font pas partie des volumes Pri15/Tet10.

Une section SOLIDE et une section DOMAINE_AIR identifient les deux
domaines physiques. Les neuf volumes du STEP ne sont pas convertis
en neuf matériaux/corps. Aucun élément de coque n'est ajouté.
Les coordonnées et connectivités du maillage restent inchangées.

Dans External Model : mètres ; Body Grouping / Material Number = Yes.
Affecter les matériaux physiques au solide et à l'air après import.
ATTENTION : INP transfère le maillage, pas les faces CAO du STEP.
Les *SURFACE sont des ensembles de facettes, sans découpage garanti
des faces géométriques synthétisées par Mechanical. Les groupes
nommés ne doivent pas servir de preuve d'un découpage de ces faces.
Le découpage géométrique demandé n'est donc pas validé pour cet INP.

Les nœuds solide/air restent distincts ; configurer le couplage FSI
aux seules faces en contact, comme pour les cas précédents.

Maillages du cas ansys125_quart, réutilisés sans modification par l'export :
solide : 59169 nœuds / 14568 éléments ; air open : 52483 nœuds / 25634 éléments.
Dimensionnement acoustique : c=343.0 m/s, fmax=2000.0 Hz,
taille CIBLE maximale=0.028583333333333332 m.
Cette valeur est une consigne du mailleur, pas un plafond strict
de toutes les arêtes réelles. Le raffinement local est conservé.
Budget couplé contrôlé avant export : 111652 nœuds / 40202 volumes,
plafonds 125000/125000 pour l'ensemble solide + air.
Les éléments de contact ajoutés ensuite dans Mechanical ne figurent pas
dans ces comptages de volumes. Conserver la marge correspondante.

Aucun plug-in nécessaire. Les conditions, matériaux et contacts sont
à configurer dans Mechanical. Les groupes de faces sont conservés.

Documentation :
https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/wb2_help/wb2h_ModelLoadapp.html
https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/mech_obj/ds_Model_Import_or.html
