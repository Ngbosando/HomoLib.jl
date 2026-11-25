# Import ANSYS : solide et air, sans sous-corps artificiels

Format : Abaqus INP, solide C3D15 et air AC3D10.
Mesh.SaveAll=1 est activé dans les deux exports INP Gmsh.
Chaque portion de face CAO possède son propre groupe physique 2D,
identifié par le suffixe _CAO_#### (pas un groupe par triangle).
Les facettes 2D intermédiaires sont converties en *SURFACE,
TYPE=ELEMENT. Aucun corps de peau CPS6/CPS8 n'est exporté.
Une section SOLIDE et une section DOMAINE_AIR identifient les deux
domaines physiques. Les étiquettes de faces CAO ne sont pas converties
en matériaux/corps supplémentaires. Aucun élément de coque n'est ajouté.
Les coordonnées et connectivités du maillage restent inchangées.

Dans External Model : mètres ; Body Grouping / Material Number = Yes.
Material Consolidation = No pour conserver SOLIDE et DOMAINE_AIR distincts.
Affecter les matériaux physiques au solide et à l'air après import.
Tolérance angulaire du contrôle des frontières : 45 degrés.
Les INP volumiques ne contiennent aucun CPS6/CPS8. Le contrôle
verification_frontieres.txt teste la séparation FSI/extérieur par angle.
ATTENTION : INP transfère le maillage, pas les faces CAO du STEP.
Les *SURFACE sont des ensembles de facettes, sans découpage garanti
des faces géométriques synthétisées par Mechanical. Les groupes
nommés ne doivent pas servir de preuve d'un découpage de ces faces.
Le découpage géométrique demandé n'est donc pas validé pour cet INP.

Les nœuds solide/air restent distincts ; configurer le couplage FSI
aux seules faces en contact, comme pour les cas précédents.

Géométrie : quart.
Maillages du cas ansys125, réutilisés sans modification par l'export :
solide : 64501 nœuds / 15800 éléments ; air open : 56759 nœuds / 27656 éléments.
Dimensionnement acoustique : c=343.0 m/s, fmax=2000.0 Hz,
taille CIBLE maximale=0.028583333333333332 m.
Cette valeur est une consigne du mailleur, pas un plafond strict
de toutes les arêtes réelles. Le raffinement local est conservé.
Budget couplé contrôlé avant export : 121260 nœuds / 43456 volumes,
plafonds 125000/125000 pour l'ensemble solide + air.
Les éléments de contact ajoutés ensuite dans Mechanical ne figurent pas
dans ces comptages de volumes. Conserver la marge correspondante.

Aucun plug-in nécessaire. Les conditions, matériaux et contacts sont
à configurer dans Mechanical. Les groupes de faces sont conservés.

Documentation :
https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/wb2_help/wb2h_ModelLoadapp.html
https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/mech_obj/ds_Model_Import_or.html
