# Quart guidé : maillages CONFORMES solide/air

Les deux cas utilisent exactement le même solide (52809 nœuds).
Section solide cible : 3.1 mm ; cœur : 4 couches Z ; plaques : 2 couches.
Les faces FSI ET tous leurs nœuds milieux ont les mêmes identifiants dans les deux domaines.
Le nombre Student est total_unique_nodes, sans compter deux fois les nœuds partagés.
Les vérifications figurent dans verification_conformite.csv (aucune face FSI orpheline).

Ouvrir les fichiers combinés *_with_air.cdb dans External Model (format bloqué natif).
Un fichier combiné par système ; ne pas importer séparément les deux domaines.
Unités SI : mètres, kilogrammes, secondes. Conserver les nœuds communs.
Regrouper les corps par matériau, sans fusionner les matériaux : SOLIDE (1), AIR (2).
SOLID186 et FLUID220 représentent les prismes quadratiques à 15 nœuds distincts ;
FLUID221 représente les tétraèdres quadratiques de l'air extérieur inférieur.
Les identifiants des nœuds FSI sont communs : le couplage acoustique conforme natif
peut identifier leur adjacence. Les régions physiques et les conditions acoustiques
restent à configurer dans Mechanical. Aucun contact non conforme n'a été créé.
Le composant FSI_NOEUDS_COMMUNS permet de contrôler visuellement ces nœuds.
Les fichiers *_fsi.dat permettent aussi de marquer exactement les faces fluides
par SFE, sans sélection de faces géométriques. Pour les utiliser, conserver les
identifiants d'origine dans External Model : Renumbering Method=Offset,
Node Offset=0 et Element Offset=0. Ces commandes ne créent aucun élément.

Les .inp contiennent les mêmes nœuds et volumes (C3D15, AC3D15 et AC3D10),
sans élément de peau. Le CDB fournit les types acoustiques ANSYS explicitement.
L'interface conforme ne garantit pas le fractionnement des faces géométriques
synthétisées par Mechanical ; elle garantit la continuité du maillage à l'interface.

La cible de taille fluide reste c/(6*fmax) = 28.583333333333332 mm ; taille cible, non
plafond de chaque arête réelle. Le maillage suit les mêmes plans de symétrie qu'avant.
Les courbes de l'ancien cas ansys125 n'ont pas été recalculées et restent associées
à leur ancien maillage. Ces nouveaux maillages sont conservés dans ansys125_conforme.
Le solveur acoustique V2 traite les blocs Pri15/Tet10 et leur interface conforme.
Les nouvelles FRF sont séparées des anciennes dans air/ansys125_conforme.
Le cas ouvert HomoLib utilise une limite de rayonnement Robin pour la comparaison ANSYS.

Génération : prepare_conformal_ansys125() dans maillage.jl. Aucun fichier sur D requis.

Contrôles de livraison : MSH relus dans Gmsh ; CDB relus indépendamment
avec contrôle de tous les nœuds, arêtes quadratiques, faces et Jacobiennes.
Les commandes SFE ont été comparées aux véritables faces communes
solide/fluide dans la connectivité native ANSYS : correspondance exacte.
La lecture MAPDL n’a pas pu démarrer à cause du serveur de licence local
inaccessible. L’import dans Mechanical n’est donc pas déclaré validé.
