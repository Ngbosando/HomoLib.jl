# Comparaisons aux exports ANSYS

PNG, PDF et CSV : sans air, détail 950–1100 Hz sans air, et air ouvert.
Les écarts sont calculés aux fréquences communes exactes, sans interpolation.
La transmission ANSYS utilise le rapport des amplitudes exportées.
Le nombre de nœuds ANSYS ne figure pas dans les exports FRF ; aucun nombre n'est supposé.

Le cas ouvert HomoLib utilise le raccord FSI corrigé et les bases GBMS/acoustiques
enrichies par des champs complets HomoLib. Les fréquences indépendantes passent
les critères de 0,1 dB, 1 degré et 2 % sur la transmission complexe. Les résultats
détaillés figurent dans provenance.json et dans air/ansys125_conforme/air_open_q2/corrige/validation.csv.
Ce contrôle de réduction aux fréquences vérifiées ne certifie pas la convergence du maillage.
Le cas sans air est repris du CSV GBMS existant : il n'est pas revalidé par cette exécution.

Les exports CLFRF_IN.txt et CLFRF_OUT.txt sont absents : aucune courbe ANSYS
fermée n'est inventée ni substituée par un autre cas.
Les sources exactes et leurs dates sont dans provenance.json.
