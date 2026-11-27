# Divergences entre recommandations de surveillance post-polypectomie colique

Le cancer colorectal est l'un des cancers les plus courants dans le monde. Il touche 1,93 million de nouveaux cas par an, avec 904 000 décès annuels [à sourcer : GLOBOCAN 2022].
L'évolution épidémiologique de ce cancer se caractérise par une divergence selon l'âge : une baisse ou une stabilisation chez les plus de 50 ans, contrastant avec une augmentation marquée de l'incidence chez les adultes de moins de 50 ans.
Nombre de chercheurs expliquent ce contraste, entre autres, par le rôle du dépistage et de la polypectomie.
Généralement, ce cancer se développe à partir d'une lésion précancéreuse bénigne qui engage la séquence de cancérisation, séquence que la coloscopie avec ablation interrompt.
Néanmoins, même après polypectomie, le patient garde un risque accru de développer des récidives locales ou de nouvelles lésions appelées lésions métachrones.
Ainsi, la surveillance post-polypectomie est fondamentale aujourd'hui dans la pratique médicale et souffre de son succès. En effet, les unités d'endoscopie sont sujettes à saturation, ce qui fait de la détermination de l'intervalle de contrôle optimal un enjeu de santé publique et d'allocation des ressources.

Pour encadrer cette pratique, les principales sociétés savantes ont actualisé leurs référentiels : l'USMSTF (2020) en Amérique du Nord, l'ESGE (2020) en Europe, la BSG (2020) au Royaume-Uni, la SFED (2021) en France et la SSG (2022) en Suisse.

Plusieurs revues narratives de la littérature (notamment Mangira et al., UEG Journal 2021 [référence à vérifier] ; Baek et al., Intestinal Research 2023) ont souligné d'importantes discordances entre ces textes, particulièrement pour les lésions à risque faible ou intermédiaire.

Cependant, trois limites persistent :
- Absence d'algorithmes validés permettant de vérifier l'adhésion des pratiques aux recommandations à partir de bases de données hospitalières.
- Absence de quantification du pourcentage global de désaccord entre sociétés savantes, ce qui empêche d'évaluer si ces divergences sont marginales ou massives et d'anticiper une saturation en cas d'harmonisation des recommandations.
- Absence de comparaison des référentiels nationaux en Europe, ce qui masque la pratique locale, plus proche de la pratique courante.

# Projet

Ce projet adopte une approche data reproductible « guidelines-as-code » : il traduit les recommandations officielles en un arbre de décision strict, le soumet à un « crash-test » combinatoire générant l'ensemble des situations cliniques possibles (sans aucun dossier patient réel), puis publie l'intégralité du code, des tests et des résultats en libre accès sur GitHub, comme outil de transparence et d'audit.

Il vise à systématiser la quantification des comparaisons entre les référentiels de surveillance post-polypectomie de cinq pays : SFED 2021 (France), ESGE 2020 (Europe), USMSTF 2020 (États-Unis), BSG 2020 (Royaume-Uni) et SSG 2022 (Suisse). Le projet isole ainsi les déterminants cliniques majeurs des désaccords et fournit un moteur de règles open source.

# Méthodes

Il s'agit d'une formalisation Python (itertools, pandas, numpy, matplotlib et pytest) de ces 5 recommandations, puis d'un test sur 15 850 profils simulés et de la génération de graphiques de comparaison avec matplotlib.

**Étape 1 : formalisation des 5 recommandations (src/guidelines.py).**
Extraction des recommandations sous forme de règles « SI [condition] ALORS [délai] ». Les termes médicaux sont traduits en variables chiffrées (taille >= 10 mm), puis les conditions sont écrites en Python dans un ordre strict (du plus urgent au moins urgent). Les cas limites sont tranchés dans les textes originaux (par ex. USMSTF 2020, tableau 4 : résection fragmentée >= 20 mm).

**Étape 2 : conversion en variables informatiques (PolypProfile).**
Chaque critère clinique est traduit en variable au sein d'une fiche unique (PolypProfile, dataclass) : nombre d'adénomes (n_adenomas), de SSP (n_ssp), d'HP (n_hp), de TSA (n_tsa), taille maximale en millimètres (max_size_mm), contingent villeux (has_villous), dysplasie de haut grade (has_hgd), dysplasie sur SSP (has_ssp_dysplasia) et résection fragmentée (piecemeal).

**Étape 3 : validation et contrôle qualité.**
- Audit croisé face aux algorithmes open source de référence du CRCHUM (src/validate_crchum.py), sur les résections en bloc (9 510 profils) : 100 % de concordance pour l'USMSTF et 97,0 % pour l'ESGE (284 désaccords : 280 liés au statut des TSA et 4 aux polypes hyperplasiques isolés >= 10 mm, deux ambiguïtés des textes décrites dans la note de méthode).
- Tests unitaires automatisés (pytest, tests/test_guidelines.py) ciblant les cas frontières (seuil de fragmentation à 20 mm pile, exception britannique sur le polype avancé isolé, règle SFED des 3-4 adénomes, avis génétique).

**Étape 4 : génération combinatoire des profils virtuels (src/simulate.py).**
Croisement exhaustif de toutes les formes lésionnelles via itertools.product et exclusion des combinaisons aberrantes, aboutissant à 15 850 profils uniques évalués par les 5 algorithmes et exportés par pandas (simulation_all_profiles.csv).

**Étape 5 : analyse quantitative et visualisation (src/analyze.py).**
- Deux recommandations sont dites concordantes lorsque l'un des intervalles est inclus dans l'autre (par ex. 10 ans et 7-10 ans ; 3-6 mois et 6 mois), règle du dépôt CRCHUM. « Pas de surveillance » et « consultation à 5 ans » (SFED) sont codés 10 ans.
- L'écart maximal est l'écart minimal incompressible entre deux intervalles (0 s'ils se chevauchent), maximum sur les paires de recommandations.
- Pour plus de 10 adénomes, BSG et SSG donnent un avis génétique sans intervalle de surveillance : ils sont exclus des comparaisons en années.
- Analyse de sensibilité : ancien codage par égalité des milieux d'intervalles (results/sensibilite_codage.csv).
- Matrices de concordance deux à deux (%), distribution des délais et figures haute résolution via matplotlib.

# Résultats

**1. Validation technique des algorithmes**
- USMSTF (États-Unis) : 100 % de concordance sur les 9 510 profils en bloc audités.
- ESGE (Europe) : 97,0 % de concordance (284 désaccords sur 9 510) : 280 profils avec TSA (notre ESGE les classe à 3 ans quelle que soit la taille, le code CRCHUM les assimile aux SSP : >= 10 mm ou dysplasie) et 4 profils avec un polype hyperplasique isolé >= 10 mm (3 ans selon l'application stricte du seuil de taille, aucune surveillance dans le code CRCHUM).
- Tests unitaires (pytest) : 11 tests sur 11 validés.

**2. Concordance globale et écarts sur les 15 850 profils simulés**
- 13 770 profils (<= 10 adénomes) sont comparables pour les 5 recommandations : elles concordent pour les 5 dans 97,7 % des cas, et par paires de 98,0 % à 100 %.
- Les 2 080 profils à plus de 10 adénomes (13,1 % de la grille) sont tous discordants : l'USMSTF recommande un contrôle à 1 an, l'ESGE et la SFED à 3 ans (écart de 2 ans), tandis que BSG et SSG ne donnent qu'un avis génétique sans intervalle. Ils représentent 87 % des 2 390 profils en désaccord.
- Selon les strates (hors > 10 adénomes) : polypes >= 10 mm en bloc, 99,2 % d'accord (n = 5 508, écart moyen 0,06 an) ; polypes >= 10 mm fragmentés, 99,6 % (n = 5 508, écart 0,03 an) ; polypes < 10 mm, 91,1 % (n = 2 754, écart moyen 0,60 an).
- Alignement intra-européen vs transatlantique : ESGE, SFED et SSG sont quasi identiques (99,2 % à 100 %). La SFED ne s'écarte de l'ESGE que pour 3-4 adénomes < 10 mm (coloscopie à 5 ans contre aucune surveillance, 112 profils, 0,7 %). L'USMSTF et la BSG s'écartent de ce bloc sur les petits polypes et sur l'exception britannique.
- Sensibilité au codage : l'ancien codage par égalité des milieux d'intervalles donnait 67,3 % d'accord global (64,6 % pour les polypes >= 10 mm) car il comptait comme désaccords des recommandations équivalentes (par ex. 3-6 mois, 2-6 mois et 6 mois).

**3. Les déterminants majeurs des divergences**
1. Plus de 10 adénomes (87 % des profils en désaccord) : 1 an pour l'USMSTF contre 3 ans pour l'ESGE et la SFED, et avis génétique sans intervalle pour BSG et SSG.
2. Les petits polypes (< 10 mm) : parmi les 310 profils discordants comparables, 216 (70 %) opposent une surveillance USMSTF (3 ans pour un contingent villeux, 3-5 ans pour 3-4 adénomes, 5-10 ans pour 1-2 SSP) à l'absence de surveillance en Europe, avec des écarts de 5 à 7 ans. Taux de désaccord parmi les petits polypes selon le facteur (facteurs non exclusifs) : 3-4 adénomes 13,5 %, 1-2 adénomes 11,5 %, contingent villeux 9,2 %, polype hyperplasique 8,9 %, SSP 7,7 %, TSA 1,1 %.
3. L'exception britannique (BSG) sur le polype avancé isolé (94 profils, 30 % des désaccords comparables) : un seul polype avancé en bloc n'entraîne aucune surveillance (10 ans), alors que les quatre autres sociétés prévoient 3 ans (écart de 7 ans).

Le seuil de fragmentation (>= 20 mm) est identique pour les 5 recommandations et ne génère pas de désaccord : les contrôles précoces (3-6 mois, 2-6 mois, 6 mois) sont concordants.

# Discussion

Ce travail apporte une cartographie quantitative des divergences entre recommandations de surveillance post-polypectomie, intégrant la SFED 2021 et la SSG 2022 aux côtés des grands référentiels internationaux.
Sur le plan clinique, ces résultats montrent que :
- les cinq référentiels concordent largement lorsque le polype est >= 10 mm ou fragmenté ; les désaccords sont concentrés sur quelques situations ;
- l'approche américaine (USMSTF) recommande davantage de surveillance pour les petits polypes (contingent villeux, 3-4 adénomes, festonnés) ; elle laisse prévoir un volume d'examens supérieur, à quantifier avec des prévalences réelles ;
- les recommandations européennes (ESGE, SFED, SSG) et surtout britannique (BSG) opèrent une désescalade marquée pour les lésions à faible risque ou isolées ; la SFED conserve une coloscopie à 5 ans pour 3-4 petits adénomes.

Sur le plan méthodologique, l'approche « guidelines-as-code » démontre son utilité pour lever les zones grises des textes médicaux (statut des polypes hyperplasiques >= 10 mm et des TSA, codage de « pas de surveillance » et des avis génétiques) et pour repérer des erreurs d'interprétation (seuil de fragmentation USMSTF, règle SFED), grâce à la comparaison avec un code indépendant. Elle offre un socle reproductible en libre accès.

# Limites de l'étude

- La simulation attribue le même poids à chacun des 15 850 profils théoriques et ne reflète pas leur prévalence en population réelle, très inégale. La grille compte 80 % de profils avec un polype >= 10 mm et 40 % de fragmentés : les pourcentages décrivent la grille, pas la pratique.
- Le modèle suppose une coloscopie initiale complète avec préparation optimale chez un adulte sans antécédent familial au premier degré.
- « Pas de surveillance » et « consultation à 5 ans » (SFED) sont codés 10 ans ; la taille maximale est appliquée à tous les types de polypes ; l'ordre des règles évalue les > 10 adénomes avant la fragmentation.
- Deux ambiguïtés des textes ne sont pas tranchées (TSA et polype hyperplasique isolé >= 10 mm pour l'ESGE et la SFED).
- La validation croisée porte sur l'USMSTF et l'ESGE uniquement, en résection en bloc ; SFED, BSG et SSG n'ont pas de code de référence indépendant.

# Conclusion

La comparaison algorithmique de cinq référentiels internationaux sur 15 850 profils cliniques simulés montre que les sociétés savantes concordent dans 97,7 % des profils comparables (<= 10 adénomes). Les désaccords sont concentrés sur trois situations : plus de 10 adénomes (1 an contre 3 ans ou avis génétique), petits polypes de < 10 mm (surveillance USMSTF contre aucune surveillance en Europe) et exception britannique du polype avancé isolé, avec des écarts pouvant atteindre 7 ans. Ces pourcentages dépendent de la grille simulée et non de la prévalence réelle. Ce projet fournit un outil transparent d'audit et d'harmonisation.
