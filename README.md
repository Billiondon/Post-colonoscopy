# Divergences entre recommandations de surveillance post-polypectomie colique

Le cancer colorectal est l’un des cancers les plus courants dans le monde(,93 million de nouveaux cas et 904 000 décès par an). Son évolution épidémiologique se caractérise par : une baisse ou stabilisation chez les plus de 50 ans, contrastant avec une augmentation marquée de l’incidence chez les adultes de moins de 50 ans. Ce contraste s’explique notamment par le rôle du dépistage et de la polypectomie.

Généralement, ce cancer se développe à partir d’une lésion précancéreuse bénigne selon une séquence de cancérisation que la coloscopie avec résection interrompt. Néanmoins, même après polypectomie, le patient conserve un risque accru de récidive locale ou de lésions métachrones. La surveillance post-polypectomie est donc centrale en pratique clinique et se heurte à son propre succès : la saturation des plateaux d’endoscopie fait de la définition de l’intervalle optimal un enjeu majeur de santé publique et d’allocation des ressources.

Pour encadrer ces pratiques, plusieurs sociétés savantes ont publié ou actualisé leurs référentiels : l’**USMSTF** (2020) en Amérique du Nord, l’**ESGE** (2020) en Europe, la **BSG** (2020) au Royaume-Uni, la **SFED** (2021) en France et la **SSG** (2022) en Suisse. Des revues narratives de la littérature (notamment Mangira et al., *UEG Journal* 2021 ; Baek et al., *Intestinal Research* 2023) ont déjà souligné des discordances notables entre ces textes, en particulier pour les lésions à risque faible ou intermédiaire.

Trois limites persistent toutefois :
- L’absence d’outils reproductibles permettant d’auditer l’adéquation des règles aux situations cliniques sans mobiliser de données patients réelles.
- Le manque de quantification des taux d’accord et d’écart d’intervalles entre référentiels.
- Le peu de comparaisons intégrant à la fois les sociétés internationales et les recommandations nationales européennes récentes (telles que la SFED 2021 et la SSG 2022).

---

## Projet

Ce projet adopte une approche *« guidelines-as-code »* : traduire les recommandations officielles en fonctions Python, les soumettre à un test combinatoire  sur des profils cliniques simulés, puis publier le code, les tests et les analyses de manière transparente et reproductible.

Il vise à comparer cinq référentiels — **USMSTF (2020)**, **ESGE (2020)**, **SFED (2021)**, **BSG (2020)** et **SSG (2022)** — sur 15 850 profils virtuels afin d’identifier les principaux facteurs de divergence et de fournir un moteur d’évaluation open-source.

---

## Méthodes

L’implémentation repose sur Python (`dataclasses`, `itertools`, `pandas`, `numpy`, `matplotlib` et `pytest`) et suit cinq étapes :

1. **Formalisation des 5 recommandations (`src/guidelines.py`)**  
   Traduction des critères cliniques en règles conditionnelles renvoyant un intervalle de surveillance (`years_min`, `years_mid`, `years_max`), un libellé et un indicateur `genetic_only` lorsque la recommandation oriente vers un avis génétique sans intervalle chiffré (cas `n_adenomas > 10` pour la BSG et la SSG)[cite: 6].

2. **Modélisation du profil lésionnel (`PolypProfile`)**  
   Représentation de chaque situation clinique via une *dataclass* regroupant les effectifs par type lésionnel (`n_adenomas`, `n_ssp`, `n_hp`, `n_tsa`), la taille maximale (`max_size_mm`), la présence d’un contingent villeux (`has_villous`), d’une dysplasie de haut grade (`has_hgd`), d’une dysplasie sur SSP (`has_ssp_dysplasia`) et le caractère fragmenté de la résection (`piecemeal`)[cite: 6].

3. **Contrôle qualité et tests (`tests/test_guidelines.py` et `src/concordance.py`)**  
   Vérification des règles d’inclusion d’intervalles (`concordant`) et d’écart minimal (`gap`)[cite: 2], accompagnée de tests unitaires automatisés (`pytest`) sur les cas limites et d’une confrontation aux implémentations de référence (notamment les travaux open-source du CRCHUM).

4. **Génération combinatoire des profils (`src/simulate.py`)**  
   Construction systématique des combinaisons de paramètres via `itertools.product` et filtrage des configurations incohérentes, aboutissant à 15 850 profils enregistrés dans `results/simulation_all_profiles.csv`.

5. **Analyse quantitative et visualisation (`src/analyze.py`)**  
   Calcul des matrices de concordance deux à deux, de la répartition des délais par société savante, des analyses de sensibilité et des écarts par strate, avec export des tableaux CSV et des figures (`fig1_matrice_accord_2a2.png`, `fig2_divergence_adenomes_villeux.png`, `fig3_repartition_delais.png`) dans `results/`[cite: 1].

---

## Résultats

### 1. Concordance deux à deux et répartition des délais
Sur les $13\,770$ profils comparables sur les cinq référentiels (hors profils à plus de 10 adénomes signalés comme avis génétique sans intervalle pour la BSG et la SSG), les taux de concordance par inclusion d’intervalles deux à deux restent élevés (entre **98,0 %** et **100,0 %** selon les paires, avec une proximité marquée entre ESGE, SSG et SFED)[cite: 1, 3, 6]. La distribution des délais montre également une forte concentration autour de **3 ans** pour l’ensemble des sociétés, tandis que l’USMSTF mobilise davantage les délais courts ($\le 6\text{ mois}$ et $1\text{ an}$)[cite: 1, 5].

### 2. Accord global selon la taille et la fragmentation
L’analyse par strate (`accord_par_strate.csv`) met en évidence un contraste net selon la taille des lésions et la présence de plus de 10 adénomes :
- **Polypes de taille maximale $\ge 10\text{ mm}$ (`petit = False`) :** l’accord total atteint **99,2 %** pour les profils non fragmentés avec $\le 10$ adénomes ($n = 5\,508$, écart moyen de $0,06\text{ an}$) et **99,6 %** pour les profils fragmentés avec $\le 10$ adénomes ($n = 5\,508$, écart moyen de $0,03\text{ an}$), reflétant un consensus large sur la surveillance à 3 ans des lésions avancées ou de grande taille en l’absence de polypose majeure.
- **Polypes $< 10\text{ mm}$ (`petit = True`, $\le 10$ adénomes) :** l’accord total est de **91,1 %** ($n = 2\,754$), avec un écart maximal moyen de **0,60 an**.
- **Profils avec $> 10$ adénomes :** l’accord strict tombe à **0,0 %** dans les strates concernées, en raison du traitement spécifique de la polypose adénomateuse / du conseil génétique selon les référentiels.

### 3. Principaux facteurs de désaccord sur les petits polypes ($< 10\text{ mm}$, $\le 10$ adénomes)
D’après `desaccord_petits_polypes.csv`, les taux de désaccord sur ce sous-ensemble varient selon les caractéristiques présentes :
- **3–4 adénomes :** **13,5 %** de désaccord ($n = 832$).
- **1–2 adénomes :** **11,5 %** de désaccord ($n = 832$).
- **Adénome villeux / tubulo-villeux :** **9,2 %** de désaccord ($n = 1\,352$), lié à la prise en compte explicite du contingent villeux dans l’USMSTF contrairement aux approches européennes.
- **Polype hyperplasique :** **8,9 %** de désaccord ($n = 1\,378$).
- **Polype(s) festonné(s) (SSP) :** **7,7 %** de désaccord ($n = 2\,544$).
- **TSA :**- **TSA :** **1,1 %** de désaccord ($n = 1\,456$).

Par ailleurs, sur les adénomes $< 10\text{ mm}$ (`fig2_divergence_adenomes_villeux.png`), l’écart maximal moyen augmente avec le nombre d’adénomes et est systématiquement plus élevé en présence d’un contingent villeux ou tubulo-villeux pour 1 à 4 adénomes[cite: 1, 4].

---

## Discussion

La comparaison de ces cinq référentiels illustre deux orientations complémentaires : l’approche nord-américaine (**USMSTF**), plus attentive à certains sous-critères comme le contingent villeux et les délais intermédiaires, et les approches européennes (**ESGE**, **SFED**, **SSG**, **BSG**), qui privilégient la simplification des strates à faible risque et la sobriété des contrôles endoscopiques.

Traduire ces textes en code exécutable permet d’expliciter les conventions d’implémentation (par exemple le codage des intervalles, la valeur numérique attribuée aux stratégies *« pas de surveillance »* ou *« consultation à 5 ans »*, et le traitement des cas relevant d’un avis génétique) et de rendre chaque hypothèse vérifiable.

---

## Limites

- **Pondération uniforme des profils :** chaque combinaison générée a un poids égal dans la simulation, ce qui ne reflète pas la fréquence réelle des différents profils en population générale ou en endoscopie.
- **Hypothèses cliniques de base :** le modèle s’applique à des situations théoriques supposant une coloscopie initiale complète avec préparation adéquate, sans prise en compte de l’ensemble des antécédents familiaux, syndromes génétiques connus ou comorbidités individuelles.
- **Sensibilité au paramétrage :** les mesures d’accord et d’écart dépendent de la règle de comparaison d’intervalles (`concordant` / `gap`) et des conventions de codage retenues pour les recommandations non chiffrées.

---

## Conclusion

L’approche *« guidelines-as-code »* offre un cadre transparent et reproductible pour comparer les recommandations de surveillance post-polypectomie de l’USMSTF, de l’ESGE, de la SFED, de la BSG et de la SSG sur 15 850 profils simulés. Si l’accord reste élevé sur les lésions de $\ge 10\text{ mm}$ hors polypose majeure, des divergences persistent sur les lésions de petite taille et les profils multiples, soulignant l’intérêt d’outils d’audit objectifs pour éclairer la pratique et l’organisation des soins.
