# Surveillance post-polypectomie : comparaison de 5 recommandations
Comparaison algorithmique (USMSTF 2020, ESGE 2020, SFED 2021, BSG 2020, SSG 2022) sur 15 850 profils cliniques simules.
* Lancer les tests : `python -m pytest tests -v`
* Lancer la simulation : `python -m src.simulate`
* Generer les graphiques : `python -m src.analyze`
* Valider avec le code CRCHUM (USMSTF et ESGE) : `python -m src.validate_crchum` (instructions en tete de `src/validate_crchum.py`)
