import os
import sys

# Permet d'importer src/guidelines.py depuis le dossier tests/
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src")))
from guidelines import PolypProfile, usmstf_2020, esge_2020, sfed_2021, bsg_2020, ssg_2022
from concordance import concordant, gap


def test_seuil_fragmentation_20mm():
    # A 20 mm pile fragmente : toutes les societes recommandent un controle precoce (>= 20 mm).
    # USMSTF 2020, tableau 4 : "Piecemeal resection of adenoma >= 20 mm : 6 mo".
    p = PolypProfile(n_adenomas=1, max_size_mm=20, piecemeal=True)
    assert usmstf_2020(p)["years_mid"] == 0.5
    assert esge_2020(p)["years_mid"] == 0.375
    assert sfed_2021(p)["years_mid"] == 0.375
    assert bsg_2020(p)["years_mid"] == 0.33
    assert ssg_2022(p)["years_mid"] == 0.375


def test_fragmentation_19mm_sans_controle_precoce():
    # Sous 20 mm, la fragmentation ne declenche pas de controle precoce : adenome >= 10 mm -> 3 ans
    p = PolypProfile(n_adenomas=1, max_size_mm=19, piecemeal=True)
    assert usmstf_2020(p)["years_mid"] == 3.0
    assert esge_2020(p)["years_mid"] == 3.0


def test_fragmentation_25mm():
    p = PolypProfile(n_adenomas=1, max_size_mm=25, piecemeal=True)
    assert usmstf_2020(p)["years_mid"] == 0.5
    assert esge_2020(p)["years_mid"] == 0.375
    assert sfed_2021(p)["years_mid"] == 0.375
    assert bsg_2020(p)["years_mid"] == 0.33
    assert ssg_2022(p)["years_mid"] == 0.375


def test_fragmentation_concordante_par_inclusion():
    # Toutes les recommandations disent "controle dans les 6 mois" : elles doivent etre concordantes
    p = PolypProfile(n_adenomas=1, max_size_mm=20, piecemeal=True)
    outs = [f(p) for f in (usmstf_2020, esge_2020, sfed_2021, bsg_2020, ssg_2022)]
    ranges = [(o["years_min"], o["years_max"]) for o in outs]
    assert all(concordant(a, b) for a in ranges for b in ranges)


def test_exception_bsg_polype_avance_isole():
    # Un seul adenome >= 10 mm : BSG ne surveille pas (10 ans), les autres donnent 3 ans
    p = PolypProfile(n_adenomas=1, max_size_mm=10)
    assert bsg_2020(p)["years_mid"] == 10.0
    assert esge_2020(p)["years_mid"] == 3.0
    assert sfed_2021(p)["years_mid"] == 3.0
    assert usmstf_2020(p)["years_mid"] == 3.0


def test_contingent_villeux_petit_adenome():
    # 1 adenome tubulo-villeux < 10 mm : USMSTF donne 3 ans, l'Europe donne 10 ans
    p = PolypProfile(n_adenomas=1, max_size_mm=5, has_villous=True)
    assert usmstf_2020(p)["years_mid"] == 3.0
    assert esge_2020(p)["years_mid"] == 10.0
    assert sfed_2021(p)["years_mid"] == 10.0
    assert bsg_2020(p)["years_mid"] == 10.0


def test_sfed_3_4_adenomes_coloscopie_5_ans():
    # 3 adenomes tubulaires < 10 mm : USMSTF 3-5 ans (4.0), SFED coloscopie a 5 ans (regle propre
    # a la SFED 2021), ESGE pas de surveillance (10 ans)
    p = PolypProfile(n_adenomas=3, max_size_mm=5)
    assert usmstf_2020(p)["years_mid"] == 4.0
    assert sfed_2021(p)["years_mid"] == 5.0
    assert esge_2020(p)["years_mid"] == 10.0


def test_sfed_1_2_adenomes_consultation_codee_10_ans():
    p = PolypProfile(n_adenomas=2, max_size_mm=5)
    assert sfed_2021(p)["years_mid"] == 10.0
    assert sfed_2021(p, consult_5y_as=5.0)["years_mid"] == 5.0


def test_plus_de_10_adenomes_avis_genetique_non_comparable():
    p = PolypProfile(n_adenomas=11, max_size_mm=5)
    assert usmstf_2020(p)["years_mid"] == 1.0 and not usmstf_2020(p)["genetic_only"]
    assert esge_2020(p)["years_mid"] == 3.0 and not esge_2020(p)["genetic_only"]
    assert bsg_2020(p)["genetic_only"] is True
    assert ssg_2022(p)["genetic_only"] is True


def test_usmstf_serres_festonnes_et_hyperplasiques():
    assert usmstf_2020(PolypProfile(n_ssp=1, max_size_mm=5))["label"] == "5-10 ans"
    assert usmstf_2020(PolypProfile(n_ssp=3, max_size_mm=5))["label"] == "3-5 ans"
    assert usmstf_2020(PolypProfile(n_ssp=5, max_size_mm=5))["label"] == "3 ans"
    assert usmstf_2020(PolypProfile(n_tsa=1, max_size_mm=5))["label"] == "3 ans"
    assert usmstf_2020(PolypProfile(n_hp=1, max_size_mm=10))["label"] == "3-5 ans"
    assert usmstf_2020(PolypProfile(n_hp=1, max_size_mm=5))["label"] == "10 ans"


def test_regle_concordance_inclusion():
    assert concordant((10.0, 10.0), (7.0, 10.0))        # 10 ans inclus dans 7-10 ans
    assert not concordant((3.0, 5.0), (5.0, 10.0))      # chevauchement sans inclusion
    assert gap((3.0, 3.0), (10.0, 10.0)) == 7.0
    assert gap((7.0, 10.0), (10.0, 10.0)) == 0.0
