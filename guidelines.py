"""Regles de decision des 5 recommandations de surveillance post-polypectomie.

Chaque fonction renvoie un dict :
    label        : libelle de la recommandation
    years_min/mid/max : intervalle recommande en annees (mid = milieu de l'intervalle)
    genetic_only : True si la recommandation est un avis genetique SANS intervalle de
                   surveillance (BSG et SSG pour > 10 adenomes). Ces cas ne sont pas
                   comparables en annees et sont exclus des calculs d'accord et d'ecart.
"""
from dataclasses import dataclass


@dataclass
class PolypProfile:
    n_adenomas: int = 0
    n_ssp: int = 0
    n_hp: int = 0
    n_tsa: int = 0
    max_size_mm: int = 0
    has_villous: bool = False
    has_hgd: bool = False
    has_ssp_dysplasia: bool = False
    piecemeal: bool = False

    @property
    def total_premalignant(self) -> int:
        hp_premalignant = self.n_hp if self.max_size_mm >= 10 else 0
        return self.n_adenomas + self.n_ssp + self.n_tsa + hp_premalignant

    @property
    def has_any_polyp(self) -> bool:
        return (self.n_adenomas + self.n_ssp + self.n_hp + self.n_tsa) > 0


def _out(label, lo, mid, hi, genetic_only=False):
    return {"label": label, "years_min": lo, "years_mid": mid, "years_max": hi,
            "genetic_only": genetic_only}


def usmstf_2020(p: PolypProfile) -> dict:
    # Tableau 4 USMSTF 2020 : "Piecemeal resection of adenoma >= 20 mm : 6 mo" (seuil >= 20 mm).
    if not p.has_any_polyp:
        return _out("10 ans", 10.0, 10.0, 10.0)
    if p.n_adenomas > 10:
        return _out("1 an + genetique", 1.0, 1.0, 1.0)
    if p.piecemeal and p.max_size_mm >= 20:
        return _out("6 mois", 0.5, 0.5, 0.5)
    intervals = []
    if p.n_adenomas > 0:
        if (5 <= p.n_adenomas <= 10) or p.max_size_mm >= 10 or p.has_villous or p.has_hgd:
            intervals.append((3.0, 3.0, 3.0, "3 ans"))
        elif 3 <= p.n_adenomas <= 4:
            intervals.append((3.0, 4.0, 5.0, "3-5 ans"))
        elif 1 <= p.n_adenomas <= 2:
            intervals.append((7.0, 8.5, 10.0, "7-10 ans"))
    if p.n_tsa > 0 or p.has_ssp_dysplasia or (p.n_ssp >= 5) or (p.n_ssp > 0 and p.max_size_mm >= 10):
        intervals.append((3.0, 3.0, 3.0, "3 ans"))
    elif (3 <= p.n_ssp <= 4) or (p.n_hp > 0 and p.max_size_mm >= 10):
        intervals.append((3.0, 4.0, 5.0, "3-5 ans"))
    elif 1 <= p.n_ssp <= 2:
        intervals.append((5.0, 7.5, 10.0, "5-10 ans"))
    elif p.n_hp > 0 and p.max_size_mm < 10:
        intervals.append((10.0, 10.0, 10.0, "10 ans"))
    best = min(intervals, key=lambda x: x[1])
    return _out(best[3], best[0], best[1], best[2])


def esge_2020(p: PolypProfile, no_surv_years: float = 10.0) -> dict:
    if not p.has_any_polyp:
        return _out("Pas de surveillance", no_surv_years, no_surv_years, no_surv_years)
    if p.piecemeal and p.max_size_mm >= 20:
        return _out("3-6 mois", 0.25, 0.375, 0.5)
    if p.n_adenomas >= 5 or p.max_size_mm >= 10 or p.has_hgd or p.has_ssp_dysplasia or p.n_tsa > 0:
        lbl = "3 ans + genetique" if p.n_adenomas > 10 else "3 ans"
        return _out(lbl, 3.0, 3.0, 3.0)
    return _out("Pas de surveillance", no_surv_years, no_surv_years, no_surv_years)


def sfed_2021(p: PolypProfile, consult_5y_as: float = 10.0) -> dict:
    # SFED 2021 : risque eleve -> coloscopie a 3 ans ; 3-4 adenomes < 10 mm en dysplasie de
    # bas grade -> coloscopie a 5 ans ; 1-2 adenomes < 10 mm -> consultation de prevention
    # a 5 ans (codee `consult_5y_as` annees dans l'analyse principale).
    if not p.has_any_polyp:
        return _out("Bas risque (consult 5 ans)", consult_5y_as, consult_5y_as, consult_5y_as)
    if p.piecemeal and p.max_size_mm >= 20:
        return _out("3-6 mois", 0.25, 0.375, 0.5)
    if p.n_adenomas >= 5 or p.max_size_mm >= 10 or p.has_hgd or p.has_ssp_dysplasia or p.n_tsa > 0:
        # Le libelle "genetique" n'a aucun effet sur les annees (3 ans dans tous les cas).
        lbl = "3 ans + genetique" if p.n_adenomas >= 10 else "3 ans"
        return _out(lbl, 3.0, 3.0, 3.0)
    if 3 <= p.n_adenomas <= 4:
        return _out("5 ans (coloscopie)", 5.0, 5.0, 5.0)
    return _out("Bas risque (consult 5 ans)", consult_5y_as, consult_5y_as, consult_5y_as)


def bsg_2020(p: PolypProfile, no_surv_years: float = 10.0) -> dict:
    if not p.has_any_polyp:
        return _out("Pas de surveillance", no_surv_years, no_surv_years, no_surv_years)
    if p.n_adenomas > 10:
        # Avis genetique : pas d'intervalle de surveillance -> non comparable en annees.
        return _out("Avis genetique", 1.0, 1.0, 1.0, genetic_only=True)
    if p.piecemeal and p.max_size_mm >= 20:
        return _out("2-6 mois", 0.17, 0.33, 0.5)
    has_advanced = (p.max_size_mm >= 10) or p.has_hgd or p.has_ssp_dysplasia or (p.n_tsa > 0)
    if (p.total_premalignant >= 5) or (p.total_premalignant >= 2 and has_advanced):
        return _out("3 ans", 3.0, 3.0, 3.0)
    return _out("Pas de surveillance", no_surv_years, no_surv_years, no_surv_years)


def ssg_2022(p: PolypProfile) -> dict:
    if not p.has_any_polyp:
        return _out("10 ans", 10.0, 10.0, 10.0)
    if p.n_adenomas > 10:
        # Exclu (avis genetique) : pas d'intervalle de surveillance -> non comparable en annees.
        return _out("Exclu (avis genetique)", 1.0, 1.0, 1.0, genetic_only=True)
    if p.piecemeal and p.max_size_mm >= 20:
        return _out("3-6 mois", 0.25, 0.375, 0.5)
    if p.n_adenomas >= 5 or p.max_size_mm >= 10 or p.has_hgd or p.has_ssp_dysplasia or p.n_tsa > 0:
        return _out("3 ans", 3.0, 3.0, 3.0)
    return _out("10 ans", 10.0, 10.0, 10.0)
