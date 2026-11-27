"""Validation croisee USMSTF / ESGE avec le code du depot CRCHUM.

Depot de reference (licence MIT) : https://github.com/Gastroenterology-CRCHUM/pathology-ai-pipeline
(accompagne le manuscrit Kmeyha L, Kandlikar-Bloch M, Moulla R, et al., von Renteln D.).

Utilisation :
    1. Cloner le depot CRCHUM a la racine de ce projet :
           git clone https://github.com/Gastroenterology-CRCHUM/pathology-ai-pipeline external/pathology-ai-pipeline
    2. python -m src.validate_crchum
       (ou : python -m src.validate_crchum --crchum chemin/vers/pathology-ai-pipeline)

Principe : chaque profil agrege est converti en liste de polypes individuels (entree attendue
par le code CRCHUM), puis les deux implementations sont comparees profil par profil.

Hypotheses de conversion (profil -> polypes) :
  - la taille maximale du profil est appliquee a chaque polype (le profil ne dit pas quel
    polype est le plus grand ; nos regles appliquent aussi la taille max a tous les types) ;
  - le contingent villeux (TVA) et le haut grade (HGD) sont portes par le 1er adenome
    (a defaut, le HGD est porte par le 1er TSA) ;
  - la dysplasie des SSP (LGD) est portee par le 1er SSP.
Perimetre : les resections fragmentees sont exclues (hors perimetre du code CRCHUM).
Comparaison USMSTF : concordance par inclusion d'intervalles (regle CRCHUM) et egalite exacte.
Comparaison ESGE : categorie (3 ans / retour au depistage), egalite exacte.
"""
import argparse
import os
import sys

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from guidelines import PolypProfile, usmstf_2020, esge_2020
from concordance import concordant
from simulate import generate_profiles

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_crchum(path):
    src = os.path.join(path, "src")
    if not os.path.isdir(os.path.join(src, "pathology_pipeline")):
        sys.exit(f"Depot CRCHUM introuvable dans '{path}'. Voir les instructions en tete de ce fichier.")
    sys.path.insert(0, src)
    from pathology_pipeline import usmstf as c_us, esge as c_es
    return c_us, c_es


def to_polyps(p: PolypProfile, c_us):
    ps = []
    size = float(p.max_size_mm)
    for i in range(p.n_adenomas):
        codes = {c_us.TVA} if (i == 0 and p.has_villous) else {c_us.TA}
        if i == 0 and p.has_hgd:
            codes.add(c_us.HGD)
        ps.append({"codes": codes, "size_mm": size})
    for i in range(p.n_ssp):
        codes = {c_us.SSA_P}
        if i == 0 and p.has_ssp_dysplasia:
            codes.add(c_us.LGD)
        ps.append({"codes": codes, "size_mm": size})
    for _ in range(p.n_hp):
        ps.append({"codes": {c_us.HP}, "size_mm": size})
    for i in range(p.n_tsa):
        codes = {c_us.TSA}
        if i == 0 and p.has_hgd and p.n_adenomas == 0:
            codes.add(c_us.HGD)
        ps.append({"codes": codes, "size_mm": size})
    return ps


def classify_esge(p: PolypProfile) -> str:
    """Cause probable d'un desaccord ESGE (a confirmer dans le texte de la recommandation)."""
    if p.n_tsa > 0:
        return "TSA : notre ESGE = 3 ans quelle que soit la taille ; CRCHUM = assimile aux SSP/TSA (>= 10 mm ou dysplasie)"
    if p.n_hp > 0 and p.n_adenomas + p.n_ssp == 0 and p.max_size_mm >= 10:
        return "HP isole >= 10 mm : notre seuil de taille s'applique a tout polype ; CRCHUM ne surveille jamais un HP"
    return "autre (a examiner)"


def main(crchum_path):
    c_us, c_es = load_crchum(crchum_path)
    rows = []
    for p in generate_profiles():
        if p.piecemeal:
            continue
        polyps = to_polyps(p, c_us)
        ref_us = c_us.usmstf_interval(polyps)
        ref_es = c_es.esge_interval(polyps)
        mine_us = usmstf_2020(p)
        mine_es = esge_2020(p)
        mine_range = (mine_us["years_min"], mine_us["years_max"])
        ref_range = c_us.INTERVAL_RANGES[ref_us]
        mine_high = mine_es["label"].startswith("3 ans")
        ref_high = ref_es == c_es.HIGH_RISK
        rows.append({
            "n_adenomas": p.n_adenomas, "n_ssp": p.n_ssp, "n_hp": p.n_hp, "n_tsa": p.n_tsa,
            "max_size_mm": p.max_size_mm, "has_villous": p.has_villous, "has_hgd": p.has_hgd,
            "has_ssp_dysplasia": p.has_ssp_dysplasia,
            "usmstf_mine": mine_us["label"], "usmstf_crchum": ref_us,
            "usmstf_exact": mine_range == tuple(float(x) for x in ref_range),
            "usmstf_concordant": concordant(mine_range, ref_range),
            "esge_mine": mine_es["label"], "esge_crchum": ref_es,
            "esge_exact": mine_high == ref_high,
            "esge_cause": "" if mine_high == ref_high else classify_esge(p),
        })
    df = pd.DataFrame(rows)

    n = len(df)
    print(f"Profils audites (resections en bloc uniquement) : {n}")
    print(f"USMSTF : egalite exacte {df.usmstf_exact.mean()*100:.1f} % | concordance par inclusion {df.usmstf_concordant.mean()*100:.1f} %")
    print(f"ESGE   : concordance {df.esge_exact.mean()*100:.1f} % ({(~df.esge_exact).sum()} desaccords)")
    if (~df.esge_exact).any():
        print(df.loc[~df.esge_exact, "esge_cause"].value_counts().to_string())

    out = df[(~df.usmstf_concordant) | (~df.esge_exact)]
    results_dir = os.path.join(ROOT, "results")
    os.makedirs(results_dir, exist_ok=True)
    out.to_csv(os.path.join(results_dir, "validation_crchum_desaccords.csv"), index=False)
    print(f"Desaccords enregistres dans results/validation_crchum_desaccords.csv ({len(out)} lignes)")
    return df


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--crchum", default=os.path.join(ROOT, "external", "pathology-ai-pipeline"))
    main(ap.parse_args().crchum)
