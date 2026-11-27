import os
import sys
import itertools
import numpy as np
import pandas as pd

# Permet d'importer guidelines.py que l'on lance depuis la racine ou depuis src/
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from guidelines import PolypProfile, usmstf_2020, esge_2020, sfed_2021, bsg_2020, ssg_2022
from concordance import concordant, gap

RECS = {
    "USMSTF": usmstf_2020,
    "ESGE": esge_2020,
    "SFED": sfed_2021,
    "BSG": bsg_2020,
    "SSG_Suisse": ssg_2022,
}


def generate_profiles():
    adenomas_list = [0, 1, 2, 3, 4, 5, 10, 11]
    ssp_list = [0, 1, 2, 3, 4, 5, 10]
    hp_list = [0, 1]
    tsa_list = [0, 1]
    size_list = [5, 9, 10, 19, 20, 25]
    bool_list = [False, True]

    grid = itertools.product(
        adenomas_list, ssp_list, hp_list, tsa_list,
        size_list, bool_list, bool_list, bool_list, bool_list
    )

    profiles = []
    for n_ad, n_ssp, n_hp, n_tsa, size, villous, hgd, ssp_dys, piece in grid:
        if (n_ad + n_ssp + n_hp + n_tsa) == 0:
            continue
        if (villous or hgd) and (n_ad + n_tsa) == 0:
            continue
        if ssp_dys and n_ssp == 0:
            continue
        if piece and size < 10:
            continue
        profiles.append(PolypProfile(n_ad, n_ssp, n_hp, n_tsa, size, villous, hgd, ssp_dys, piece))
    return profiles


def evaluate(p: PolypProfile) -> dict:
    outs = {name: fn(p) for name, fn in RECS.items()}
    # Recommandations comparables en annees (on exclut les avis genetiques sans intervalle).
    comp = {n: (o["years_min"], o["years_max"]) for n, o in outs.items() if not o["genetic_only"]}
    pairs = list(itertools.combinations(comp, 2))
    accord = all(concordant(comp[a], comp[b]) for a, b in pairs)
    ecart = max((gap(comp[a], comp[b]) for a, b in pairs), default=0.0)
    mids = {round(outs[n]["years_mid"], 4) for n in comp}

    row = {
        "n_adenomas": p.n_adenomas,
        "n_ssp": p.n_ssp,
        "n_hp": p.n_hp,
        "n_tsa": p.n_tsa,
        "max_size_mm": p.max_size_mm,
        "has_villous": p.has_villous,
        "has_hgd": p.has_hgd,
        "has_ssp_dysplasia": p.has_ssp_dysplasia,
        "piecemeal": p.piecemeal,
    }
    for name, o in outs.items():
        g = o["genetic_only"]
        row[name] = np.nan if g else o["years_mid"]
        row[f"{name}_min"] = np.nan if g else o["years_min"]
        row[f"{name}_max"] = np.nan if g else o["years_max"]
        row[f"{name}_label"] = o["label"]
    row["n_recs_comparables"] = len(comp)
    row["accord_total"] = accord                      # concordance par inclusion d'intervalles
    row["accord_total_milieux"] = len(mids) == 1      # ancien codage : egalite des milieux (sensibilite)
    row["ecart_max_ans"] = round(ecart, 4)
    return row


if __name__ == "__main__":
    rows = [evaluate(p) for p in generate_profiles()]

    # Sauvegarde toujours dans coloscopie-recos/results/
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    results_dir = os.path.join(base_dir, "results")
    os.makedirs(results_dir, exist_ok=True)
    output_path = os.path.join(results_dir, "simulation_all_profiles.csv")

    df = pd.DataFrame(rows)
    df.to_csv(output_path, index=False)
    print(f"SUCCES : {len(df)} profils cliniques simules et sauvegardes dans {output_path}")
    print(df.groupby(df["max_size_mm"] >= 10)[["accord_total", "ecart_max_ans"]].mean())
