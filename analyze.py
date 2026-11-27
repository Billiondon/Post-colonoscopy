import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Chemin automatique vers le dossier results/
base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(base_dir, "results")):
    base_dir = os.path.dirname(os.path.abspath(__file__))
results_dir = os.path.join(base_dir, "results")

df = pd.read_csv(os.path.join(results_dir, "simulation_all_profiles.csv"))
recs = ["USMSTF", "ESGE", "SFED", "BSG", "SSG_Suisse"]


# Profils ou les 5 recommandations donnent un intervalle (les > 10 adenomes sont traites a part) :
# toutes les paires sont ainsi calculees sur les memes profils et restent comparables entre elles.
common = df["n_recs_comparables"] == len(recs)


def pair_concordance(a, b):
    """% de profils ou les recommandations a et b concordent (inclusion d'intervalles),
    sur les profils comparables pour les 5 recommandations."""
    ok = common
    amin, amax, bmin, bmax = df[f"{a}_min"], df[f"{a}_max"], df[f"{b}_min"], df[f"{b}_max"]
    inclus = ((bmin <= amin) & (amax <= bmax)) | ((amin <= bmin) & (bmax <= amax))
    return inclus[ok].mean() * 100, int(ok.sum())


# --- GRAPHIQUE 1 : Matrice de concordance 2 a 2 (%) ---
n = len(recs)
mat = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        mat[i, j] = pair_concordance(recs[i], recs[j])[0]

fig, ax = plt.subplots(figsize=(7, 5.5))
im = ax.imshow(mat, cmap="Blues", vmin=80, vmax=100)
ax.set_xticks(range(n))
ax.set_yticks(range(n))
ax.set_xticklabels(recs, fontsize=10, fontweight="bold")
ax.set_yticklabels(recs, fontsize=10, fontweight="bold")
for i in range(n):
    for j in range(n):
        color = "white" if mat[i, j] > 92 else "black"
        ax.text(j, i, f"{mat[i, j]:.1f}%", ha="center", va="center", color=color, fontsize=10)
plt.colorbar(im, label="Taux de concordance (%)")
plt.title(f"Concordance 2 à 2 entre les 5 recommandations (n = {int(common.sum()):,} profils)".replace(",", " "))
plt.figtext(0.5, 0.005,
            "Concordance = un intervalle inclus dans l'autre. Profils à > 10 adénomes exclus (avis génétique sans intervalle pour BSG/SSG).",
            ha="center", fontsize=7)
plt.tight_layout(rect=(0, 0.02, 1, 1))
plt.savefig(os.path.join(results_dir, "fig1_matrice_accord_2a2.png"), dpi=300)
plt.close()

# --- GRAPHIQUE 2 : Ecart moyen selon le nombre d'adenomes et le contingent villeux (< 10 mm) ---
sub = df[(df["max_size_mm"] < 10) & (df["n_adenomas"] > 0)]
pivot = sub.pivot_table(index="n_adenomas", columns="has_villous", values="ecart_max_ans", aggfunc="mean")
ax = pivot.plot(kind="bar", figsize=(8, 5), color=["#4C72B0", "#DD8452"], edgecolor="black")
plt.title("Impact du nombre d'adénomes et du contingent villeux (adénomes < 10 mm)")
plt.ylabel("Écart maximal moyen entre recommandations (années)")
plt.xlabel("Nombre d'adénomes")
plt.xticks(rotation=0)
plt.legend(["Tubuleux pur", "Contingent villeux / tubulo-villeux"])
plt.grid(axis="y", linestyle="--", alpha=0.5)
plt.tight_layout()
plt.savefig(os.path.join(results_dir, "fig2_divergence_adenomes_villeux.png"), dpi=300)
plt.close()

# --- GRAPHIQUE 3 : Distribution des delais recommandes par societe savante ---
categories = ["<= 6 mois", "1 an", "3 ans", "3-5 / 5 ans", "5-10 / 10 ans"]


def bucket(val):
    if val <= 0.5: return "<= 6 mois"
    if val <= 1.0: return "1 an"
    if val <= 3.0: return "3 ans"
    if val <= 5.0: return "3-5 / 5 ans"
    return "5-10 / 10 ans"


dist_data = {}
for r in recs:
    s = df[r].dropna().apply(bucket).value_counts(normalize=True) * 100
    dist_data[r] = [s.get(c, 0.0) for c in categories]

dist_df = pd.DataFrame(dist_data, index=categories).T
dist_df.to_csv(os.path.join(results_dir, "distribution_delais_pourcent.csv"))

ax = dist_df.plot(kind="bar", stacked=True, figsize=(9, 5), colormap="viridis", edgecolor="black")
plt.title("Répartition des délais de 1er contrôle par recommandation (%)")
plt.ylabel("Pourcentage des profils simulés (%)")
plt.xticks(rotation=0, fontweight="bold")
plt.legend(title="Délai recommandé", bbox_to_anchor=(1.02, 1), loc="upper left")
plt.figtext(0.5, 0.005, "BSG et SSG : profils à > 10 adénomes exclus (avis génétique sans intervalle).",
            ha="center", fontsize=7)
plt.tight_layout(rect=(0, 0.02, 1, 1))
plt.savefig(os.path.join(results_dir, "fig3_repartition_delais.png"), dpi=300)
plt.close()

# --- TABLEAUX : sensibilite au codage et stratification ---
df["petit"] = df["max_size_mm"] < 10
df["fragmente"] = df["piecemeal"]
df["plus_de_10_adenomes"] = df["n_adenomas"] > 10

subsets = {
    "Tous les profils": df,
    "Polypes < 10 mm": df[df["petit"]],
    "Polypes >= 10 mm": df[~df["petit"]],
    "Non fragmentes": df[~df["fragmente"]],
    "Non fragmentes et <= 10 adenomes": df[(~df["fragmente"]) & (~df["plus_de_10_adenomes"])],
    "> 10 adenomes": df[df["plus_de_10_adenomes"]],
}
sens = pd.DataFrame([
    {
        "sous_ensemble": nom,
        "n_profils": len(s),
        "accord_inclusion_pct": round(s["accord_total"].mean() * 100, 1),
        "accord_milieux_pct (ancien codage)": round(s["accord_total_milieux"].mean() * 100, 1),
        "ecart_max_moyen_ans": round(s["ecart_max_ans"].mean(), 2),
    }
    for nom, s in subsets.items()
])
sens.to_csv(os.path.join(results_dir, "sensibilite_codage.csv"), index=False)

strates = (df.groupby(["petit", "fragmente", "plus_de_10_adenomes"])
             .agg(n_profils=("accord_total", "size"),
                  accord_pct=("accord_total", lambda x: round(x.mean() * 100, 1)),
                  ecart_max_moyen_ans=("ecart_max_ans", lambda x: round(x.mean(), 2)))
             .reset_index())
strates.to_csv(os.path.join(results_dir, "accord_par_strate.csv"), index=False)

# Facteurs de desaccord parmi les petits polypes (< 10 mm, <= 10 adenomes)
pp = df[df["petit"] & (~df["plus_de_10_adenomes"])]
facteurs = []
for nom, masque in {
    "Adenome villeux / tubulo-villeux": pp["has_villous"],
    "3-4 adenomes": pp["n_adenomas"].between(3, 4),
    "1-2 adenomes": pp["n_adenomas"].between(1, 2),
    "Polype(s) festonne(s) (SSP)": pp["n_ssp"] > 0,
    "TSA": pp["n_tsa"] > 0,
    "Polype hyperplasique": pp["n_hp"] > 0,
}.items():
    s = pp[masque]
    facteurs.append({"facteur": nom, "n_profils": len(s),
                     "desaccord_pct": round((1 - s["accord_total"].mean()) * 100, 1)})
pd.DataFrame(facteurs).to_csv(os.path.join(results_dir, "desaccord_petits_polypes.csv"), index=False)

print(sens.to_string(index=False))
print()
print(strates.to_string(index=False))
print("SUCCES : Les 3 graphiques (fig1, fig2, fig3) et les tableaux ont ete generes dans results/ !")
