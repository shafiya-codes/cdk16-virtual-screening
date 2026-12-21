"""Re-analyse the tables reported in Sakina (2026), Clin. Mol. Biomed. 1(2):38-44.

Reads the CSVs in ../data (transcribed from the paper's Tables 1-3) and:
  1. recomputes the docking-score -> pKi transform and the implied heavy-atom count,
  2. flags how many of the 14 ADMET-filtered compounds exceed DILI 0.9,
  3. plots docking score vs ligand efficiency and the predicted DILI profile.

Run from the repo root:  python scripts/analyze_tables.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

R, T = 1.987e-3, 298.0                      # kcal/mol/K, K
LN10_RT = 2.303 * R * T                     # = 1.364 kcal/mol
SELECTED = {"ZINC04235972", "ZINC02160262"}  # compounds taken to MD


def load():
    dock = pd.read_csv(ROOT / "data/docking_top13.csv")
    admet = pd.read_csv(ROOT / "data/admet_14.csv")
    return dock, admet


def docking_summary(dock):
    dock = dock.copy()
    # pKi = |dG| / (2.303 R T): a monotonic rescaling of the docking score, not an affinity
    dock["pKi_from_score"] = (-dock["docking_score_kcal_mol"] / LN10_RT).round(2)
    # LE = |score| / heavy atoms  ->  heavy atoms = |score| / LE
    dock["implied_heavy_atoms"] = (
        -dock["docking_score_kcal_mol"] / dock["ligand_efficiency"]
    ).round(1)
    dock["selected_for_md"] = dock["compound_id"].isin(SELECTED)
    return dock


def admet_summary(admet):
    n_high = int((admet["dili"] > 0.9).sum())
    print(f"Compounds with predicted DILI > 0.9: {n_high} of {len(admet)}")
    print("Selected compounds' DILI:")
    print(admet[admet["compound_id"].isin(SELECTED)][["compound_id", "dili"]]
          .to_string(index=False))


def plot_docking(dock):
    fig, ax = plt.subplots(figsize=(6, 4.2))
    colors = ["#c0392b" if s else "#7f8c8d" for s in dock["selected_for_md"]]
    ax.scatter(dock["docking_score_kcal_mol"], dock["ligand_efficiency"],
               c=colors, s=55, edgecolor="black", linewidth=0.5)
    for _, r in dock[dock["selected_for_md"]].iterrows():
        ax.annotate(r["compound_id"], (r["docking_score_kcal_mol"], r["ligand_efficiency"]),
                    textcoords="offset points", xytext=(6, 6), fontsize=8)
    ax.set_xlabel("InstaDock score (kcal/mol)")
    ax.set_ylabel("Ligand efficiency (kcal/mol/heavy atom)")
    ax.set_title("Docking score vs ligand efficiency\n(red = taken to 100 ns MD)")
    ax.invert_xaxis()
    fig.tight_layout()
    fig.savefig(OUT / "docking_vs_le.png", dpi=200)
    plt.close(fig)


def plot_dili(admet):
    d = admet.sort_values("dili", ascending=False)
    colors = ["#c0392b" if c in SELECTED else "#7f8c8d" for c in d["compound_id"]]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.bar(d["compound_id"], d["dili"], color=colors, edgecolor="black", linewidth=0.5)
    ax.axhline(0.9, ls="--", c="black", lw=0.8)
    ax.set_ylabel("Predicted DILI probability (ADMETlab 3.0)")
    ax.set_ylim(0, 1.05)
    ax.set_title("Predicted DILI for the 14 retained compounds")
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "dili_14_compounds.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    dock, admet = load()
    dock = docking_summary(dock)
    dock.to_csv(OUT / "docking_summary.csv", index=False)
    print(dock.to_string(index=False))
    print()
    admet_summary(admet)
    plot_docking(dock)
    plot_dili(admet)
    print(f"\nWrote outputs to {OUT}")
