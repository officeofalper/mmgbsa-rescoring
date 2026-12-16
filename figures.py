"""Figure 1: what MM-GBSA rescoring changed, and what it did not."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = {"holo": "#0072B2", "apo": "#E69F00", "other": "#009E73",
     "ink": "#1d1422", "grey": "#8a8193", "warn": "#CC79A7"}
ORDER = ["4RMH", "4RMG", "9FDR", "5MAT", "3ZGV", "1J8F", "3ZGO"]
SEEDS = [1, 2, 3, 4, 5]

d = json.load(open("results/mmgbsa.json"))
ref = {r["pdb"]: r for r in json.load(
    open("/home/claude/sirt-docking/figures/v3_summary.json"))["rows"]}
vals = {p: np.array([d[f"{p}_s{s}"]["dG"] for s in SEEDS]) for p in ORDER}
med = np.array([np.median(vals[p]) for p in ORDER])
vina = np.array([ref[p]["score"] for p in ORDER])
rmsd = np.array([ref[p]["rmsd"] for p in ORDER])
right = rmsd < 2.0
col = [C["holo"] if r else C["warn"] for r in right]

fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.3))

# A — the ranking, before and after (ranks, because the two scales differ)
a = ax[0]
rv = np.argsort(np.argsort(vina)) + 1          # 1 = most negative Vina score
rm = np.argsort(np.argsort(med)) + 1           # 1 = most negative MM-GBSA dG
for i, p in enumerate(ORDER):
    lw = 2.6 if p in ("4RMH", "5MAT") else 0.9
    a.plot([0, 1], [rv[i], rm[i]], color=col[i] if lw > 1 else C["grey"],
           lw=lw, zorder=3 if lw > 1 else 1)
    a.scatter([0, 1], [rv[i], rm[i]], s=46, color=col[i], zorder=4)
    a.annotate(p, (-0.06, rv[i]), fontsize=8, va="center", ha="right", color=col[i])
    a.annotate(p, (1.06, rm[i]), fontsize=8, va="center", color=col[i])
a.set_xlim(-0.55, 1.55); a.set_xticks([0, 1])
a.set_xticklabels(["ranked by\nVina score", "ranked by\nMM-GBSA ΔG"])
a.set_ylim(7.6, 0.4); a.set_yticks(range(1, 8))
a.set_ylabel("rank (1 = best energy)")
a.set_title("A  4RMH overtakes 5MAT", fontsize=10, loc="left")

# B — seed spread: the flip is inside the noise
b = ax[1]
for i, p in enumerate(ORDER):
    b.scatter([i] * 5, vals[p], s=30, color=col[i], alpha=0.75, zorder=3)
    b.plot([i - 0.28, i + 0.28], [med[i]] * 2, color=col[i], lw=2.2, zorder=4)
b.set_xticks(range(7)); b.set_xticklabels(ORDER, fontsize=8)
b.set_ylabel("MM-GBSA ΔG (kcal/mol)")
b.axhspan(min(vals["5MAT"]), max(vals["4RMH"]), color=C["grey"], alpha=0.16, zorder=0)
b.set_title("B  Five poses per receptor; shaded = 4RMH/5MAT overlap", fontsize=10, loc="left")

# C — correlation with correctness
c = ax[2]
c.scatter(rmsd, med, s=52, color=col, zorder=3)
for i, p in enumerate(ORDER):
    c.annotate(p, (rmsd[i], med[i]), fontsize=8, xytext=(5, 4),
               textcoords="offset points", color=col[i])
c.axvline(2.0, color=C["ink"], lw=0.9, ls="--")
c.annotate("2 Å success threshold", (2.15, med.min()), fontsize=8, color=C["ink"])
c.set_xlabel("top-pose RMSD to the crystal pose (Å)")
c.set_ylabel("MM-GBSA ΔG (kcal/mol)")
c.set_title("C  ρ = +0.68 (p = 0.09); Vina managed +0.46", fontsize=10, loc="left")

fig.text(0.995, 0.985, "Standard rescoring of public structures: a methods exercise, not a new finding",
         ha="right", va="top", fontsize=7, color=C["grey"])
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig("figures/fig1_rescoring.png", dpi=150)
print("figures/fig1_rescoring.png", fig.get_size_inches() * 150)
