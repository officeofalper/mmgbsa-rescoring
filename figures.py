"""Figure 1: what MM-GBSA rescoring changed, and what it did not.

Rewritten for the corrected run (30 December 2026). The withdrawn version of
this study rescored the ninth-ranked pose, which made the method look ten times
noisier than it is; panel C now asks the question that mistake obscured, namely
whether the spread in energy tracks the spread in pose.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

C = {"holo": "#0072B2", "apo": "#E69F00", "other": "#009E73",
     "ink": "#1d1422", "grey": "#8a8193", "warn": "#CC79A7"}
ORDER = ["4RMH", "4RMG", "9FDR", "5MAT", "3ZGV", "1J8F", "3ZGO"]
SEEDS = [1, 2, 3, 4, 5]

d = json.load(open("results/mmgbsa.json"))
dock = json.load(open("results/redock_poses.json"))
vals = {p: np.array([d[f"{p}_s{s}"]["dG"] for s in SEEDS]) for p in ORDER}
poses = {p: np.array([dock[f"{p}_s{s}"]["rmsd"] for s in SEEDS]) for p in ORDER}
vina = np.array([min(dock[f"{p}_s{s}"]["score"] for s in SEEDS) for p in ORDER])
med = np.array([np.median(vals[p]) for p in ORDER])
rmed = np.array([np.median(poses[p]) for p in ORDER])
right = rmed < 2.0
col = [C["holo"] if r else C["warn"] for r in right]

fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.3))

# A - the ranking, before and after (ranks, because the two scales differ)
a = ax[0]
rv = np.argsort(np.argsort(vina)) + 1
rm = np.argsort(np.argsort(med)) + 1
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

# B - the five poses per receptor; the gap that matters is now clean
b = ax[1]
for i, p in enumerate(ORDER):
    b.scatter(np.full(5, i), vals[p], s=34, color=col[i], alpha=.85, zorder=3)
    b.plot([i - .26, i + .26], [np.median(vals[p])] * 2, color=col[i], lw=2.4, zorder=4)
# The claim is about these two receptors only - 4RMG sits between them in
# energy, so a shaded band across the panel would say more than is true.
worst4, best5 = max(vals["4RMH"]), min(vals["5MAT"])
for y, lab in ((worst4, "4RMH worst"), (best5, "5MAT best")):
    b.plot([-0.45, 6.45], [y] * 2, color=C["grey"], lw=.8, ls=(0, (4, 3)), zorder=1)
b.annotate("", xy=(6.3, worst4), xytext=(6.3, best5),
           arrowprops=dict(arrowstyle="<->", color=C["ink"], lw=1.1))
b.annotate(f"{best5 - worst4:.1f} kcal/mol\nbetween the two sets",
           (6.15, (worst4 + best5) / 2), fontsize=8, color=C["ink"],
           ha="right", va="center")
b.set_xticks(range(7)); b.set_xticklabels(ORDER, fontsize=8)
b.set_ylabel("ΔG (kcal/mol)")
b.set_title("B  no overlap between 4RMH and 5MAT", fontsize=10, loc="left")

# C - does the energy spread track the pose spread?
c = ax[2]
ps = np.array([poses[p].max() - poses[p].min() for p in ORDER])
gs = np.array([vals[p].max() - vals[p].min() for p in ORDER])
c.scatter(ps, gs, s=60, color=col, zorder=3)
for i, p in enumerate(ORDER):
    c.annotate(p, (ps[i], gs[i]), fontsize=8, xytext=(6, 3),
               textcoords="offset points", color=col[i])
rho, pv = spearmanr(ps, gs)
c.set_xlabel("spread of the five poses (Å)")
c.set_ylabel("spread of the five ΔG (kcal/mol)")
c.set_title(f"C  energy scatter follows pose scatter (ρ = {rho:+.2f})",
            fontsize=10, loc="left")

for x in ax:
    x.spines[["top", "right"]].set_visible(False)
    x.tick_params(labelsize=8)
fig.tight_layout()
fig.savefig("figures/fig1_rescoring.png", dpi=150)
print("figures/fig1_rescoring.png written")
print(f"panel C: rho = {rho:+.3f}, p = {pv:.3f}")
print(f"panel B: 4RMH worst {worst4:.2f}, 5MAT best {best5:.2f}, corridor {best5-worst4:.2f}")
