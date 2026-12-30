# Does a better energy function fix what the docking score got wrong?

Standard MM-GBSA rescoring of public crystal structures. A methods exercise, not a
new scientific finding.

**Live page:** https://officeofalper.github.io/mmgbsa-rescoring/web/ — the ranking, the
per-receptor numbers and a control that lets you pick a single seed and watch what does
and does not move. No installation needed.

> **This repository was wrong for eleven days.** The first version of it rescored the
> ninth-ranked pose instead of the top one and concluded that MM-GBSA does not repair the
> inversion. It does. Section 7 is the full account; the withdrawn numbers are kept in
> `results/mmgbsa_withdrawn.json` rather than deleted.

## 1. The question this answers

The companion project [sirt-docking](https://github.com/officeofalper/sirt-docking)
ended on an uncomfortable result. Docking SirReal2 into seven SIRT2 structures, the
**best score in the whole study belonged to a wrong answer**: 5MAT placed the ligand
9.69 Å from the crystal pose and scored −12.74 kcal/mol, while the correct receptor
4RMH scored −12.27 and was right to 0.36 Å. In a real virtual screen the score is all
you have, so a score that cannot tell those apart is not a small problem. SirReal2 binds
by rearranging SIRT2's active site and opening a pocket that does not exist in the resting
enzyme (Rumpf et al., 2015), which is why the choice of receptor conformation decides so
much on this target.

Two things could be wrong. Either Vina's empirical scoring function is too crude — in
which case a more physical energy function should fix it — or the problem is deeper
than scoring, and no energy function evaluated on a rigid receptor can help.

MM-GBSA is the natural test, because it is the next rung up and still cheap: molecular
mechanics interaction energy plus generalised-Born continuum solvation, on a minimised
structure. Genheden and Ryde (2015) place these methods between empirical scoring and
strict alchemical perturbation in both accuracy and cost — which is exactly what makes
the question practical, because that is the rung a working group reaches for before
spending FEP time.

Predictions and a falsification criterion were written before the run, in
[`PREREGISTRATION_rerun.md`](PREREGISTRATION_rerun.md).

## 2. What was done

All 35 poses were re-docked for this run: seven receptors, five Vina seeds each, the
top-scored pose of each run. The ligand, the box and the protocol are sirt-docking's.

| | |
|---|---|
| Protein | Amber ff14SB, protonated at pH 7.4 with PDBFixer, loops not rebuilt |
| Ligand | OpenFF 2.2.0, partial charges from NAGL (AM1-BCC quality, no QM) |
| Solvent | OBC2 implicit, no cutoff |
| Minimisation | restrained, 1500 steps; protein beyond 8 Å of the ligand frozen |
| Energies | single-trajectory: complex, receptor and ligand from the **same** coordinates |
| Entropy | none (see Section 6) |

Freezing the distant protein is what makes this run on two CPU cores, and it is also the
honest choice: this is a rescoring of the pose docking found, not a second search for a
better one.

It is not free, though. An unfrozen full minimisation of 4RMH seed 1 gives −59.51 against
the frozen −58.75, a difference of 0.76 kcal/mol — about the size of the whole seed-to-seed
spread for that receptor. So freezing costs roughly one seed's worth of uncertainty. It is
well inside the 9.59 kcal/mol gap the study turns on, but it would matter for a comparison
of that size, and anyone reusing this protocol should know it. The control is in
`results/freeze_control.json`; it took 453 s against 155 s frozen.

## 3. Result: the inversion is repaired

| receptor | what it is | pose RMSD, five seeds | Vina | median ΔG | five ΔG | sd |
|---|---|---|---|---|---|---|
| **4RMH** | holo, SirReal2's own crystal | 0.36 0.34 0.41 0.36 0.37 | -12.27 | **-59.50** | -59.60 … -58.75 | 0.36 |
| 4RMG | holo, solved with a SirReal analogue | 9.17 0.57 0.79 0.69 0.79 | -11.38 | -56.75 | -57.41 … -43.81 | 5.77 |
| 9FDR | apo, pocket reported open | 3.50 3.48 3.45 3.45 3.48 | -10.53 | -48.89 | -49.36 … -48.31 | 0.41 |
| **5MAT** | pocket opened by a different inhibitor | 9.69 9.68 8.71 8.72 9.71 | -12.74 | **-49.91** | -50.09 … -49.35 | 0.31 |
| 3ZGV | ADP-ribose bound | 9.69 9.50 5.43 9.66 9.68 | -10.46 | -31.88 | -37.70 … -28.32 | 3.94 |
| 1J8F | apo, pocket closed | 11.18 11.18 11.17 11.59 11.57 | -8.64 | -34.43 | -34.72 … -28.94 | 3.05 |
| 3ZGO | apo, pocket closed | 8.35 8.39 8.43 10.94 10.93 | -8.71 | -32.20 | -32.82 … -30.34 | 1.08 |

4RMH now leads 5MAT by **9.59 kcal/mol** on the median. The two sets of five do not
overlap at all: 5MAT's best value (−50.09) is 8.66 kcal/mol short of 4RMH's worst
(−58.75). A one-sided Mann–Whitney test over the two sets of five gives p = 0.004.

The preregistered criterion was:

> For the inversion to count as repaired, 4RMH must beat 5MAT by more than the spread of
> 4RMH's own five values.

4RMH's own spread is **0.85 kcal/mol**. The gap is 9.59. The criterion is met with room
to spare, which is not a sentence the withdrawn version of this repository could write.

The second inversion is gone too. 4RMG — mostly correct, median pose 0.79 Å — now sits
above 9FDR, which is 3.5 Å wrong in every run.

### The method is quiet when the pose is quiet

This is the part the withdrawn version got backwards. Where the five poses of a receptor
are genuinely the same answer, the five energies are too:

| | pose spread | ΔG sd |
|---|---|---|
| 9FDR | 0.06 Å | 0.41 |
| 4RMH | 0.07 Å | 0.36 |
| 5MAT | 1.00 Å | 0.31 |
| 4RMG | 8.60 Å | 5.77 |

Vina's own seed-to-seed standard deviations on these receptors run 0.02–0.51 kcal/mol, so
on a fixed pose MM-GBSA is in the same band, not an order of magnitude worse. Across all
seven receptors the spread in energy tracks the spread in pose, ρ = +0.68.

1J8F makes the point in miniature. Its five poses fall into two groups, three at 11.17–11.18 Å
and two at 11.57–11.59 Å, and its five energies split the same way: −34.72, −34.58, −34.43
against −29.09, −28.94. The method is not adding noise; it is reporting a real difference.

### What is still not established

Ranking by ΔG is not the same as ranking by correctness. Spearman ρ between median ΔG and
median pose RMSD is **+0.61 (p = 0.15)** over seven structures — better than Vina's +0.43
(p = 0.34), and not significant either way. The ordering is not monotonic in RMSD: 3ZGO is
8.4 Å wrong and scores −32.20, while 5MAT is 9.7 Å wrong and scores −49.91.

The reading that fits is that ΔG measures how well the pocket holds the ligand, not how
close the pose is to the crystal. 5MAT's induced pocket really does bind SirReal2 well.
4RMH simply binds it better — and that, on this target, is enough.

### The predictions

Four were written down in advance, by the assistant and not by me; the file says so, and
the section left for my own predictions is still empty because I did not fill it before
the numbers landed.

| | prediction | outcome |
|---|---|---|
| 1 | 4RMH's five ΔG span under 2 kcal/mol | **right** — 0.85 |
| 2 | 4RMH first, ahead of 5MAT by more than 2.66 | **right** — first, by 9.59 |
| 3 | ρ(ΔG, pose RMSD) exceeds +0.68 | **wrong** — it fell, to +0.61 |
| 4 | the "ten times noisier than Vina" claim does not survive | **right**, with a caveat: it dies on fixed poses, where sd is 0.31–0.41, but large sd values remain where the poses genuinely differ |

Prediction 3 was wrong for an interesting reason. The expectation was that pairing each ΔG
with the RMSD of the pose it was actually computed on would tighten the correlation. It did
not, because what ΔG tracks is pocket quality rather than pose accuracy, and the two come
apart at 5MAT.

## 4. What this says

**The scoring function was the weak link, at least here.** A more physical energy function,
on the same rigid receptors and the same poses, puts the right structure first by a margin
nobody would hesitate over. For this target, MM-GBSA rescoring after docking would have
caught the error that the docking score made.

That is worth stating plainly because the withdrawn version of this repository said the
opposite, and because the negative claim is the one that circulates: MM-GBSA rescoring is
often described as too noisy to settle cases like this. On a fixed pose it is not.

What it does not license is the general claim. Seven structures, one ligand, one target,
and a correlation with pose accuracy that is still not significant.

## 5. Files

| file | |
|---|---|
| `mmgbsa.py` | one complex: build, minimise, three energies |
| `run_all.py` | all 35, resumable |
| `figures.py` | Figure 1 |
| `make_web_data.py` | builds `web/data.js` from the results |
| `web/index.html` | the interactive page |
| `PREREGISTRATION_rerun.md` | predictions and criterion, written before this run |
| `PREREGISTRATION.md` | the withdrawn run's version, kept |
| `results/mmgbsa.json` | every energy, every seed |
| `results/redock_poses.json` | the poses this run used, with scores and RMSDs |
| `results/mmgbsa_withdrawn.json` | the withdrawn values, kept rather than deleted |
| `results/freeze_control.json` | the frozen/unfrozen check on 4RMH seed 1 |

```
pip install -r requirements.txt
python run_all.py          # ~150 s per complex on two cores, resumable
python figures.py
python make_web_data.py
```

sirt-docking must sit beside this repository: the receptors and the docking code come
from there.

## 6. What this does not show

**No entropy term.** Standard for MM-GBSA, but it means ΔG here is not a binding free
energy and cannot be compared with a measured affinity. Only the ranking carries
information.

**One minimised structure per pose, not an ensemble.** Proper MM-GBSA averages over an MD
trajectory (Genheden & Ryde, 2015). The seed-to-seed agreement reported above suggests the
shortcut is not costing much on fixed poses, but it has not been tested against an ensemble.

**The receptors are still rigid.** This run changes the energy function only. It says
nothing about sirt-docking's finding that the failures are about protein conformation.

**Seven structures, one ligand, one target.**

**No explicit water.** On the sister target HSP90 this mattered enormously
([hsp90-docking](https://github.com/officeofalper/hsp90-docking), 4.6). Whether OBC2
captures what those bridging waters do was not tested here.

**ΔG magnitudes are not comparable across force fields.** −59 kcal/mol is a number this
protocol produces, not an affinity.

## 7. The correction

The first version of this study, published 19 December 2026 and withdrawn on 30 December,
rescored the wrong pose.

`ligand()` was meant to keep Vina's top-ranked pose and discard the other eight. It did
this:

```python
while mol.GetNumConformers() > 1:
    mol.RemoveConformer(mol.GetConformers()[-1].GetId())
```

RDKit re-indexes the conformer tuple as conformers are removed, so the loop deletes
conformers 0 through 7 and leaves the **ninth** — Vina's worst mode. For 4RMH seed 1 that
pose sits 10.6 Å from the crystal rather than 0.36 Å. Every energy in the first version was
computed on a pose the study never meant to select, and the results table paired those
energies with the RMSD of a different pose.

The headline went with it. The first version reported five 4RMH poses "differing from one
another by 0.06 Å" that scattered by 7.8 kcal/mol, and concluded that the repair was lost
inside the method's own noise. Those were the ninth-ranked poses, which are about 7 Å
apart. A 7.8 kcal/mol spread across poses that far apart is ordinary.

The 0.06 Å figure was itself unfounded: the stored results held only each pose's distance
to the crystal, and two poses 0.37 and 0.32 Å from a common reference can be anywhere from
0.05 to 0.69 Å from each other. Measuring the real pairwise separation — 0.06 to 0.13 Å for
the top poses — is what exposed the selection bug, and that measurement was prompted by a
question from a reader on LinkedIn asking whether the scatter came from minimisation or
from the solvation term. Neither.

`ligand()` now takes conformer 0 explicitly and asserts that the coordinates it kept are
the ones Vina ranked first.

Because the environment was rebuilt between the two runs, package versions moved and the
re-docked poses are not bit-identical to the originals — 4RMH's distances to the crystal
are 0.36 / 0.34 / 0.41 / 0.36 / 0.37 Å here against 0.37 / 0.35 / 0.32 / 0.32 / 0.37 Å
before. This is therefore reported as a **new run**, not as corrected values of the old
one.

## 7. References

- Eberhardt, J., Santos-Martins, D., Tillack, A.F., Forli, S. (2021). AutoDock Vina 1.2.0. *J. Chem. Inf. Model.* 61, 3891–3898. [doi:10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203)
- Eastman, P., et al. (2017). OpenMM 7. *PLoS Comput. Biol.* 13, e1005659. [doi:10.1371/journal.pcbi.1005659](https://doi.org/10.1371/journal.pcbi.1005659)
- Onufriev, A., Bashford, D., Case, D.A. (2004). Exploring protein native states and large-scale conformational changes with a modified generalized Born model. *Proteins* 55, 383–394. [doi:10.1002/prot.20033](https://doi.org/10.1002/prot.20033)
- Maier, J.A., et al. (2015). ff14SB. *J. Chem. Theory Comput.* 11, 3696–3713. [doi:10.1021/acs.jctc.5b00255](https://doi.org/10.1021/acs.jctc.5b00255)
- Rumpf, T., et al. (2015). Selective Sirt2 inhibition by ligand-induced rearrangement of the active site. *Nat. Commun.* 6, 6263. [doi:10.1038/ncomms7263](https://doi.org/10.1038/ncomms7263)
