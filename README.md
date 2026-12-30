> ## ⚠ Withdrawn, 30 December 2026 — the results below are not valid
>
> `mmgbsa.py` rescored the wrong pose. `ligand()` was meant to keep Vina's
> top-ranked pose and discard the rest; the loop that removed the others left the
> **last** conformer instead — the ninth of nine. For 4RMH seed 1 that pose sits
> **10.6 Å** from the crystal, not 0.36 Å. Every number in Sections 4–6 was computed
> on a pose the study never meant to score, and the "pose RMSD" column of the results
> table belongs to a *different* pose than the ΔG beside it.
>
> This also dissolves the headline. The five 4RMH poses that "differ from one another
> by 0.06 Å" were the ninth-ranked poses, which are about **7 Å** apart. A 7.8 kcal/mol
> spread across poses that far apart is ordinary, and says nothing about the method's
> noise. The true pairwise separation of the **top** poses is 0.06–0.13 Å (median 0.12),
> measured directly — the stored results only ever held each pose's distance to the
> crystal, which does not pin down their distance to each other.
>
> What still stands: the question, and the sirt-docking result that motivates it
> (Section 1). The docking score really did put a 9.67 Å answer first.
>
> The study is being re-run with the correct poses. Because the environment was
> rebuilt in the meantime, package versions have moved and the regenerated poses are
> not bit-identical to the originals, so the re-run will be reported as a **new run**,
> not as corrected values of the old one.

# Does a better energy function fix what the docking score got wrong?

Standard MM-GBSA rescoring of public crystal structures. A methods exercise, not a
new scientific finding.

**Live page:** https://officeofalper.github.io/mmgbsa-rescoring/web/ — the ranking, the
seed scatter and the per-receptor numbers, with a control that lets you pick a single seed
and watch the ordering change. No installation needed.

## 1. The question this answers

The companion project [sirt-docking](https://github.com/officeofalper/sirt-docking)
ended on an uncomfortable result. Docking SirReal2 into seven SIRT2 structures, the
**best score in the whole study belonged to a wrong answer**: 5MAT placed the ligand
9.67 Å from the crystal pose and scored −12.45 kcal/mol, while the correct receptor
4RMH scored −12.19 and was right to 0.35 Å. In a real virtual screen the score is all
you have, so a score that cannot tell those apart is not a small problem. SirReal2 binds
by rearranging SIRT2's active site and opening a pocket that does not exist in the resting
enzyme (Rumpf et al., 2015), which is why the choice of receptor conformation decides so
much on this target.

Two things could be wrong. Either Vina's empirical scoring function is too crude — in
which case a more physical energy function should fix it — or the problem is deeper
than scoring, and no energy function evaluated on a rigid receptor can help.

MM-GBSA is the natural test, because it is the next rung up and still cheap: molecular
mechanics interaction energy plus generalised-Born continuum solvation, on a minimised
structure. It sits between a docking score and free-energy perturbation, and it is what
a working group would reach for before spending FEP time.

Predictions were written first, in [`PREREGISTRATION.md`](PREREGISTRATION.md).

## 2. What was done

Nothing was re-docked. The poses are exactly the ones sirt-docking produced: for each
of seven receptors, the top-scored pose from each of five seeds, 35 complexes in all.

| | |
|---|---|
| Protein | Amber ff14SB, protonated at pH 7.4 with PDBFixer, no loop rebuilding |
| Ligand | OpenFF 2.2.0, partial charges from NAGL (AM1-BCC quality, no QM needed) |
| Solvent | OBC2 implicit, no cutoff |
| Minimisation | restrained, 1500 steps; protein beyond 8 Å of the ligand frozen |
| Energies | single-trajectory: complex, receptor and ligand from the **same** coordinates |
| Entropy | none (see Section 5) |

Freezing the distant protein is what makes this affordable on two CPU cores, and it is
also the honest thing to do: this is a rescoring of the pose docking found, not a second
search for a better one. It changes nothing — the unfrozen full minimisation of 4RMH
seed 1 gives ΔG = −47.74 kcal/mol against −48.05 frozen. That control was run once by hand,
before `FREE_SHELL` was added to `mmgbsa.py`, and is not reproducible from the stored
results; set `FREE_SHELL` high enough to free the whole protein to repeat it.

Single-trajectory MM-GBSA leaves the strain of the frozen protein in both E(complex) and
E(receptor), where it cancels. That is why the absolute energies below are large and
positive while ΔG is not.

## 3. Result

![Rescoring](figures/fig1_rescoring.png)

| receptor | state | pose RMSD | Vina score | MM-GBSA ΔG (median) | range over 5 poses | sd |
|---|---|---|---|---|---|---|
| **4RMH** | holo, self | 0.35 Å | −12.19 | **−43.39** | −48.05 … −40.23 | 3.03 |
| **4RMG** | holo, other crystal | 0.90 Å | −10.91 | −36.68 | −37.28 … −29.65 | 3.23 |
| 9FDR | apo, open pocket | 3.48 Å | −10.50 | −39.22 | −40.34 … −32.28 | 3.38 |
| 5MAT | wrongly open | 9.67 Å | **−12.45** | −40.72 | −45.05 … −38.24 | 2.70 |
| 3ZGV | ADP-ribose | 9.68 Å | −10.12 | −31.61 | −32.87 … −25.93 | 3.38 |
| 1J8F | apo | 11.21 Å | −8.71 | −29.65 | −32.34 … −27.61 | 1.86 |
| 3ZGO | apo | 8.38 Å | −8.52 | −30.25 | −31.06 … −26.31 | 1.87 |

**The inversion flips, and the flip does not survive its own error bar.** 4RMH's median
ΔG is 2.66 kcal/mol better than 5MAT's, where Vina had it 0.26 kcal/mol worse. So the
ordering is now right. But 4RMH's five rescored poses differ from one another by only
0.06 Å (0.32–0.37 Å RMSD) and still scatter by **3 kcal/mol** — more than the gap the
method is being asked to resolve. 5MAT's best pose (−45.05) beats 4RMH's worst (−40.23),
the two distributions overlap, and a one-sided Mann–Whitney test on the two sets of five
gives p = 0.075 (two-sided, 0.15). The criterion written down in advance was that 4RMH
must beat 5MAT *by more than the seed spread*. It does not.

The 3 kcal/mol figure is 4RMH's alone, and that is deliberate: it is the only receptor
whose five poses are near-identical, so its scatter is the cleanest estimate of what this
method does to the *same* answer. Elsewhere the five poses are not interchangeable —
5MAT's span 1.0 Å, 3ZGV's 3.8 Å and 4RMG's 7.7 Å — so for those receptors the spread in
the table mixes method noise with real differences between poses.

**It still ranks a wrong receptor above a right one — with a caveat that weakens it.**
9FDR puts the ligand 3.48 Å out in every run and scores −39.22, ahead of 4RMG at −36.68.
But 4RMG is only mostly right: its five rescored poses are 0.74, 0.88, 0.90, 2.27 and
8.41 Å, so three of the five clear the 2 Å threshold, exactly the 60% Section 3.1 of
[sirt-docking](https://github.com/officeofalper/sirt-docking) reports. Its *best* ΔG
(−37.28) belongs to its *worst* pose (8.41 Å), and the median that appears in the table
comes from the 2.27 Å pose, which is itself a failure. So this comparison is between a
consistently-wrong receptor and an inconsistent one, not between wrong and right. Panel A
shows both swaps; this is the weaker of the two.

**The correlation with correctness improves but stays weak.** Spearman ρ between ΔG and
pose RMSD is +0.68 (p = 0.09) against Vina's +0.46 (p = 0.29), over seven structures.
Better, and not significant.

**MM-GBSA is about ten times noisier than the docking score.** Vina's five-seed standard
deviations across these seven receptors ran 0.01 to 0.47 kcal/mol. These run 1.86 to 3.38. Minimising
each pose separately turns sub-ångström differences into kilocalories.

### The predictions

| | prediction | outcome |
|---|---|---|
| 1 | the 5MAT inversion survives | **not falsified**, by the criterion set in advance — the medians flip, the distributions do not separate |
| 2 | ΔG will not separate right from wrong, \|ρ\| ≤ 0.5 | **not supported**: ρ = +0.68, but p = 0.09 at n = 7, and 9FDR still outranks 4RMG. Calling it wrong would be treating an n = 7 ρ as more than a direction |
| 3 | seed spread > 1 kcal/mol for at least half the receptors | **right**, for all seven |
| 4 | the two apo receptors give the least negative ΔG | **right**: 1J8F and 3ZGO are last |

## 4. What this says

Moving one rung up the hierarchy was not enough. The answer to "was the scoring function
the weak link?" is *partly, and not usefully*: the more physical function does put the
right receptor first, but by a margin smaller than its own noise, so nobody could have
acted on it. Getting a decision out of this comparison would need the expensive rung —
free-energy perturbation or an equivalent — not the middle one.

That is worth knowing in the negative, because MM-GBSA rescoring is routinely used as a
cheap filter after docking. On this target, on these structures, it would not have saved
anyone from 5MAT.

## 5. What this does not show

- **No entropy term.** Standard for MM-GBSA, and it means ΔG here is not a binding free
  energy and must not be compared to a measured one. Only the ranking is meant to carry
  information.
- **One minimised structure per pose, not an ensemble.** Proper MM-GBSA averages over an
  MD trajectory. The scatter in Section 3 is partly the price of that shortcut, and an
  ensemble would likely shrink it. What it would not change is that the receptors are
  still rigid crystal conformations.
- **The receptors are still rigid.** This study changes the energy function and nothing
  else. The finding that sirt-docking's failures are about protein conformation is
  untouched by it.
- **Seven structures, one ligand, one target.** Same limit as the parent project.
- **Implicit solvent has no explicit waters.** On the companion target HSP90 that mattered
  enormously ([hsp90-docking](https://github.com/officeofalper/hsp90-docking), Section 4.6).
  Whether OBC2 captures what those bridging waters do is not tested here.
- **ΔG magnitudes are not comparable across force fields.** −43 kcal/mol is a number from
  this protocol, not an affinity.

## 6. Files

| | |
|---|---|
| `mmgbsa.py` | one complex: build, minimise, three energies |
| `run_all.py` | the 35 complexes, resumable |
| `figures.py` | Figure 1 |
| `PREREGISTRATION.md` | predictions, written before the first result |
| `results/mmgbsa.json` | every energy, every seed |
| `make_web_data.py` | builds `web/data.js` from the results |
| `web/index.html` | the interactive page |

Poses and receptors come from [sirt-docking](https://github.com/officeofalper/sirt-docking);
that repository must sit beside this one for the scripts to run.

## 7. References

- Eberhardt, J., Santos-Martins, D., Tillack, A.F., Forli, S. (2021). AutoDock Vina 1.2.0. *J. Chem. Inf. Model.* 61, 3891–3898. [doi:10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203)
- Eastman, P., et al. (2017). OpenMM 7. *PLoS Comput. Biol.* 13, e1005659. [doi:10.1371/journal.pcbi.1005659](https://doi.org/10.1371/journal.pcbi.1005659)
- Onufriev, A., Bashford, D., Case, D.A. (2004). Exploring protein native states and large-scale conformational changes with a modified generalized Born model. *Proteins* 55, 383–394. [doi:10.1002/prot.20033](https://doi.org/10.1002/prot.20033)
- Maier, J.A., et al. (2015). ff14SB. *J. Chem. Theory Comput.* 11, 3696–3713. [doi:10.1021/acs.jctc.5b00255](https://doi.org/10.1021/acs.jctc.5b00255)
- Rumpf, T., et al. (2015). Selective Sirt2 inhibition by ligand-induced rearrangement of the active site. *Nat. Commun.* 6, 6263. [doi:10.1038/ncomms7263](https://doi.org/10.1038/ncomms7263)
