# Preregistration — the re-run, 30 December 2026

The first version of this study rescored the wrong pose. `ligand()` was meant to
keep Vina's top-ranked pose and kept the ninth of nine instead; for 4RMH seed 1
that pose sits 10.6 Å from the crystal rather than 0.36 Å. Every number in the
withdrawn version describes poses the study never meant to select.

This file is written **before** the corrected run, so that being wrong costs
something.

## What changed

* `ligand()` now takes conformer 0 explicitly and asserts that the coordinates it
  kept are the ones Vina ranked first.
* All 35 poses were re-docked. The environment was rebuilt in the meantime and
  package versions have moved, so the poses are not bit-identical to the originals
  (4RMH's distances to the crystal are now 0.356 / 0.341 / 0.408 / 0.355 / 0.365 Å
  against 0.37 / 0.35 / 0.32 / 0.32 / 0.37 before). **This is a new run, not a
  corrected copy of the old numbers.**
* Nothing else changed: same force fields, same solvent model, same minimisation,
  same single-trajectory ΔG.

## What is now known that was not known before

The five 4RMH top poses are **0.06–0.13 Å apart** (median 0.12), measured directly
with a symmetry-aware RMSD. The withdrawn version asserted 0.06 Å from the spread
of their *distances to the crystal*, which does not constrain their distance to
each other at all. So the question the study wanted to ask — does this method give
the same answer to the same pose? — is only now actually being asked.

## Predictions

These are **the assistant's**, not Alper's. Alper has not seen any result from the
corrected run; if he records his own before the numbers land, they go in the
section below, and if he does not, this file says so rather than leaving a blank
that could later be mistaken for his.

1. **4RMH's five ΔG values will span less than 2 kcal/mol**, against 7.8 in the
   withdrawn run. The old spread was across poses ~7 Å apart; these are ~0.1 Å apart.
2. **4RMH will rank first on median ΔG**, and ahead of 5MAT by more than 2.66
   kcal/mol. Its pose improves from 10.6 Å to 0.36 Å; 5MAT's top pose is still
   9.67 Å from where the ligand truly binds, but it is the best pose in its own
   pocket, so it should not improve as much.
3. **Spearman ρ between median ΔG and pose RMSD will exceed +0.68.** Under the bug
   the ΔG and the tabulated RMSD described different molecules, so whatever
   correlation appeared was close to accidental.
4. **The "about ten times noisier than Vina" claim will not survive.** Per-receptor
   standard deviations should fall well below the 1.86–3.38 kcal/mol of the
   withdrawn run for the receptors whose five poses are genuinely close together.

## Falsification criterion

Unchanged from the withdrawn version, because the criterion itself was sound:

> **For the inversion to count as repaired, 4RMH must beat 5MAT by more than the
> spread of 4RMH's own five values.** A flip of the medians alone does not count.

If prediction 1 holds and prediction 2 holds, that criterion is met and the answer
to the study's question changes from *"partly, and not usefully"* to *"yes"*. That
would be a real result, and it would also mean the withdrawn version had the right
question and the wrong answer for eleven days.

## Alper's own predictions

*(To be written before looking at `results/mmgbsa.json`. If this section is still
empty when the results are reported, it stays empty — it will not be filled in
afterwards.)*
