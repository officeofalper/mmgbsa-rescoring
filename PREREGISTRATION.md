# Predictions, written before the first result

The point of writing these down is that a prediction recorded afterwards is not
a prediction. In the companion project ([hsp90-docking](https://github.com/officeofalper/hsp90-docking))
three of four preregistered predictions turned out wrong, and knowing that in
advance is what made the result worth reporting.

## The question

In [sirt-docking](https://github.com/officeofalper/sirt-docking), Vina's score
could not tell a correct receptor from a wrong one. 5MAT puts the ligand 9.67 Å
from the crystal pose and scores **−12.45 kcal/mol**, the best number anywhere in
that study; the correct receptor 4RMH scores **−12.19** and is right to 0.35 Å.
That is the single most dangerous finding there, because in a real virtual screen
the score is all you have.

Is the scoring function the problem, or is it deeper than that? MM-GBSA is the
next rung up: molecular mechanics plus continuum solvation, on a minimised
structure, no entropy term. If the trouble is specifically that Vina's empirical
function is too crude, a more physical function should reverse the inversion.

## Predictions

**1. The 5MAT inversion will survive.** MM-GBSA will still rank 5MAT at or above
4RMH. Reason: MM-GBSA rewards buried non-polar contact much as Vina does, and
with no entropy term it has no way to charge for the rigidity a large buried
ligand loses. 5MAT's pocket is wrongly open, not empty, so the wrong pose is a
well-packed one.

**2. MM-GBSA will not separate right from wrong poses.** Spearman ρ between ΔG
and pose RMSD will be weak, |ρ| ≤ 0.5, no better than Vina's score manages.

**3. The seed-to-seed spread will be much wider than Vina's.** Vina's scores
varied by 0.02 to 0.47 kcal/mol across five seeds. MM-GBSA ΔG will vary by more
than 1 kcal/mol for at least half the receptors, because minimisation amplifies
small differences between poses.

**4. The two apo receptors will give the least negative ΔG.** 1J8F and 3ZGO have
shut pockets, so docking put the ligand on the surface, and a surface pose buries
less of it.

## What would count as the prediction being wrong

Prediction 1 fails if 4RMH's ΔG is more negative than 5MAT's by more than the
seed spread of either. That is the outcome that would say the scoring function
was the weak link all along.

## Alper's own predictions

*(Write yours here before looking at results/mmgbsa.json. Mine are above and are
not evidence of anything — they are on record so that being wrong costs
something.)*
