"""MM-GBSA rescoring of the docked poses from the sirt-docking study.

The question
------------
In sirt-docking, Vina's score did not tell the correct receptor from the wrong
one: 5MAT, which places the ligand 9.67 A from the crystal pose, scores -12.45,
the best number in that whole study, while the correct receptor 4RMH scores
-12.19. If the trouble is the scoring function rather than the pose search, a
more physical energy function should reverse that.

MM-GBSA is the next rung up from a docking score and well short of free-energy
perturbation: molecular-mechanics interaction energy plus a generalised-Born
continuum solvation term, evaluated on a single minimised structure. It is the
middle tier of the standard hierarchy, and it costs minutes per complex rather
than days.

Protocol
--------
Single-trajectory MM-GBSA. For every complex the three energies (complex,
receptor, ligand) are taken from the SAME coordinates, so intramolecular terms
cancel and what remains is interaction plus desolvation.

  dG = E_complex - E_receptor - E_ligand

Protein: Amber ff14SB. Ligand: OpenFF 2.2.0 with NAGL partial charges.
Solvent: OBC2 implicit. No cutoff. No entropy term (see README).

Receptors are exactly the ones docking saw: protein chain only, superposed onto
4RMH, cofactors and waters removed (sirt-docking/prep_receptors.py).
"""
import os, sys, json, time
import numpy as np

SIRT = "/home/claude/sirt-docking"
sys.path.insert(0, SIRT)
WORK = os.path.join(SIRT, "work")
OUT = "results/mmgbsa.json"

import openmm as mm
from openmm import app, unit
from pdbfixer import PDBFixer
from openff.toolkit import Molecule
from openmmforcefields.generators import SMIRNOFFTemplateGenerator
from rdkit import Chem
from rdkit.Chem import AllChem

MIN_STEPS = int(os.environ.get("MIN_STEPS", 1500))
RESTRAINT = 5.0            # kcal/mol/A^2 on protein heavy atoms during minimisation
FREE_SHELL = 8.0           # A: protein atoms further than this from the ligand are frozen
KJ = unit.kilojoule_per_mole
KC = unit.kilocalorie_per_mole


def receptor(pid):
    """Protonate the docking receptor without rebuilding any missing loop."""
    fx = PDBFixer(filename=os.path.join(WORK, f"rec_{pid}.pdb"))
    fx.findMissingResidues(); fx.missingResidues = {}      # keep the chain as docked
    fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
    fx.findMissingAtoms(); fx.addMissingAtoms()
    fx.addMissingHydrogens(7.4)
    return fx.topology, fx.positions


def ligand(pid, seed):
    """Top-scored pose of this run, with hydrogens placed on it.

    Vina writes its modes in rank order, so conformer 0 is the top pose.

    The first version of this function tried to discard the other eight with

        while mol.GetNumConformers() > 1:
            mol.RemoveConformer(mol.GetConformers()[-1].GetId())

    which does NOT leave conformer 0: RDKit re-indexes the tuple as conformers
    are removed, so the loop deletes 0..7 and keeps the ninth-ranked pose. Every
    number in the withdrawn version of this study was computed that way - for
    4RMH seed 1, a pose 10.6 A from the crystal rather than 0.36 A. The assert
    below is here so the same thing cannot happen quietly again.
    """
    import docking as D
    poses = D.poses_from_pdbqt(os.path.join(WORK, f"dock_{pid}_s{seed}.pdbqt"))
    want = np.array(poses.GetConformer(0).GetPositions(), copy=True)

    mol = Chem.Mol(poses)
    for cid in [c.GetId() for c in mol.GetConformers()]:
        if cid != 0:
            mol.RemoveConformer(cid)
    assert mol.GetNumConformers() == 1, f"{pid} s{seed}: {mol.GetNumConformers()} conformers left"
    got = mol.GetConformers()[0].GetPositions()
    assert np.allclose(got, want, atol=1e-6), (
        f"{pid} s{seed}: kept a conformer that is not Vina's top pose "
        f"(max atom displacement {np.abs(got - want).max():.3f} A)")

    mol = Chem.AddHs(mol, addCoords=True)
    return mol


_CHARGES = None

def charged_template(rdlig):
    """SirReal2 is the ligand in every complex, so its NAGL charges are computed
    once and transplanted onto each new pose."""
    global _CHARGES
    off = Molecule.from_rdkit(rdlig, allow_undefined_stereo=True)
    if _CHARGES is None:
        off.assign_partial_charges("openff-gnn-am1bcc-0.1.0-rc.3.pt")
        _CHARGES = off.partial_charges
    else:
        off.partial_charges = _CHARGES
    return off


def energy(system, positions):
    ctx = mm.Context(system, mm.VerletIntegrator(1.0 * unit.femtosecond),
                     mm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(positions)
    e = ctx.getState(getEnergy=True).getPotentialEnergy()
    del ctx
    return e.value_in_unit(KC)


def one(pid, seed):
    t0 = time.time()
    rec_top, rec_pos = receptor(pid)
    rdlig = ligand(pid, seed)
    off = charged_template(rdlig)

    gen = SMIRNOFFTemplateGenerator(molecules=[off], forcefield="openff-2.2.0")
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
    ff.registerTemplateGenerator(gen.generator)

    lig_top = off.to_topology().to_openmm()
    lig_pos = off.conformers[0].to_openmm()

    model = app.Modeller(rec_top, rec_pos)
    n_rec = model.topology.getNumAtoms()
    model.add(lig_top, lig_pos)
    top, pos = model.topology, model.positions
    n_all = top.getNumAtoms()

    kw = dict(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    sys_cplx = ff.createSystem(top, **kw)
    top_masses = [sys_cplx.getParticleMass(i) for i in range(sys_cplx.getNumParticles())]

    # Relieve force-field strain without re-docking. Only the ligand and the
    # protein within FREE_SHELL of it may move; everything beyond is frozen, and
    # what can move is restrained. This is a rescoring of the pose docking found,
    # not a second search for a better one.
    xyz = np.asarray(pos.value_in_unit(unit.nanometer), dtype=float)
    lig_xyz = xyz[n_rec:]
    d = np.linalg.norm(xyz[:n_rec, None, :] - lig_xyz[None, :, :], axis=2).min(1)
    frozen = np.where(d > FREE_SHELL / 10.0)[0]
    for i in frozen:
        sys_cplx.setParticleMass(int(i), 0.0)

    rest = mm.CustomExternalForce("k*periodicdistance(x,y,z,x0,y0,z0)^2")
    rest.addGlobalParameter("k", RESTRAINT * unit.kilocalorie_per_mole / unit.angstrom**2)
    for p in ("x0", "y0", "z0"): rest.addPerParticleParameter(p)
    froz = set(int(i) for i in frozen)
    for a in top.atoms():
        if a.index not in froz and a.element is not None and a.element.symbol != "H":
            rest.addParticle(a.index, pos[a.index].value_in_unit(unit.nanometer))
    sys_cplx.addForce(rest)
    sim = app.Simulation(top, sys_cplx, mm.VerletIntegrator(1.0 * unit.femtosecond),
                         mm.Platform.getPlatformByName("CPU"))
    sim.context.setPositions(pos)
    sim.minimizeEnergy(maxIterations=MIN_STEPS)
    pos = sim.context.getState(getPositions=True).getPositions()
    del sim
    sys_cplx.removeForce(sys_cplx.getNumForces() - 1)      # drop the restraint
    for i in frozen:
        sys_cplx.setParticleMass(int(i), top_masses[int(i)])

    # three energies, one set of coordinates
    sub_rec = app.Modeller(top, pos); sub_lig = app.Modeller(top, pos)
    atoms = list(top.atoms())
    sub_rec.delete([a for a in atoms if a.index >= n_rec])
    sub_lig.delete([a for a in atoms if a.index < n_rec])
    e_c = energy(sys_cplx, pos)
    e_r = energy(ff.createSystem(sub_rec.topology, **kw), sub_rec.positions)
    e_l = energy(ff.createSystem(sub_lig.topology, **kw), sub_lig.positions)

    return {"pdb": pid, "seed": seed, "dG": e_c - e_r - e_l, "n_frozen": int(len(frozen)),
            "E_complex": e_c, "E_receptor": e_r, "E_ligand": e_l,
            "n_atoms": n_all, "seconds": round(time.time() - t0, 1)}


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    print(json.dumps(one(sys.argv[1], int(sys.argv[2])), indent=1))
