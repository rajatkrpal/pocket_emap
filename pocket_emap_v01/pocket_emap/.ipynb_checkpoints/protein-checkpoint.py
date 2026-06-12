from __future__ import annotations

from pathlib import Path
from typing import List

import numpy as np

from .models import AtomRecord

try:
    import openmm
    from openmm import unit
    from openmm.app import PDBFile, Modeller, ForceField, NoCutoff
except ImportError as exc:
    raise ImportError(
        "OpenMM is required for AMBER14SB protein charges. "
        "Install with: mamba install -c conda-forge openmm"
    ) from exc


WATER_NAMES = {"HOH", "WAT", "SOL", "TIP3", "TIP3P"}


def assign_protein_charges_amber14sb(
    protein_pdb: str | Path,
    out_pdb: str | Path,
    ph: float = 7.4,
    keep_waters: bool = False,
) -> List[AtomRecord]:
    """
    Prepare a standard-protein PDB with OpenMM, add hydrogens, assign AMBER14 charges,
    and extract charges from the NonbondedForce.

    Limitations:
    - Standard amino acids only.
    - Nonstandard residues, cofactors, metals, covalent ligands need custom templates.
    """
    protein_pdb = Path(protein_pdb)
    out_pdb = Path(out_pdb)

    pdb = PDBFile(str(protein_pdb))
    ff = ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    modeller = Modeller(pdb.topology, pdb.positions)

    if not keep_waters:
        to_delete = []
        for res in modeller.topology.residues():
            if res.name.upper() in WATER_NAMES:
                to_delete.extend(list(res.atoms()))
        if to_delete:
            modeller.delete(to_delete)

    # Adds hydrogens using force-field templates. This is also where many template
    # matching failures surface.
    modeller.addHydrogens(ff, pH=ph)

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=NoCutoff,
        constraints=None,
        rigidWater=False,
    )

    nonbonded = None
    for force in system.getForces():
        if isinstance(force, openmm.NonbondedForce):
            nonbonded = force
            break

    if nonbonded is None:
        raise RuntimeError("Could not find OpenMM NonbondedForce in generated System.")

    # Write prepared protein for visualization.
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    with open(out_pdb, "w", encoding="utf-8") as f:
        PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)

    positions_ang = modeller.positions.value_in_unit(unit.angstrom)

    atoms: List[AtomRecord] = []
    for idx, atom in enumerate(modeller.topology.atoms()):
        charge, sigma, epsilon = nonbonded.getParticleParameters(idx)
        res = atom.residue
        pos = positions_ang[idx]
        element = atom.element.symbol if atom.element is not None else atom.name[0]

        atoms.append(
            AtomRecord(
                index=idx,
                name=atom.name,
                element=element,
                xyz=np.array([pos.x, pos.y, pos.z], dtype=float),
                charge=charge.value_in_unit(unit.elementary_charge),
                residue_name=res.name,
                residue_id=str(res.id),
                chain_id=res.chain.id,
                source="protein",
                metadata={
                    "openmm_atom_index": idx,
                    "sigma_nm": sigma.value_in_unit(unit.nanometer),
                    "epsilon_kj_mol": epsilon.value_in_unit(unit.kilojoule_per_mole),
                },
            )
        )
    return atoms
