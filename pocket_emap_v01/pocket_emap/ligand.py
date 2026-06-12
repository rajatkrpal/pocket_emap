from __future__ import annotations

import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import List, Tuple

import numpy as np

from .models import AtomRecord

try:
    from rdkit import Chem, RDConfig
    from rdkit.Chem import AllChem, ChemicalFeatures
    from rdkit.Chem import rdPartialCharges
except ImportError as exc:
    raise ImportError(
        "RDKit is required for ligand handling. Install with: mamba install -c conda-forge rdkit"
    ) from exc


def read_ligand_sdf(path: str | Path, add_hs: bool = True):
    path = Path(path)
    suppl = Chem.SDMolSupplier(str(path), removeHs=False)
    mol = suppl[0] if suppl and len(suppl) else None
    if mol is None:
        raise ValueError(f"Could not read ligand SDF: {path}")

    if mol.GetNumConformers() == 0:
        raise ValueError("Ligand SDF must contain 3D coordinates for v0.1.")

    if add_hs:
        mol = Chem.AddHs(mol, addCoords=True)
    return mol


def write_ligand_sdf(mol, out_path: str | Path):
    writer = Chem.SDWriter(str(out_path))
    writer.write(mol)
    writer.close()


def ligand_atoms_gasteiger(mol) -> List[AtomRecord]:
    rdPartialCharges.ComputeGasteigerCharges(mol, nIter=12, throwOnParamFailure=False)
    conf = mol.GetConformer()

    atoms = []
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        pos = conf.GetAtomPosition(idx)
        raw = atom.GetProp("_GasteigerCharge") if atom.HasProp("_GasteigerCharge") else "0.0"
        try:
            charge = float(raw)
            if math.isnan(charge) or math.isinf(charge):
                charge = 0.0
        except Exception:
            charge = 0.0

        atoms.append(
            AtomRecord(
                index=idx,
                name=f"L{idx}",
                element=atom.GetSymbol(),
                xyz=np.array([pos.x, pos.y, pos.z], dtype=float),
                charge=charge,
                residue_name="LIG",
                residue_id="1",
                chain_id="L",
                source="ligand",
                metadata={"formal_charge": atom.GetFormalCharge()},
            )
        )
    return atoms


def run_ambertools_am1bcc(
    ligand_sdf: str | Path,
    outdir: str | Path,
    net_charge: int | None = None,
    antechamber_exe: str = "antechamber",
) -> Path:
    """
    Generate GAFF2 atom types and AM1-BCC charges with AmberTools antechamber.

    This requires AmberTools installed and `antechamber` available on PATH.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ligand_sdf = Path(ligand_sdf)
    out_mol2 = outdir / "ligand_am1bcc_gaff2.mol2"

    if shutil.which(antechamber_exe) is None:
        raise RuntimeError(
            "AmberTools antechamber not found on PATH. "
            "Install with: mamba install -c conda-forge ambertools"
        )

    cmd = [
        antechamber_exe,
        "-i", str(ligand_sdf),
        "-fi", "sdf",
        "-o", str(out_mol2),
        "-fo", "mol2",
        "-c", "bcc",
        "-at", "gaff2",
        "-s", "2",
    ]
    if net_charge is not None:
        cmd.extend(["-nc", str(net_charge)])

    completed = subprocess.run(
        cmd,
        cwd=str(outdir),
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            "antechamber failed.\n"
            f"Command: {' '.join(cmd)}\n"
            f"STDOUT:\n{completed.stdout}\n"
            f"STDERR:\n{completed.stderr}\n"
        )
    return out_mol2


def parse_mol2_atoms(mol2_path: str | Path) -> List[AtomRecord]:
    """
    Minimal Tripos MOL2 atom parser.
    Expected ATOM columns:
    atom_id atom_name x y z atom_type subst_id subst_name charge
    """
    atoms: List[AtomRecord] = []
    in_atoms = False
    with open(mol2_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("@<TRIPOS>ATOM"):
                in_atoms = True
                continue
            if line.startswith("@<TRIPOS>") and in_atoms:
                break
            if not in_atoms or not line.strip():
                continue

            parts = line.split()
            if len(parts) < 9:
                continue

            atom_id = int(parts[0]) - 1
            name = parts[1]
            x, y, z = map(float, parts[2:5])
            atom_type = parts[5]
            charge = float(parts[8])
            element = "".join([c for c in name if c.isalpha()])[:2].title()
            if atom_type:
                element = atom_type.split(".")[0].title()
                if len(element) > 1 and element[1].islower() is False:
                    element = element[0]

            atoms.append(
                AtomRecord(
                    index=atom_id,
                    name=name,
                    element=element,
                    xyz=np.array([x, y, z], dtype=float),
                    charge=charge,
                    residue_name="LIG",
                    residue_id="1",
                    chain_id="L",
                    source="ligand",
                    metadata={"gaff2_atom_type": atom_type},
                )
            )
    if not atoms:
        raise ValueError(f"No atoms parsed from MOL2 file: {mol2_path}")
    return atoms


def ligand_atoms_ambertools_am1bcc(
    ligand_sdf: str | Path,
    outdir: str | Path,
    net_charge: int | None = None,
) -> Tuple[List[AtomRecord], Path]:
    mol2_path = run_ambertools_am1bcc(ligand_sdf, outdir, net_charge=net_charge)
    atoms = parse_mol2_atoms(mol2_path)
    return atoms, mol2_path


def detect_ligand_features(mol) -> dict:
    """
    RDKit feature families:
    Donor, Acceptor, Aromatic, Hydrophobe, PosIonizable, NegIonizable, etc.
    """
    fdef = os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef")
    factory = ChemicalFeatures.BuildFeatureFactory(fdef)

    atom_features = {a.GetIdx(): set() for a in mol.GetAtoms()}

    for feat in factory.GetFeaturesForMol(mol):
        family = feat.GetFamily()
        for atom_id in feat.GetAtomIds():
            if family == "Donor":
                atom_features[atom_id].add("HBD")
            elif family == "Acceptor":
                atom_features[atom_id].add("HBA")
            elif family == "Hydrophobe":
                atom_features[atom_id].add("HYDROPHOBE")
            elif family == "Aromatic":
                atom_features[atom_id].add("AROMATIC")
            elif family == "PosIonizable":
                atom_features[atom_id].add("CATIONIC_OR_POS_IONIZABLE")
            elif family == "NegIonizable":
                atom_features[atom_id].add("ANIONIC_OR_NEG_IONIZABLE")
            else:
                atom_features[atom_id].add(family.upper())

    # Hydrophobic fallback for carbons/halogens/sulfur that RDKit may not mark.
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        sym = atom.GetSymbol()
        if sym in {"C", "S", "F", "Cl", "Br", "I"}:
            atom_features[idx].add("HYDROPHOBE_CANDIDATE")
        if atom.GetIsAromatic():
            atom_features[idx].add("AROMATIC")

    return {idx: sorted(list(vals)) for idx, vals in atom_features.items() if vals}


def attach_ligand_features(atoms: List[AtomRecord], feature_map: dict) -> None:
    for atom in atoms:
        atom.features = feature_map.get(atom.index, [])
