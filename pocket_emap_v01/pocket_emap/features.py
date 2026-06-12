from __future__ import annotations

from typing import Sequence, List, Dict, Any
import numpy as np

from .models import AtomRecord, FeatureRecord, ContactRecord


# Atom-name rules for standard amino acids.
# Protein feature means what the receptor atom/group is.
# receptor_demand means what ligand group would complement it.
PROTEIN_HBA = {
    ("ASP", "OD1"), ("ASP", "OD2"),
    ("GLU", "OE1"), ("GLU", "OE2"),
    ("ASN", "OD1"),
    ("GLN", "OE1"),
    ("SER", "OG"),
    ("THR", "OG1"),
    ("TYR", "OH"),
    ("CYS", "SG"),
    ("HIS", "ND1"), ("HIS", "NE2"),
    ("HID", "NE2"),
    ("HIE", "ND1"),
}
PROTEIN_HBD = {
    ("LYS", "NZ"),
    ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE"),
    ("ASN", "ND2"),
    ("GLN", "NE2"),
    ("SER", "OG"),
    ("THR", "OG1"),
    ("TYR", "OH"),
    ("TRP", "NE1"),
    ("HIS", "ND1"), ("HIS", "NE2"),
    ("HID", "ND1"),
    ("HIE", "NE2"),
    ("HIP", "ND1"), ("HIP", "NE2"),
    ("CYS", "SG"),
}
PROTEIN_POSITIVE = {
    ("LYS", "NZ"),
    ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE"),
    ("HIP", "ND1"), ("HIP", "NE2"),
}
PROTEIN_NEGATIVE = {
    ("ASP", "OD1"), ("ASP", "OD2"),
    ("GLU", "OE1"), ("GLU", "OE2"),
}

HYDROPHOBIC_RESIDUES = {
    "ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR", "CYS"
}

BACKBONE_HBA = {"O", "OXT"}
BACKBONE_HBD = {"N"}  # only meaningful if N-H is present/protonated


def _feature_record(atom: AtomRecord, feature: str, demand: str, note: str = "") -> FeatureRecord:
    return FeatureRecord(
        source="protein",
        feature=feature,
        receptor_demand=demand,
        xyz=[float(v) for v in atom.xyz],
        atom_index=atom.index,
        atom_name=atom.name,
        residue_name=atom.residue_name,
        residue_id=str(atom.residue_id),
        chain_id=str(atom.chain_id),
        charge=float(atom.charge),
        note=note,
    )


def annotate_protein_binding_site_features(
    pocket_atoms: Sequence[AtomRecord],
    include_backbone: bool = True,
) -> List[FeatureRecord]:
    features: List[FeatureRecord] = []

    for atom in pocket_atoms:
        res = atom.residue_name.upper()
        name = atom.name.upper()
        key = (res, name)

        atom_features = []

        if key in PROTEIN_HBA or (include_backbone and name in BACKBONE_HBA):
            features.append(_feature_record(
                atom,
                "PROTEIN_HBOND_ACCEPTOR",
                "LIGAND_HBOND_DONOR",
                "Protein atom can accept an H-bond; complementary ligand feature is donor.",
            ))
            atom_features.append("PROTEIN_HBA")

        if key in PROTEIN_HBD or (include_backbone and name in BACKBONE_HBD):
            features.append(_feature_record(
                atom,
                "PROTEIN_HBOND_DONOR",
                "LIGAND_HBOND_ACCEPTOR",
                "Protein atom can donate an H-bond; complementary ligand feature is acceptor.",
            ))
            atom_features.append("PROTEIN_HBD")

        if key in PROTEIN_POSITIVE or atom.charge > 0.35:
            features.append(_feature_record(
                atom,
                "PROTEIN_POSITIVE_REGION",
                "LIGAND_NEGATIVE_OR_ELECTRONEGATIVE_GROUP",
                "Positive receptor atom/group; complementary ligand feature is anionic/electronegative.",
            ))
            atom_features.append("PROTEIN_POSITIVE")

        if key in PROTEIN_NEGATIVE or atom.charge < -0.45:
            features.append(_feature_record(
                atom,
                "PROTEIN_NEGATIVE_REGION",
                "LIGAND_POSITIVE_OR_HBOND_DONOR_GROUP",
                "Negative receptor atom/group; complementary ligand feature is cationic or donor-like.",
            ))
            atom_features.append("PROTEIN_NEGATIVE")

        # Hydrophobic receptor-site atom. Keep it protein-side and conservative.
        if res in HYDROPHOBIC_RESIDUES and atom.element.upper() in {"C", "S"}:
            features.append(_feature_record(
                atom,
                "PROTEIN_HYDROPHOBIC_SITE",
                "LIGAND_HYDROPHOBIC_GROUP",
                "Hydrophobic receptor atom; complementary ligand feature is hydrophobic.",
            ))
            atom_features.append("PROTEIN_HYDROPHOBIC")

        atom.features = sorted(set(atom.features + atom_features))

    return features


def ligand_hydrophobic_atom_indices(ligand_atoms: Sequence[AtomRecord]) -> set[int]:
    ids = set()
    for atom in ligand_atoms:
        feats = set(atom.features)
        if (
            "HYDROPHOBE" in feats
            or "HYDROPHOBE_CANDIDATE" in feats
            or atom.element in {"C", "S", "F", "Cl", "Br", "I"}
        ):
            ids.add(atom.index)
    return ids


def protein_hydrophobic_atoms(protein_atoms: Sequence[AtomRecord]) -> List[AtomRecord]:
    out = []
    for atom in protein_atoms:
        if atom.residue_name.upper() in HYDROPHOBIC_RESIDUES and atom.element.upper() in {"C", "S"}:
            out.append(atom)
    return out


def detect_hydrophobic_contacts(
    protein_atoms: Sequence[AtomRecord],
    ligand_atoms: Sequence[AtomRecord],
    cutoff: float = 4.5,
) -> List[ContactRecord]:
    lig_h = [a for a in ligand_atoms if a.index in ligand_hydrophobic_atom_indices(ligand_atoms)]
    prot_h = protein_hydrophobic_atoms(protein_atoms)

    contacts: List[ContactRecord] = []
    if not lig_h or not prot_h:
        return contacts

    lig_xyz = np.array([a.xyz for a in lig_h], dtype=float)
    prot_xyz = np.array([a.xyz for a in prot_h], dtype=float)

    d2 = ((prot_xyz[:, None, :] - lig_xyz[None, :, :]) ** 2).sum(axis=2)
    pairs = np.argwhere(d2 <= cutoff * cutoff)

    for i, j in pairs:
        pa = prot_h[int(i)]
        la = lig_h[int(j)]
        contacts.append(ContactRecord(
            interaction="HYDROPHOBIC_CONTACT",
            distance_angstrom=float(np.sqrt(d2[i, j])),
            protein_atom={
                "chain": pa.chain_id,
                "residue": pa.residue_name,
                "resi": pa.residue_id,
                "atom": pa.name,
                "index": pa.index,
                "xyz": [float(v) for v in pa.xyz],
            },
            ligand_atom={
                "atom_index": la.index,
                "atom": la.name,
                "element": la.element,
                "xyz": [float(v) for v in la.xyz],
            },
        ))
    return contacts


def detect_hbond_contact_candidates(
    protein_atoms: Sequence[AtomRecord],
    ligand_atoms: Sequence[AtomRecord],
    cutoff: float = 3.5,
) -> List[ContactRecord]:
    """
    Distance-only H-bond candidates.
    v0.1 does not enforce angular geometry. Treat as annotation, not definitive H-bond detection.
    """
    prot_d = [a for a in protein_atoms if "PROTEIN_HBD" in a.features]
    prot_a = [a for a in protein_atoms if "PROTEIN_HBA" in a.features]
    lig_d = [a for a in ligand_atoms if "HBD" in a.features]
    lig_a = [a for a in ligand_atoms if "HBA" in a.features]

    contacts: List[ContactRecord] = []

    def add_pairs(prot_list, lig_list, label):
        if not prot_list or not lig_list:
            return
        px = np.array([a.xyz for a in prot_list])
        lx = np.array([a.xyz for a in lig_list])
        d2 = ((px[:, None, :] - lx[None, :, :]) ** 2).sum(axis=2)
        for i, j in np.argwhere(d2 <= cutoff * cutoff):
            pa = prot_list[int(i)]
            la = lig_list[int(j)]
            contacts.append(ContactRecord(
                interaction=label,
                distance_angstrom=float(np.sqrt(d2[i, j])),
                protein_atom={
                    "chain": pa.chain_id,
                    "residue": pa.residue_name,
                    "resi": pa.residue_id,
                    "atom": pa.name,
                    "index": pa.index,
                    "xyz": [float(v) for v in pa.xyz],
                },
                ligand_atom={
                    "atom_index": la.index,
                    "atom": la.name,
                    "element": la.element,
                    "xyz": [float(v) for v in la.xyz],
                },
            ))

    add_pairs(prot_d, lig_a, "HBOND_CANDIDATE_PROTEIN_DONOR_LIGAND_ACCEPTOR")
    add_pairs(prot_a, lig_d, "HBOND_CANDIDATE_PROTEIN_ACCEPTOR_LIGAND_DONOR")
    return contacts
