from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Sequence

import numpy as np

from .features import (
    BACKBONE_HBA,
    BACKBONE_HBD,
    HYDROPHOBIC_RESIDUES,
    PROTEIN_HBA,
    PROTEIN_HBD,
)
from .map_analysis import grid_point_array
from .models import AtomRecord, Grid


VDW_RADII = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "F": 1.47,
    "P": 1.80,
    "S": 1.80,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
}


@dataclass
class ProbeMapResult:
    name: str
    values: np.ndarray
    favorable_level: float | None
    statistics: dict
    components: dict
    parameters: dict


def _element_key(element: str) -> str:
    return element.strip().upper()


def vdw_radius(atom: AtomRecord) -> float:
    return VDW_RADII.get(_element_key(atom.element), 1.70)


def receptor_acceptor_atoms(atoms: Sequence[AtomRecord], include_backbone: bool = True) -> list[AtomRecord]:
    out = []
    for atom in atoms:
        key = (atom.residue_name.upper(), atom.name.upper())
        if key in PROTEIN_HBA or (include_backbone and atom.name.upper() in BACKBONE_HBA):
            out.append(atom)
    return out


def receptor_donor_atoms(atoms: Sequence[AtomRecord], include_backbone: bool = True) -> list[AtomRecord]:
    out = []
    for atom in atoms:
        key = (atom.residue_name.upper(), atom.name.upper())
        if key in PROTEIN_HBD or (include_backbone and atom.name.upper() in BACKBONE_HBD):
            out.append(atom)
    return out


def receptor_histidine_ch_donor_atoms(atoms: Sequence[AtomRecord]) -> list[AtomRecord]:
    """
    Weak histidine C-H donor candidates.

    This is a distance-only approximation. It does not enforce C-H...acceptor
    angular geometry, so the weight is intentionally weak.
    """
    his_names = {"HIS", "HID", "HIE", "HIP"}
    ch_names = {"CD2", "CE1"}
    return [
        atom
        for atom in atoms
        if atom.residue_name.upper() in his_names
        and atom.name.upper() in ch_names
        and atom.element.upper() == "C"
    ]


def receptor_hydrophobic_atoms(atoms: Sequence[AtomRecord]) -> list[AtomRecord]:
    return [
        atom
        for atom in atoms
        if atom.residue_name.upper() in HYDROPHOBIC_RESIDUES
        and atom.element.upper() in {"C", "S"}
    ]


def receptor_polar_atoms(atoms: Sequence[AtomRecord]) -> list[AtomRecord]:
    return [
        atom
        for atom in atoms
        if atom.element.upper() in {"N", "O"}
        or abs(float(atom.charge)) > 0.35
    ]


def _gaussian_well(
    pts: np.ndarray,
    atoms: Sequence[AtomRecord],
    *,
    weight: float,
    r0: float,
    sigma: float,
    cutoff: float,
    chunk_size: int,
) -> np.ndarray:
    out = np.zeros(pts.shape[0], dtype=float)
    if not atoms:
        return out

    xyz = np.array([a.xyz for a in atoms], dtype=float)
    cutoff2 = cutoff * cutoff
    for start in range(0, pts.shape[0], chunk_size):
        p = pts[start : start + chunk_size]
        d2 = np.sum((p[:, None, :] - xyz[None, :, :]) ** 2, axis=2)
        mask = d2 <= cutoff2
        d = np.sqrt(np.maximum(d2, 1.0e-8))
        contrib = -abs(weight) * np.exp(-((d - r0) ** 2) / (2.0 * sigma * sigma))
        out[start : start + chunk_size] = np.where(mask, contrib, 0.0).sum(axis=1)
    return out


def _repulsive_gaussian(
    pts: np.ndarray,
    atoms: Sequence[AtomRecord],
    *,
    weight: float,
    r0: float,
    sigma: float,
    cutoff: float,
    chunk_size: int,
) -> np.ndarray:
    out = np.zeros(pts.shape[0], dtype=float)
    if not atoms:
        return out

    xyz = np.array([a.xyz for a in atoms], dtype=float)
    cutoff2 = cutoff * cutoff
    for start in range(0, pts.shape[0], chunk_size):
        p = pts[start : start + chunk_size]
        d2 = np.sum((p[:, None, :] - xyz[None, :, :]) ** 2, axis=2)
        mask = d2 <= cutoff2
        d = np.sqrt(np.maximum(d2, 1.0e-8))
        contrib = abs(weight) * np.exp(-((d - r0) ** 2) / (2.0 * sigma * sigma))
        out[start : start + chunk_size] = np.where(mask, contrib, 0.0).sum(axis=1)
    return out


def _steric_penalty(
    pts: np.ndarray,
    atoms: Sequence[AtomRecord],
    *,
    probe_radius: float,
    clash_tolerance: float,
    clash_weight: float,
    chunk_size: int,
) -> np.ndarray:
    out = np.zeros(pts.shape[0], dtype=float)
    if not atoms:
        return out

    xyz = np.array([a.xyz for a in atoms], dtype=float)
    radii = np.array([vdw_radius(a) for a in atoms], dtype=float)

    for start in range(0, pts.shape[0], chunk_size):
        p = pts[start : start + chunk_size]
        d = np.sqrt(np.maximum(np.sum((p[:, None, :] - xyz[None, :, :]) ** 2, axis=2), 1.0e-8))
        overlap = probe_radius + radii[None, :] - clash_tolerance - d
        penalty = clash_weight * np.square(np.maximum(overlap, 0.0))
        out[start : start + chunk_size] = penalty.sum(axis=1)
    return out


def _probe_statistics(values: np.ndarray, valid_mask: np.ndarray | None) -> dict:
    vals = values[valid_mask] if valid_mask is not None else values.ravel()
    vals = vals[np.isfinite(vals)]

    def stats(arr: np.ndarray) -> dict:
        if arr.size == 0:
            return {"count": 0, "min": None, "max": None, "median": None, "mean": None}
        return {
            "count": int(arr.size),
            "min": float(np.min(arr)),
            "max": float(np.max(arr)),
            "median": float(np.median(arr)),
            "mean": float(np.mean(arr)),
        }

    favorable = vals[vals < 0.0]
    return {
        "units": "arbitrary probe score; lower is more favorable",
        "all_values": stats(vals),
        "favorable_negative_values": stats(favorable),
    }


def _favorable_level(values: np.ndarray, valid_mask: np.ndarray | None, percentile: float) -> float | None:
    vals = values[valid_mask] if valid_mask is not None else values.ravel()
    vals = vals[np.isfinite(vals)]
    favorable = vals[vals < 0.0]
    if favorable.size == 0:
        return None
    return float(np.percentile(favorable, 100.0 - percentile))


def compute_probe_maps(
    grid: Grid,
    receptor_atoms: Sequence[AtomRecord],
    valid_mask: np.ndarray | None = None,
    *,
    percentile: float = 95.0,
    hbond_weight: float = 5.0,
    hbond_r0: float = 2.9,
    hbond_sigma: float = 0.35,
    hbond_cutoff: float = 4.0,
    histidine_ch_weight: float = 1.25,
    histidine_ch_r0: float = 3.2,
    histidine_ch_sigma: float = 0.45,
    hydrophobic_weight: float = 3.0,
    hydrophobic_r0: float = 3.8,
    hydrophobic_sigma: float = 0.45,
    hydrophobic_cutoff: float = 5.0,
    polar_penalty_weight: float = 1.0,
    probe_radius: float = 1.7,
    clash_tolerance: float = 0.4,
    clash_weight: float = 10.0,
    chunk_size: int = 20000,
) -> dict[str, ProbeMapResult]:
    pts = grid_point_array(grid).reshape(-1, 3)

    acceptors = receptor_acceptor_atoms(receptor_atoms)
    donors = receptor_donor_atoms(receptor_atoms)
    his_ch = receptor_histidine_ch_donor_atoms(receptor_atoms)
    hydrophobes = receptor_hydrophobic_atoms(receptor_atoms)
    polar = receptor_polar_atoms(receptor_atoms)

    steric = _steric_penalty(
        pts,
        receptor_atoms,
        probe_radius=probe_radius,
        clash_tolerance=clash_tolerance,
        clash_weight=clash_weight,
        chunk_size=chunk_size,
    )

    donor_hbond = _gaussian_well(
        pts,
        acceptors,
        weight=hbond_weight,
        r0=hbond_r0,
        sigma=hbond_sigma,
        cutoff=hbond_cutoff,
        chunk_size=chunk_size,
    )
    acceptor_hbond = _gaussian_well(
        pts,
        donors,
        weight=hbond_weight,
        r0=hbond_r0,
        sigma=hbond_sigma,
        cutoff=hbond_cutoff,
        chunk_size=chunk_size,
    )
    acceptor_his_ch = _gaussian_well(
        pts,
        his_ch,
        weight=histidine_ch_weight,
        r0=histidine_ch_r0,
        sigma=histidine_ch_sigma,
        cutoff=hbond_cutoff,
        chunk_size=chunk_size,
    )
    hydrophobic_contact = _gaussian_well(
        pts,
        hydrophobes,
        weight=hydrophobic_weight,
        r0=hydrophobic_r0,
        sigma=hydrophobic_sigma,
        cutoff=hydrophobic_cutoff,
        chunk_size=chunk_size,
    )
    hydrophobic_polar_penalty = _repulsive_gaussian(
        pts,
        polar,
        weight=polar_penalty_weight,
        r0=3.0,
        sigma=0.7,
        cutoff=4.5,
        chunk_size=chunk_size,
    )

    maps = {
        "donor_probe": {
            "values": donor_hbond + steric,
            "components": {
                "receptor_acceptor_count": len(acceptors),
                "hbond_weight": hbond_weight,
                "steric": "vdw overlap squared penalty",
            },
        },
        "acceptor_probe": {
            "values": acceptor_hbond + acceptor_his_ch + steric,
            "components": {
                "receptor_donor_count": len(donors),
                "histidine_ch_donor_count": len(his_ch),
                "hbond_weight": hbond_weight,
                "histidine_ch_weight": histidine_ch_weight,
                "steric": "vdw overlap squared penalty",
            },
        },
        "hydrophobic_probe": {
            "values": hydrophobic_contact + hydrophobic_polar_penalty + steric,
            "components": {
                "receptor_hydrophobic_count": len(hydrophobes),
                "receptor_polar_count": len(polar),
                "hydrophobic_weight": hydrophobic_weight,
                "polar_penalty_weight": polar_penalty_weight,
                "steric": "vdw overlap squared penalty",
            },
        },
    }

    params = {
        "hbond_r0": hbond_r0,
        "hbond_sigma": hbond_sigma,
        "hbond_cutoff": hbond_cutoff,
        "histidine_ch_r0": histidine_ch_r0,
        "histidine_ch_sigma": histidine_ch_sigma,
        "hydrophobic_r0": hydrophobic_r0,
        "hydrophobic_sigma": hydrophobic_sigma,
        "hydrophobic_cutoff": hydrophobic_cutoff,
        "probe_radius": probe_radius,
        "clash_tolerance": clash_tolerance,
        "clash_weight": clash_weight,
        "percentile": percentile,
    }

    out: dict[str, ProbeMapResult] = {}
    for name, item in maps.items():
        values = item["values"].reshape(grid.counts)
        if valid_mask is not None:
            values = np.where(valid_mask, values, 0.0)
        level = _favorable_level(values, valid_mask, percentile)
        out[name] = ProbeMapResult(
            name=name,
            values=values,
            favorable_level=level,
            statistics=_probe_statistics(values, valid_mask),
            components=item["components"],
            parameters=params,
        )
    return out


def probe_result_to_dict(result: ProbeMapResult) -> dict:
    return {
        "name": result.name,
        "favorable_level": result.favorable_level,
        "statistics": result.statistics,
        "components": result.components,
        "parameters": result.parameters,
    }
