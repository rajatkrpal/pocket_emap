from __future__ import annotations

from typing import Sequence
import numpy as np

from .models import AtomRecord, Grid


def ligand_centered_grid(
    ligand_atoms: Sequence[AtomRecord],
    padding: float = 6.0,
    spacing: float = 0.5,
    box: tuple[float, float, float] | None = None,
) -> Grid:
    coords = np.array([a.xyz for a in ligand_atoms], dtype=float)

    if box is None:
        xyz_min = coords.min(axis=0) - padding
        xyz_max = coords.max(axis=0) + padding
    else:
        center = coords.mean(axis=0)
        half = np.array(box, dtype=float) / 2.0
        xyz_min = center - half
        xyz_max = center + half

    lengths = xyz_max - xyz_min
    counts = tuple((np.ceil(lengths / spacing).astype(int) + 1).tolist())
    return Grid(origin=xyz_min, spacing=spacing, counts=counts)


def atoms_inside_grid(atoms: Sequence[AtomRecord], grid: Grid, margin: float = 0.0):
    nx, ny, nz = grid.counts
    xyz_min = grid.origin - margin
    xyz_max = grid.origin + grid.spacing * np.array([nx - 1, ny - 1, nz - 1]) + margin
    out = []
    for atom in atoms:
        if np.all(atom.xyz >= xyz_min) and np.all(atom.xyz <= xyz_max):
            out.append(atom)
    return out


def atoms_within_ligand_radius(
    protein_atoms: Sequence[AtomRecord],
    ligand_atoms: Sequence[AtomRecord],
    radius: float = 6.0,
):
    prot_xyz = np.array([a.xyz for a in protein_atoms], dtype=float)
    lig_xyz = np.array([a.xyz for a in ligand_atoms], dtype=float)
    keep = np.zeros(len(protein_atoms), dtype=bool)

    # Chunk to avoid huge memory.
    chunk = 2048
    for start in range(0, len(prot_xyz), chunk):
        block = prot_xyz[start : start + chunk]
        d2 = ((block[:, None, :] - lig_xyz[None, :, :]) ** 2).sum(axis=2)
        keep[start : start + chunk] = np.any(d2 <= radius * radius, axis=1)

    return [atom for atom, flag in zip(protein_atoms, keep) if flag]
