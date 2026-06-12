from __future__ import annotations

from typing import Sequence
import numpy as np

from .models import AtomRecord, Grid


COULOMB_KJ_MOL_PER_E2_NM = 138.935456


def compute_coulomb_potential_grid(
    grid: Grid,
    source_atoms: Sequence[AtomRecord],
    dielectric: float = 4.0,
    cutoff_angstrom: float | None = None,
    min_distance_angstrom: float = 0.75,
    chunk_size: int = 20000,
) -> np.ndarray:
    """
    Compute electrostatic potential at grid points from fixed partial charges.

    Coordinates are in Angstrom.
    Charges are in elementary charge.
    Output unit: kJ mol^-1 e^-1, i.e., interaction energy of a +1e probe.

    min_distance_angstrom prevents singularities very close to charged atoms.
    """
    x, y, z = grid.axes
    xx, yy, zz = np.meshgrid(x, y, z, indexing="ij")
    pts = np.stack([xx.ravel(), yy.ravel(), zz.ravel()], axis=1)

    atom_xyz = np.array([a.xyz for a in source_atoms], dtype=float)
    atom_q = np.array([a.charge for a in source_atoms], dtype=float)

    values = np.zeros(pts.shape[0], dtype=float)
    cutoff2 = None if cutoff_angstrom is None else cutoff_angstrom**2
    min_d2 = min_distance_angstrom**2

    # potential = k * q / r_nm = k * q / (0.1 * r_A)
    prefactor = COULOMB_KJ_MOL_PER_E2_NM / dielectric / 0.1

    for start in range(0, pts.shape[0], chunk_size):
        p = pts[start : start + chunk_size]
        diff = p[:, None, :] - atom_xyz[None, :, :]
        d2 = np.sum(diff * diff, axis=2)
        d2 = np.maximum(d2, min_d2)

        if cutoff2 is not None:
            mask = d2 <= cutoff2
            contrib = np.where(mask, atom_q[None, :] / np.sqrt(d2), 0.0)
        else:
            contrib = atom_q[None, :] / np.sqrt(d2)

        values[start : start + chunk_size] = prefactor * contrib.sum(axis=1)

    return values.reshape(grid.counts)
