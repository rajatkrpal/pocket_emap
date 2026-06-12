from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Dict, Any, Optional, Tuple
import numpy as np


@dataclass
class AtomRecord:
    index: int
    name: str
    element: str
    xyz: np.ndarray
    charge: float
    residue_name: str = ""
    residue_id: str = ""
    chain_id: str = ""
    source: str = "unknown"
    features: List[str] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)

    def key(self) -> str:
        parts = [self.chain_id, self.residue_name, str(self.residue_id), self.name]
        return ":".join([p for p in parts if p != ""])


@dataclass
class Grid:
    origin: np.ndarray
    spacing: float
    counts: Tuple[int, int, int]
    values: Optional[np.ndarray] = None

    @property
    def axes(self):
        nx, ny, nz = self.counts
        x = self.origin[0] + np.arange(nx) * self.spacing
        y = self.origin[1] + np.arange(ny) * self.spacing
        z = self.origin[2] + np.arange(nz) * self.spacing
        return x, y, z


@dataclass
class FeatureRecord:
    source: str
    feature: str
    receptor_demand: str
    xyz: List[float]
    atom_index: Optional[int] = None
    atom_name: str = ""
    residue_name: str = ""
    residue_id: str = ""
    chain_id: str = ""
    charge: Optional[float] = None
    note: str = ""


@dataclass
class ContactRecord:
    interaction: str
    distance_angstrom: float
    protein_atom: Dict[str, Any]
    ligand_atom: Dict[str, Any]
