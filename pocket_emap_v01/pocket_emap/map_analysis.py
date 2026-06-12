from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Sequence

import numpy as np
from scipy import ndimage

from .models import AtomRecord, Grid


@dataclass
class HotspotRecord:
    kind: str
    rank: int
    centroid: list[float]
    peak_xyz: list[float]
    peak_value: float
    mean_value: float
    size: int
    level: float


def ligand_center(ligand_atoms: Sequence[AtomRecord], method: str = "cog") -> np.ndarray:
    coords = np.array([a.xyz for a in ligand_atoms], dtype=float)
    if method == "cog":
        return coords.mean(axis=0)
    raise ValueError(f"Unsupported ligand center method: {method}")


def grid_point_array(grid: Grid) -> np.ndarray:
    x, y, z = grid.axes
    xx, yy, zz = np.meshgrid(x, y, z, indexing="ij")
    return np.stack([xx, yy, zz], axis=-1)


def spherical_grid_mask(grid: Grid, center: np.ndarray, radius: float) -> np.ndarray:
    pts = grid_point_array(grid)
    d2 = np.sum((pts - center.reshape(1, 1, 1, 3)) ** 2, axis=-1)
    return d2 <= radius * radius


def distance_to_atoms_mask(
    grid: Grid,
    atoms: Sequence[AtomRecord],
    min_distance: float | None = None,
    max_distance: float | None = None,
    chunk_size: int = 20000,
) -> np.ndarray:
    if not atoms:
        return np.zeros(grid.counts, dtype=bool)

    pts = grid_point_array(grid).reshape(-1, 3)
    atom_xyz = np.array([a.xyz for a in atoms], dtype=float)
    nearest = np.empty(pts.shape[0], dtype=float)

    for start in range(0, pts.shape[0], chunk_size):
        p = pts[start : start + chunk_size]
        d2 = np.sum((p[:, None, :] - atom_xyz[None, :, :]) ** 2, axis=2)
        nearest[start : start + chunk_size] = np.sqrt(np.min(d2, axis=1))

    mask = np.ones(pts.shape[0], dtype=bool)
    if min_distance is not None:
        mask &= nearest >= min_distance
    if max_distance is not None:
        mask &= nearest <= max_distance
    return mask.reshape(grid.counts)


def apply_value_mask(values: np.ndarray, valid_mask: np.ndarray, outside_value: float = 0.0) -> np.ndarray:
    return np.where(valid_mask, values, outside_value)


def automatic_contour_levels(
    values: np.ndarray,
    valid_mask: np.ndarray | None = None,
    pos_percentile: float = 95.0,
    neg_percentile: float = 95.0,
) -> tuple[float | None, float | None]:
    vals = values[valid_mask] if valid_mask is not None else values.ravel()
    vals = vals[np.isfinite(vals)]

    pos = vals[vals > 0.0]
    neg = vals[vals < 0.0]

    pos_level = float(np.percentile(pos, pos_percentile)) if pos.size else None
    neg_level = float(np.percentile(np.abs(neg), neg_percentile)) if neg.size else None
    return pos_level, neg_level


def potential_statistics(values: np.ndarray, valid_mask: np.ndarray | None = None) -> dict:
    vals = values[valid_mask] if valid_mask is not None else values.ravel()
    vals = vals[np.isfinite(vals)]

    def stats(arr: np.ndarray) -> dict:
        if arr.size == 0:
            return {
                "count": 0,
                "min": None,
                "max": None,
                "median": None,
                "mean": None,
            }
        return {
            "count": int(arr.size),
            "min": float(np.min(arr)),
            "max": float(np.max(arr)),
            "median": float(np.median(arr)),
            "mean": float(np.mean(arr)),
        }

    pos = vals[vals > 0.0]
    neg = vals[vals < 0.0]
    return {
        "units": "kJ mol^-1 e^-1",
        "all_values": stats(vals),
        "positive_values": stats(pos),
        "negative_values_signed": stats(neg),
        "negative_values_abs": stats(np.abs(neg)),
    }


def extract_hotspots(
    grid: Grid,
    values: np.ndarray,
    valid_mask: np.ndarray | None,
    *,
    kind: str,
    level: float,
    max_count: int = 5,
    min_size: int = 8,
) -> tuple[np.ndarray, list[HotspotRecord]]:
    if kind not in {"positive", "negative"}:
        raise ValueError("kind must be 'positive' or 'negative'")

    base_mask = np.ones(values.shape, dtype=bool) if valid_mask is None else valid_mask
    if kind == "positive":
        candidate_mask = base_mask & (values >= level)
        score_values = values
    else:
        candidate_mask = base_mask & (values <= -abs(level))
        score_values = np.abs(values)

    labels, n_labels = ndimage.label(candidate_mask)
    if n_labels == 0:
        return np.zeros_like(values), []

    pts = grid_point_array(grid)
    clusters = []
    for label_id in range(1, n_labels + 1):
        mask = labels == label_id
        size = int(mask.sum())
        if size < min_size:
            continue
        scores = score_values[mask]
        cluster_values = values[mask]
        coords = pts[mask]
        peak_flat = int(np.argmax(scores))
        peak_xyz = coords[peak_flat]
        peak_value = float(cluster_values[peak_flat])
        centroid = np.average(coords, axis=0, weights=scores)
        clusters.append(
            {
                "mask": mask,
                "score": float(scores.max()),
                "size": size,
                "centroid": centroid,
                "peak_xyz": peak_xyz,
                "peak_value": peak_value,
                "mean_value": float(cluster_values.mean()),
            }
        )

    clusters.sort(key=lambda c: (c["score"], c["size"]), reverse=True)
    clusters = clusters[:max_count]

    hotspot_values = np.zeros_like(values)
    records: list[HotspotRecord] = []
    for rank, cluster in enumerate(clusters, start=1):
        hotspot_values[cluster["mask"]] = values[cluster["mask"]]
        records.append(
            HotspotRecord(
                kind=kind,
                rank=rank,
                centroid=[float(v) for v in cluster["centroid"]],
                peak_xyz=[float(v) for v in cluster["peak_xyz"]],
                peak_value=float(cluster["peak_value"]),
                mean_value=float(cluster["mean_value"]),
                size=int(cluster["size"]),
                level=float(level),
            )
        )

    return hotspot_values, records


def hotspot_records_to_dicts(records: Sequence[HotspotRecord]) -> list[dict]:
    return [asdict(record) for record in records]
