from __future__ import annotations

import json
from pathlib import Path
from dataclasses import asdict
from typing import Sequence

from .map_analysis import HotspotRecord
from .models import AtomRecord, FeatureRecord, ContactRecord, Grid


def write_json_report(
    out_path: str | Path,
    *,
    features: Sequence[FeatureRecord],
    hydrophobic_contacts: Sequence[ContactRecord],
    hbond_candidates: Sequence[ContactRecord],
    grid: Grid,
    parameters: dict,
    map_info: dict | None = None,
):
    report = {
        "parameters": parameters,
        "grid": {
            "origin": [float(v) for v in grid.origin],
            "spacing": float(grid.spacing),
            "counts": list(grid.counts),
        },
        "receptor_interaction_demand_features": [asdict(f) for f in features],
        "hydrophobic_contacts": [asdict(c) for c in hydrophobic_contacts],
        "hbond_contact_candidates_distance_only": [asdict(c) for c in hbond_candidates],
        "map_info": map_info or {},
        "notes": [
            "Electrostatic potential is a fixed-charge Coulombic grid, not a Poisson-Boltzmann map.",
            "OpenDX maps are stored as rectangular grids; spherical or surface masks are encoded by setting outside values to zero.",
            "Hydrophobic contacts are simple distance-based annotations.",
            "H-bond candidates are distance-only in v0.1 and do not enforce angular geometry.",
            "Protein-side features are interpreted as receptor demand: what ligand feature would complement this receptor atom/group.",
        ],
    }
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")


def write_feature_pdb(out_path: str | Path, features: Sequence[FeatureRecord]):
    """
    Write receptor feature sites as pseudoatoms in PDB format for PyMOL/NGL.
    B-factor encodes feature class roughly:
      HBA=10, HBD=20, POS=30, NEG=40, HYD=50
    """
    bmap = {
        "PROTEIN_HBOND_ACCEPTOR": 10.0,
        "PROTEIN_HBOND_DONOR": 20.0,
        "PROTEIN_POSITIVE_REGION": 30.0,
        "PROTEIN_NEGATIVE_REGION": 40.0,
        "PROTEIN_HYDROPHOBIC_SITE": 50.0,
    }
    lines = []
    for i, f in enumerate(features, start=1):
        x, y, z = f.xyz
        b = bmap.get(f.feature, 0.0)
        resn = {
            "PROTEIN_HBOND_ACCEPTOR": "HBA",
            "PROTEIN_HBOND_DONOR": "HBD",
            "PROTEIN_POSITIVE_REGION": "POS",
            "PROTEIN_NEGATIVE_REGION": "NEG",
            "PROTEIN_HYDROPHOBIC_SITE": "HYD",
        }.get(f.feature, "FEA")
        atom_name = "X"
        lines.append(
            f"HETATM{i:5d} {atom_name:<4s} {resn:>3s} F{str(i % 10):1s}{i:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"  1.00{b:6.2f}           X\n"
        )
    lines.append("END\n")
    Path(out_path).write_text("".join(lines), encoding="utf-8")


def write_hotspot_pdb(out_path: str | Path, hotspots: Sequence[HotspotRecord]):
    """
    Write electrostatic hotspot centroids as pseudoatoms.
    POS means positive receptor potential, favorable for ligand negative groups.
    NEG means negative receptor potential, favorable for ligand positive groups.
    """
    lines = []
    for i, h in enumerate(hotspots, start=1):
        x, y, z = h.centroid
        resn = "EPO" if h.kind == "positive" else "ENE"
        b = abs(float(h.peak_value))
        lines.append(
            f"HETATM{i:5d} X    {resn:>3s} H{str(i % 10):1s}{i:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"  1.00{b:6.2f}           X\n"
        )
    lines.append("END\n")
    Path(out_path).write_text("".join(lines), encoding="utf-8")


def write_pymol_script(
    out_path: str | Path,
    *,
    protein_pdb: str,
    ligand_file: str,
    dx_file: str,
    feature_pdb: str,
    pos_level: float | None,
    neg_level: float | None,
    clean_map: bool = False,
    positive_hotspot_dx: str | None = None,
    negative_hotspot_dx: str | None = None,
    hotspot_pdb: str | None = None,
    potential_stats: dict | None = None,
    probe_files: dict | None = None,
    probe_hotspot_files: dict | None = None,
    probe_levels: dict | None = None,
):
    positive_commands = ""
    negative_commands = ""
    hotspot_load_commands = ""
    hotspot_style_commands = ""
    probe_commands = ""

    if clean_map and positive_hotspot_dx and pos_level is not None:
        positive_commands = f"""
load {positive_hotspot_dx}, positive_hotspots
isomesh pos_hotspot_mesh, positive_hotspots, {pos_level:.4f}
color blue, pos_hotspot_mesh
isosurface pos_hotspot_surface, positive_hotspots, {pos_level:.4f}
color blue, pos_hotspot_surface
set transparency, 0.45, pos_hotspot_surface
"""
    elif pos_level is not None:
        positive_commands = f"""
isomesh pos_potential_mesh, pot, {pos_level:.4f}
color blue, pos_potential_mesh
isosurface pos_potential_surface, pot, {pos_level:.4f}
color blue, pos_potential_surface
set transparency, 0.65, pos_potential_surface
"""

    if clean_map and negative_hotspot_dx and neg_level is not None:
        negative_commands = f"""
load {negative_hotspot_dx}, negative_hotspots
isomesh neg_hotspot_mesh, negative_hotspots, {-abs(neg_level):.4f}
color red, neg_hotspot_mesh
isosurface neg_hotspot_surface, negative_hotspots, {-abs(neg_level):.4f}
color red, neg_hotspot_surface
set transparency, 0.45, neg_hotspot_surface
"""
    elif neg_level is not None:
        negative_commands = f"""
isomesh neg_potential_mesh, pot, {-abs(neg_level):.4f}
color red, neg_potential_mesh
isosurface neg_potential_surface, pot, {-abs(neg_level):.4f}
color red, neg_potential_surface
set transparency, 0.65, neg_potential_surface
"""

    if hotspot_pdb:
        hotspot_load_commands = f"load {hotspot_pdb}, electrostatic_hotspots\n"
        hotspot_style_commands = """
show spheres, electrostatic_hotspots
set sphere_scale, 0.55, electrostatic_hotspots
select positive_electrostatic_hotspots, electrostatic_hotspots and resn EPO
select negative_electrostatic_hotspots, electrostatic_hotspots and resn ENE
color blue, positive_electrostatic_hotspots
color red, negative_electrostatic_hotspots
"""

    stats_comments = ""
    if potential_stats:
        pos = potential_stats.get("positive_values", {})
        neg_signed = potential_stats.get("negative_values_signed", {})
        neg_abs = potential_stats.get("negative_values_abs", {})
        all_values = potential_stats.get("all_values", {})
        stats_comments = f"""
# Potential statistics for loaded display map, units kJ mol^-1 e^-1.
# all values: count={all_values.get("count")}, min={all_values.get("min")}, max={all_values.get("max")}, median={all_values.get("median")}
# positive values: count={pos.get("count")}, min={pos.get("min")}, max={pos.get("max")}, median={pos.get("median")}
# negative values signed: count={neg_signed.get("count")}, min={neg_signed.get("min")}, max={neg_signed.get("max")}, median={neg_signed.get("median")}
# negative values abs, use for neg-level magnitude: count={neg_abs.get("count")}, min={neg_abs.get("min")}, max={neg_abs.get("max")}, median={neg_abs.get("median")}
"""

    if probe_files:
        probe_colors = {
            "donor_probe": "cyan",
            "acceptor_probe": "magenta",
            "hydrophobic_probe": "yelloworange",
        }
        probe_labels = {
            "donor_probe": "ligand donor probe; favorable near receptor acceptors",
            "acceptor_probe": "ligand acceptor probe; favorable near receptor donors, including weak histidine C-H donors",
            "hydrophobic_probe": "hydrophobic carbon-like probe; favorable near receptor hydrophobic atoms",
        }
        blocks = [
            """
# Probe maps use arbitrary score units; lower/more negative is more favorable.
"""
        ]
        for name, path in probe_files.items():
            obj = name
            color = probe_colors.get(name, "white")
            label = probe_labels.get(name, name)
            level = None if probe_levels is None else probe_levels.get(name)
            hotspot_path = None if probe_hotspot_files is None else probe_hotspot_files.get(name)
            blocks.append(f"load {path}, {obj}\n")
            blocks.append(f"disable {obj}\n")
            blocks.append(f"# {name}: {label}\n")
            if hotspot_path and level is not None:
                hotspot_obj = f"{name}_hotspots"
                mesh_obj = f"{name}_hotspot_mesh"
                surf_obj = f"{name}_hotspot_surface"
                blocks.append(f"load {hotspot_path}, {hotspot_obj}\n")
                blocks.append(f"isomesh {mesh_obj}, {hotspot_obj}, {float(level):.4f}\n")
                blocks.append(f"color {color}, {mesh_obj}\n")
                blocks.append(f"isosurface {surf_obj}, {hotspot_obj}, {float(level):.4f}\n")
                blocks.append(f"color {color}, {surf_obj}\n")
                blocks.append(f"set transparency, 0.50, {surf_obj}\n")
        probe_commands = "".join(blocks)

    pml = f"""
reinitialize

load {protein_pdb}, protein
load {ligand_file}, ligand
load {dx_file}, pot
load {feature_pdb}, receptor_features
{hotspot_load_commands}

hide everything
show cartoon, protein
color gray70, protein
show sticks, ligand
color orange, ligand
show spheres, receptor_features
set sphere_scale, 0.35, receptor_features

# Electrostatic map.
# Positive receptor potential: favorable for negative ligand groups.
# Negative receptor potential: favorable for positive ligand groups.
{stats_comments}
{positive_commands}
{negative_commands}
{hotspot_style_commands}
{probe_commands}

# Feature pseudoatoms. B-factor classes:
# HBA=10, HBD=20, POS=30, NEG=40, HYD=50
select receptor_HBA_demands_ligand_HBD, receptor_features and resn HBA
select receptor_HBD_demands_ligand_HBA, receptor_features and resn HBD
select receptor_positive_demands_ligand_negative, receptor_features and resn POS
select receptor_negative_demands_ligand_positive, receptor_features and resn NEG
select receptor_hydrophobic_demands_ligand_hydrophobe, receptor_features and resn HYD

color magenta, receptor_HBA_demands_ligand_HBD
color cyan, receptor_HBD_demands_ligand_HBA
color blue, receptor_positive_demands_ligand_negative
color red, receptor_negative_demands_ligand_positive
color yelloworange, receptor_hydrophobic_demands_ligand_hydrophobe

set mesh_width, 0.6
set cartoon_transparency, 0.25
zoom ligand, 8
orient ligand
"""
    Path(out_path).write_text(pml.strip() + "\n", encoding="utf-8")
