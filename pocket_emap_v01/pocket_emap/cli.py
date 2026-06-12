from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from .ligand import (
    read_ligand_sdf,
    write_ligand_sdf,
    ligand_atoms_gasteiger,
    ligand_atoms_ambertools_am1bcc,
    detect_ligand_features,
    attach_ligand_features,
)
from .protein import assign_protein_charges_amber14sb
from .grid import ligand_centered_grid, atoms_within_ligand_radius
from .electrostatics import compute_coulomb_potential_grid
from .map_analysis import (
    ligand_center,
    spherical_grid_mask,
    distance_to_atoms_mask,
    apply_value_mask,
    automatic_contour_levels,
    potential_statistics,
    extract_hotspots,
)
from .probes import compute_probe_maps, probe_result_to_dict
from .features import (
    annotate_protein_binding_site_features,
    detect_hydrophobic_contacts,
    detect_hbond_contact_candidates,
)
from .dx import write_opendx
from .output import write_json_report, write_feature_pdb, write_hotspot_pdb, write_pymol_script


def build_parser():
    p = argparse.ArgumentParser(
        prog="pocket-emap",
        description="v0.1 Coulombic electrostatic map and receptor interaction-demand annotator",
    )
    p.add_argument("--protein", required=True, help="Protein PDB file")
    p.add_argument("--ligand", required=True, help="3D ligand SDF file")
    p.add_argument("--outdir", default="emap_out", help="Output directory")

    p.add_argument(
        "--ligand-charge",
        choices=["gasteiger", "ambertools-am1bcc"],
        default="gasteiger",
        help="Ligand charge model",
    )
    p.add_argument(
        "--ligand-net-charge",
        type=int,
        default=None,
        help="Net ligand charge for AmberTools antechamber, e.g. 0, 1, -1",
    )
    p.add_argument(
        "--protein-charge",
        choices=["amber14sb"],
        default="amber14sb",
        help="Protein charge model",
    )
    p.add_argument("--ph", type=float, default=7.4, help="pH used by OpenMM Modeller.addHydrogens")

    p.add_argument(
        "--map-source",
        choices=["protein", "ligand", "complex", "pocket-protein", "pocket-complex"],
        default="protein",
        help="Atoms used as electrostatic source. pocket-* modes use only protein atoms near the ligand.",
    )
    p.add_argument("--source-radius", type=float, default=10.0, help="Protein source radius for pocket-* map sources in Angstrom")
    p.add_argument("--spacing", type=float, default=0.5, help="Grid spacing in Angstrom")
    p.add_argument("--padding", type=float, default=6.0, help="Padding around ligand extents in Angstrom")
    p.add_argument(
        "--box",
        type=float,
        nargs=3,
        default=None,
        metavar=("X", "Y", "Z"),
        help="Explicit ligand-centered box dimensions in Angstrom",
    )
    p.add_argument("--dielectric", type=float, default=4.0, help="Effective dielectric constant")
    p.add_argument("--cutoff", type=float, default=None, help="Electrostatic source cutoff in Angstrom")
    p.add_argument("--min-distance", type=float, default=0.75, help="Minimum atom-grid distance in Angstrom")
    p.add_argument("--pocket-radius", type=float, default=6.0, help="Protein atoms within this distance of ligand are annotated")
    p.add_argument("--hydrophobic-cutoff", type=float, default=4.5, help="Hydrophobic contact cutoff in Angstrom")
    p.add_argument("--hbond-cutoff", type=float, default=3.5, help="Distance-only H-bond candidate cutoff in Angstrom")
    p.add_argument("--clean-map", action="store_true", help="Show pocket-local electrostatic hotspots instead of cluttered full contours")
    p.add_argument("--grid-shape", choices=["box", "sphere"], default="box", help="Mask display map to a ligand-centered sphere or keep box")
    p.add_argument("--grid-radius", type=float, default=None, help="Ligand-centered spherical display-mask radius in Angstrom")
    p.add_argument("--surface-distance-min", type=float, default=1.2, help="Minimum grid distance from pocket source atoms for clean maps")
    p.add_argument("--surface-distance-max", type=float, default=5.0, help="Maximum grid distance from pocket source atoms for clean maps")
    p.add_argument("--hotspot-percentile", type=float, default=95.0, help="Percentile used to define hotspot contour levels")
    p.add_argument("--hotspot-count", type=int, default=5, help="Maximum positive and negative hotspot clusters to display")
    p.add_argument("--hotspot-min-size", type=int, default=8, help="Minimum number of grid points in a hotspot cluster")
    p.add_argument("--auto-levels", action="store_true", help="Set PyMOL contour levels from map percentiles")
    p.add_argument("--pos-percentile", type=float, default=95.0, help="Positive-map percentile for auto levels")
    p.add_argument("--neg-percentile", type=float, default=95.0, help="Negative-magnitude percentile for auto levels")
    p.add_argument("--pos-level", type=float, default=None, help="Positive PyMOL contour level. Overrides auto-levels if set")
    p.add_argument("--neg-level", type=float, default=None, help="Negative PyMOL contour absolute level. Overrides auto-levels if set")
    p.add_argument("--probe-maps", action="store_true", help="Also compute donor, acceptor, and hydrophobic probe-score maps")
    p.add_argument("--probe-percentile", type=float, default=95.0, help="Probe-score hotspot percentile; higher keeps stronger favorable minima")
    p.add_argument("--probe-hotspot-count", type=int, default=5, help="Maximum hotspot clusters per probe map")
    p.add_argument("--probe-hotspot-min-size", type=int, default=8, help="Minimum grid points in a probe hotspot cluster")
    p.add_argument("--probe-hbond-weight", type=float, default=5.0, help="Favorable H-bond probe score weight")
    p.add_argument("--probe-hbond-distance", type=float, default=2.9, help="Preferred H-bond probe distance in Angstrom")
    p.add_argument("--probe-his-ch-weight", type=float, default=1.25, help="Weak histidine C-H donor score weight for acceptor probes")
    p.add_argument("--probe-hydrophobic-weight", type=float, default=3.0, help="Favorable hydrophobic probe score weight")
    p.add_argument("--probe-clash-weight", type=float, default=10.0, help="VDW-overlap steric penalty weight for probe maps")
    p.add_argument("--keep-waters", action="store_true", help="Keep waters in protein preparation")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Ligand.
    mol = read_ligand_sdf(args.ligand, add_hs=True)
    ligand_sdf_out = outdir / "ligand_charged.sdf"
    write_ligand_sdf(mol, ligand_sdf_out)

    if args.ligand_charge == "gasteiger":
        ligand_atoms = ligand_atoms_gasteiger(mol)
        ligand_file_for_pymol = str(ligand_sdf_out)
    else:
        ligand_atoms, mol2_path = ligand_atoms_ambertools_am1bcc(
            args.ligand, outdir, net_charge=args.ligand_net_charge
        )
        ligand_file_for_pymol = str(mol2_path)

    ligand_features = detect_ligand_features(mol)
    attach_ligand_features(ligand_atoms, ligand_features)

    # Protein.
    prepared_protein = outdir / "prepared_protein.pdb"
    protein_atoms = assign_protein_charges_amber14sb(
        args.protein,
        prepared_protein,
        ph=args.ph,
        keep_waters=args.keep_waters,
    )

    # Pocket grid.
    grid = ligand_centered_grid(
        ligand_atoms,
        padding=args.padding,
        spacing=args.spacing,
        box=tuple(args.box) if args.box else None,
    )

    pocket_source_atoms = atoms_within_ligand_radius(
        protein_atoms,
        ligand_atoms,
        radius=args.source_radius,
    )

    if args.map_source == "protein":
        source_atoms = protein_atoms
    elif args.map_source == "ligand":
        source_atoms = ligand_atoms
    elif args.map_source == "complex":
        source_atoms = protein_atoms + ligand_atoms
    elif args.map_source == "pocket-protein":
        source_atoms = pocket_source_atoms
    else:
        source_atoms = pocket_source_atoms + ligand_atoms

    potential = compute_coulomb_potential_grid(
        grid,
        source_atoms,
        dielectric=args.dielectric,
        cutoff_angstrom=args.cutoff,
        min_distance_angstrom=args.min_distance,
    )

    raw_dx_file = None
    display_potential = potential
    valid_mask = None
    mask_report = {
        "enabled": False,
        "grid_shape": args.grid_shape,
        "grid_radius": args.grid_radius,
        "surface_distance_min": None,
        "surface_distance_max": None,
        "valid_grid_points": int(potential.size),
        "total_grid_points": int(potential.size),
        "masked_grid_points": 0,
    }

    use_sphere_mask = args.grid_shape == "sphere" or args.clean_map
    use_surface_mask = args.clean_map
    if use_sphere_mask or use_surface_mask:
        valid_mask = np.ones(grid.counts, dtype=bool)
        center = ligand_center(ligand_atoms, method="cog")

        grid_radius = args.grid_radius
        if grid_radius is None and use_sphere_mask:
            grid_radius = max(args.padding, args.source_radius)

        if use_sphere_mask:
            valid_mask &= spherical_grid_mask(grid, center, grid_radius)

        if use_surface_mask:
            surface_atoms = pocket_source_atoms if pocket_source_atoms else protein_atoms
            valid_mask &= distance_to_atoms_mask(
                grid,
                surface_atoms,
                min_distance=args.surface_distance_min,
                max_distance=args.surface_distance_max,
            )

        display_potential = apply_value_mask(potential, valid_mask, outside_value=0.0)
        raw_dx_file = outdir / "pocket_potential_raw.dx"
        write_opendx(grid, potential, raw_dx_file)
        mask_report = {
            "enabled": True,
            "grid_shape": "sphere" if use_sphere_mask else "box",
            "grid_center": [float(v) for v in center],
            "grid_radius": float(grid_radius) if grid_radius is not None else None,
            "surface_distance_min": float(args.surface_distance_min) if use_surface_mask else None,
            "surface_distance_max": float(args.surface_distance_max) if use_surface_mask else None,
            "valid_grid_points": int(valid_mask.sum()),
            "total_grid_points": int(valid_mask.size),
            "masked_grid_points": int(valid_mask.size - valid_mask.sum()),
        }

    auto_level_requested = args.auto_levels or args.clean_map or args.pos_level is None or args.neg_level is None
    auto_pos, auto_neg = automatic_contour_levels(
        display_potential,
        valid_mask=valid_mask,
        pos_percentile=args.hotspot_percentile if args.clean_map else args.pos_percentile,
        neg_percentile=args.hotspot_percentile if args.clean_map else args.neg_percentile,
    ) if auto_level_requested else (None, None)

    pos_level = args.pos_level if args.pos_level is not None else auto_pos
    neg_level = args.neg_level if args.neg_level is not None else auto_neg
    display_potential_stats = potential_statistics(display_potential, valid_mask=valid_mask)
    raw_potential_stats = potential_statistics(potential, valid_mask=None)

    dx_file = outdir / "pocket_potential.dx"
    write_opendx(grid, display_potential, dx_file)

    positive_hotspot_dx = None
    negative_hotspot_dx = None
    hotspot_records = []
    if args.clean_map:
        if pos_level is not None:
            pos_hotspot_values, pos_hotspots = extract_hotspots(
                grid,
                display_potential,
                valid_mask,
                kind="positive",
                level=pos_level,
                max_count=args.hotspot_count,
                min_size=args.hotspot_min_size,
            )
            positive_hotspot_dx = outdir / "positive_hotspots.dx"
            write_opendx(grid, pos_hotspot_values, positive_hotspot_dx)
            hotspot_records.extend(pos_hotspots)

        if neg_level is not None:
            neg_hotspot_values, neg_hotspots = extract_hotspots(
                grid,
                display_potential,
                valid_mask,
                kind="negative",
                level=neg_level,
                max_count=args.hotspot_count,
                min_size=args.hotspot_min_size,
            )
            negative_hotspot_dx = outdir / "negative_hotspots.dx"
            write_opendx(grid, neg_hotspot_values, negative_hotspot_dx)
            hotspot_records.extend(neg_hotspots)

    probe_results = {}
    probe_files = {}
    probe_hotspot_files = {}
    probe_hotspot_records = {}
    if args.probe_maps:
        probe_atoms = pocket_source_atoms if args.map_source.startswith("pocket-") else source_atoms
        probe_results = compute_probe_maps(
            grid,
            probe_atoms,
            valid_mask=valid_mask,
            percentile=args.probe_percentile,
            hbond_weight=args.probe_hbond_weight,
            hbond_r0=args.probe_hbond_distance,
            histidine_ch_weight=args.probe_his_ch_weight,
            hydrophobic_weight=args.probe_hydrophobic_weight,
            clash_weight=args.probe_clash_weight,
        )
        for probe_name, result in probe_results.items():
            probe_dx = outdir / f"{probe_name}.dx"
            write_opendx(grid, result.values, probe_dx)
            probe_files[probe_name] = str(probe_dx)

            if result.favorable_level is None:
                probe_hotspot_records[probe_name] = []
                continue
            hotspot_values, records = extract_hotspots(
                grid,
                result.values,
                valid_mask,
                kind="negative",
                level=abs(result.favorable_level),
                max_count=args.probe_hotspot_count,
                min_size=args.probe_hotspot_min_size,
            )
            hotspot_dx = outdir / f"{probe_name}_hotspots.dx"
            write_opendx(grid, hotspot_values, hotspot_dx)
            probe_hotspot_files[probe_name] = str(hotspot_dx)
            probe_hotspot_records[probe_name] = records

    # Binding-site receptor demand features.
    pocket_protein_atoms = atoms_within_ligand_radius(
        protein_atoms,
        ligand_atoms,
        radius=args.pocket_radius,
    )
    receptor_features = annotate_protein_binding_site_features(pocket_protein_atoms)

    hydrophobic_contacts = detect_hydrophobic_contacts(
        pocket_protein_atoms,
        ligand_atoms,
        cutoff=args.hydrophobic_cutoff,
    )
    hbond_candidates = detect_hbond_contact_candidates(
        pocket_protein_atoms,
        ligand_atoms,
        cutoff=args.hbond_cutoff,
    )

    feature_pdb = outdir / "receptor_features.pdb"
    write_feature_pdb(feature_pdb, receptor_features)

    hotspot_pdb = None
    if hotspot_records:
        hotspot_pdb = outdir / "electrostatic_hotspots.pdb"
        write_hotspot_pdb(hotspot_pdb, hotspot_records)

    report_json = outdir / "pocket_features.json"
    write_json_report(
        report_json,
        features=receptor_features,
        hydrophobic_contacts=hydrophobic_contacts,
        hbond_candidates=hbond_candidates,
        grid=grid,
        parameters=vars(args),
        map_info={
            "source_atom_count": len(source_atoms),
            "pocket_source_atom_count": len(pocket_source_atoms),
            "raw_dx_file": str(raw_dx_file) if raw_dx_file else None,
            "display_dx_file": str(dx_file),
            "mask": mask_report,
            "potential_statistics": {
                "display_map": display_potential_stats,
                "raw_map": raw_potential_stats,
            },
            "visualization": {
                "auto_levels": bool(auto_level_requested),
                "positive_percentile": float(args.hotspot_percentile if args.clean_map else args.pos_percentile),
                "negative_percentile": float(args.hotspot_percentile if args.clean_map else args.neg_percentile),
                "positive_level": float(pos_level) if pos_level is not None else None,
                "negative_level": -float(neg_level) if neg_level is not None else None,
                "clean_map": bool(args.clean_map),
                "hotspot_count": int(args.hotspot_count),
                "hotspot_min_size": int(args.hotspot_min_size),
            },
            "electrostatic_hotspots": [
                {
                    "kind": h.kind,
                    "rank": h.rank,
                    "centroid": h.centroid,
                    "peak_xyz": h.peak_xyz,
                    "peak_value": h.peak_value,
                    "mean_value": h.mean_value,
                    "size": h.size,
                    "level": h.level,
                }
                for h in hotspot_records
            ],
            "probe_maps": {
                name: {
                    **probe_result_to_dict(result),
                    "dx_file": probe_files.get(name),
                    "hotspot_dx_file": probe_hotspot_files.get(name),
                    "hotspots": [
                        {
                            "rank": h.rank,
                            "centroid": h.centroid,
                            "peak_xyz": h.peak_xyz,
                            "peak_value": h.peak_value,
                            "mean_value": h.mean_value,
                            "size": h.size,
                            "level": h.level,
                        }
                        for h in probe_hotspot_records.get(name, [])
                    ],
                }
                for name, result in probe_results.items()
            },
        },
    )

    pml_file = outdir / "view_pymol.pml"
    write_pymol_script(
        pml_file,
        protein_pdb=str(prepared_protein),
        ligand_file=ligand_file_for_pymol,
        dx_file=str(dx_file),
        feature_pdb=str(feature_pdb),
        pos_level=pos_level,
        neg_level=neg_level,
        clean_map=args.clean_map,
        positive_hotspot_dx=str(positive_hotspot_dx) if positive_hotspot_dx else None,
        negative_hotspot_dx=str(negative_hotspot_dx) if negative_hotspot_dx else None,
        hotspot_pdb=str(hotspot_pdb) if hotspot_pdb else None,
        potential_stats=display_potential_stats,
        probe_files=probe_files,
        probe_hotspot_files=probe_hotspot_files,
        probe_levels={
            name: result.favorable_level
            for name, result in probe_results.items()
        },
    )

    print("pocket-emap v0.1 finished.")
    print(f"Output directory: {outdir}")
    print(f"OpenDX map: {dx_file}")
    print(f"Feature report: {report_json}")
    print(f"PyMOL script: {pml_file}")
    print("")
    print("Open in PyMOL with:")
    print(f"  @{pml_file}")


if __name__ == "__main__":
    main()
