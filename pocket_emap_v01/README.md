# pocket-emap v0.1

A minimal Coulombic electrostatic map generator for protein-ligand binding sites.

## What v0.1 does

Input:

- protein PDB file
- ligand SDF file with 3D coordinates
- ligand-centered pocket box
- ligand charge model:
  - `gasteiger` using RDKit
  - `ambertools-am1bcc` using AmberTools `antechamber` with GAFF2 atom typing and AM1-BCC charges
- protein charge model:
  - `amber14sb` using OpenMM's AMBER14 force-field XML files

Output:

- `pocket_potential.dx` — OpenDX electrostatic potential map
- `positive_hotspots.dx` and `negative_hotspots.dx` — optional clean-map hotspot volumes
- `donor_probe.dx`, `acceptor_probe.dx`, `hydrophobic_probe.dx` — optional probe-score maps
- `donor_probe_hotspots.dx`, `acceptor_probe_hotspots.dx`, `hydrophobic_probe_hotspots.dx` — optional probe-score hotspot volumes
- `prepared_protein.pdb` — OpenMM-prepared protein, usually with hydrogens added
- `ligand_charged.sdf` or `ligand_am1bcc.mol2`
- `pocket_features.json` — receptor-side interaction demand map
- `electrostatic_hotspots.pdb` — optional positive/negative hotspot centroids
- `view_pymol.pml` — PyMOL visualization script

## Scientific model

v0.1 computes a fixed-charge Coulombic electrostatic potential on a 3D grid:

```text
phi(r) = 138.935456 / dielectric * sum_i(q_i / r_i_nm)
```

The output unit is approximately `kJ mol^-1 e^-1`, because it is the electrostatic energy of a +1e probe at each grid point.

This is **not** a Poisson-Boltzmann solver and is **not** a replacement for APBS. It is a first pocket-aware molecular-mechanics electrostatic field.

## Installation

Recommended: use conda/mamba.

```bash
mamba create -n pocket-emap -c conda-forge python=3.11 rdkit openmm numpy scipy
mamba activate pocket-emap
pip install -e .
```

Optional, for GAFF2 + AM1-BCC ligand charges:

```bash
mamba install -c conda-forge ambertools
```

## Usage

Basic RDKit/Gasteiger ligand charges:

```bash
python -m pocket_emap.cli \
  --protein receptor.pdb \
  --ligand ligand.sdf \
  --outdir emap_out \
  --ligand-charge gasteiger \
  --protein-charge amber14sb \
  --map-source protein \
  --spacing 0.5 \
  --padding 6.0 \
  --dielectric 4.0
```

GAFF2 + AM1-BCC ligand charges with AmberTools:

```bash
python -m pocket_emap.cli \
  --protein receptor.pdb \
  --ligand ligand.sdf \
  --outdir emap_out \
  --ligand-charge ambertools-am1bcc \
  --protein-charge amber14sb \
  --map-source protein
```

Cleaner pocket-local hotspot map:

```bash
python -m pocket_emap.cli \
  --protein receptor.pdb \
  --ligand ligand.sdf \
  --outdir emap_out_clean \
  --ligand-charge gasteiger \
  --protein-charge amber14sb \
  --map-source pocket-protein \
  --source-radius 10.0 \
  --clean-map \
  --grid-radius 10.0 \
  --spacing 0.5 \
  --padding 6.0 \
  --dielectric 4.0 \
  --hotspot-percentile 95 \
  --hotspot-count 5
```

Optional donor/acceptor/hydrophobic probe maps:

```bash
python -m pocket_emap.cli \
  --protein receptor.pdb \
  --ligand ligand.sdf \
  --outdir emap_out_probes \
  --map-source pocket-protein \
  --source-radius 10.0 \
  --clean-map \
  --grid-radius 10.0 \
  --probe-maps \
  --probe-percentile 95
```

Then in PyMOL:

```pml
@emap_out/view_pymol.pml
```

## Interpretation

The electrostatic contours show the receptor potential:

- positive contour: region favorable for negative ligand groups
- negative contour: region favorable for positive ligand groups

The receptor feature pseudoatoms annotate binding-site demand:

- protein H-bond donor → receptor wants ligand H-bond acceptor
- protein H-bond acceptor → receptor wants ligand H-bond donor
- protein positive atom/group → receptor wants ligand anionic/negative group
- protein negative atom/group → receptor wants ligand cationic/positive group
- hydrophobic protein region → receptor wants ligand hydrophobic group

## Clean-map mode

`--clean-map` reduces visual clutter by:

- using only the selected pocket-local source atoms when `--map-source pocket-protein` or `pocket-complex` is used
- masking the display map to a ligand-centered sphere
- masking grid points that are too far from the selected pocket protein atoms
- computing contour levels from the actual positive and negative map percentiles
- clustering the strongest positive and negative regions into hotspot volumes

The `.dx` file is still rectangular because OpenDX stores regular volumetric grids as boxes. Spherical and receptor-surface restrictions are encoded by setting values outside the selected display region to zero. Avoid contour levels near zero for masked maps.

## Probe maps

`--probe-maps` adds three optional probe-score grids:

- `donor_probe.dx`: ligand donor probe, favorable near receptor H-bond acceptors
- `acceptor_probe.dx`: ligand acceptor probe, favorable near receptor H-bond donors, including weak histidine C-H donor candidates
- `hydrophobic_probe.dx`: hydrophobic carbon-like probe, favorable near receptor hydrophobic atoms

These are distance-based probe scores in arbitrary units; lower and more negative values are more favorable. They include a van der Waals overlap steric penalty, but they are not full Lennard-Jones force-field energies and are not calibrated MOE scores.

## Limitations

- Input protein must be mostly standard residues for AMBER14SB assignment.
- Ligand must have 3D coordinates.
- Protein protonation is handled by OpenMM's `Modeller.addHydrogens`; serious work needs careful pH/protonation treatment.
- Histidine state should be checked manually.
- Metals, cofactors, covalent ligands, nonstandard residues, and membrane-specific electrostatics are not solved in v0.1.
- Hydrophobic interactions are simple distance-based contacts, not an energetic hydrophobic free-energy model.
