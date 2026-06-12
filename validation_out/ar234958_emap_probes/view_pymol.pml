reinitialize

load validation_out/ar234958_emap_probes/prepared_protein.pdb, protein
load validation_out/ar234958_emap_probes/ligand_charged.sdf, ligand
load validation_out/ar234958_emap_probes/pocket_potential.dx, pot
load validation_out/ar234958_emap_probes/receptor_features.pdb, receptor_features
load validation_out/ar234958_emap_probes/electrostatic_hotspots.pdb, electrostatic_hotspots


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

# Potential statistics for loaded display map, units kJ mol^-1 e^-1.
# all values: count=23057, min=-219.46534717674865, max=86.52591673185357, median=-6.210461198674177
# positive values: count=8687, min=0.000278355384675798, max=86.52591673185357, median=12.395787419851672
# negative values signed: count=14370, min=-219.46534717674865, max=-0.0034269811678221754, median=-15.437807041035864
# negative values abs, use for neg-level magnitude: count=14370, min=0.0034269811678221754, max=219.46534717674865, median=15.437807041035864


load validation_out/ar234958_emap_probes/positive_hotspots.dx, positive_hotspots
isomesh pos_hotspot_mesh, positive_hotspots, 37.6751
color blue, pos_hotspot_mesh
isosurface pos_hotspot_surface, positive_hotspots, 37.6751
color blue, pos_hotspot_surface
set transparency, 0.45, pos_hotspot_surface


load validation_out/ar234958_emap_probes/negative_hotspots.dx, negative_hotspots
isomesh neg_hotspot_mesh, negative_hotspots, -64.6037
color red, neg_hotspot_mesh
isosurface neg_hotspot_surface, negative_hotspots, -64.6037
color red, neg_hotspot_surface
set transparency, 0.45, neg_hotspot_surface


show spheres, electrostatic_hotspots
set sphere_scale, 0.55, electrostatic_hotspots
select positive_electrostatic_hotspots, electrostatic_hotspots and resn EPO
select negative_electrostatic_hotspots, electrostatic_hotspots and resn ENE
color blue, positive_electrostatic_hotspots
color red, negative_electrostatic_hotspots


# Probe maps use arbitrary score units; lower/more negative is more favorable.
load validation_out/ar234958_emap_probes/donor_probe.dx, donor_probe
disable donor_probe
# donor_probe: ligand donor probe; favorable near receptor acceptors
load validation_out/ar234958_emap_probes/donor_probe_hotspots.dx, donor_probe_hotspots
isomesh donor_probe_hotspot_mesh, donor_probe_hotspots, -5.4409
color cyan, donor_probe_hotspot_mesh
isosurface donor_probe_hotspot_surface, donor_probe_hotspots, -5.4409
color cyan, donor_probe_hotspot_surface
set transparency, 0.50, donor_probe_hotspot_surface
load validation_out/ar234958_emap_probes/acceptor_probe.dx, acceptor_probe
disable acceptor_probe
# acceptor_probe: ligand acceptor probe; favorable near receptor donors, including weak histidine C-H donors
load validation_out/ar234958_emap_probes/acceptor_probe_hotspots.dx, acceptor_probe_hotspots
isomesh acceptor_probe_hotspot_mesh, acceptor_probe_hotspots, -5.5340
color magenta, acceptor_probe_hotspot_mesh
isosurface acceptor_probe_hotspot_surface, acceptor_probe_hotspots, -5.5340
color magenta, acceptor_probe_hotspot_surface
set transparency, 0.50, acceptor_probe_hotspot_surface
load validation_out/ar234958_emap_probes/hydrophobic_probe.dx, hydrophobic_probe
disable hydrophobic_probe
# hydrophobic_probe: hydrophobic carbon-like probe; favorable near receptor hydrophobic atoms
load validation_out/ar234958_emap_probes/hydrophobic_probe_hotspots.dx, hydrophobic_probe_hotspots
isomesh hydrophobic_probe_hotspot_mesh, hydrophobic_probe_hotspots, -15.0503
color yelloworange, hydrophobic_probe_hotspot_mesh
isosurface hydrophobic_probe_hotspot_surface, hydrophobic_probe_hotspots, -15.0503
color yelloworange, hydrophobic_probe_hotspot_surface
set transparency, 0.50, hydrophobic_probe_hotspot_surface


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
