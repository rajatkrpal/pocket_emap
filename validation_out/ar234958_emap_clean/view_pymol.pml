reinitialize

load validation_out/ar234958_emap_clean/prepared_protein.pdb, protein
load validation_out/ar234958_emap_clean/ligand_charged.sdf, ligand
load validation_out/ar234958_emap_clean/pocket_potential.dx, pot
load validation_out/ar234958_emap_clean/receptor_features.pdb, receptor_features
load validation_out/ar234958_emap_clean/electrostatic_hotspots.pdb, electrostatic_hotspots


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
# all values: count=22959, min=-215.82683899666088, max=86.65927456116869, median=-4.602010865019449
# positive values: count=9257, min=0.0015048442022350624, max=86.65927456116869, median=10.67625172051812
# negative values signed: count=13702, min=-215.82683899666088, max=-0.0017654469932733374, median=-14.476092908177467
# negative values abs, use for neg-level magnitude: count=13702, min=0.0017654469932733374, max=215.82683899666088, median=14.476092908177467


load validation_out/ar234958_emap_clean/positive_hotspots.dx, positive_hotspots
isomesh pos_hotspot_mesh, positive_hotspots, 37.2189
color blue, pos_hotspot_mesh
isosurface pos_hotspot_surface, positive_hotspots, 37.2189
color blue, pos_hotspot_surface
set transparency, 0.45, pos_hotspot_surface


load validation_out/ar234958_emap_clean/negative_hotspots.dx, negative_hotspots
isomesh neg_hotspot_mesh, negative_hotspots, -64.4698
color red, neg_hotspot_mesh
isosurface neg_hotspot_surface, negative_hotspots, -64.4698
color red, neg_hotspot_surface
set transparency, 0.45, neg_hotspot_surface


show spheres, electrostatic_hotspots
set sphere_scale, 0.55, electrostatic_hotspots
select positive_electrostatic_hotspots, electrostatic_hotspots and resn EPO
select negative_electrostatic_hotspots, electrostatic_hotspots and resn ENE
color blue, positive_electrostatic_hotspots
color red, negative_electrostatic_hotspots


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
