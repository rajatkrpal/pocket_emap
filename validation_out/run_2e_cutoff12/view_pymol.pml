reinitialize

load validation_out/run_2e_cutoff12/prepared_protein.pdb, protein
load validation_out/run_2e_cutoff12/ligand_charged.sdf, ligand
load validation_out/run_2e_cutoff12/pocket_potential.dx, pot
load validation_out/run_2e_cutoff12/receptor_features.pdb, receptor_features

hide everything
show cartoon, protein
color gray70, protein
show sticks, ligand
color orange, ligand
show spheres, receptor_features
set sphere_scale, 0.35, receptor_features

# Electrostatic contour map.
# Positive receptor potential: favorable for negative ligand groups.
isomesh pos_potential_mesh, pot, 50.0000
color blue, pos_potential_mesh

# Negative receptor potential: favorable for positive ligand groups.
isomesh neg_potential_mesh, pot, -150.0000
color red, neg_potential_mesh

# Optional solid transparent surfaces.
isosurface pos_potential_surface, pot, 50.0000
color blue, pos_potential_surface
set transparency, 0.65, pos_potential_surface

isosurface neg_potential_surface, pot, -150.0000
color red, neg_potential_surface
set transparency, 0.65, neg_potential_surface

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
