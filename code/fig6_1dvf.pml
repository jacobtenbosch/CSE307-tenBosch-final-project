delete all
fetch 1dvf, type=pdb, async=0
hide everything
bg_color white
set orthoscopic, 0
set depth_cue, 0
set specular, 0
set ray_shadows, 0
set_color paperblue, [0.00, 0.68, 0.88]
set_color papergreen, [0.17, 0.65, 0.24]
set_color paperred, [0.97, 0.33, 0.20]
select back, 1dvf and polymer and chain A+B
select front, 1dvf and polymer and chain C+D
select iwat, 1dvf and solvent and ((chain A and resi 1097+1156) or (chain B and resi 1011+1041+1096+1119+1131) or (chain C and resi 1028+1090+1141) or (chain D and resi 1002+1006+1029+1044+1058))
show cartoon, back or front
cartoon tube
set cartoon_tube_radius, 0.62
set cartoon_flat_sheets, 0
set cartoon_fancy_helices, 0
set cartoon_smooth_loops, 0
color papergreen, back
color paperblue, front
show spheres, iwat
color paperred, iwat
set sphere_scale, 0.7, iwat
create surf, back
hide everything, surf
show surface, surf
set surface_carve_selection, front, surf
set surface_carve_cutoff, 4.5, surf
set surface_quality, 1
rebuild
set_view (0.0720, 0.9939, -0.0839, 0.4850, -0.1084, -0.8678, -0.8715, 0.0218, -0.4898, 2.8653, -1.7953, -385.7488, 19.9568, -14.9614, 0.3181, 325.7488, 445.7488, -9.8074)
