delete all
fetch 1cho, type=pdb, async=0
hide everything
bg_color white
set orthoscopic, 0
set depth_cue, 0
set specular, 0
set ray_shadows, 0
set_color paperblue, [0.00, 0.68, 0.88]
set_color papergreen, [0.17, 0.65, 0.24]
set_color paperred, [0.97, 0.33, 0.20]
select back, 1cho and polymer and chain E+F+G
select front, 1cho and polymer and chain I
select iwat, 1cho and solvent and ((chain F and resi 164+165) or (chain G and resi 250+252+258+264+278+289+295+302) or (chain I and resi 57+61+66+76+82+83+90+92+93))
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
set surface_carve_cutoff, 4.0, surf
set surface_quality, 1
rebuild
set_view (0.8582, 0.4851, 0.1682, 0.1763, 0.0292, -0.9839, -0.4822, 0.8740, -0.0605, 2.0918, 2.0627, -331.0846, -13.5260, 10.2022, -11.7208, 271.0846, 391.0846, -10.5006)
