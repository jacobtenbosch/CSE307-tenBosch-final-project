delete all
fetch 1jtg, type=pdb, async=0
hide everything
bg_color white
set orthoscopic, 0
set depth_cue, 0
set specular, 0
set ray_shadows, 0
set_color paperblue, [0.00, 0.68, 0.88]
set_color papergreen, [0.17, 0.65, 0.24]
set_color paperred, [0.97, 0.33, 0.20]
select back, 1jtg and polymer and chain A
select front, 1jtg and polymer and chain B
select iwat, ((1jtg and solvent) within 4.2 of back) and ((1jtg and solvent) within 4.2 of front)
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
orient back or front
