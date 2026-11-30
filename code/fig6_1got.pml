delete all
fetch 1got, type=pdb, async=0
hide everything
bg_color white
set orthoscopic, 0
set depth_cue, 0
set specular, 0
set ray_shadows, 0
set_color paperblue, [0.00, 0.68, 0.88]
set_color papergreen, [0.17, 0.65, 0.24]
set_color paperred, [0.97, 0.33, 0.20]
select back, 1got and polymer and chain A
select front, 1got and polymer and chain B+G
select iwat, 1got and solvent and ((chain A and resi 367+394+426+438+459+489+493+506+523+527+537+554+560+599+662+692) or (chain B and resi 378+389+398+399+403+410+417+424+429+437+446+460+462+470+478+480+496+500+546))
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
set_view (0.4460, -0.5463, 0.7089, -0.4517, -0.8212, -0.3486, 0.7726, -0.1648, -0.6131, -0.7959, -0.4851, -428.5412, 31.4017, 31.3162, 17.6927, 368.5412, 488.5412, -11.9640)
