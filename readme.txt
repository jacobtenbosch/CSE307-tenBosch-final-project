================================================================================
Reproduction of Lo Conte, Chothia & Janin (1999)
"The Atomic Structure of Protein-Protein Recognition Sites"
J. Mol. Biol. 285, 2177-2198                                  (OriginalPaper.pdf)

CSE 307 Structural Bioinformatics final project - Jacob ten Bosch
Slides: CSE307-tenBosch-finalPresentation.pdf
================================================================================

CONTENTS
  1. Overview and verdict
  2. Folder map
  3. Setting up (Python, HBPLUS)
  4. Running the whole project
  5. How each phase is reproduced
  6. Every file in code/ : role, command, expected output
  7. The data/ folder
  8. Limitations


--------------------------------------------------------------------------------
1. OVERVIEW AND VERDICT
--------------------------------------------------------------------------------
The paper describes the interfaces of 75 protein-protein complexes. This project
recomputes its analyses from the PDB structures for 72 of them (the other three,
*1-*3, were private co-ordinates that were never deposited).

Mean over complexes                          This work        Paper
------------------------------------------------------------------------------
Interface area B, A^2 (s.d.)                 1903 (754)       1940 (760)
Interface atoms per interface                216              211
Contact atoms, fraction of number / area     0.52 / 0.77      0.51 / 0.76
Buried atoms, fraction of number / area      0.23 / 0.23      0.35 / 0.26
Non-polar / neutral polar / charged, % area  55 / 29 / 15     56 / 29 / 15
Hydrogen bonds per interface                 10.1             10.1
Interface waters, same 35 complexes          17.8             18.0
V/Vo   (buried atoms)                        0.998            1.01
V'/Vo  (with water, high resolution)         1.008            1.00

The paper's main conclusions are recovered: most interfaces bury 1200-2000 A^2,
about half of the interface atoms make contacts and carry three quarters of the
area, there are about ten hydrogen bonds and about one water per 100 A^2, and
buried interface atoms are packed like the protein interior. Two results are NOT
reproduced as well: the fraction of fully buried atoms, and the split of
hydrogen bonds into "charged" and "neutral". No parameter was adjusted to move
any result towards the paper.


--------------------------------------------------------------------------------
2. FOLDER MAP
--------------------------------------------------------------------------------
  runProject.py            runs the whole reproduction (no arguments)
  readme.txt               this file
  requirements.txt         pinned Python packages (for venv + pip)
  environment.yml          the same environment for conda
  OriginalPaper.pdf        the paper being reproduced
  CSE307-tenBosch-finalPresentation.pdf   final presentation slides
  code/                    all scripts (section 6)
  data/                    all inputs (section 7); no script writes here
  outputs/                 empty in the repository; everything generated goes here
      results/             result tables (CSV) and run reports (Markdown)
      results/tables/      the paper's tables, this work beside the paper
      figures/             figures and the 3D viewer
      logs/                per-script audit logs and one log per pipeline stage
      cache/               intermediate geometry; safe to delete


--------------------------------------------------------------------------------
3. SETTING UP
--------------------------------------------------------------------------------
3.1 Python 3.14.6 and packages. Use either of the following, from the repository
folder (internet needed for this step only).

  A) venv + pip (macOS / Linux)
        python3.14 -m venv venv
        source venv/bin/activate
        python -m pip install -r requirements.txt
     On Windows:  py -3.14 -m venv venv  ,  venv\Scripts\activate  , then the
     same pip command.

  B) conda
        conda env create -f environment.yml
        conda activate bioe307-ppi

  A C compiler is needed because freesasa 2.2.1 is compiled during installation
  (no ready-made build existed for Python 3.14). macOS: "xcode-select --install"
  once. Linux: gcc (e.g. build-essential). Windows: Microsoft C++ Build Tools.
  Both A and B were tested from scratch on macOS (Apple M1 Pro); Windows and
  Linux were not tested.
  Versions: numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, matplotlib 3.11.2,
  freesasa 2.2.1, requests 2.34.2.

3.2 HBPLUS is REQUIRED (version 3.2 was used).
  HBPLUS (McDonald & Thornton, 1994), the hydrogen-bond program the paper used,
  is licensed software, so neither the program nor its source or output files
  are in this repository. runProject.py looks for it in this order:
      1. the environment variable HBPLUS_EXE (full path of the executable)
      2. a program called hbplus (or hbplus.exe) on the PATH
      3. ~/hbplus_build/hbplus
  and stops at once, listing these places, if it is in none of them. For a copy
  installed elsewhere:  export HBPLUS_EXE=/full/path/to/hbplus

  HOW TO DOWNLOAD AND INSTALL THE HBPLUS PROGRAM (if it is not installed)
  Download site, run by HBPLUS co-author Roman Laskowski:
      https://github.com/RomanLas/HBPLUS

  macOS / Linux (needs internet and a C compiler). Type these in a terminal, in
  any folder where you want to keep HBPLUS:
        curl -L -O https://github.com/RomanLas/HBPLUS/raw/0bd4df6aab49054322c23c4dcfcc07075a84bc05/hbplus.tar.gz
        tar -xzf hbplus.tar.gz
        cd hbplus
        make
        export HBPLUS_EXE="$PWD/hbplus"
  Then, in the same terminal, go to this repository's folder and run
  python runProject.py . (A new terminal needs the export line again, with the
  full path of the hbplus program.)
  If make fails, the authors give these two commands instead:
        gcc -c *.c
        gcc -o hbplus hbp_gen.o hbp_inpdb.o hbp_findh.o hbp_hhb.o hbp_qnh.o hbp_main.o -lm

  Windows (not tested here): download
      https://github.com/RomanLas/HBPLUS/raw/0bd4df6aab49054322c23c4dcfcc07075a84bc05/winhbplus.zip
  extract it, and set HBPLUS_EXE to the full path of the extracted hbplus.exe.

  Terms: the program's manual says it is for academic users who have signed the
  authors' confidentiality agreement (confid.txt in the downloaded folder).
  The source files in this download are identical to those used for this
  project (tested on macOS). The authors' web page calls it version 3.06; the
  program built from these files reports itself as version 3.2.

3.3 PyMOL is optional. If found (PYMOL_EXE, "pymol" on the PATH, or the standard
macOS application), an extra rendering of three Figure 6 panels is made;
otherwise that step is skipped with a message.


--------------------------------------------------------------------------------
4. RUNNING THE WHOLE PROJECT
--------------------------------------------------------------------------------
From the folder that contains code/ and data/, with the environment active:

        python runProject.py

No arguments, no prompts, no internet. Runtime: about 6-7 minutes on an Apple
M1 Pro, about 12 when the computer is busy, longer if it sleeps during the run.
Expected screen output (times vary):

        preflight ok: Python 3.14.6, 72 complexes, 365 listed monomers, HBPLUS found (hbplus)
        20 stages; roughly 7-11 minutes on a recent laptop.

        [ 1/20] code/compute_interface_areas.py --sensitivity  (about 60 s) ...
                done in 59 s   (elapsed 66 s)
        ...
        Finished successfully in ... minutes. All tests passed.

Stages in order (data flows downwards):
   script                                    phase
   compute_interface_areas --sensitivity     2
   classify_atoms                            3
   chemical_composition                      4
   hbond_interface                           5a
   interface_waters                          5b
   voronoi_vo                                6
   voronoi_packing                           6
   voronoi_packing --rule both               6
   plot_atom_classes                         3
   plot_chemical_character                   4
   make_tables                               tables of phases 2-6
   make_figures --render-fig6                figures of phases 2-6
   make_fig6_viewer                          5b (3D view)
   seven test_*.py checks

Phase 1 (downloading the structures) is already done: its files are in data/.
If a stage fails, or a complex cannot be processed, the run stops and names the
script and its log in outputs/logs/ (one stageNN_<script>.log per stage). To
regenerate everything, delete the contents of outputs/ and run again.


--------------------------------------------------------------------------------
5. HOW EACH PHASE IS REPRODUCED
--------------------------------------------------------------------------------
In file names, {csv,md,png} means one file per ending. Figures also have a PDF
of the same name unless marked "PNG only". Wide table pictures are split into
_part1.png and _part2.png. Colours in the grouped histograms: blue =
protease-inhibitor (24), orange = antibody-antigen (17), green = others (31).

The last two scripts, make_tables.py and make_figures.py, collect the results of
phases 2-6 into outputs/results/tables/ and outputs/figures/ with the paper's
values beside them. The quickest visual test is the set of
outputs/figures/supp_parity_*.png plots (B, nhb, nwat, nonpolar, V_over_Vo,
Vp_over_Vo): one point per complex, paper against this work; points on the
diagonal are exact reproductions.

----- Phase 1: dataset construction --------------------------------------------
Method: the 72 deposited structures of the paper's Table 1 are downloaded from
RCSB (fetch_structures.py). Each is split into the two interacting components
(assign_chains.py drafts the split; the draft was reviewed and edited by hand
into data/chain_assignments.csv, whose notes column explains the decisions).
Result: 72 of 75 complexes. 1a0o replaces 1a0b (the paper's code now names a
different molecule; 1a0o is the CheA-CheY structure) and 2jel replaces the
superseded 1jel. 3hfl and 1a2k are obsolete at RCSB but kept as cited. A new
download on 29 Nov 2026 gave files identical to data/raw_pdb/.
Group sizes differ from the paper: antibody-antigen 17 (19), enzyme complexes
8 (9).

----- Phase 2: interface area (ASA) --------------------------------------------
Method: accessible surface area (FreeSASA, Lee-Richards, probe 1.4 A, 100
slices, the paper's group radii); B = ASA(1) + ASA(2) - ASA(complex).
Outputs: outputs/results/interface_areas.csv (B per complex),
nslices_sensitivity.csv (B for 20-200 slices; it changes by only a few A^2);
outputs/results/tables/table1_complexes.{csv,md} and _part1/2.png (Table 1, with
the H-bond and water columns of phase 5);
table2_conformation_change.{csv,md,png} and table2_B_check.csv (Table 2);
outputs/figures/fig1_interface_area_histogram.png (Figure 1) and the working
version fig1_phase2_interface_area.png.
Reproduced: mean B 1903 (754) against 1940 (760); per complex r = 0.985, median
difference 0.8 %, 62 of 72 within 5 %. The 19 standard protease-inhibitor
complexes average 1501 (paper 1530), antibody-antigen 1668 (1680). Interfaces below 1200 / 1200-2000 / above
2000 A^2 number 4 / 49 / 19 here and 3 / 52 / 20 in the paper (75 complexes),
with the same main peak and long tail.
Deviations: B averages 38 A^2 lower (likely the different surface program and
today's PDB files; not tested separately). Largest: 1aip 1904 vs 2940 (the paper
appears to include both EF-Ts chains), 4cpa 1161 vs 1360 (copy selection), 2jel
1529 vs 1360 (different entry). In Table 2 the "type of change" text is
TRANSCRIBED from the paper, not computed; only B is this work's. 18 of the 19
available complexes there exceed the paper's 2000 A^2 cut (1aip does not).

----- Phase 3: atom classification (A/B/C) -------------------------------------
Method: an interface atom loses accessible area on binding; a contact atom lies
within (sum of radii + 0.5 A) of a partner atom; a buried atom is accessible
when free and has zero area in the complex. Classes: A peripheral, B buried,
C contact only.
Outputs: outputs/results/atom_classes.csv (one row per atom),
atom_class_per_complex.csv, atom_class_table3.csv, atom_class_run_report.md;
outputs/results/tables/table3_atom_classes.{csv,md,png} (Table 3);
outputs/figures/fig2_atom_classes_schematic.png (Figure 2, original redrawing
from the mean counts over all 72 complexes), fig2_atom_class_fractions.png and
its copy fig2_supp_atom_class_fractions.png (PNG only).
Reproduced: 216 interface atoms per interface (paper 211); contact atoms 0.52 of
the number and 0.77 of the area (0.51, 0.76); side chains 0.80 of the area
(0.80); protease-inhibitors have the most contact and buried atoms.
Deviations: the buried fraction is NOT reproduced (0.23 vs 0.35 by number, 0.23
vs 0.26 by area). The cause has not been established; plausible factors are the
surface program and how strictly "zero area" is applied (here below 0.000001
A^2). It also affects phases 4 and 6. Table 3 "buried with water" rows are NOT
COMPUTED (paper values shown). 1487 buried atoms fail the contact test; they are
listed in outputs/logs/atom_class_anomalies.csv and not reassigned.

----- Phase 4: chemical character and amino-acid composition -------------------
Method: each interface atom is non-polar, neutral polar or charged (an
atom-level rule of this project; the paper assigns chemical groups), and area is
summed by class and by residue type. Distances between compositions follow the
paper's Figure 4.
Outputs (outputs/results/): chemical_character_per_complex.csv,
chemical_character_table6.csv, aa_composition_per_complex.csv,
aa_composition_table4.csv, aa_distances.csv, chemical_run_report.md;
outputs/results/tables/table4_aa_composition.{csv,md} and _part1/2.png (Table 4;
Table 6 is listed in phase 6); outputs/figures/
fig3_chemical_character_histograms.png (Figure 3), fig3_supp_chemical_character_2pct.png,
fig3_phase4_chemical_character.png, fig4_amino_acid_distances.png (Figure 4),
fig4_supp_interface_vs_surface.png.
Reproduced: 55.3 / 29.3 / 14.9 % non-polar / neutral polar / charged (paper
55.8 / 28.8 / 14.8), per complex r = 0.97 / 0.98 / 0.98. Arg is the largest
contributor to interfaces (10.4 %, paper 10.1), Lys is depleted, aromatics are
enriched (21.9 vs 8.9 % on the surface; paper 21 vs 8). Composition distances:
surface-interface 2.55 (2.6), interface-oligomer interior 2.66 (2.6). The
distances between oligomer columns use only the paper's numbers, so they check
the formula and are not an independent reproduction.
Deviations: buried atoms are 58.8 % non-polar by area (paper 63).

----- Phase 5a: interface hydrogen bonds ---------------------------------------
Method: HBPLUS with default criteria (D-A <= 3.9 A, H-A <= 2.5 A, angles >= 90
degrees); bonds between the two components are counted and classified.
Outputs: outputs/results/hbond_per_complex.csv, hbond_bonds.csv (every bond),
hbond_table5.csv, hbond_run_report.md, hbplus_raw/ (HBPLUS files);
outputs/results/tables/table5_polar_interactions.{csv,md,png} (Table 5).
Reproduced: mean 10.1 bonds (paper 10.1); identical for 59 of 72 complexes, r =
0.93. Main-main / main-side / side-side 0.25 / 0.40 / 0.35 (0.24 / 0.40 / 0.36),
salt bridges 0.135 (0.13), donor and acceptor groups within 0.02. In the 36
high-resolution structures there is one bond per 169 A^2 (paper 170).
Deviations: charged / neutral is NOT reproduced (0.47 / 0.53 vs 0.30 / 0.70). A
bond counts as charged here if either partner is a charged Arg, Lys, Asp or Glu
atom; the paper probably used a narrower rule that it does not state. Largest
outlier: 1mkw, 1 bond vs 14 (chain selection suspected, not proven).

----- Phase 5b: interface water molecules --------------------------------------
Method: a water counts if it is within (1.40 A + atom radius + 1.0 A) of atoms
of BOTH components; structures at the paper's resolution <= 2.4 A.
Outputs: outputs/results/water_per_complex.csv, water_interface_waters.csv,
water_run_report.md; outputs/figures/fig6_viewer.html (Figure 6, 3D).
Reproduced: mean 17.8 waters vs 18.0 on the same 35 complexes (36 are computed;
1jhl has no waters in its file and no paper value); 18 identical, all within 3,
r = 0.997; 0.92 waters per 100 A^2 (paper about 1).
Figure 6:
  * The project's panels in data/figure6_manual/ were MADE BY HAND in PyMOL. No
    code reproduces those exact images. They show Fig6_1cho.png 1CHO,
    Fig6_1dvf.png 1DVF, Fig6_BLIP.png 1JTG, Fig6_1got.png 1GOT.
  * SUBSTITUTION: the paper's fourth complex *3 (TEM-1 beta-lactamase - BLIP)
    was never deposited. PDB 1JTG, a different crystal structure of the same
    pair, is shown instead (chain A back, chain B front). It is used for display
    only and appears in no table or statistic.
  * To view in 3D, open outputs/figures/fig6_viewer.html in Google Chrome.
    Buttons choose the complex; drag rotates, scroll zooms, Shift-drag or
    right-drag moves, double-click resets. Blue and green = the two backbones,
    white-grey = contact surface of the green component, red = interface waters.
    It is a new rendering, not a copy of the PNGs.
  * Interface waters, here / paper: 1cho 19 / 17, 1dvf 15 / 15, 1got 35 / 36,
    1JTG 26 (paper *3: 31, not comparable). As in the paper, waters mostly ring
    the non-polar 1cho interface and spread across the more polar 1dvf one.
  * The AI-generated code/fig6_*.pml files were used while making the panels but
    do NOT recreate them: run headless, 1cho, 1dvf and 1got come out with a
    green surface, and 1jtg comes out at a very different angle.

----- Phase 6: packing density (Voronoi) ---------------------------------------
Method: V is the summed Voronoi volume (radical-plane construction) of the
buried interface atoms; Vo is the volume the same atom types occupy inside
monomeric proteins (364 structures). V/Vo = 1 means packed like a protein
interior. V'/Vo adds crystal waters as neighbours (high-resolution set).
Outputs (outputs/results/): vo_table_radical.csv, vo_table_bisector.csv,
vo_diagnostics.{csv,md}, voronoi_per_complex.csv, voronoi_group_stats.csv,
voronoi_rule_comparison.csv, voronoi_atoms.csv, voronoi_run_report.md, and the
same voronoi names ending _both_rules (comparison with the plain bisector
construction); outputs/results/tables/table6_chemical_character_packing.{csv,md}
and _part1/2.png, table6_chemical_character_packing_display.{csv,md} (Table 6);
outputs/figures/fig5_packing_density.png (Figure 5: (a) V/Vo; (b) V'/Vo, black =
buried atoms make up more than 60 % of the interface area) and
fig5_packing_density_both_rules.png.
Reproduced: V/Vo 0.998 (s.d. 0.027) vs 1.01 (0.02); range 0.933-1.067 (paper
0.95-1.07); all within 7 % of 1; V'/Vo on the same 35 complexes 1.007 vs 1.004;
per complex r = 0.81 (V/Vo) and 0.91 (V'/Vo). The radical rule agrees with the
paper better than the bisector rule (r 0.68 and 0.77).
Deviations: V/Vo is about 0.014 low, as expected with a different monomer set.
Because of the lower buried fraction (phase 3), fewer complexes exceed 60 % (9
of 35; paper 17 of 36), the V'/Vo peak is broader, and complexes with very few
buried atoms are noisy. The hand-written text copied into the reports
(data/reference/voronoi_recommendation.md) compares V'/Vo 1.008 with 1.004 on
"the same rows"; 1.008 is the mean of all 36, and on the same 35 it is 1.007.


--------------------------------------------------------------------------------
6. EVERY FILE IN code/ : ROLE, COMMAND, EXPECTED OUTPUT
--------------------------------------------------------------------------------
Type commands in the repository folder with the environment active, after one
full "python runProject.py" (many scripts read earlier results). Output files
are listed by phase in section 5. --only CODE ... limits a run to some PDB codes
and writes *.partial.* files, EXCEPT in hbond_interface.py (warning below).
--help lists each script's options.

----- Phase 1 (not part of runProject.py) --------------------------------------
fetch_structures.py - downloads the 72 structures (internet).
    python code/fetch_structures.py
  Expected: "[1/72] 2ptc: success ..." then "Success: 72 ... Failed: 0".
  Writes outputs/fetched_pdb/ and outputs/logs/fetch_log.csv.
assign_chains.py - drafts the two-component split from COMPND records. The
reviewed data/chain_assignments.csv is a fixed input.
    python code/assign_chains.py
  Expected: "Total complexes: 72" and "Draft written to:
  outputs/chain_assignments.draft.csv".

----- Phase 2 ------------------------------------------------------------------
compute_interface_areas.py - computes B for every complex.
    python code/compute_interface_areas.py --sensitivity
    python code/compute_interface_areas.py --only 2ptc 1tco
  Expected: "Complexes: 72, computed: 72, failed: 0" ... "Sanity checks passed."
  Also writes radius_fallback_log.csv, ligand_assignment_log.csv and
  modified_residue_log.csv in outputs/logs/.
plot_interface_areas.py - working histogram of B; defines the group colours.
    python code/plot_interface_areas.py
  Expected: "Plotted 72 complexes ... fig1_phase2_interface_area.png"

----- Phase 3 ------------------------------------------------------------------
classify_atoms.py - interface, contact and buried atoms.
    python code/classify_atoms.py
    python code/classify_atoms.py --only 2ptc 1tco
  Expected: "Complexes: 72, classified: 72, failed: 0", "Anomalies logged: 1487"
plot_atom_classes.py - class fractions by number and area, per group.
    python code/plot_atom_classes.py
  Expected: "... -> outputs/figures/fig2_atom_class_fractions.png"

----- Phase 4 ------------------------------------------------------------------
chemical_composition.py - chemical character, composition and distances.
    python code/chemical_composition.py
    python code/chemical_composition.py --only 2ptc 1tco
  Expected: one line per complex and "Results: outputs/results/
  chemical_character_table6.csv, ...". (--only may print a harmless division
  warning.) Also writes outputs/logs/chemical_fallback_log.csv.
plot_chemical_character.py - working version of Figure 3 with 2 % bins.
    python code/plot_chemical_character.py
  Expected: "Plotted 72 complexes -> ... fig3_phase4_chemical_character.png"

----- Phase 5 ------------------------------------------------------------------
hbond_interface.py - runs HBPLUS and classifies interface bonds.
    python code/hbond_interface.py
    python code/hbond_interface.py --only 1cho 2ptc
    python code/hbond_interface.py --hbplus ~/hbplus_build/hbplus
  Expected: "2ptc: Nhb= 12 paper=12 ..." and "Wrote results to outputs/results".
  Also writes outputs/logs/hbond_run_log.csv.
  WARNING: --only here OVERWRITES the full result files; rerun without it before
  making tables or running the tests.
interface_waters.py - interface water molecules.
    python code/interface_waters.py
    python code/interface_waters.py --only 1cho 2ptc
  Expected: "... 2ptc: Nwat= 18 paper=18 waters=157" ... "failed: 0".
  Also writes outputs/logs/water_run_log.csv.
make_fig6_viewer.py - writes the WebGL Figure 6.
    python code/make_fig6_viewer.py
    python code/make_fig6_viewer.py --only 1cho
  Expected: "wrote outputs/figures/fig6_viewer.html (12.9 MB)" (smaller with
  --only).
render_fig6.py - optional PyMOL renderings of 1cho, 1dvf, 1got from this run.
    python code/render_fig6.py
  Expected: "FIG6_DONE 1cho" etc.; without PyMOL "PyMOL not found; ... skipped".
  Writes outputs/figures/fig6/ (images, sessions, command files).
fig6_montage.py - joins those renderings (needs render_fig6.py first).
    python code/fig6_montage.py
  Expected: "outputs/figures/fig6_interface_renderings.png"
fit_fig6_view.py - one-off helper (2-3 minutes) that estimated the starting
camera of the 1JTG panel from its PNG.
    python code/fit_fig6_view.py
  Expected: "median offset between red areas and projected waters 2.1 pixels".
  Writes outputs/figures/fig6_view_fit_1jtg.json.
fig6_1cho.pml, fig6_1dvf.pml, fig6_1got.pml, fig6_1jtg.pml - AI-generated PyMOL
commands (phase 5b notes). Need PyMOL and internet; run from outputs/:
    cd outputs && pymol -cq ../code/fig6_1cho.pml && cd ..
    cd outputs && pymol -cq ../code/fig6_1dvf.pml && cd ..
    cd outputs && pymol -cq ../code/fig6_1got.pml && cd ..
    cd outputs && pymol -cq ../code/fig6_1jtg.pml && cd ..
  Expected: with -cq no window or image, only a downloaded <code>.pdb in
  outputs/; remove -cq to see the scene. Replace "pymol" with your executable
  (macOS: /Applications/PyMOL.app/Contents/MacOS/PyMOL).

----- Phase 6 ------------------------------------------------------------------
voronoi_vo.py - reference volumes Vo from data/vo_monomers/.
    python code/voronoi_vo.py
  Expected: "SKIPPED 4p3r: IndexError..." (intended, section 7), "monomers
  365/365" and one summary line per rule. Also writes outputs/logs/vo_run_log.csv
  and a cache in outputs/cache/vo/.
voronoi_packing.py - V/Vo and V'/Vo (needs phases 2, 3 and Vo).
    python code/voronoi_packing.py
    python code/voronoi_packing.py --rule both
    python code/voronoi_packing.py --only 1cho 2ptc
  Expected: "radical: V/Vo mean 0.9976 (sd 0.0274, n 72); V'/Vo mean 1.0083
  (sd 0.0233, n 36)". Also writes outputs/logs/voronoi_run_log.csv.
plot_packing.py - two-rule histograms (also called by --rule both).
    python code/plot_packing.py
  Expected: "Plotted 72 complexes -> ... fig5_packing_density_both_rules.png"
voronoi_select.py - how the monomer set was chosen (not in runProject.py;
internet). RCSB grows, so a new run does NOT return the committed set.
    python code/voronoi_select.py query
    python code/voronoi_select.py fetch
    python code/voronoi_select.py finalize
  Expected (29 Nov 2026): 8808 candidates; some "FAILED" lines for entries with
  no PDB-format file; "final monomer set: 365 entries". Writes only to
  outputs/vo_selection/.

----- Tables and figures (phases 2-6) ------------------------------------------
make_tables.py - builds Tables 1-6.
    python code/make_tables.py
    python code/make_tables.py --only table5
  Expected: "[table5] ['outputs/results/tables/table5_polar_interactions.png']"
make_figures.py - Figures 1-5, parity plots and, with PyMOL, Figure 6.
    python code/make_figures.py --render-fig6
    python code/make_figures.py --only fig5
  Expected: "[fig5] ('outputs/figures/fig5_packing_density.png', ...)"; without
  PyMOL "[fig6] skipped: PyMOL not found".
Their function libraries, with a command that exercises each:
  tables_p7.py (builds each table)   python code/make_tables.py --only table1
  fig_common.py (shared styling)     python code/make_figures.py --only fig1
  figs_hist.py (Figures 1, 3, 5)     python code/make_figures.py --only fig1 fig3 fig5
  figs_diagrams.py (Figures 2, 4)    python code/make_figures.py --only fig2 fig4
  figs_parity.py (parity plots)      python code/make_figures.py --only supp
  Expected: a "[name] ..." line for each item drawn.

----- Shared library modules ---------------------------------------------------
Not run by themselves; the command shown exercises them.
paths.py - folder locations used by every script.
structure_prep.py - reads PDB files and prepares the two components (removes
waters, hydrogens, zero-occupancy atoms and alternate positions; keeps modified
residues; assigns ligands).
radii.py - the paper's atom radius classes, with logged fall-backs.
sasa.py - FreeSASA calls.
    python code/compute_interface_areas.py --only 2ptc     (the four above)
hbplus_io.py - finds and runs HBPLUS, reads its output.
    python code/hbond_interface.py --only 1cho 2ptc      (then rerun without --only)
voronoi_cells.py - Voronoi cell geometry and volume.
    python code/test_voronoi.py
voronoi_complex.py - cell volumes of one complex's buried atoms (cached).
    python code/voronoi_packing.py --only 1cho 2ptc
fig6_mesh.py - tubes, spheres, surface and camera for the 3D view.
    python code/make_fig6_viewer.py --only 1cho

----- Checks (last seven stages) -----------------------------------------------
Each exits with code 0 and prints the message shown.
  python code/test_atom_classification.py   "all classification checks passed"
  python code/test_ligand_assignment.py     "all ligand assignment checks passed"
  python code/test_hbond_classification.py  "all classification checks passed"
  python code/test_chemical_composition.py  "all chemical composition tests passed"
  python code/test_interface_waters.py      "all interface-water checks passed"
  python code/test_voronoi.py               "... smoke test passed"
  python code/test_figures_tables.py        "9/9 checks passed" (table cells
                                            equal their source files)

----- Development script and shell wrappers ------------------------------------
ligand_rule_report.py - compared results before and after a ligand-rule change,
using the development repository's git history, which is not included here.
    python code/ligand_rule_report.py
  Expected: "error: cannot read results/interface_areas.csv at git ref 'HEAD'
  ..." (exit code 1, no output file).
Shell wrappers (macOS / Linux; not used by runProject.py) run one script with
venv/ if present, else python3, pass options on, and give that script's output:
    bash code/compute-interface-areas     -> compute_interface_areas.py
    bash code/classify-atoms              -> classify_atoms.py
    bash code/chemical-composition        -> chemical_composition.py
    bash code/hbond-interfaces            -> hbond_interface.py
    bash code/interface-waters            -> interface_waters.py
    bash code/voronoi-packing             -> voronoi_packing.py
    bash code/make-tables                 -> make_tables.py
    bash code/make-figures                -> make_figures.py
    bash code/fetch-structures            -> fetch_structures.py (internet)


--------------------------------------------------------------------------------
7. THE data/ FOLDER  (inputs only)
--------------------------------------------------------------------------------
pdb_codes.csv            the 72 PDB codes
chain_assignments.csv    chains forming components 1 and 2 (hand-edited)
raw_pdb/                 the 72 structures from RCSB
radii/                   atom radius classes, lookup and fall-backs
vo_monomers/             434 monomeric structures, gzip-compressed (.pdb.gz,
                         read directly; one file is too large for GitHub
                         uncompressed). 365 are listed for Vo; 69 were rejected
                         by the selection step. 4p3r is listed but all atoms of
                         its first model have occupancy 0.00, so it is skipped.
reference/               values typed or transcribed from the paper (paper_*.csv),
                         the monomer lists (vo_candidates.csv, vo_monomers.csv)
                         and the hand-written voronoi_recommendation.md
figure6_manual/          the four hand-made Figure 6 panels and notes.txt
figure6_viewer/          1jtg.pdb, its chain file, and panels.json (colours,
                         surface cut-offs, camera views)


--------------------------------------------------------------------------------
8. LIMITATIONS
--------------------------------------------------------------------------------
* 72 of 75 complexes, with two substituted entries (phase 1).
* Not reproduced well: buried-atom fraction and its effect on packing (phases 3
  and 6); charged versus neutral hydrogen bonds (phase 5a).
* Transcribed or missing: Table 2 text, Table 3 "buried with water" rows.
* Figure 6 panels are hand-made, 1JTG replaces *3, and the viewer is an
  approximation.
* One audit item is open: a citrate in 1agr on a chain belonging to neither
  component is dropped although it touches component 1.
* Assumptions the paper does not state: water radius 1.40 A, atom-level
  polar/charged rules, and the definition of the buried share used in Figure 5.
* Tools differ: the paper used Lee & Richards and Richards Voronoi programs,
  HBPLUS and GRASP; this project uses FreeSASA, HBPLUS 3.2, its own Python
  Voronoi code (SciPy gives cell vertices), PyMOL and a WebGL viewer. The
  proposal had planned PyMOL for hydrogen bonds and Voronoia for packing.
* Tested on macOS only; other platforms or HBPLUS builds might differ slightly.
* Code in this project was written with help from Claude Code.
================================================================================
