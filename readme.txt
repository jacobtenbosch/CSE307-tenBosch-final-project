================================================================================
Reproduction of Lo Conte, Chothia & Janin (1999)
"The Atomic Structure of Protein-Protein Recognition Sites"
J. Mol. Biol. 285, 2177-2198                                  (OriginalPaper.pdf)

CSE 307 Structural Bioinformatics final project - Jacob ten Bosch
Slides: CSE307-tenBosch-finalPresentation.pdf
================================================================================

CONTENTS
  1. What is reproduced, and the verdict in brief
  2. Folder map
  3. Setting up (Python, HBPLUS)
  4. Running the whole project
  5. How the outputs reproduce the paper (Figures 1-6, Tables 1-6)
  6. Every file in code/ : role, command, expected output
  7. The data/ folder
  8. Limitations and differences from the paper


--------------------------------------------------------------------------------
1. WHAT IS REPRODUCED, AND THE VERDICT IN BRIEF
--------------------------------------------------------------------------------
The paper describes 75 protein-protein complex interfaces: their size (interface
area B), atom classes, chemical character, amino-acid composition, hydrogen
bonds, interface waters and packing density (Voronoi volumes). This project
recomputes all of these from the PDB structures for 72 complexes (the other
three, *1-*3, were private co-ordinates that were never deposited).

Quantity (mean over complexes)               This work        Paper
------------------------------------------------------------------------------
Interface area B, A^2 (s.d.)                 1903 (754)       1940 (760)
Hydrogen bonds per interface                 10.1             10.1
Interface waters, same 35 complexes          17.8             18.0
Interface atoms per interface                216              211
Contact atoms, fraction of number / area     0.52 / 0.77      0.51 / 0.76
Buried atoms, fraction of number / area      0.23 / 0.23      0.35 / 0.26   (*)
Non-polar / neutral polar / charged, % area  55 / 29 / 15     56 / 29 / 15
Distance interface-to-surface composition    2.55             2.6
V/Vo   (buried atoms)                        0.998            1.01
V'/Vo  (with water, high resolution)         1.008            1.00
(*) the largest systematic difference; see sections 5 and 8.

Per complex, this work against the paper: Pearson r = 0.985 for B (72
complexes), 0.93 for the number of hydrogen bonds (72; 59 exactly equal),
0.997 for interface waters (35; all within 3 waters), 0.97-0.98 for the three
chemical-character percentages, 0.81 for V/Vo (72) and 0.91 for V'/Vo (35).

The paper's main conclusions are recovered: most interfaces bury 1200-2000 A^2;
interface chemistry resembles the protein surface and is rich in aromatic
residues and Arg; about half of the interface atoms make contacts and carry
three quarters of the area; there are about ten hydrogen bonds and about one
water per 100 A^2; and buried interface atoms are packed like the protein
interior (V/Vo close to 1). What is NOT recovered as well: the fraction of
fully buried atoms (0.23 against 0.35) and the split of hydrogen bonds into
"charged" and "neutral" (0.47/0.53 against 0.30/0.70).

No parameter was adjusted to move any result towards the paper. Paper values are
used for comparison columns and overlays (and the paper's Table 1 resolution
selects the high-resolution subset, as the paper does).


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
      results/tables/      Tables 1-6 of the paper, this work beside the paper
      figures/             Figures 1-6 and extra plots
      logs/                per-script audit logs and one log per pipeline stage
      cache/               intermediate geometry; safe to delete


--------------------------------------------------------------------------------
3. SETTING UP
--------------------------------------------------------------------------------
3.1 Python 3.14.6 and packages. Use either of the following, from the repository
folder. Internet access is needed for this step only.

  A) venv + pip (macOS / Linux)
        python3.14 -m venv venv
        source venv/bin/activate
        python -m pip install -r requirements.txt
     On Windows:  py -3.14 -m venv venv  ,  venv\Scripts\activate  , then the
     same pip command.

  B) conda
        conda env create -f environment.yml
        conda activate bioe307-ppi

  C compiler: the package freesasa 2.2.1 (the accessible-surface calculation) is
  compiled during installation when no ready-made build exists, which was the
  case for Python 3.14. macOS: run "xcode-select --install" once. Linux: install
  gcc (e.g. build-essential). Windows: Microsoft C++ Build Tools.
  Both A and B were tested from scratch on macOS (Apple M1 Pro). Windows and
  Linux were not tested.

  Versions used: numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, matplotlib 3.11.2,
  freesasa 2.2.1, requests 2.34.2.

3.2 HBPLUS is REQUIRED (version 3.2 was used).
  HBPLUS (McDonald & Thornton, 1994), the hydrogen-bond program the paper used,
  is licensed software, so neither the program nor its source or output files
  are in this repository. It must already be installed on the computer.
  runProject.py finds it without being asked, in this order:
      1. the environment variable HBPLUS_EXE (full path of the executable)
      2. a program called hbplus (or hbplus.exe) on the PATH
      3. ~/hbplus_build/hbplus   (the location used for this project)
  If it is in none of these places, runProject.py stops at once and prints the
  places it searched. Example of the first option (macOS / Linux):
        export HBPLUS_EXE=/full/path/to/hbplus
  If your HBPLUS is elsewhere, setting that variable or copying the executable
  to ~/hbplus_build/hbplus is all that is needed.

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
  Tested on macOS: the source files in this download are identical to those used
  for this project. The authors' web page calls it version 3.06; the program
  built from these files reports itself as version 3.2.


3.3 PyMOL is optional. If it is found (PYMOL_EXE, "pymol" on the PATH, or the
standard macOS application) an extra PyMOL rendering of three Figure 6 panels is
made; otherwise that step is skipped with a message. The required Figure 6
viewer does not use PyMOL.


--------------------------------------------------------------------------------
4. RUNNING THE WHOLE PROJECT
--------------------------------------------------------------------------------
From the folder that contains code/ and data/, with the environment active:

        python runProject.py

No arguments, no prompts, no internet. Runtime: about 6-7 minutes on an Apple
M1 Pro, and up to about 12 minutes when the computer is busy (the slowest step
builds reference volumes from 364 monomers).
Expected screen output (times vary):

        preflight ok: Python 3.14.6, 72 complexes, 365 listed monomers, HBPLUS found (hbplus)
        20 stages; roughly 7-11 minutes on a recent laptop.

        [ 1/20] code/compute_interface_areas.py --sensitivity  (about 60 s) ...
                done in 59 s   (elapsed 66 s)
        ...
        Finished successfully in ... minutes. All tests passed.

Order of the stages (data flows downwards; runProject.py has the same list with
comments):
   1 compute_interface_areas --sensitivity   interface area B
   2 classify_atoms                          atom classes A/B/C
   3 chemical_composition                    chemical and residue composition
   4 hbond_interface                         hydrogen bonds (HBPLUS)
   5 interface_waters                        interface water molecules
   6 voronoi_vo                              reference volumes Vo
   7 voronoi_packing                         V/Vo and V'/Vo (radical plane)
   8 voronoi_packing --rule both             comparison of two tessellation rules
   9 plot_atom_classes, plot_chemical_character
  10 make_tables                             Tables 1-6
  11 make_figures --render-fig6              Figures 1-5 (and 6 if PyMOL)
  12 make_fig6_viewer                        Figure 6, WebGL page
  13 the seven test_*.py checks

If a stage fails, or a complex cannot be processed, the run stops with a message
that names the script and its log in outputs/logs/. To regenerate everything,
delete the contents of outputs/ and run the command again.


--------------------------------------------------------------------------------
5. HOW THE OUTPUTS REPRODUCE THE PAPER
--------------------------------------------------------------------------------
Where to look first: open the PNG files in outputs/figures/ and
outputs/results/tables/ next to the paper, and open
outputs/figures/fig6_viewer.html in Google Chrome. Every figure also has a PDF
version with the same name. Tables exist as .csv (numbers), .md (readable text)
and .png (picture; wide tables are split into _part1 and _part2).

Colours in Figures 1, 3 and 5(a): blue = protease-inhibitor (24 complexes, large
protease complexes included, as in the paper), orange = antibody-antigen (17;
paper 19), green = others (31; paper 32). The paper uses black, hatched, white.

----- Table 1: complexes, interface area B, H-bonds, waters ---------------------
File: outputs/results/tables/table1_complexes.{csv,md} and _part1/_part2.png
Reading it: one row per complex in the paper's order, with paper and computed
values side by side; group means (s.d.) at the end.
                         B (A^2)                 H-bonds           Waters
  group              this work    paper      work    paper     work    paper
  protease-inh.      1501 (178)   1530 (170)  8.8     9.5      14.5    14.6
  large protease     3169 (525)   3300 (540) 15.2    15.8
  antibody-antigen   1668 (267)   1680 (260)  9.6     8.5
  enzyme complexes   1960 (645)   2030 (630)  8.6     8.9
  G-proteins         2400 (1098)  2500 (1090)13.6    14.2
  miscellaneous      1852 (843)   1870 (840)  8.2     8.4
  all                1903 (754)   1940 (760) 10.1    10.1      17.8    18.3
Why this counts as reproduced: B agrees per complex with r = 0.985; the median
absolute difference is 0.8 % and 62 of 72 complexes are within 5 %. H-bond counts
are identical for 59 of 72 and within 1 for 63. Waters: 18 of 35 identical, 31
within 1, all within 3 (largest differences 2: 1cho +2, 1dan +2, 1dhk -2,
1gua -2).
Differences: B is on average 38 A^2 lower (a different implementation of the Lee
& Richards algorithm and today's PDB files are likely contributors; not tested
separately). Largest B differences: 1aip 1904 vs 2940 (the best-ordered single
EF-Tu/EF-Ts pair was selected; the paper's interface appears to include both
EF-Ts chains, see the note in data/chain_assignments.csv), 4cpa 1161 vs 1360
(copy selection, noted in the same file), 2jel 1529 vs 1360 (a different PDB
entry). H-bonds: 1mkw 1 vs 14 (large outlier; the interface area agrees but
HBPLUS finds one bond between the selected chains L,H and K - the chain choice
for this thrombin/prethrombin-2 crystal is the suspected cause, not proven),
2jel 10 vs 5 and 1a0o 2 vs 5 (substituted entries), 1vfb 12 vs 9, 1mlc 8 vs 5,
1tco 6 vs 8 (bonds to the drug FK506 are not counted), 1dan, 1tx4, 1aip -2.
In the 36 high-resolution structures there is one H-bond per 169 A^2 with
r = 0.85 between H-bonds and B (paper: one per 170 A^2, r = 0.84), and the
correlation is much weaker at lower resolution (r = 0.36), as the paper says.

----- Table 2: conformation changes at large interfaces -------------------------
File: outputs/results/tables/table2_conformation_change.{csv,md,png};
      outputs/results/tables/table2_B_check.csv
IMPORTANT: the "type of change" text is TRANSCRIBED from the paper, not computed;
no free-versus-bound structures were compared. Only the B column is this work's.
Check of the paper's selection rule (B > 2000 A^2): of the 19 complexes of the
table that are available, 18 exceed 2000 A^2 with our B. The exception is 1aip
(1904). 1ydr (2002 here, 2000 in the paper) sits exactly on the cut-off and is
not in the paper's table. *3 reads n/a.

----- Table 3: categories of interface atoms ------------------------------------
File: outputs/results/tables/table3_atom_classes.{csv,md,png}
Definitions: interface atom = loses accessible area on binding; contact atom =
within (sum of radii + 0.5 A) of a partner atom; buried = accessible when free,
zero accessible area in the complex.
                                   all        prot-inh    antib-ag    others
  atoms per interface          216 (211)    210 (207)   193 (185)   233 (229)
  contact, number fraction     0.52 (0.51)  0.56 (0.56) 0.50 (0.48) 0.50 (0.49)
  buried, number fraction      0.23 (0.35)  0.29 (0.40) 0.19 (0.31) 0.20 (0.32)
  contact, area fraction       0.77 (0.76)  0.79 (0.79) 0.74 (0.73) 0.76 (0.75)
  buried, area fraction        0.23 (0.26)  0.29 (0.32) 0.19 (0.22) 0.20 (0.24)
  main-chain area fraction     0.20 (0.19)  0.24 (0.23) 0.19 (0.19) 0.17 (0.17)
  side-chain area fraction     0.80 (0.80)  0.76 (0.76) 0.81 (0.81) 0.82 (0.82)
(paper values in brackets). Accessible surface main/side/non-protein:
0.23/0.76/0.007 (paper 0.22/0.77/0.006).
Reproduced: atom numbers, contact fractions and the main/side-chain split agree
to within 0.02, and protease-inhibitors have the most contact and buried atoms,
as in the paper. NOT reproduced: the buried fraction is about 0.12 lower in
every group (0.03 lower by area). The cause has not been established; plausible
factors are the surface program and how strictly "zero area" is applied (here
below 0.000001 A^2). This also lowers %B in Table 6 and gives fewer atoms per
packing ratio. The "buried with water" rows are NOT COMPUTED (the paper's values
are shown). 1487 buried atoms fail the +0.5 A contact test; they are listed in
outputs/logs/atom_class_anomalies.csv and not reassigned.

----- Table 4 and Figure 4: amino-acid composition ------------------------------
Files: outputs/results/tables/table4_aa_composition.{csv,md} and _part1/2.png;
       outputs/figures/fig4_amino_acid_distances.png;
       outputs/figures/fig4_supp_interface_vs_surface.png
Percent of area by residue type; A = accessible surface, B = interface.
  all complexes                     this work         paper
  Arg, interface / surface          10.4 / 8.7        10.1 / 8.9
  Lys, interface / surface           6.7 / 11.2        6.7 / 11.8
  aromatic (H,Y,F,W) int./surf.     21.9 / 8.9        21 / 8
  aliphatic (L,I,V,M) int./surf.    16.3 / 11.3       17 / 11
  charged/hydrophobic ratio, surf.   2.7               2.9
  charged/hydrophobic ratio, int.    1.3               1.3
  Tyr, antibody-antigen interface   17.8              16.6
Figure 4 distances between compositions (ours / paper): surface-interface 2.55 /
2.6; surface-oligomer surface 1.30 / 1.2; interface-oligomer interface 2.00 /
1.9; interface-oligomer interior 2.66 / 2.6. The three distances between the
oligomer columns (3.66/3.7, 3.90/3.9, 1.34/1.3) use only numbers copied from the
paper: they check the formula and are not an independent reproduction.
Reproduced: Arg is the largest contributor to interfaces, Lys is depleted,
aromatics are enriched, and interfaces lie about half way between surface and
interior. Largest single difference: Glu in protease-inhibitor interfaces (4.5
vs 6.1).

----- Figure 1: histogram of interface areas ------------------------------------
File: outputs/figures/fig1_interface_area_histogram.png
Reading it: number of complexes in 200 A^2 bins of B, stacked by group.
Small (< 1200) / standard (1200-2000) / large (> 2000): 4 / 49 / 19 here, 3 / 52
/ 20 in the paper (75 complexes).
Reproduced: the main peak between 1200 and 2000 A^2, the long tail to about
4700, and the second protease-inhibitor peak near 3300 (thrombin and factor VIIA
complexes). Bins start at multiples of 200; the paper's axis is offset by 100.
The paper's 20 large interfaces include *3; we lack *3 and 1aip drops below
2000 while 1ydr rises just above it.

----- Figure 2: classes of interface atoms --------------------------------------
Files: outputs/figures/fig2_atom_classes_schematic.png (redrawn schematic);
       outputs/figures/fig2_supp_atom_class_fractions.png (bar chart; the same
       image as fig2_atom_class_fractions.png)
The paper's Figure 2 is an idealised drawing: one side of a standard-size
interface with 29 buried (B), 22 contact-only (C) and 28 peripheral (A) atoms.
Our schematic is an original drawing using the mean per-side counts over ALL 72
complexes: B 24, C 31, A 53. These two sets are not like-for-like. For our 49
standard-size interfaces only, one side has 90.5 atoms (paper text 87): about 22
buried, 26 contact-only and 43 peripheral. The overall size agrees; we find
fewer buried and more peripheral atoms (same cause as in Table 3). The bar chart
shows the fractions per group: contact atoms (B+C) are about half the atoms and
about three quarters of the area, the paper's central statement.

----- Figure 3 and Table 6 (left half): chemical character ----------------------
Files: outputs/figures/fig3_chemical_character_histograms.png (5 % bins, as the
       paper); fig3_supp_chemical_character_2pct.png; Table 6 files below
Reading it: distribution over complexes of the percentage of interface area that
is (a) non-polar, (b) neutral polar, (c) charged.
Mean 55.3 / 29.3 / 14.9 % (paper Table 6: 55.8 / 28.8 / 14.8; text 56/29/15).
Per complex r = 0.97 / 0.98 / 0.98. The paper's extremes are recovered: 1dvf
42.5 % non-polar (paper 42), the most non-polar are 1ppf 69.8, 1ebp 69.3 and
1acb 67.1 (paper about 70 for these three), charged ranges from 0.0 % (1ebp) to
26.6 % (1gua; paper 27). Antibody-antigen interfaces are the most polar and
protease-inhibitors among the most non-polar, as in the paper. Accessible
surface of the complexes: 51.8 % non-polar (paper 53). Shares for buried atoms
are lower than the paper's (58.8 % by area, 53.8 % by atom count, paper 63).
Which atoms count as charged / polar / non-polar is this project's atom-level
rule (the paper assigns chemical groups); see chemical_composition.py.

----- Table 5: polar interactions -----------------------------------------------
File: outputs/results/tables/table5_polar_interactions.{csv,md,png}
Fractions pooled over 725 interface hydrogen bonds.
                          this work   paper
  main-main                 0.247     0.24
  main-side                 0.399     0.40
  side-side                 0.354     0.36
  salt bridge               0.135     0.13
  neutral                   0.532     0.70     differs
  charged                   0.468     0.30     differs
  donor/acceptor groups: main N 0.199 (0.18), main O 0.259 (0.26), Arg/Lys N+
  0.159 (0.17), Asp/Glu O- 0.131 (0.14), amide 0.092 (0.09), OH 0.131 (0.13),
  other 0.029 (0.03).
Reproduced: bond types, salt bridges and all donor/acceptor groups within 0.02,
and about two thirds of bonds involve the main chain. Charged vs neutral is not
reproduced: a bond is counted as charged here if either partner is an Arg, Lys,
Asp or Glu charged atom (the paper's footnote reads the same way), so the paper
probably used a narrower rule that it does not state; nothing was adjusted.

----- Interface waters (Table 1, column Nwat) -----------------------------------
Files: outputs/results/water_per_complex.csv, water_interface_waters.csv,
       water_run_report.md; outputs/figures/supp_parity_nwat.png
A water counts if it is within (1.40 A + atom radius + 1.0 A) of atoms of BOTH
components; structures with the paper's resolution <= 2.4 A. 36 repository
complexes, 35 with a paper value (1jhl has no waters in its file). Mean 17.8 vs
18.0 on the same 35 (published 18.3 includes *3); range of our 36: 0 (1jhl) to
51; 0.92 waters per 100 A^2 (paper about 1); correlation of Nwat with B 0.48
(paper 0.5, "poor").

----- Figure 5 and Table 6 (right half): packing density ------------------------
Files: outputs/figures/fig5_packing_density.png
       outputs/results/voronoi_per_complex.csv, voronoi_group_stats.csv,
       voronoi_run_report.md
       outputs/results/tables/table6_chemical_character_packing.{csv,md},
       table6_chemical_character_packing_display.{csv,md},
       table6_chemical_character_packing_part1.png and _part2.png
Reading it: V is the summed Voronoi volume of the buried interface atoms, Vo the
volume the same atom types occupy inside monomeric proteins; V/Vo = 1 means
packed like a protein interior. (a) 72 complexes, stacked by group. (b) V'/Vo,
with crystal waters as neighbours, 35 complexes; black = those buried atoms make
up more than 60 % of the interface area (%B' > 60).
                               this work                    paper
  V/Vo mean (s.d.)             0.998 (0.027)                1.01 (0.02)
  V/Vo range                   0.933 - 1.067                0.95 - 1.07
  V'/Vo mean, same 35          1.007 (0.021)                1.004 (0.022)
  %B mean (72)                 22.7                         26
  %B' mean                     49.7 (36 incl. 1jhl)         59
  complexes with %B' > 60      9 of 35                      17 of 36
  V/Vo at <= 2.0 A / >= 2.5 A  0.989 / 1.006                1.004 / 1.016
Why this counts as reproduced: both distributions are narrow peaks at 1; all 72
V/Vo values are within 7 % of 1 (the paper: all within 7 % of the protein
interior); the extremes match (highest 1igc 1.067, paper 1.07; lowest 1ak4 0.933,
paper 0.95); low-resolution structures are slightly looser; per-complex r is
0.81 (V/Vo) and 0.91 (V'/Vo).
Differences: V/Vo is offset by about -0.014, expected because Vo comes from our
own monomer set rather than the unpublished tables the authors used; 1dfj, the
other "poorly packed" case in the paper (1.07), gives 1.043. The V'/Vo peak is
broader than the paper's (11 of 35 within 0.005 of 1.00; paper 16 of 36), and
fewer complexes are black, because of the lower buried fraction. Complexes with
very few buried atoms have noisy ratios (2pcc 8 atoms, 1mkw 10, 1a0o 13; V'/Vo
of 2pcc is 1.086).
The volumes use the radical-plane variant of the Voronoi construction. The
comparison with the plain bisector construction is in
outputs/results/voronoi_run_report_both_rules.md,
voronoi_rule_comparison_both_rules.csv and
outputs/figures/fig5_packing_density_both_rules.png: radical gives V/Vo 0.998,
V'/Vo 1.008, r with the paper 0.81 / 0.91; bisector 0.996, 0.987, 0.68 / 0.77.
The written recommendation that is copied into those reports
(data/reference/voronoi_recommendation.md) quotes "V'/Vo 1.008 vs 1.004 (paper,
same rows)"; 1.008 is the mean over all 36, and over the same 35 rows it is
1.007.

----- Figure 6: interfaces and interface waters ---------------------------------
(1) THE PROJECT'S FIGURE 6 PANELS WERE MADE BY HAND in PyMOL: the author worked
interactively and saved the display as PNG. No script or session file of those
actions was saved, and no code here reproduces those exact images.
    File in data/figure6_manual/   Structure (from notes.txt)
    Fig6_1cho.png                  1CHO  chymotrypsin - ovomucoid third domain
    Fig6_1dvf.png                  1DVF  Fv D1.3 - Fv E5.2
    Fig6_BLIP.png                  1JTG  TEM-1 beta-lactamase - BLIP
    Fig6_1got.png                  1GOT  transducin Gt-alpha - Gt-beta-gamma
(2) WHAT THE RUN GENERATES: outputs/figures/fig6_viewer.html, a self-contained
WebGL page (open it in Google Chrome, directly from disk). It shows the same four
complexes: buttons choose a panel; drag rotates, scroll zooms, Shift-drag or
right-drag moves, double-click resets; check boxes hide backbones, surface or
waters. Blue = front component, green = back component, white-grey = surface of
the back component where it faces the front one, red = interface waters. It is a
new rendering from the structures (own surface approximation and lighting), not
a copy of the PNGs.
(3) SUBSTITUTION: the paper's fourth complex, *3 (TEM-1 beta-lactamase - BLIP,
Strynadka et al. 1996), was not deposited. PDB 1JTG, a different crystal
structure of this enzyme-inhibitor pair, is shown instead (chain A at the back,
chain B in front; the second copy C/D is not used). 1JTG is used for display only
and appears in no table, statistic or Figures 1-5.
(4) COMPARISON WITH THE PAPER'S FIGURE 6 (page 2190):
    complex   waters here   paper   B here   paper   H-bonds here / paper
    1cho          19          17     1467     1470        10 / 10
    1dvf          15          15     1636     1680        11 / 10
    1got          35          36     2490     2500        18 / 18
    *3 / 1JTG     26          31      -       2560         - / 11
The arrangement matches: two backbones in blue and green, a shaded contact
patch on the back component and the waters around it. As in the paper, waters
form mostly a ring around the non-polar 1cho interface, are spread across the
more polar 1dvf interface (non-polar 62.9 % vs 42.5 %; paper 64 vs 42), and lie
1got shows two separate patches (the small one at lower left is the N-terminal
helix patch), where the paper describes the waters as mostly peripheral. The paper drew its figure with GRASP and shades the
surface differently. 1JTG has fewer waters than *3, as expected of a different
structure; its numbers are not a reproduction of *3.
(5) PyMOL command files code/fig6_*.pml: AI-generated commands used while making
the hand-made panels. They are NOT a recipe for those images. Checked by running
them headless on the same structures: for 1cho, 1dvf and 1got they give the same
viewpoint, backbones and waters, but the surface comes out green instead of the
white-grey of the saved PNGs; for 1jtg the "orient" view also differs completely
from the saved panel, which was rotated by hand. Their water selections match
the pipeline's lists exactly for 1cho/1dvf/1got; the 4.2 A selection in the 1jtg
file picks the same 26 waters as the pipeline rule.
(6) Optional, only with PyMOL: outputs/figures/fig6_interface_renderings.png, a
separate scripted rendering of 1cho, 1dvf and 1got only (grey surface), with
sessions in outputs/figures/fig6/.

----- Extra plots: this work against the paper, complex by complex --------------
outputs/figures/supp_parity_B.png, _nhb, _nwat, _nonpolar, _V_over_Vo and
_Vp_over_Vo: each point is one complex (x = paper, y = this work) with the
identity line, r, mean difference and the largest outliers labelled. Points on
the line are exact reproductions; this is the quickest visual test.


--------------------------------------------------------------------------------
6. EVERY FILE IN code/ : ROLE, COMMAND, EXPECTED OUTPUT
--------------------------------------------------------------------------------
All commands are typed in the repository folder with the environment active.
Run "python runProject.py" once first: many scripts read results written by
earlier ones. "Expected output" shows the last or key lines printed.
Options common to several scripts: --only CODE ... limits the run to some PDB
codes; --input, --pdb-dir, --results-dir, --logs-dir, --reference-dir change the
default folders; --help lists the options. With --only, the scripts write
separate *.partial.* files, EXCEPT hbond_interface.py (see 6.4).

6.1 compute_interface_areas.py          (pipeline stage 1)
Role: accessible surface area of both components and the complex; interface area
B = ASA(1) + ASA(2) - ASA(complex). Lee-Richards, probe 1.4 A, 100 slices, the
paper's group radii.
Inputs: data/chain_assignments.csv, data/raw_pdb/, data/radii/
Command:   python code/compute_interface_areas.py --sensitivity
Quick try: python code/compute_interface_areas.py --only 2ptc 1tco
Expected:  "Complexes: 72, computed: 72, failed: 0" ... "Sanity checks passed."
Writes (outputs/results/): interface_areas.csv (B per complex),
nslices_sensitivity.csv (B for 20-200 slices; changes of a few A^2 show the
setting does not matter); (outputs/logs/): radius_fallback_log.csv,
ligand_assignment_log.csv, modified_residue_log.csv;
(outputs/figures/): fig1_phase2_interface_area.png (working version of Fig. 1).
Options: --n-slices N, --no-plot.

6.2 classify_atoms.py                   (stage 2)
Role: classifies every atom: interface, contact, buried (types A, B, C).
Command:   python code/classify_atoms.py
Quick try: python code/classify_atoms.py --only 2ptc 1tco
Expected:  "Complexes: 72, classified: 72, failed: 0", "Anomalies logged: 1487"
Writes: outputs/results/atom_classes.csv (one row per atom), atom_class_per_complex.csv,
atom_class_table3.csv (Table 3 with differences), atom_class_run_report.md;
outputs/logs/atom_class_anomalies.csv

6.3 chemical_composition.py             (stage 3; needs 6.1, 6.2)
Role: non-polar / neutral polar / charged area, amino-acid composition (Table 4),
composition distances (Figure 4), Table 6 left columns.
Command:   python code/chemical_composition.py
Quick try: python code/chemical_composition.py --only 2ptc 1tco   (a harmless
           division warning may be printed for empty groups)
Expected:  one line per complex "1tco: nonpolar .. polar .. charged .." and
           "Results: outputs/results/chemical_character_table6.csv, ..."
Writes: outputs/results/chemical_character_per_complex.csv,
chemical_character_table6.csv, aa_composition_per_complex.csv,
aa_composition_table4.csv, aa_distances.csv, chemical_run_report.md;
outputs/logs/chemical_fallback_log.csv

6.4 hbond_interface.py                  (stage 4; needs HBPLUS)
Role: runs HBPLUS (default criteria: D-A <= 3.9 A, H-A <= 2.5 A, angles >= 90)
on a cleaned copy of each complex and keeps bonds between the two components;
classifies them (Tables 5A/5B).
Command:   python code/hbond_interface.py
Quick try: python code/hbond_interface.py --only 1cho 2ptc
Own HBPLUS location: python code/hbond_interface.py --hbplus ~/hbplus_build/hbplus
Expected:  "2ptc: Nhb= 12 paper=12 MM/MS/SS=4/7/1 ..." and
           "Wrote results to outputs/results"
Writes: outputs/results/hbond_per_complex.csv, hbond_bonds.csv (every bond),
hbond_table5.csv, hbond_run_report.md (HBPLUS version, criteria, flags);
outputs/logs/hbond_run_log.csv; raw HBPLUS files in outputs/results/hbplus_raw/.
WARNING: --only here OVERWRITES the full files with the chosen complexes; run it
again without --only before making tables or running the tests.

6.5 interface_waters.py                 (stage 5; needs 6.1)
Role: interface water molecules (rule in section 5).
Command:   python code/interface_waters.py
Quick try: python code/interface_waters.py --only 1cho 2ptc
Expected:  "[1/2] 2ptc: Nwat= 18 paper=18 waters=157" ... "failed: 0"
Writes: outputs/results/water_per_complex.csv, water_interface_waters.csv,
water_run_report.md; outputs/logs/water_run_log.csv

6.6 voronoi_vo.py                       (stage 6)
Role: reference volumes Vo: mean Voronoi cell volume of each (residue, atom) type
when fully buried inside a monomer, for both tessellation rules.
Inputs: data/vo_monomers/*.pdb.gz, data/reference/vo_monomers.csv
Command:   python code/voronoi_vo.py          [--force] [--workers N]
Expected:  "SKIPPED 4p3r: IndexError..." (intended, see section 7),
           "monomers 365/365", then one summary line per rule.
Writes: outputs/results/vo_table_radical.csv, vo_table_bisector.csv,
vo_diagnostics.csv/.md (spread and split-half stability of Vo);
outputs/logs/vo_run_log.csv; cache in outputs/cache/vo/.

6.7 voronoi_packing.py                  (stages 7 and 8; needs 6.1, 6.2, 6.6)
Role: V/Vo for buried interface atoms and V'/Vo with crystal waters.
Command:   python code/voronoi_packing.py                (radical rule: results)
           python code/voronoi_packing.py --rule both    (comparison)
Quick try: python code/voronoi_packing.py --only 1cho 2ptc
Expected:  "radical: V/Vo mean 0.9976 (sd 0.0274, n 72); V'/Vo mean 1.0083
           (sd 0.0233, n 36)"; with --rule both also the bisector line.
Writes: outputs/results/voronoi_per_complex.csv, voronoi_group_stats.csv,
voronoi_rule_comparison.csv, voronoi_atoms.csv, voronoi_run_report.md;
outputs/logs/voronoi_run_log.csv. With --rule both the same names end in
_both_rules, plus outputs/figures/fig5_packing_density_both_rules.png.
Options: --force (recompute cache), --workers N, --no-plot.

6.8 plot_interface_areas.py     (working histogram of B; also called by 6.1)
Command:  python code/plot_interface_areas.py
Expected: "Plotted 72 complexes ... -> outputs/figures/fig1_phase2_interface_area.png"
Also defines the group colours used by all figures.

6.9 plot_atom_classes.py                (stage 9)
Command:  python code/plot_atom_classes.py
Expected: "... n=[72, 24, 17, 31] -> outputs/figures/fig2_atom_class_fractions.png"
Role: B/C/A fractions by atom number and area, per group.

6.10 plot_chemical_character.py         (stage 9)
Command:  python code/plot_chemical_character.py
Expected: "Plotted 72 complexes -> outputs/figures/fig3_phase4_chemical_character.png"
Role: working version of Figure 3 with 2 % bins.

6.11 plot_packing.py   (two-rule packing histograms; called by 6.7 --rule both)
Command:  python code/plot_packing.py
Expected: "Plotted 72 complexes -> outputs/figures/fig5_packing_density_both_rules.png"
Dark bars: %B' > 60; step outline: the paper's per-complex values.

6.12 make_tables.py                     (stage 10; needs stages 1-7)
Role: builds Tables 1-6, this work beside the paper.
Command:  python code/make_tables.py
          python code/make_tables.py --only table5
Expected: "[table5] ['outputs/results/tables/table5_polar_interactions.png']"
Writes: outputs/results/tables/ (files listed in section 5, plus table2_B_check.csv)

6.13 tables_p7.py - the functions that build each table (used by 6.12; not run
by itself). Exercise it with:  python code/make_tables.py --only table1
Expected: "[table1]" followed by the two PNG names.

6.14 make_figures.py                    (stage 11; needs stages 1-7 and 9)
Role: draws the paper's Figures 1-5 from the new results, the parity plots and,
if PyMOL exists, the scripted Figure 6.
Command:  python code/make_figures.py --render-fig6
          python code/make_figures.py --only fig5
Expected: "[fig5] ('outputs/figures/fig5_packing_density.png', {'na': 72,
          'nb': 35, 'high': 9})". Without PyMOL: "[fig6] skipped: PyMOL not found".
Writes (outputs/figures/, .png and .pdf): fig1_interface_area_histogram,
fig2_atom_classes_schematic, fig2_supp_atom_class_fractions.png (copy, PNG only),
fig3_chemical_character_histograms, fig3_supp_chemical_character_2pct,
fig4_amino_acid_distances, fig4_supp_interface_vs_surface, fig5_packing_density,
six supp_parity_* plots, and with PyMOL fig6_interface_renderings.

6.15 fig_common.py - shared reading, styling and table-drawing functions of 6.13,
6.14 and 6.16-6.19. Not run by itself; exercised by:
          python code/make_figures.py --only fig1

6.16 figs_hist.py - Figures 1, 3 and 5 (stacked histograms).
Exercise: python code/make_figures.py --only fig1 fig3 fig5
Expected: three lines "[fig1] ...", "[fig3] ...", "[fig5] ..."

6.17 figs_diagrams.py - Figure 2 schematic, Figure 4 distance diagram and a
supplementary composition chart.  Exercise (after stage 9):
          python code/make_figures.py --only fig2 fig4

6.18 figs_parity.py - the this-work-versus-paper scatter plots.
Exercise: python code/make_figures.py --only supp
Expected: "[supp] {'B': {'n': 72, 'r': ..." for six quantities.

6.19 fig6_montage.py - joins the three PyMOL renderings into one figure. Needs
PyMOL renderings from 6.20 first.
Command:  python code/fig6_montage.py
Expected: "outputs/figures/fig6_interface_renderings.png". Without the
renderings it stops with "No such file or directory".

6.20 render_fig6.py - optional PyMOL renderings of 1cho, 1dvf, 1got from this
run's waters and atom classes (not the hand-made panels).
Command:  python code/render_fig6.py            [--pymol PATH] [--size 1600]
Expected: "[1cho] waters 19, ... running PyMOL ..." then "FIG6_DONE 1cho";
without PyMOL: "PyMOL not found; ... skipped" (exit code 0).
Writes: outputs/figures/fig6/<code>.png, <code>_session.py, <code>.pml

6.21 make_fig6_viewer.py                (stage 12; needs 6.5)
Role: writes the WebGL Figure 6 (all four complexes).
Command:  python code/make_fig6_viewer.py
Expected: "1cho: chains front I / back E, F, G, 19 interface waters" ... and
          "wrote outputs/figures/fig6_viewer.html (12.9 MB)"
Then open outputs/figures/fig6_viewer.html in Google Chrome. (Adding #1jtg, or
another code, to the address opens one panel.)

6.22 fig6_mesh.py - geometry for 6.21 and 6.23 (backbone tubes, spheres, surface,
PyMOL-style camera). Not run by itself; exercised by:
          python code/make_fig6_viewer.py --only 1cho

6.23 fit_fig6_view.py - one-off helper, not in the pipeline. Estimates the angle
of the hand-rotated 1JTG panel from the PNG; the result was copied into
data/figure6_viewer/panels.json and only sets the viewer's starting camera.
Command:  python code/fit_fig6_view.py          (about 2-3 minutes)
Expected: "1jtg: 26 waters, 18 red areas in the picture ..." and "median offset
          between red areas and projected waters 2.1 pixels"
Writes: outputs/figures/fig6_view_fit_1jtg.json

6.24-6.27 fig6_1cho.pml, fig6_1dvf.pml, fig6_1got.pml, fig6_1jtg.pml - the
AI-generated PyMOL command files of section 5 (Figure 6, point 5). Unchanged.
They need PyMOL AND internet ("fetch" downloads the structure into the current
folder, so start from outputs/):
          cd outputs && pymol -cq ../code/fig6_1cho.pml && cd ..
          cd outputs && pymol -cq ../code/fig6_1dvf.pml && cd ..
          cd outputs && pymol -cq ../code/fig6_1got.pml && cd ..
          cd outputs && pymol -cq ../code/fig6_1jtg.pml && cd ..
Replace "pymol" with your PyMOL executable (macOS application:
/Applications/PyMOL.app/Contents/MacOS/PyMOL). With -cq it runs without a window
and saves no image (only <code>.pdb appears in outputs/); remove -cq to see the
scene. Not verified to recreate the saved PNGs - in fact they do not (see
section 5).

Library modules used by the analysis (not run by themselves):

6.28 paths.py - the folder locations used by every script.
          python code/compute_interface_areas.py --only 2ptc   exercises it.
6.29 structure_prep.py - reads PDB files (also .pdb.gz) and prepares the two
components: removes waters, hydrogens and zero-occupancy atoms, keeps one
alternate position, treats modified residues as protein, assigns ligands by LINK
records, contacts, then chain letter.   Exercised by the command in 6.28.
6.30 radii.py - atom radii from the paper's six classes with logged element
fall-backs.   Exercised by the command in 6.28.
6.31 sasa.py - FreeSASA calls (Lee-Richards).  Exercised by the command in 6.28.
6.32 hbplus_io.py - finds HBPLUS, writes its input file, runs it, reads .hb2.
Exercised by:  python code/hbond_interface.py --only 1cho 2ptc  (then rerun 6.4)
6.33 voronoi_cells.py - cell geometry: half-space intersection (scipy gives the
vertices), volume as a sum of face pyramids, checked against a convex hull.
Exercised by:  python code/test_voronoi.py
6.34 voronoi_complex.py - cell volumes of one complex's buried atoms, checked
against stages 1 and 2, cached in outputs/cache/voronoi/.
Exercised by:  python code/voronoi_packing.py --only 1cho 2ptc

Checks (stage 13). Each ends with a pass message and exit code 0; they write only
to outputs/.
6.35 test_atom_classification.py   python code/test_atom_classification.py
     "all classification checks passed"   (hand-built cases + real area sums)
6.36 test_ligand_assignment.py     python code/test_ligand_assignment.py
     "all ligand assignment checks passed"
6.37 test_hbond_classification.py  python code/test_hbond_classification.py
     "all classification checks passed"
6.38 test_chemical_composition.py  python code/test_chemical_composition.py
     "all chemical composition tests passed"
6.39 test_interface_waters.py      python code/test_interface_waters.py
     "all interface-water checks passed"
6.40 test_voronoi.py               python code/test_voronoi.py
     "voronoi geometry checks passed (tests 1-7)" ... "smoke test passed"
6.41 test_figures_tables.py        python code/test_figures_tables.py
     "9/9 checks passed"  (table cells equal their source files)

Scripts that are NOT part of runProject.py (and why)

6.42 fetch_structures.py - downloads the 72 structures from RCSB (internet). The
copies used are already in data/raw_pdb/.
Command:  python code/fetch_structures.py       [--force] [--sleep S] [--retries N]
Expected: "[1/72] 2ptc: success ..." and "Success: 72 ... Failed: 0". On
          29 Nov 2026 all 72 downloads were identical to data/raw_pdb/.
Writes: outputs/fetched_pdb/, outputs/logs/fetch_log.csv

6.43 assign_chains.py - drafts the split of each structure into two components
from its COMPND records. The draft was reviewed and edited by hand into
data/chain_assignments.csv, which is a fixed input and must not be regenerated.
Command:  python code/assign_chains.py          [--codes 1cho 2ptc]
Expected: "Total complexes: 72", "high: 36", "needs_review: 36",
          "Draft written to: outputs/chain_assignments.draft.csv"

6.44 voronoi_select.py - how the monomer set for Vo was chosen (RCSB queries;
internet for query and fetch). RCSB grows, so a new run does NOT return the
committed set; keep using the committed files for the results.
Commands: python code/voronoi_select.py query
          python code/voronoi_select.py fetch
          python code/voronoi_select.py finalize
Expected (29 Nov 2026): query "8808 ... candidates 8808"; fetch "450 selected
entries, 432 already present" with some "FAILED" lines for entries that have no
PDB-format file; finalize "final monomer set: 365 entries ... dropped 85" (same
number, different list from data/reference/vo_monomers.csv).
Writes only to outputs/vo_selection/.

6.45 ligand_rule_report.py - written during development to compare results before
and after a change of the ligand rule, using result files stored in the
development repository's git history. That history is not part of this
repository, so here it can only report that:
Command:  python code/ligand_rule_report.py
Expected: "error: cannot read results/interface_areas.csv at git ref 'HEAD'. ..."
          (exit code 1). No output file.

Shell wrappers (macOS / Linux only; not used by runProject.py). Each runs one
script with venv/ if present, else the active python3, and passes options on.
6.46 bash code/compute-interface-areas      -> compute_interface_areas.py
6.47 bash code/classify-atoms               -> classify_atoms.py
6.48 bash code/chemical-composition         -> chemical_composition.py
6.49 bash code/hbond-interfaces             -> hbond_interface.py
6.50 bash code/interface-waters             -> interface_waters.py
6.51 bash code/voronoi-packing              -> voronoi_packing.py
6.52 bash code/make-tables                  -> make_tables.py
6.53 bash code/make-figures                 -> make_figures.py
6.54 bash code/fetch-structures             -> fetch_structures.py (internet)
Expected output and files: those of the script named.


--------------------------------------------------------------------------------
7. THE data/ FOLDER  (inputs only)
--------------------------------------------------------------------------------
pdb_codes.csv            the 72 PDB codes of the paper's Table 1
chain_assignments.csv    which chains form component 1 and 2; reviewed and edited
                         by hand (notes column explains the decisions)
raw_pdb/                 the 72 structures, as downloaded from RCSB
radii/                   the paper's radius classes, atom lookup, fall-backs
vo_monomers/             434 monomeric structures, each gzip-compressed
                         (.pdb.gz, read directly; compressed because one file is
                         over GitHub's size limit uncompressed). 365 are listed
                         in vo_monomers.csv and read by voronoi_vo.py; the other
                         69 were downloaded but rejected by the selection step.
                         4p3r is listed but every atom of its first model has
                         occupancy 0.00, so the code skips it: Vo uses 364.
reference/
  paper_table1_nhb.csv, paper_table1_nwat.csv, paper_class_means.csv,
  paper_table3.csv ... paper_table6.csv, paper_fig4_distances.csv
                         values typed from the paper, for comparison (Table 1
                         resolutions also select the water subset; the oligomer
                         columns of Table 4 are used in Figure 4)
  paper_table1_B_transcribed.csv, paper_table2_transcribed.csv
                         Table 1 B column and Table 2 text transcribed from the PDF
  vo_candidates.csv, vo_monomers.csv     RCSB search results and final monomer list
  voronoi_recommendation.md              hand-maintained text on the rule choice
figure6_manual/          the four hand-made Figure 6 panels and notes.txt
figure6_viewer/          1jtg.pdb (substitute for *3), its chain file, and
                         panels.json (colours, surface cut-offs, camera views)

Entries that differ from the paper's Table 1: 1a0o replaces 1a0b (the paper's
code now names a different molecule; 1a0o is the CheA-CheY structure) and 2jel
replaces 1jel (superseded). 3hfl and 1a2k are obsolete at RCSB but kept as cited.


--------------------------------------------------------------------------------
8. LIMITATIONS AND DIFFERENCES FROM THE PAPER
--------------------------------------------------------------------------------
* 72 of 75 complexes: *1, *2 and *3 were never deposited. Group sizes therefore
  differ (antibody-antigen 17 vs 19, enzyme complexes 8 vs 9).
* Substituted entries 1a0o (paper 1a0b) and 2jel (paper 1jel).
* Table 2 conformation changes are transcribed, not computed.
* Table 3 "buried with water" rows are not computed.
* Buried-atom fraction 0.23 vs 0.35: lowers %B and %B', leaves fewer atoms in
  each packing ratio, and gives fewer complexes with %B' > 60. Cause not
  established.
* Charged / neutral H-bonds 0.47 / 0.53 vs 0.30 / 0.70, although the group
  fractions agree.
* Outliers: 1aip (B 1904 vs 2940, chain/copy selection), 4cpa (1161 vs 1360),
  2jel (B and H-bonds, different entry), 1mkw (1 H-bond vs 14).
* One audit item left open: a citrate in 1agr on a chain that belongs to neither
  component is dropped although it touches component 1.
* Assumptions the paper does not state: water radius 1.40 A; atom-level rules for
  polar/charged groups; the definition used here for %B'.
* Figure 6 panels were made by hand; the fourth shows 1JTG instead of *3; the
  viewer is an approximation of those panels.
* Tools: the paper used its own versions of the Lee & Richards and Richards
  Voronoi programs, HBPLUS and GRASP. This project uses FreeSASA, HBPLUS 3.2, a
  custom Python Voronoi implementation (SciPy supplies cell vertices), PyMOL and
  a custom WebGL viewer. The project proposal had planned PyMOL for hydrogen
  bonds and Voronoia for packing; HBPLUS (the paper's own program) and custom
  Voronoi code were used instead.
* Results were produced on macOS (Apple M1 Pro). Other platforms or HBPLUS builds
  might differ slightly in the last digits.
* Code in this project was written with help from Claude Code.
================================================================================
