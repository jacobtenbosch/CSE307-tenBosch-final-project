#!/usr/bin/env python3
"""Phase 7 checks: table cells equal their source CSV values, row counts, group means, expected outputs.

Run after python code/make_tables.py and python code/make_figures.py:  python code/test_figures_tables.py
"""
import csv
import statistics
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig_common import RESULTS, REF, TABLES, FIGS, PAPER_CODE, read_csv  # noqa: E402

REPO_OF = {v: k for k, v in PAPER_CODE.items()}
CHECKS = []


def check(f):
    CHECKS.append(f)
    return f


def table(name):
    return list(csv.reader(open(TABLES / f"{name}.csv", encoding="utf-8")))


@check
def counts():
    ia = read_csv(RESULTS / "interface_areas.csv")
    assert len(ia) == 72, len(ia)
    wt = read_csv(RESULTS / "water_per_complex.csv")
    n_ok = sum(r["status"] == "ok" for r in wt)
    n_paper = sum(r["paper_nwat"] != "" for r in wt)
    assert n_ok == 36 and n_paper == 35, (n_ok, n_paper)


@check
def paper_B_transcription():
    rows = read_csv(REF / "paper_table1_B_transcribed.csv")
    assert len(rows) == 75
    pub = {"A": (1530, 170), "B": (3300, 540), "C": (1680, 260), "D": (2030, 630), "E": (2500, 1090), "F": (1870, 840)}
    for s, (m, sd) in pub.items():
        v = [float(r["paper_B"]) for r in rows if r["section"] == s]
        assert abs(statistics.mean(v) - m) <= 5, (s, statistics.mean(v), m)
        assert abs(statistics.stdev(v) - sd) <= 5, (s, statistics.stdev(v), sd)
    v = [float(r["paper_B"]) for r in rows]
    assert abs(statistics.mean(v) - 1940) <= 5 and abs(statistics.stdev(v) - 760) <= 5
    # Res / Nhb / Nwat of the transcription agree with the reference files
    nhb = {r["pdb_code"]: r for r in read_csv(REF / "paper_table1_nhb.csv")}
    nw = {r["pdb_code"]: r for r in read_csv(REF / "paper_table1_nwat.csv")}
    for r in rows:
        rc = REPO_OF.get(r["paper_code"], r["paper_code"])
        if rc in nhb:
            assert int(nhb[rc]["paper_nhb"]) == int(r["paper_nhb"]), rc
            assert nw[rc]["paper_nwat"] == r["paper_nwat"], rc


@check
def table1_cells():
    t = table("table1_complexes")
    hdr, body = t[0], t[1:]
    ia = {r["pdb_code"]: r for r in read_csv(RESULTS / "interface_areas.csv")}
    hb = {r["pdb_code"]: r for r in read_csv(RESULTS / "hbond_per_complex.csv")}
    wt = {r["pdb_code"]: r for r in read_csv(RESULTS / "water_per_complex.csv")}
    codes = [r[0].rstrip("†") for r in body if r[1] and not r[0].startswith("(*") and not r[0] == "" and r[2]]
    assert len(codes) == 72, len(codes)
    gifts = [r for r in body if r[0].startswith("(*")]
    assert len(gifts) == 3 and all(g[3] == "n/a" for g in gifts)
    for r in body:
        if not r[2] or r[0].startswith("(*") or r[0] == "":
            continue
        rc = REPO_OF.get(r[0].rstrip("†"), r[0].rstrip("†"))
        assert r[3] == f"{float(ia[rc]['B']):.0f}", (rc, r[3])
        assert r[6] == hb[rc]["my_nhb"], rc
        if rc in wt and wt[rc]["status"] == "ok":
            assert r[9] == wt[rc]["my_nwat"], rc
        else:
            assert r[9] == "", rc
    # group means reproduce the means of the source file by section
    sec = {r["pdb_code"]: r["section"] for r in read_csv(RESULTS / "voronoi_per_complex.csv")}
    for lab, S in [("Protease-inhibitor", "A"), ("Large protease", "B"), ("Antibody-antigen", "C"), ("Enzyme", "D"),
                   ("G-proteins", "E"), ("Miscellaneous", "F"), ("All complexes", None)]:
        row = next(r for r in body if r[1].startswith(lab) and "n = " in r[1])
        v = [float(ia[c]["B"]) for c in ia if S is None or sec[c] == S]
        assert row[3].startswith(f"{statistics.mean(v):.0f} ("), (lab, row[3], statistics.mean(v))
        assert f"({statistics.stdev(v):.0f})" in row[3], lab
        h = [int(hb[c]["my_nhb"]) for c in ia if S is None or sec[c] == S]
        assert row[6].startswith(f"{statistics.mean(h):.1f} ("), (lab, row[6])


@check
def table2_rows():
    t = table("table2_conformation_change")
    rows = [r for r in t[1:] if r[1]]
    assert len(rows) == 20, len(rows)
    paper = [r["paper_code"] for r in read_csv(REF / "paper_table2_transcribed.csv")]
    assert [r[0].strip("()†") for r in rows] == paper
    ia = {r["pdb_code"]: float(r["B"]) for r in read_csv(RESULTS / "interface_areas.csv")}
    for r in rows:
        if r[0] == "(*3)":
            assert r[2] == "n/a (not in PDB)" and "BLIP" in r[1] and r[3]
        else:
            rc = REPO_OF.get(r[0].rstrip("†"), r[0].rstrip("†"))
            assert r[2] == f"{ia[rc]:.0f}", (r[0], r[2])
    chk = read_csv(TABLES / "table2_B_check.csv")
    assert len(chk) == 20
    for r in chk:
        if r["paper_code"] != "*3":
            assert abs(float(r["my_B"]) - ia[r["repo_code"]]) < 0.06
    t1 = {r["paper_code"]: r["paper_B"] for r in read_csv(REF / "paper_table1_B_transcribed.csv")}
    assert all(t1[r["paper_code"]] == r["paper_B"] for r in chk), "Table 2 paper B differs from Table 1 B"


@check
def table3_cells():
    src = {(r["section"], r["category"], r["group"], r["quantity"]): r for r in read_csv(RESULTS / "atom_class_table3.csv")}
    t = table("table3_atom_classes")
    r = next(x for x in t if x[0] == "Average number")
    assert r[1] == f"{float(src[('average_number', 'atoms_per_interface', 'all_interfaces', 'interface')]['ours_mean_of_complexes']):.0f}"
    contact = [x for x in t if x[0] == "Contact"]
    assert len(contact) == 2
    assert contact[0][1] == f"{float(src[('A_number_fraction', 'contact', 'all_interfaces', 'interface')]['ours_mean_of_complexes']):.2f}"
    assert contact[1][4] == f"{float(src[('B_area_fraction', 'contact', 'protease_inhibitor', 'interface')]['ours_mean_of_complexes']):.2f}"


@check
def table4_cells():
    src = {r["residue"]: r for r in read_csv(RESULTS / "aa_composition_table4.csv")}
    t = table("table4_aa_composition")
    hdr = t[0]
    for row in t[1:]:
        s = src[row[0]]
        assert row[hdr.index("All complexes A mine")] == s["all_A_ours_mean"], row[0]
        assert row[hdr.index("Others B paper")] == s["oth_B_paper"], row[0]
        assert row[hdr.index("Oligomer interface")] == s["olig_interface"], row[0]


@check
def table5_cells():
    src = read_csv(RESULTS / "hbond_table5.csv")
    t = table("table5_polar_interactions")
    pooled = {}
    for r in src:
        if r["table"] == "5A" or r["basis"] == "distinct polar atoms":
            pooled[r["category"].lower()] = r["pooled_fraction"]
    for row in t[1:]:
        key = row[0].replace("ᵇ", "").lower()
        if key in pooled and row[1] != "":
            assert row[1] == f"{float(pooled[key]):.3f}", (key, row[1])
    assert any(r[0].startswith("Charged") and r[1] == "0.468" for r in t)


@check
def table6_cells_and_means():
    cc = {r["pdb_code"]: r for r in read_csv(RESULTS / "chemical_character_per_complex.csv")}
    vp = {r["pdb_code"]: r for r in read_csv(RESULTS / "voronoi_per_complex.csv")}
    t = table("table6_chemical_character_packing")
    hdr = t[0]
    n = 0
    for row in t[1:]:
        pc = row[0]
        if pc.startswith("*"):
            assert row[hdr.index("nonpolar_pct_mine")] == ""
            continue
        rc = REPO_OF.get(pc, pc)
        n += 1
        assert abs(float(row[hdr.index("nonpolar_pct_mine")]) - float(cc[rc]["nonpolar_pct"])) < 0.06, rc
        assert abs(float(row[hdr.index("interface_atoms_mine")]) - float(cc[rc]["interface_atoms"])) < 0.06
        assert abs(float(row[hdr.index("V_over_Vo_mine")]) - float(vp[rc]["V_over_Vo_radical"])) < 0.0006, rc
        if vp[rc]["Vp_over_Vo_radical"]:
            assert abs(float(row[hdr.index("Vprime_over_Vo_mine")]) - float(vp[rc]["Vp_over_Vo_radical"])) < 0.0006
    assert n == 72, n
    # group-mean rows (display table) reproduce the group-stats files
    gm = {(r["section"], r["quantity"]): r for r in read_csv(RESULTS / "chemical_character_table6.csv") if r["kind"] == "group_mean"}
    vg = {(r["section"], r["quantity"]): r for r in read_csv(RESULTS / "voronoi_group_stats.csv") if r["rule"] == "radical"}
    disp = table("table6_chemical_character_packing_display")
    means = [r for r in disp if r[0] in ("Protease-inhibitor", "Large protease complexes", "Antibody-antigen", "Enzyme complexes",
                                       "G-proteins, signal transd.", "Miscellaneous", "All complexes")]
    assert len(means) == 7
    for row, s in zip(means, list("ABCDEF") + ["all"]):
        assert row[1].split(" ")[0] == f"{float(gm[(s, 'nonpolar_pct')]['ours']):.0f}", (s, row[1])
        assert row[4].split(" ")[0] == f"{float(gm[(s, 'interface_atoms')]['ours']):.0f}", (s, row[4])
        assert row[5].split(" ")[0] == f"{float(vg[(s, 'V/Vo')]['ours_mean']):.2f}", (s, row[5])
        assert row[6].split(" ")[0] == f"{float(vg[(s, '%B')]['ours_mean']):.0f}", (s, row[6])


@check
def outputs_exist():
    scripted_fig6 = (FIGS / "fig6_interface_renderings.png").exists()      # needs PyMOL
    for n in ["fig1_interface_area_histogram", "fig2_atom_classes_schematic", "fig2_supp_atom_class_fractions",
              "fig3_chemical_character_histograms", "fig3_supp_chemical_character_2pct", "fig4_amino_acid_distances",
              "fig5_packing_density"] + (["fig6_interface_renderings"] if scripted_fig6 else []):
        assert (FIGS / f"{n}.png").exists(), n
        if not n.endswith("fractions"):
            assert (FIGS / f"{n}.pdf").exists(), n
    for k in ["B", "nhb", "nwat", "V_over_Vo", "Vp_over_Vo", "nonpolar"]:
        assert (FIGS / f"supp_parity_{k}.png").exists(), k
    if scripted_fig6:
        fig6 = sorted(p.stem for p in (FIGS / "fig6").glob("*.png"))
        assert fig6 == ["1cho", "1dvf", "1got"], fig6      # the scripted renderer draws no *3 / 1JTG panel
    else:
        print("  note: scripted PyMOL Figure 6 not present (PyMOL not found); its checks are skipped")
    for n in ["table1_complexes_part1", "table1_complexes_part2", "table2_conformation_change", "table3_atom_classes",
              "table4_aa_composition_part1", "table4_aa_composition_part2", "table5_polar_interactions",
              "table6_chemical_character_packing_part1", "table6_chemical_character_packing_part2"]:
        assert (TABLES / f"{n}.png").exists(), n


def main():
    failed = 0
    for f in CHECKS:
        try:
            f()
            print(f"PASS {f.__name__}")
        except Exception:
            failed += 1
            print(f"FAIL {f.__name__}")
            traceback.print_exc()
    print(f"{len(CHECKS) - failed}/{len(CHECKS)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
