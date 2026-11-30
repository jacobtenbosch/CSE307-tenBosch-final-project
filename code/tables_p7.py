"""Phase 7: Tables 1-6 (CSV + Markdown + rendered PNG), this work vs the paper. Reporting only.

Paper values are shown beside the project's values and never used to change them. The paper's Table 1 B column and
Table 2 text were transcribed from the PDF (data/reference/paper_table1_B_transcribed.csv, paper_table2_transcribed.csv).
"""
import statistics

from fig_common import *

REPO_OF = {v: k for k, v in PAPER_CODE.items()}          # paper code -> repo code
SEC_NAME = {"A": "A. Protease-inhibitor (19)", "B": "B. Large protease complexes (5)", "C": "C. Antibody-antigen (19)",
            "D": "D. Enzyme complexes (9)", "E": "E. G-proteins, cell cycle, signal transduction (11)",
            "F": "F. Miscellaneous (12)"}
GROUP_LABEL = {"A": "Protease-inhibitor", "B": "Large protease complexes", "C": "Antibody-antigen",
               "D": "Enzyme complexes", "E": "G-proteins, signal transd.", "F": "Miscellaneous", "all": "All complexes"}
# group mean (s.d.) printed in the paper's Table 1 (transcribed from the PDF text)
PUB_T1 = {"A": dict(B=(1530, 170), nhb=(9.5, 2.3), nwat=(14.6, 4.7)), "B": dict(B=(3300, 540), nhb=(15.8, 4.3)),
          "C": dict(B=(1680, 260), nhb=(8.5, 3.5)), "D": dict(B=(2030, 630), nhb=(8.9, 4.4)),
          "E": dict(B=(2500, 1090), nhb=(14.2, 7.5)), "F": dict(B=(1870, 840), nhb=(8.4, 3.4)),
          "all": dict(B=(1940, 760), nhb=(10.1, 4.8), nwat=(18.3, 11.1))}
# group mean (s.d.) printed in the paper's Table 6: nonpolar, polar, charged, atoms, V/Vo, %B, V'/Vo, %B'
PUB_T6 = {"A": [(61, 4), (29, 3), (9, 4), (170, 16), (1.00, 0.01), (34, 9), (1.00, 0.01), (63, 16)],
          "B": [(54, 4), (26, 3), (20, 4), (348, 49), (1.02, 0.03), (25, 7), None, None],
          "C": [(51, 4), (33, 3), (15, 4), (185, 29), (1.01, 0.03), (21, 8), None, None],
          "D": [(56, 4), (24, 3), (20, 4), (221, 75), (1.02, 0.02), (20, 7), None, None],
          "E": [(56, 4), (25, 3), (19, 4), (264, 117), (1.02, 0.02), (26, 4), None, None],
          "F": [(57, 4), (28, 3), (14, 4), (202, 95), (1.01, 0.04), (28, 6), None, None],
          "all": [(56, 6), (29, 6), (15, 6), (211, 81), (1.01, 0.02), (26, 9), (1.00, 0.02), (59, 18)]}


def _t1_paper_rows():
    return read_csv(REF / "paper_table1_B_transcribed.csv")


def _emit(name, header, rows, title, foot, widths, parts=None, aligns=None, fontsize=9, fig_w=11.0, **kw):
    """Write CSV + MD for all rows, and one PNG per part (parts: list of (suffix, start, stop) row slices)."""
    write_table_files(name, header, rows, title, foot, TABLES)
    pngs = []
    parts = parts or [("", 0, len(rows))]
    for i, (suffix, a, b) in enumerate(parts):
        t = title if len(parts) == 1 else f"{title} (part {i + 1} of {len(parts)})"
        f = foot if i == len(parts) - 1 or i == 0 else foot
        pngs.append(render_table_png(name + suffix, header, rows[a:b], t, f, widths=widths, aligns=aligns,
                                     fontsize=fontsize, fig_w=fig_w, **kw))
    return pngs


def _d(m, p, nd=0):
    if m is None or p is None:
        return ""
    v = round(m - p, nd)
    return "0" if v == 0 else f"{v:+.{nd}f}"


# ------------------------------------------------------------------ Table 1
def table1():
    ia = {r["pdb_code"]: r for r in read_csv(RESULTS / "interface_areas.csv")}
    hb = {r["pdb_code"]: r for r in read_csv(RESULTS / "hbond_per_complex.csv")}
    wt = {r["pdb_code"]: r for r in read_csv(RESULTS / "water_per_complex.csv")}
    header = ["Code", "Complex", "Res (Å)", "B mine", "B paper", "ΔB", "Nhb mine", "Nhb paper", "ΔNhb", "Nwat mine",
              "Nwat paper", "ΔNwat"]
    rows, vals = [], {s: dict(B=[], nhb=[], nwat=[]) for s in "ABCDEF"}
    allv = dict(B=[], nhb=[], nwat=[])
    cur = None
    for r in _t1_paper_rows():
        s = r["section"]
        if s != cur:
            rows.append(("section", [SEC_NAME[s]] + [""] * (len(header) - 1)))
            cur = s
        pc = r["paper_code"]
        rc = REPO_OF.get(pc, pc)
        pB, pH = float(r["paper_B"]), int(r["paper_nhb"])
        pW = int(r["paper_nwat"]) if r["paper_nwat"] else None
        if pc.startswith("*"):
            rows.append(("na", [f"({pc})", r["complex"] + "  [n/a (not in PDB)]", r["paper_res"], "n/a", f"{pB:.0f}", "", "n/a",
                                f"{pH}", "", "n/a" if pW is not None else "", f"{pW}" if pW is not None else "", ""]))
            continue
        code = pc if rc == pc else f"{pc}†"
        mB = float(ia[rc]["B"])
        mH = int(hb[rc]["my_nhb"])
        w = wt.get(rc)
        mW = int(w["my_nwat"]) if w and w["status"] == "ok" else None
        vals[s]["B"].append(mB)
        vals[s]["nhb"].append(mH)
        allv["B"].append(mB)
        allv["nhb"].append(mH)
        if mW is not None and pW is not None:
            vals[s]["nwat"].append(mW)
            allv["nwat"].append(mW)
        rows.append(("normal", [code, r["complex"], r["paper_res"], f"{mB:.0f}", f"{pB:.0f}", _d(mB, pB), f"{mH}", f"{pH}",
                                _d(mH, pH), "" if mW is None else f"{mW}", "" if pW is None else f"{pW}",
                                _d(mW, pW)]))
    rows.append(("section", ["Group mean (s.d.): this work (rows) vs paper (published)"] + [""] * (len(header) - 1)))
    for s in list("ABCDEF") + ["all"]:
        v = allv if s == "all" else vals[s]
        pub = PUB_T1[s]
        n = len(v["B"])
        cells = ["", f"{GROUP_LABEL[s]}: n = {n} (paper {dict(A=19, B=5, C=19, D=9, E=11, F=12, all=75)[s]})", ""]
        for key, nd in (("B", 0), ("nhb", 1), ("nwat", 1)):
            mm = statistics.mean(v[key]) if v[key] else None
            ms = statistics.stdev(v[key]) if len(v[key]) > 1 else None
            pm = pub.get(key)
            cells += [f"{mm:.{nd}f} ({ms:.{nd}f})" if mm is not None and ms is not None and (key != "nwat" or s in ("A", "all")) else "",
                      f"{pm[0]:g} ({pm[1]:g})" if pm else "",
                      _d(mm, pm[0], nd) if pm and mm is not None else ""]
        rows.append(("mean", cells))
    foot = [f"This work: n = 72 complexes (the 3 gift complexes *1-*3 are not in the PDB and appear as n/a; their paper values are shown). "
            f"B: FreeSASA Lee-Richards, probe 1.4 Å; Nhb: HBPLUS; Nwat: waters within vdW + 1 Å of both components, only for the paper's resolution ≤ 2.4 Å subset.",
            "† Repo 1a0o = paper 1a0b (CheA-CheY); repo 2jel = paper 1jel (superseded entry); the paper's code is shown. "
            "Paper B transcribed from the PDF and checked against the published group means (not used in any calculation).",
            "Nwat mean/s.d.: this work over the complexes with a paper value (35: 1jhl has no waters in its file; paper's 36 include *3); "
            "published all-complex mean 18.3 (11.1) includes *3. Group means: this work over repo complexes; paper values as printed (incl. gift complexes). s.d. = sample s.d."]
    n_rows = len(rows)
    # split at the start of section D
    cut = next(i for i, (st, c) in enumerate(rows) if st == "section" and c[0].startswith("D."))
    pngs = _emit("table1_complexes", header, rows, "Table 1. Protein-protein complexes: interface area B, hydrogen bonds and waters (n = 72)",
                 foot, [0.9, 3.4, 0.6, 1.2, 1.2, 0.7, 1.0, 1.0, 0.7, 1.1, 1.1, 0.8],
                 parts=[("_part1", 0, cut), ("_part2", cut, n_rows)],
                 aligns=["left", "left"] + ["right"] * 10, fig_w=12.5)
    return pngs


# ------------------------------------------------------------------ Table 2
def table2():
    ia = {r["pdb_code"]: float(r["B"]) for r in read_csv(RESULTS / "interface_areas.csv")}
    t2 = read_csv(REF / "paper_table2_transcribed.csv")
    header = ["Code", "Complex", "B (Å²), this work", "Type of change"]
    rows, check, cur = [], [], None
    for r in t2:
        if r["section"] != cur:
            cur = r["section"]
            rows.append(("section", [cur, "", "", ""]))
        pc = r["paper_code"]
        rc = REPO_OF.get(pc, pc)
        if pc == "*3":
            rows.append(("normal", ["(*3)", r["complex"], "n/a (not in PDB)", r["type_of_change"]]))
            mine = None
        else:
            mine = ia[rc]
            code = pc if rc == pc else f"{pc}†"
            rows.append(("normal", [code, r["complex"], f"{mine:.0f}", r["type_of_change"]]))
        check.append(dict(paper_code=pc, repo_code=("" if pc == "*3" else rc), complex=r["complex"],
                          my_B=("" if mine is None else f"{mine:.1f}"), paper_B=r["paper_B"],
                          diff=("" if mine is None else f"{mine - float(r['paper_B']):+.1f}"),
                          my_B_gt_2000=("n/a" if mine is None else str(mine > 2000))))
    import csv as _csv
    with open(TABLES / "table2_B_check.csv", "w", newline="", encoding="utf-8") as f:
        w = _csv.DictWriter(f, fieldnames=list(check[0]))
        w.writeheader()
        w.writerows(check)
    foot = ["Conformation changes: text transcribed from the paper's Table 2; no free-vs-bound comparison was done here (descriptive table). "
            "The B column is this work's interface area (outputs/results/interface_areas.csv); the paper's B values are in table2_B_check.csv.",
            "The same 20 complexes in the paper's order. *3 (β-lactamase-BLIP) is not in the PDB, so its B reads n/a. n = 19 complexes with B here. "
            "With this work's B, 1aip (1904 Å²) falls below the paper's 2000 Å² cut-off (paper: 2940 Å²); see table2_B_check.csv."]
    pngs = _emit("table2_conformation_change", header, rows,
                 "Table 2. Conformation change upon formation of large interfaces (n = 19 of the paper's 20 rows)", foot,
                 [0.6, 2.6, 1.3, 5.6], aligns=["left", "left", "right", "left"], fig_w=13.0, wrap_col=3, wrap_chars=80)
    gt = [c for c in check if c["my_B_gt_2000"] == "True"]
    lt = [c["paper_code"] for c in check if c["my_B_gt_2000"] == "False"]
    return pngs, dict(n_available=len([c for c in check if c["my_B"]]), n_gt_2000=len(gt), below=lt)


# ------------------------------------------------------------------ Table 3
def table3():
    ours = {(r["section"], r["category"], r["group"], r["quantity"]): r for r in read_csv(RESULTS / "atom_class_table3.csv")}
    paper = read_csv(REF / "paper_table3.csv")
    cols = [("all_interfaces", "all_interfaces", "interface"), ("protease_inhibitor", "protease_inhibitor", "interface"),
            ("antibody_antigen", "antibody_antigen", "interface"), ("other_interfaces", "other_interfaces", "interface"),
            ("accessible_surface", "all_interfaces", "accessible_free")]
    names = {"atoms_per_interface": "Average number", "contact": "Contact", "buried": "Buriedᵃ",
             "buried_with_water": "Buried with waterᵇ", "main_chain": "Main-chain", "side_chain": "Side-chain",
             "non_protein": "Non-protein groups"}
    title_cols = ["All interfaces", "Protease-inhibitor", "Antibody-antigen", "Other interfaces", "Accessible surface"]
    header = ["Category"] + ["mine", "paper", "Δ"] * 5
    rows, sec = [], None
    rows.append(("section", [""] + [x for t in title_cols for x in (t, "", "")]))
    for p in paper:
        s = p["section"]
        if s != sec:
            sec = s
            if s == "A_number_fraction":
                rows.append(("section", ["A. Number fraction"] + [""] * (len(header) - 1)))
            if s == "B_area_fraction":
                rows.append(("section", ["B. Area fractionᶜ"] + [""] * (len(header) - 1)))
        cells = [names[p["category"]] if s != "average_number" else "Average number"]
        for pcol, grp, qty in cols:
            pv = p[pcol]
            o = ours.get((s, p["category"], grp, qty))
            nd = 3 if p["category"] == "non_protein" else (0 if s == "average_number" else 2)
            if p["category"] == "buried_with_water":
                cells += ["not computed", pv if pv != "" else "–", ""] if pcol != "accessible_surface" else ["–", "–", ""]
                continue
            mv = fnum(o["ours_mean_of_complexes"]) if o and o["ours_mean_of_complexes"] != "" else None
            pvf = fnum(pv)
            if pcol == "accessible_surface" and pv == "":
                cells += ["–", "–", ""]
                continue
            cells += [fmt(mv, nd, "–"), fmt(pvf, nd if p["category"] != "non_protein" else 3, "–") if pv != "0" else "0",
                      _d(mv, pvf, nd)]
        rows.append(("normal", cells))
    foot = ["n = 72 complexes (24 protease-inhibitor, 17 antibody-antigen, 31 others; paper 75 = 24/19/32). Values: mean of the per-complex values "
            "(pooled values are in outputs/results/atom_class_table3.csv). Accessible surface: surface of the free components.",
            "a Interface atoms with zero accessible-surface area. b 'Buried with water' needs the solvent-aware calculation of the 36 high-resolution "
            "structures and is not computed here (paper values shown). c Average interface area per atom 8.8 Å² here vs 9.2 Å² in the paper.",
            "Known deviation: buried-atom fraction 0.23 here vs 0.35 (area 0.23 vs 0.26); contact fractions agree."]
    pngs = _emit("table3_atom_classes", header, rows, "Table 3. Categories of interface atoms (n = 72)", foot,
                 [1.9] + [0.95, 0.75, 0.6] * 5, aligns=["left"] + ["right"] * 15, fontsize=8.5, fig_w=13.5)
    return pngs


# ------------------------------------------------------------------ Table 4
T4_PAIRS = [("all", "All complexes"), ("pi", "Protease-inhibitor"), ("ab", "Antibody-antigen"), ("oth", "Others")]


def table4():
    data = read_csv(RESULTS / "aa_composition_table4.csv")
    res = {r["residue"]: r for r in data}
    order = [r["residue"] for r in data if len(r["residue"]) == 3 and r["residue"].isupper()] + ["Others", "Ratio(charged/hydrophobic)"]
    out_pngs = []
    allrows = {}
    for idx, (groups, olig) in enumerate([(T4_PAIRS[:2], True), (T4_PAIRS[2:], False)]):
        header = ["Type"]
        title_row = [""]
        for g, label in groups:
            header += ["A mine", "A paper", "B mine", "B paper"]
            title_row += [label, "", "", ""]
        if olig:
            header += ["Surface", "Interior", "Interface"]
            title_row += ["Oligomers (paper)", "", ""]
        rows = [("section", title_row)]
        for k in order:
            r = res[k]
            nm = "Ratioᶜ" if k.startswith("Ratio") else ("Othersᵇ" if k == "Others" else k.capitalize())
            nd = 1
            cells = [nm]
            for g, _ in groups:
                for ab in "AB":
                    cells += [fmt(r[f"{g}_{ab}_ours_mean"], nd), fmt(r[f"{g}_{ab}_paper"], nd)]
            if olig:
                cells += [fmt(r["olig_surface"], nd), fmt(r["olig_interior"], nd), fmt(r["olig_interface"], nd)]
            rows.append(("normal", cells))
        allrows[idx] = (header, rows)
        foot = ["Per cent area contributions to the solvent-accessible surface of the complexes (A) and to the interface (B); this work: mean of "
                "n = 72 complexes (24/17/31), paper n = 75 (24/19/32). Oligomer columns are copied from the paper (Janin et al. 1988).",
                "b Non-protein groups. c Charged/hydrophobic ratio of the sums (Arg, Lys, Asp, Glu)/(Ile, Leu, Val, Phe, Met). "
                "Differences (mine − paper) for every cell are in table4_aa_composition.csv."]
        title = "Table 4. Amino acid composition of protein-protein interfaces (n = 72)"
        pngs = render_table_png(f"table4_aa_composition_part{idx + 1}", header, rows,
                                f"{title} (part {idx + 1} of 2)", foot,
                                widths=[1.5] + [1.1] * (len(header) - 1), aligns=["left"] + ["right"] * (len(header) - 1),
                                fontsize=9, fig_w=12.0)
        out_pngs.append(pngs)
    # one full CSV/MD with mine, paper and difference for all columns
    header = ["Type"]
    for g, label in T4_PAIRS:
        for ab in "AB":
            header += [f"{label} {ab} mine", f"{label} {ab} paper", f"{label} {ab} diff"]
    header += ["Oligomer surface", "Oligomer interior", "Oligomer interface"]
    rows = []
    for k in order:
        r = res[k]
        cells = [k]
        for g, _ in T4_PAIRS:
            for ab in "AB":
                cells += [r[f"{g}_{ab}_ours_mean"], r[f"{g}_{ab}_paper"], r[f"{g}_{ab}_diff"]]
        cells += [r["olig_surface"], r["olig_interior"], r["olig_interface"]]
        rows.append(("normal", cells))
    write_table_files("table4_aa_composition", header, rows,
                      "Table 4. Amino acid composition of protein-protein interfaces (n = 72, mine vs paper)",
                      ["A = accessible surface of the complexes, B = interface; mean of per-complex % areas."], TABLES)
    return out_pngs


# ------------------------------------------------------------------ Table 5
def table5():
    data = read_csv(RESULTS / "hbond_table5.csv")
    header = ["Type", "Fraction, mine (pooled)", "per-complex mean", "Paper", "Δ (pooled − paper)"]
    rows = [("section", ["A. H-bondᵃ", "", "", "", ""])]
    sec = None
    for r in data:
        t = r["table"]
        if t == "5A":
            pass
        else:
            if r["basis"] != "distinct polar atoms":
                continue
            if sec is None:
                sec = True
                rows.append(("section", ["B. Donor/acceptor groupᶜ", "", "", "", ""]))
        pm = fnum(r["pooled_fraction"])
        pp = fnum(r["paper_fraction"])
        rows.append(("normal", [r["category"].replace("side-chain", "Side-chain").replace("main-chain", "Main-chain")
                                if t == "5A" else r["category"],
                                fmt(pm, 3, "–"), fmt(r.get("per_complex_mean"), 3, "–"),
                                fmt(pp, 2, "–"), _d(pm, pp, 3) if pp is not None else ""]))
    foot = ["n = 72 complexes. Average number of hydrogen bonds: 10.07 here (72 complexes) vs 10.1 in 75 interfaces. a H-bonds from HBPLUS between the two components, "
            "protein-protein only. Fractions are pooled over all complexes (headline); the per-complex mean is listed beside.",
            "b Known deviation: charged vs neutral H-bonds are 0.47 / 0.53 here vs 0.30 / 0.70 in the paper, although the Arg/Lys and Asp/Glu group "
            "fractions of part B agree; the paper's 'charged' definition is probably narrower than 'either partner is Arg/Lys/Asp/Glu' (no adjustment made).",
            "c Fraction of the polar groups involved in all H-bonds as donor or acceptor (each distinct polar atom once per complex). Bond counts: 725 bonds."]
    rows = [(s, [c.replace("Neutral", "Neutralᵇ") if c == "neutral" else c for c in cells]) for s, cells in rows]
    rows = [(s, [("Neutralᵇ" if c == "neutral" else ("Chargedᵇ" if c == "charged" else ("Salt bridge" if c == "salt bridge" else c))) for c in cells])
            for s, cells in rows]
    fix = {"A. H-bond a": "A. H-bondᵃ", "B. Donor/acceptor group c": "B. Donor/acceptor groupᶜ", "Neutral b": "Neutralᵇ",
           "Charged b": "Chargedᵇ"}
    rows = [(st, [fix.get(c, c) for c in cells]) for st, cells in rows]
    foot = [f.replace(" a H-bonds", " ᵃ H-bonds").replace("b Known", "ᵇ Known").replace("c Fraction", "ᶜ Fraction") for f in foot]
    pngs = _emit("table5_polar_interactions", header, rows, "Table 5. Polar interactions at protein-protein interfaces (n = 72)", foot,
                 [3.2, 1.6, 1.4, 0.9, 1.5], aligns=["left", "right", "right", "right", "right"], fig_w=10.5)
    return pngs


# ------------------------------------------------------------------ Table 6
def table6():
    cc = {r["pdb_code"]: r for r in read_csv(RESULTS / "chemical_character_per_complex.csv")}
    vp = {r["pdb_code"]: r for r in read_csv(RESULTS / "voronoi_per_complex.csv")}
    p6 = read_csv(REF / "paper_table6.csv")
    gm = {(r["section"], r["quantity"]): r for r in read_csv(RESULTS / "chemical_character_table6.csv") if r["kind"] == "group_mean"}
    vg = {(r["section"], r["quantity"]): r for r in read_csv(RESULTS / "voronoi_group_stats.csv") if r["rule"] == "radical"}
    header = ["Code", "Non-polar %", "Neutral polar %", "Charged %", "Interface atoms", "V/Vo", "%B", "V'/Vo", "%B'"]
    rows, csv_rows = [], []
    cur = None
    pk = [("nonpolar_pct", 0), ("polar_pct", 0), ("charged_pct", 0), ("interface_atoms", 0), ("V_over_Vo", 2), ("pctB", 0),
          ("Vprime_over_Vo", 2), ("pctB_water", 0)]
    for r in p6:
        s = r["section"]
        if s != cur:
            cur = s
            rows.append(("section", [SEC_NAME[s].replace("A. Protease-inhibitor (19)", "A. Protease-inhibitor (19)")] + [""] * 8))
        pc = r["paper_file"]
        rc = REPO_OF.get(pc, pc)
        gift = pc.startswith("*")
        mine = [None] * 8
        flag = ""
        if not gift:
            c, v = cc[rc], vp[rc]
            mine = [fnum(c["nonpolar_pct"]), fnum(c["polar_pct"]), fnum(c["charged_pct"]), fnum(c["interface_atoms"]),
                    fnum(v["V_over_Vo_radical"]), fnum(v["pctB_radical"]), fnum(v["Vp_over_Vo_radical"]), fnum(v["pctBp_radical"])]
            if fnum(v["n_waters"], 0) == 0 and mine[6] is not None:
                # no solvent in the file: V'/Vo is still defined (no waters) but is not a with-solvent value
                flag = "‡"
        cells = [f"({pc})" if gift else (pc if rc == pc else f"{pc}†")]
        cs = [pc]
        for i, (k, nd) in enumerate(pk):
            pv = fnum(r[k])
            mv = mine[i]
            ms = "–" if mv is None else f"{mv:.{nd}f}"
            if i >= 6 and flag and mv is not None:
                ms += "‡"
            ps = "" if pv is None else f"{pv:.{nd}f}"
            cells.append(f"{ms} ({ps})" if ps else ms)
            cs += ["" if mv is None else f"{mv:.{nd + 1}f}", ps, _d(mv, pv, nd + 1)]
        if gift:
            cells[0] = f"({pc}) n/a, not in PDB"
        rows.append(("na" if gift else "normal", cells))
        csv_rows.append(cs)
    rows.append(("section", ["Group mean (s.d.): this work vs paper (published)"] + [""] * 8))
    for s in list("ABCDEF") + ["all"]:
        cells = [GROUP_LABEL[s]]
        quant = ["nonpolar_pct", "polar_pct", "charged_pct", "interface_atoms"]
        pub = PUB_T6[s]
        for i in range(8):
            if i < 4:
                g = gm[(s if s != "all" else "all", quant[i])]
            else:
                g = vg[(s, ["V/Vo", "%B", "V'/Vo", "%B'"][i - 4])]
            nd = 2 if i in (4, 6) else (0 if i != 3 else 0)
            if i < 4:
                m, sd = float(g["ours"]), float(g["ours_sd"]) if g["ours_sd"] else None
            else:
                m, sd = float(g["ours_mean"]), float(g["ours_sd"])
            ms = f"{m:.{nd}f} ({sd:.{nd}f})"
            ps = ""
            if pub[i]:
                ps = f"{pub[i][0]:.{nd}f} ({pub[i][1]:.{nd}f})"
            cells.append(f"{ms}\nvs {ps}" if ps else ms)
        rows.append(("mean", cells))
    foot = ["Cell format: this work (paper). n = 72 complexes (gift complexes *1-*3 shown as n/a with the paper's values). V/Vo and V'/Vo with the radical-plane rule; "
            "%B and %B' are shares of the interface area (assumption in Phase 6 for %B').",
            "† Repo 1a0o = paper 1a0b; repo 2jel = paper 1jel. ‡ 1jhl: no waters in its file, so its V'/Vo (and %B') are computed without solvent; the paper has no V' for 1jhl. "
            "Group means: this work over repo complexes (V'/Vo n = 36 incl. 1jhl; %B' likewise), 'vs' = values printed in the paper's Table 6 (incl. gift complexes).",
            "Charged/non-polar/neutral polar: this project's atom-type rules (Phase 4); the three types sum to 100 − non-protein share. Differences (mine − paper) per cell are in the CSV."]
    # CSV with explicit columns
    csv_header = ["paper_code"]
    for k, _ in pk:
        csv_header += [f"{k}_mine", f"{k}_paper", f"{k}_diff"]
    write_table_files("table6_chemical_character_packing", csv_header, [("normal", c) for c in csv_rows],
                      "Table 6 (per complex, mine vs paper)", foot, TABLES)
    cut = next(i for i, (st, c) in enumerate(rows) if st == "section" and c[0].startswith("D."))
    end_per = next(i for i, (st, c) in enumerate(rows) if st == "section" and c[0].startswith("Group mean"))
    # rows include group-mean rows for the image; write MD for the image rows too
    write_table_files("table6_chemical_character_packing_display", header, rows,
                      "Table 6. Chemical character and atomic volumes (this work (paper))", foot, TABLES)
    pngs = []
    for i, (suffix, a, b) in enumerate([("_part1", 0, cut), ("_part2", cut, len(rows))]):
        pngs.append(render_table_png("table6_chemical_character_packing" + suffix, header, rows[a:b],
                                     f"Table 6. Chemical character and atomic volumes of interfaces, radical-plane Voronoi (n = 72) (part {i + 1} of 2)",
                                     foot, widths=[1.9, 1.15, 1.25, 1.1, 1.3, 1.1, 1.0, 1.1, 1.0],
                                     aligns=["left"] + ["right"] * 8, fontsize=9, fig_w=12.5))
    return pngs
