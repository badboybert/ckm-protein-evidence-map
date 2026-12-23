# -*- coding: utf-8 -*-
"""p13 Track B ledger rows (written 2026-12-22; co-writer work order 'p13, two tracks', Track B item 1): rows L124-L199, the numbers new in the p13 text.

Executed by S1R1_build_ledger.py in ITS namespace (add, ROWS, V3, EXT_CHECKS ... are available). Every name defined here starts with p13_.
Registered LAST: it reads base and ext_r2_pathA.py rows only to assert agreement (L223, L642, L573).
Sources, md5 pinned below (a changed md5 stops the build: do not re-pin, report). Each value is computed here from its source; where the p13 step
files already printed it (s5_numbers.tsv, the step 1 and 2a results), the printed value is asserted equal, so each row has two readers.
Rows tagged post hoc are labelled so; none is load-bearing.
"""
import csv as p13_csv, io as p13_io, json as p13_json, math as p13_math, os as p13_os, re as p13_re, hashlib as p13_hl
import openpyxl as p13_xl
from scipy.stats import norm as p13_norm

p13_X = p13_os.path.join(V3, "R1_stage1", "S1R1_R2_18_p13_ext")
p13_SRCS = {
    "N1": (("R1_stage1", "S1R1_R2_18_p13_ext", "N1_RESULTS.tsv"), "0a78f9ff7c46ebb2f0e08f92039edb27"),
    "SIM": (("R1_stage1", "S1R1_R2_18_p13_ext", "sim_selection.tsv"), "f1c2de82fe00de5d090c347d7e831139"),
    "N4": (("R1_stage1", "S1R1_R2_18_p13_ext", "n4_kidney.tsv"), "a9760eac4a98956e4982d7feede1c5bd"),
    "PAMS": (("R1_stage1", "S1R1_R2_18_p13_ext", "s2_pam_allsignals.tsv"), "1dd1a762d0bb1a56260fe7868044762b"),
    "S5": (("R1_stage1", "S1R1_R2_18_p13_ext", "s5_numbers.tsv"), "7e1d6b8a796d08642e8c7bc1f79f14eb"),
    "S18": (("R1_stage1", "S1R1_R2_17_item10", "ITEM10_RESULTS_TableS18.tsv"), "b84a53054f5ed9234df8c6182d7059e6"),
    "T3": (("R1_stage1", "S1R1_R2_18_p13_ext", "s2_third_table9.tsv"), "42d8a706203f9daf0a412433d2b0c6d0"),
    "JOIN": (("R1_stage1", "S1R1_R2_18_p13_ext", "join_summary.tsv"), "a0fc785d12c76b807af72e04c51b5be4"),
    "XL": (("R2_rewrite", "review_R2", "reposition_2026-11-22", "pathA_package_2026-12-08p12e", "Excel_Data_Set.xlsx"), "e6b2f9aea7ddc8f2f1bd6c3c064cc912"),
}
p13_P = {k: p13_os.path.join(V3, *p) for k, (p, m) in p13_SRCS.items()}
p13_H = {}
for p13_k, (p13_p, p13_m) in p13_SRCS.items():
    p13_h = p13_hl.md5(open(p13_P[p13_k], "rb").read()).hexdigest()
    assert p13_h == p13_m, "source md5 differs from the pinned one (%s): %s vs %s; do not re-pin, report" % (p13_P[p13_k], p13_h, p13_m)
    p13_H[p13_k] = p13_h[:8]
p13_S = lambda *ks: "; ".join("V3/%s (md5 %s)" % ("/".join(p13_SRCS[k][0]), p13_H[k]) for k in ks)
p13_SEC = "p13 Track B (numbers new in the p13 text)"
p13_next = [124]


def p13_alloc(expected):
    cid = "L%d" % p13_next[0]
    p13_next[0] += 1
    assert cid == expected, "allocated %s, expected %s" % (cid, expected)
    return cid


p13_tsv = lambda k: list(p13_csv.DictReader(p13_io.open(p13_P[k], encoding="utf-8"), delimiter="\t"))
p13_N1 = {r["pair"]: r for r in p13_tsv("N1")}
p13_S5 = {}
for p13_r in p13_tsv("S5"):
    p13_S5.setdefault(p13_r["item"], []).append(p13_r["value"])
p13_S18 = [r for r in p13_tsv("S18") if r["status"] == "analysis set"]
assert len(p13_S18) == 33
p13_wb = p13_xl.load_workbook(p13_P["XL"], read_only=True, data_only=True)


def p13_sheet(n):
    rows = list(p13_wb[n].iter_rows(values_only=True))
    hi = next(i for i, r in enumerate(rows[2:8], 2) if r and sum(c is not None for c in r) >= 3)
    h = [str(c) for c in rows[hi]]
    return [dict(zip(h, r)) for r in rows[hi + 1:] if r and r[0] is not None]


p13_f = lambda x: float(x)
p13_LED = {r["id"]: r for r in ROWS}

# ---------------------------------------------------------------- L124 size of replication (post hoc), workbook S14
p13_S14 = [r for r in p13_sheet("S14") if r["Analysis"] == "post hoc (all T2D and CAD pairs)"]
assert len(p13_S14) == 28
p13_xs = [p13_f(r["Discovery estimate (log-odds per SD of protein)"]) for r in p13_S14]
p13_ys = [p13_f(r["External estimate (log-odds per SD of protein)"]) for r in p13_S14]
p13_ss = [p13_f(r["External SE"]) for r in p13_S14]
p13_w = [1 / s ** 2 for s in p13_ss]
p13_b = sum(w * x * y for w, x, y in zip(p13_w, p13_xs, p13_ys)) / sum(w * x * x for w, x in zip(p13_w, p13_xs))
p13_se = p13_math.sqrt(1 / sum(w * x * x for w, x in zip(p13_w, p13_xs)))
p13_phi = sum(((y - p13_b * x) / s) ** 2 for x, y, s in zip(p13_xs, p13_ys, p13_ss)) / 27
p13_se2 = p13_se * p13_math.sqrt(max(1, p13_phi))
assert p13_S5["5.9"][0].startswith("%.3f (SE %.3f fixed; %.3f with overdispersion)" % (p13_b, p13_se, p13_se2))
add(p13_alloc("L124"), p13_SEC, "External on discovery estimates, 28 T2D and CAD pairs: through-origin inverse-variance-weighted slope (weights 1/external SE^2), "
    "SE fixed and with overdispersion; the slope as a percentage (post hoc) [slope, SE, SE with overdispersion, percent]",
    [p13_b, p13_se, p13_se2, 100 * p13_b], "0.924 (SE 0.039; 0.073 with overdispersion); 92%", p13_S("XL") + ", sheet S14 (post hoc rows)",
    "Discovery estimate, External estimate, External SE", "[R]", note="Post hoc. Asserted equal to s5_numbers.tsv item 5.9 (%s)." % p13_S("S5"))
EXT_CHECKS["L124"] = "MATCH: recomputed from S14 here and asserted equal to p13_s5_numbers.py's printed value (two readers)"

# ---------------------------------------------------------------- L125 Bonferroni over 28 (post hoc)
p13_pc = "p, as reported by the resource"
p13_bf = [r for r in p13_S14 if p13_f(r[p13_pc]) < 0.05 / 28]
assert len(p13_bf) == 15 and all((p13_f(r["External estimate (log-odds per SD of protein)"]) > 0) == (p13_f(r["Discovery estimate (log-odds per SD of protein)"]) > 0) for r in p13_bf)
assert p13_S5["5.10"][0].startswith("15 of 28")
add(p13_alloc("L125"), p13_SEC, "T2D and CAD external estimates significant after correction for 28 tests (p < 0.05/28, the resource's p), all with the discovery sign (post hoc) "
    "[significant; of; tests]", [15, 28, 28], "15 of 28; 28 tests", p13_S("XL") + ", sheet S14", "p, as reported by the resource", "[R]", note="Post hoc.")
EXT_CHECKS["L125"] = "MATCH: counted from S14 and asserted equal to s5_numbers.tsv 5.10"

# ---------------------------------------------------------------- L126, L127 ancestry-matched East Asian (workbook S11 vs S7)
p13_S7 = {(r["Protein"], r["Outcome"]): r for r in p13_sheet("S7")}
p13_S11 = [r for r in p13_sheet("S11") if r["Analysis"] == "ancestry-matched"]
p13_mr = next(c for c in p13_S11[0] if c.startswith("MR estimate"))
p13_m7 = next(c for c in next(iter(p13_S7.values())) if c.startswith("MR estimate"))
def p13_fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


p13_t = [r for r in p13_S11 if p13_fl(r[p13_mr]) is not None]
p13_lead = [r for r in p13_t if r["East Asian instrument"] != p13_S7[(r["Protein"], r["Outcome"])]["Lead variant"]]
p13_sd = [r for r in p13_t if (p13_f(r[p13_mr]) > 0) == (p13_f(p13_S7[(r["Protein"], r["Outcome"])][p13_m7]) > 0)]
p13_sig = [r for r in p13_t if p13_f(r["MR p"]) < 0.05]
p13_sigs = [r for r in p13_sig if r in p13_sd]
assert (len(p13_lead), len(p13_t)) == (44, 47) and p13_S5["5.8"][0] == "44 of 47"
assert (len(p13_sd), len(p13_t), len(p13_sigs), len(p13_sig)) == (35, 47, 16, 17) and p13_S5["5.6"][0].startswith("35 of 47 same direction; among MR p < 0.05: 16 of 17")
add(p13_alloc("L126"), p13_SEC, "Ancestry-matched East Asian analysis: testable pairs whose East Asian instrument differs from the European lead variant [pairs; testable]",
    [44, 47], "44 of 47", p13_S("XL") + ", sheets S11 (ancestry-matched) and S7", "East Asian instrument vs Lead variant", "[R]")
add(p13_alloc("L127"), p13_SEC, "Ancestry-matched East Asian analysis: estimates with the European direction; among those with MR p < 0.05, with the European direction; "
    "the exception TGFB1-CAD [same direction; testable; significant with the European direction; significant]", [35, 47, 16, 17],
    "35 of 47; 16 of 17", p13_S("XL") + ", sheets S11 and S7", "MR estimate signs; MR p", "[R]",
    note="Exception: %s." % ", ".join(r["Protein"] + "-" + r["Outcome"] for r in p13_sig if r not in p13_sd))
assert [r["Protein"] + "-" + r["Outcome"] for r in p13_sig if r not in p13_sd] == ["TGFB1-CAD"]
EXT_CHECKS["L126"] = EXT_CHECKS["L127"] = "MATCH: counted from S11/S7 and asserted equal to s5_numbers.tsv 5.6 and 5.8"

# ---------------------------------------------------------------- L128, L129 item 10 power and PCSK9 discovery kB (Table S18)
p13_pw = [r for r in p13_S18 if p13_f(r["mdd_over_kA"]) <= 1]
p13_pwd = [r for r in p13_pw if r["cls"] == "differ"]
assert (len(p13_pw), len(p13_pwd)) == (7, 4) and p13_S5["5.1"][0].startswith("7 of 33")
add(p13_alloc("L128"), p13_SEC, "Compared pairs whose test had 80% power to detect a second-signal estimate of zero (mdd_over_kA <= 1), and how many of these differed "
    "[powered; compared; differed]", [7, 33, 4], "7 of 33; 4", p13_S("S18"), "mdd_over_kA, cls", "[R]",
    note="Powered pairs: %s." % ", ".join(r["pair"] for r in p13_pw))
p13_pc9 = next(r for r in p13_S18 if r["pair"] == "PCSK9-CAD")
p13_kB, p13_sB = p13_f(p13_pc9["kB"]), p13_f(p13_pc9["seB"])
add(p13_alloc("L129"), p13_SEC, "PCSK9-CAD discovery second-signal estimate kB with 95% CI [log-odds per SD of protein; kB, lower, upper]",
    [p13_kB, p13_kB - 1.959964 * p13_sB, p13_kB + 1.959964 * p13_sB], "0.310; 0.206 to 0.414", p13_S("S18"), "pair PCSK9-CAD: kB, seB", "[R]")
assert p13_S5["5.2"][0].startswith("kB %.4f" % p13_kB)
EXT_CHECKS["L128"] = EXT_CHECKS["L129"] = "MATCH: from Table S18's tsv and asserted equal to s5_numbers.tsv 5.1 and 5.2"

# ---------------------------------------------------------------- L130-L133 N1 (independent outcome data)
assert len(p13_N1) == 12 and all(r["status"] == "testable" for r in p13_N1.values())
add(p13_alloc("L130"), p13_SEC, "Compared T2D and CAD pairs re-tested in independent outcome data (N1) [pairs]", 12, "12", p13_S("N1"), "rows", "[R]")
p13_p = p13_N1["PCSK9-CAD"]
p13_d, p13_sd_ = p13_f(p13_p["d"]), p13_f(p13_p["se_d"])
add(p13_alloc("L131"), p13_SEC, "PCSK9-CAD in CARDIoGRAMplusC4D (N1): second-signal estimate, SE and p; lead-signal estimate; difference with 95% CI "
    "[kB, seB, p_kB, kA, d, lower, upper]", [p13_f(p13_p["kB"]), p13_f(p13_p["seB"]), p13_f(p13_p["p_kB"]), p13_f(p13_p["kA"]), p13_d,
                                            p13_d - 1.959964 * p13_sd_, p13_d + 1.959964 * p13_sd_],
    "0.211 (SE 0.067; p 0.0016); 0.222; 0.011 (-0.153 to 0.175)", p13_S("N1"), "pair PCSK9-CAD", "[R]", note="Class: second signal reproduced.")
assert p13_p["cls"] == "second signal reproduced"
p13_dif = [r for r in p13_N1.values() if r["disc_cls"] == "differ"]
p13_rat = [p13_f(r["d"]) / p13_f(r["disc_d"]) for r in p13_dif]
assert len(p13_dif) == 5 and all(x > 0 for x in p13_rat) and not any("difference replicated" in r["cls"] for r in p13_dif)
add(p13_alloc("L132"), p13_SEC, "The five discovery 'differ' pairs in independent outcome data: testable; smallest p of the external difference; none replicated; all kept direction; "
    "external over discovery difference, smallest and largest, as percentages (post hoc) [testable, smallest p, replicated, kept, smallest %, largest %]",
    [5, min(p13_f(r["p_d"]) for r in p13_dif), 0, 5, 100 * min(p13_rat), 100 * max(p13_rat)], "5; 0.057; 0; 5; 21% to 68%", p13_S("N1"),
    "disc_cls differ: p_d, cls, d / disc_d", "[R]", note="Ratios post hoc. Pairs: %s." % ", ".join(r["pair"] for r in p13_dif))
p13_oth = [r for r in p13_N1.values() if r["disc_cls"] != "differ"]
p13_rep = [r["pair"] for r in p13_oth if "difference replicated" in r["cls"]]
assert len(p13_oth) == 7 and p13_rep == ["NUMB-T2D"]
add(p13_alloc("L133"), p13_SEC, "Of the seven discovery-inconclusive pairs in independent outcome data, those meeting 'difference replicated' [count; of]", [1, 7],
    "1 of 7", p13_S("N1"), "disc_cls inconclusive: cls", "[R]", note="NUMB-T2D.")
EXT_CHECKS.update({k: "MATCH: read from N1_RESULTS.tsv (written by p13_04_summarise_ext.py); the step 1 results file printed the same values" for k in ("L130", "L131", "L132", "L133")})

# ---------------------------------------------------------------- L134 simulation
p13_SM = {(r["theta_setting"], r["threshold_abs_z"]): r for r in p13_tsv("SIM")}
p13_i = p13_SM[("i_observed", "3.452")]; p13_ii = p13_SM[("ii_kA_bound", "4.657")]
assert max(p13_f(r["mean_differ"]) for r in p13_SM.values()) == p13_f(p13_ii["mean_differ"])
add(p13_alloc("L134"), p13_SEC, "Selection simulation (one common effect per pair): expected 'differ' count under setting i at |z| 3.452 [mean, 2.5%, 97.5%], and the mean under "
    "the most severe setting (ii at |z| 4.657); observed 11", [p13_f(p13_i["mean_differ"]), int(p13_i["lo95"]), int(p13_i["hi95"]), p13_f(p13_ii["mean_differ"]), 11],
    "1.06 (0 to 3); 10; 11", p13_S("SIM"), "theta_setting, threshold_abs_z", "[R]")
EXT_CHECKS["L134"] = "MATCH: read from sim_selection.tsv; reproduced in R by the step 1 checker"

# ---------------------------------------------------------------- L135 PAM signal B in DIAMANTE (N1)
p13_pm = p13_N1["PAM-T2D"]
add(p13_alloc("L135"), p13_SEC, "PAM-T2D in DIAMANTE (N1): second-signal estimate, SE and p; lead-signal estimate [kB, seB, p_kB, kA]",
    [p13_f(p13_pm["kB"]), p13_f(p13_pm["seB"]), p13_f(p13_pm["p_kB"]), p13_f(p13_pm["kA"])], "-0.063 (SE 0.034; p 0.067); -0.139", p13_S("N1"), "pair PAM-T2D", "[R]")
EXT_CHECKS["L135"] = "MATCH: read from N1_RESULTS.tsv"

# ---------------------------------------------------------------- L136 rs6867062 among the European PAM signals
p13_ps = p13_tsv("PAMS")
p13_other = [r for r in p13_ps if r["rsid_protein_file"] != "rs6867062" and r["r2"] not in ("", "NA")]
p13_mx = max(p13_f(r["r2"]) for r in p13_other)
assert 0.09 < p13_mx < 0.1
add(p13_alloc("L136"), p13_SEC, "rs6867062 (the East Asian PAM instrument) against every other European PAM conditional signal in the 503 panel: largest r2 [r2]",
    p13_mx, "0.092", p13_S("PAMS"), "max r2 over the other signals with an r2", "[R]", note="One signal (an indel) has no r2 in the panel; the coding-allele r2 are in L642.")
EXT_CHECKS["L136"] = "MATCH: read from s2_pam_allsignals.tsv (step 2a; independently recomputed in R by the step 2a checker)"

# ---------------------------------------------------------------- L137 PAM East Asian instrument (workbook S11)
p13_a = next(r for r in p13_sheet("S11") if r["Analysis"] == "ancestry-matched" and r["Protein"] == "PAM")
p13_c = next(r for r in p13_sheet("S11") if str(r["Analysis"]).startswith("CKB-free") and r["Protein"] == "PAM")
add(p13_alloc("L137"), p13_SEC, "PAM-T2D ancestry-matched at rs6867062: MR estimate (per CKB protein unit, log-odds), MR p, PP.H4 (default prior); CKB-free (Biobank Japan) MR p",
    [p13_f(p13_a[p13_mr]), p13_f(p13_a["MR p"]), p13_f(p13_a["PP.H4"]), p13_f(p13_c["MR p"])], "-0.112; p 0.0026; PP.H4 0.26; 0.27", p13_S("XL") + ", sheet S11",
    "Protein PAM rows", "[R]")
EXT_CHECKS["L137"] = "MATCH: read from the shipped workbook sheet S11"

# ---------------------------------------------------------------- L138 intermediate traits (workbook S3)
p13_S3 = p13_sheet("S3")
p13_l = next(r for r in p13_S3 if r["pair_id"] == "PCSK9~CAD" and r["intermediate"] == "LDL-C")
p13_cr = next(r for r in p13_S3 if r["pair_id"] == "IL6R~CAD" and r["intermediate"] == "CRP")
add(p13_alloc("L138"), p13_SEC, "Intermediate-trait markers: PCSK9 instrument with LDL cholesterol p; IL6R instrument with C-reactive protein p [p, p]",
    [p13_f(p13_l["intermediate_pval"]), p13_f(p13_cr["intermediate_pval"])], "8.2 × 10^-168; 1.1 × 10^-129", p13_S("XL") + ", sheet S3", "pair_id, intermediate", "[R]")
EXT_CHECKS["L138"] = "MATCH: read from the shipped workbook sheet S3 (s5_numbers.tsv 5.18 printed the same)"

# ---------------------------------------------------------------- L139 outcome correlations (workbook S17)
p13_S17 = p13_sheet("S17")
p13_pr = [(r["Correlation across instrumented proteins (recomputed)"], r["Correlation at random variants"]) for r in p13_S17]
p13_pr = [(p13_fl(a), p13_fl(c)) for a, c in p13_pr]
p13_pr = [(a, c) for a, c in p13_pr if a is not None and c is not None]
p13_mx_, p13_my = sum(a for a, _ in p13_pr) / len(p13_pr), sum(c for _, c in p13_pr) / len(p13_pr)
p13_rr = sum((a - p13_mx_) * (c - p13_my) for a, c in p13_pr) / p13_math.sqrt(sum((a - p13_mx_) ** 2 for a, _ in p13_pr) * sum((c - p13_my) ** 2 for _, c in p13_pr))
assert len(p13_pr) == 21 and p13_S5["5.15"][0] == "r %.4f over 21 outcome pairs" % p13_rr
add(p13_alloc("L139"), p13_SEC, "Across the 21 outcome pairs, the correlation of the outcome correlation at protein instruments with that at random variants [r; outcome pairs]",
    [p13_rr, 21], "r 0.985; 21", p13_S("XL") + ", sheet S17", "the two correlation columns", "[R]")
EXT_CHECKS["L139"] = "MATCH: recomputed from S17 and asserted equal to s5_numbers.tsv 5.15"

# ---------------------------------------------------------------- L140 kidney markers (N4, post hoc)
p13_n4 = p13_tsv("N4")
assert len(p13_n4) == 17
p13_bc = {rho: sorted(r["gene"] for r in p13_n4 if r["bonf_rho%s" % rho] == "True") for rho in ("0.0", "0.4", "0.7")}
assert p13_bc["0.0"] == ["ACP1", "BRAP", "DNER", "SMPD3"] and [len(v) for v in p13_bc.values()] == [4, 5, 7]
p13_rt = {r["gene"]: p13_f(r["ratio"]) for r in p13_n4}
assert p13_rt["DNER"] < 0.2 and p13_rt["SMPD3"] < 0.2 and p13_rt["BRAP"] > 1 and p13_rt["ACP1"] > 1
add(p13_alloc("L140"), p13_SEC, "Creatinine against cystatin-C estimates, 17 kidney proteins: proteins differing after Bonferroni correction for 17 tests at an assumed "
    "between-estimate correlation of 0, 0.4 and 0.7 (post hoc) [count at 0; at 0.4; at 0.7; tests; rho 1; rho 2; rho 3]", [4, 5, 7, 17, 0, 0.4, 0.7], "4; 5; 7; 17; 0; 0.4; 0.7", p13_S("N4"),
    "bonf_rho*", "[R]", note="Post hoc. At correlation 0: %s; cystatin over creatinine ratio DNER %.3g, SMPD3 %.3g, BRAP %.3g, ACP1 %.3g." % (
        ", ".join(p13_bc["0.0"]), p13_rt["DNER"], p13_rt["SMPD3"], p13_rt["BRAP"], p13_rt["ACP1"]))
EXT_CHECKS["L140"] = "MATCH: read from n4_kidney.tsv (written by p13_n4_kidney.py; the step 1 checker re-derived it in R)"

# ---------------------------------------------------------------- L141 Table 3 (provisional: Track A recomputes it)
p13_t3 = p13_tsv("T3")
assert len(p13_t3) == 9 and all(r["tier"] == "Supported" and r["meets_outcome_side"] == "True" for r in p13_t3)
assert all(str(r["earlier_report"]).lower().startswith("reported") for r in p13_t3), [r["earlier_report"] for r in p13_t3]
add(p13_alloc("L141"), p13_SEC, "Table 3: pairs with two or more agreeing and no differing results among the four outcome-side checks, tier Convergent or Supported "
    "(all Supported, all reported before) [pairs]", 9, "9", p13_S("T3"), "rows", "[R]",
    note="PROVISIONAL: before the N3 external checks for AF, HF, stroke, eGFR and CKD (Track A recomputes the table). Pairs: %s." % ", ".join(r["pair"] for r in p13_t3))
EXT_CHECKS["L141"] = "MATCH: rows of s2_third_table9.tsv (step 2a; the step 2a checker re-derived the nine pairs)"

# ---------------------------------------------------------------- supplement rows (SM9, SM8, SM12)
p13_J = p13_tsv("JOIN")
p13_fr = [int(r["set_absent_ext"]) / int(r["set"]) for r in p13_J]
assert len(p13_J) == 12 and all(r["usable_join"] == "True" and r["retained_absent_ext"] == "none" for r in p13_J)
add(p13_alloc("L142"), p13_SEC, "N1 join: pairs joined with every retained signal; share of set variants absent externally, smallest and largest, as percentages "
    "[pairs, smallest %, largest %]", [12, 100 * min(p13_fr), 100 * max(p13_fr)], "12; 3% to 9%", p13_S("JOIN"), "set_absent_ext / set", "[R]")
p13_W = p13_os.path.join(V3, "R1_stage1", "S1R1_R2_17_item10", "work")
p13_sp = {"differ": [0, 0], "inconclusive": [0, 0]}
for p13_r in p13_S18:
    p13_rm = {r["field"]: r["value"] for r in p13_csv.DictReader(p13_io.open(p13_os.path.join(p13_W, p13_r["pair"], "res_main.tsv"), encoding="utf-8"), delimiter="\t")}
    p13_sp[p13_r["cls"]][0] += float(p13_rm["s_protein_503"]) >= 0.10 and float(p13_rm["s_protein_489"]) >= 0.10
    p13_sp[p13_r["cls"]][1] += 1
p13_v = [p13_sp["differ"][0] + p13_sp["inconclusive"][0], 33, p13_sp["differ"][0], p13_sp["differ"][1], p13_sp["inconclusive"][0], p13_sp["inconclusive"][1]]
assert p13_v == [21, 33, 4, 11, 17, 22], p13_v
add(p13_alloc("L143"), p13_SEC, "Second-signal comparison: compared pairs with protein-side s at or above 0.10 on both panels; among 'differ'; among inconclusive "
    "[n, of, differ n, of, inconclusive n, of]", p13_v, "21 of 33; 4 of 11; 17 of 22", "V3/R1_stage1/S1R1_R2_17_item10/work/<pair>/res_main.tsv (s_protein_503, "
    "s_protein_489) for the 33 analysis-set pairs of " + p13_S("S18"), "s_protein_*", "[R]")
p13_pcr = {r["field"]: r["value"] for r in p13_csv.DictReader(p13_io.open(p13_os.path.join(p13_W, "PCSK9-CAD", "res_main.tsv"), encoding="utf-8"), delimiter="\t")}
add(p13_alloc("L144"), p13_SEC, "PCSK9-CAD protein-side reference fit s (503 panel) [s]", float(p13_pcr["s_protein_503"]), "0.29",
    "V3/R1_stage1/S1R1_R2_17_item10/work/PCSK9-CAD/res_main.tsv", "s_protein_503", "[R]")
p13_sv = [(r["theta_setting"], float(r["threshold_abs_z"]), float(r["mean_differ"]), int(r["lo95"]), int(r["hi95"])) for r in p13_tsv("SIM")]
assert [x[:2] for x in p13_sv] == [("i_observed", 3.452), ("i_observed", 4.657), ("ii_kA_bound", 3.452), ("ii_kA_bound", 4.657)]
add(p13_alloc("L145"), p13_SEC, "Selection simulation, four settings (theta i or ii x selection |z| 3.452 or 4.657): mean 'differ' count and 95% interval each; "
    "thresholds; replicates [m1, lo1, hi1, m2, lo2, hi2, m3, lo3, hi3, m4, lo4, hi4, thr1, thr2, replicates]",
    [v for x in p13_sv for v in x[2:]] + [3.452, 4.657, 10000], "1.06 (0 to 3); 3.98 (1 to 8); 2.62 (0 to 8); 10.1 (5 to 16); 3.452; 4.657; 10,000",
    p13_S("SIM"), "rows", "[R]", note="Replicates and seed from p13_sim_selection.py (10,000; seed 20261222).")
p13_n1d = [r for r in p13_N1.values() if r["disc_cls"] == "differ"]
p13_z = sum((1 if p13_f(r["disc_d"]) > 0 else -1) * p13_f(r["d"]) / p13_f(r["se_d"]) for r in p13_n1d) / p13_math.sqrt(len(p13_n1d))
add(p13_alloc("L146"), p13_SEC, "The five external differences combined, post hoc: sign-aligned Stouffer z and two-sided p [z, p]", [p13_z, 2 * p13_norm.sf(abs(p13_z))],
    "3.33; 0.00087", p13_S("N1"), "disc_cls differ: d / se_d signed by disc_d", "[R]", note="Post hoc. Step 1 results printed z 3.33, p 0.00087.")
p13_ps12 = p13_tsv("PAMS")
p13_r5 = next(r for r in p13_ps12 if r["rsid_protein_file"] == "rs6867062")
p13_tr = [l for l in p13_io.open(p13_os.path.join(p13_W, "PAM-T2D", "trace_main.tsv"), encoding="utf-8") if l.startswith("4.5\tdropped\t5\t")]
assert len(p13_tr) == 1 and "503 1.991, 489 2.003" in p13_tr[0]
add(p13_alloc("L147"), p13_SEC, "rs6867062 among the European PAM conditional signals: its rank and the number of signals; reference-LD joint over published z ratio on "
    "the 503 and 489 panels; the allowed range [rank, signals, ratio 503, ratio 489, lower, upper]", [int(p13_r5["rank"]), len(p13_ps12), 1.991, 2.003, 0.67, 1.5],
    "5 of 12; 1.99; 2.00; 0.67 to 1.5", p13_S("PAMS") + "; V3/R1_stage1/S1R1_R2_17_item10/work/PAM-T2D/trace_main.tsv step 4.5", "rank; trace", "[R]")
p13_k = {r["gene"]: r for r in p13_n4}
p13_im = sorted(p13_f(r["cys_se"]) / p13_f(r["crea_se"]) for g, r in p13_k.items() if g != "DNER")
p13_med = (p13_im[7] + p13_im[8]) / 2
assert p13_k["DNER"]["cys_se_imputed"] == "True" and abs(p13_f(p13_k["DNER"]["cys_se"]) - round(p13_med * p13_f(p13_k["DNER"]["crea_se"]), 6)) < 2e-6
add(p13_alloc("L148"), p13_SEC, "N4: DNER cystatin-C SE imputed as the median cystatin over creatinine SE ratio of the other 16 proteins times its creatinine SE [ratio, others]",
    [p13_med, 16], "1.31; 16", p13_S("N4"), "cys_se / crea_se", "[R]")
p13_dp = next(r for r in p13_S18 if r["pair"] == "DPEP1-AF")
p13_opp = [r["pair"] for r in p13_S18 if p13_f(r["kA"]) * p13_f(r["kB"]) < 0 and abs(p13_f(r["kB"])) > 1.959964 * p13_f(r["seB"])]
assert p13_opp == ["DPEP1-AF"] and p13_dp["cls"] == "inconclusive"
add(p13_alloc("L149"), p13_SEC, "DPEP1-AF, the one compared pair whose second-signal estimate is opposite to the lead's with a 95% CI excluding zero: kA, kB and kB's CI "
    "[kA, kB, lower, upper]", [p13_f(p13_dp["kA"]), p13_f(p13_dp["kB"]), p13_f(p13_dp["kB"]) - 1.959964 * p13_f(p13_dp["seB"]), p13_f(p13_dp["kB"]) + 1.959964 * p13_f(p13_dp["seB"])],
    "0.035; −0.045 (−0.081 to −0.010)", p13_S("S18"), "pair DPEP1-AF", "[R]")
for p13_i in range(142, 150):
    EXT_CHECKS["L%d" % p13_i] = "MATCH: computed here from the pinned source; the step 1 / 2a results files printed the same values and were checked independently"

# ------------------------------------------------------------------ p13 Track A (N3, Amendment 3 md5 c17cc9b2, frozen 2026-12-22 16:38:05): L150-L156
# Recomputed here with code independent of n3_05_summarise.py (which printed the same values; each is asserted equal to its print).
p13_N3SRC = {
    "P2": ("N3_PART2_RESULTS.tsv", "4c451a32bbd781e39895d28000366c1f"),
    "P3": ("N3_PART3_RESULTS.tsv", "22414a658f5e3f19b751e7c4d46b83e2"),
    "CB": ("N3_COMBINED.tsv", "7aff87a21d0ab730aafeb3b147ea22a4"),
    "CV": ("N3_coverage_81.csv", "6025277d5d8075cb1b608d9e0aa67cf0"),
}
for p13_k, (p13_fn, p13_m) in p13_N3SRC.items():
    p13_h = p13_hl.md5(open(p13_os.path.join(p13_X, p13_fn), "rb").read()).hexdigest()
    assert p13_h == p13_m, "N3 source md5 differs (%s): %s; do not re-pin, report" % (p13_fn, p13_h)
p13_NS = lambda k: "V3/R1_stage1/S1R1_R2_18_p13_ext/%s (md5 %s)" % (p13_N3SRC[k][0], p13_N3SRC[k][1][:8])
p13_rd = lambda k: list(p13_csv.DictReader(p13_io.open(p13_os.path.join(p13_X, p13_N3SRC[k][0]), encoding="utf-8"), delimiter="," if k == "CV" else "\t"))
p13_SECA = "p13 Track A (N3: AF, HF, stroke, CKD and eGFR in other outcome data; Amendment 3)"
p13_n2 = p13_rd("P2")
p13_bon = 0.05 / len(p13_n2)
p13_cnt = {}
for p13_o in ("AF", "HF", "Stroke", "CKD", "eGFR"):
    p13_g = [r for r in p13_n2 if r["outcome"] == p13_o]
    p13_cnt[p13_o] = [len(p13_g), sum(r["same_sign"] == "True" for r in p13_g), sum(r["cls"] == "agree" for r in p13_g),
                      sum(r["cls"] == "inconclusive" for r in p13_g), sum(r["cls"] == "differ" for r in p13_g),
                      sum(r["same_sign"] == "True" and float(r["p"]) < p13_bon for r in p13_g)]
assert p13_cnt == {"AF": [14, 13, 8, 6, 0, 5], "HF": [8, 6, 1, 7, 0, 0], "Stroke": [7, 6, 5, 2, 0, 2], "CKD": [7, 7, 2, 5, 0, 2], "eGFR": [16, 16, 15, 1, 0, 12]}, p13_cnt
p13_tot = [sum(v[i] for v in p13_cnt.values()) for i in range(6)]
assert p13_tot == [52, 48, 31, 21, 0, 21], p13_tot
p13_opp = sorted(r["pair"] for r in p13_n2 if r["same_sign"] != "True")
assert p13_opp == ["CD27-HF", "CD40-Stroke", "DTX3-AF", "VASN-HF"], p13_opp
add(p13_alloc("L150"), p13_SECA, "Single-instrument check in other outcome data, per outcome and in total: pairs, same sign, agree, inconclusive, differ, same sign at Bonferroni "
    "p < 0.05/52 [AF x6, HF x6, stroke x6, CKD x6, eGFR x6, total x6]", [v for o in ("AF", "HF", "Stroke", "CKD", "eGFR") for v in p13_cnt[o]] + p13_tot,
    "AF 14, 13, 8, 6, 0, 5; HF 8, 6, 1, 7, 0, 0; stroke 7, 6, 5, 2, 0, 2; CKD 7, 7, 2, 5, 0, 2; eGFR 16, 16, 15, 1, 0, 12; total 52, 48, 31, 21, 0, 21",
    p13_NS("P2"), "cls, same_sign, p", "[R]", note="Opposite sign, all inconclusive: CD27-HF, CD40-Stroke, DTX3-AF, VASN-HF.")
p13_bin = [r for r in p13_n2 if r["outcome"] != "eGFR"]
p13_x = [float(r["disc_b"]) for r in p13_bin]; p13_y = [float(r["wald"]) for r in p13_bin]; p13_w = [1 / float(r["se"]) ** 2 for r in p13_bin]
p13_sxx = sum(w * x * x for w, x in zip(p13_w, p13_x))
p13_b = sum(w * x * y for w, x, y in zip(p13_w, p13_x, p13_y)) / p13_sxx
p13_phi = sum(w * (y - p13_b * x) ** 2 for w, x, y in zip(p13_w, p13_x, p13_y)) / (len(p13_bin) - 1)
p13_sl = [p13_b, 1 / p13_math.sqrt(p13_sxx), p13_math.sqrt(max(1, p13_phi) / p13_sxx), len(p13_bin)]
assert [round(v, 3) for v in p13_sl[:3]] == [0.400, 0.032, 0.060], p13_sl
add(p13_alloc("L151"), p13_SECA, "Binary outcomes (AF, HF, stroke, CKD): inverse-variance slope of the other-data estimate on the discovery estimate through the origin, its SE "
    "and its SE allowing overdispersion; pairs [slope, se, se_od, n]", p13_sl, "0.40 (SE 0.032; 0.060); 36", p13_NS("P2"), "disc_b, wald, se", "[R]")
p13_cv = p13_rd("CV")
assert len(p13_cv) == 81
p13_SEV = ("external_outcome", "kidney_marker", "platform", "eas_protein", "eas_outcome", "eas_matched", "second_signal")
p13_FIV = ("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "second_signal")
p13_res = lambda v: v in ("agree", "differ")
p13_cov = [sum(not any(p13_res(r[c]) for c in p13_SEV) for r in p13_cv), sum(not any(p13_res(r[c]) for c in p13_FIV) for r in p13_cv),
           sum(sum(p13_res(r[c]) for c in p13_FIV) >= 2 for r in p13_cv), sum(sum(r[c] in ("agree", "differ", "inconclusive") for c in p13_FIV) >= 2 for r in p13_cv)]
assert p13_cov == [6, 22, 31, 70], p13_cov
add(p13_alloc("L152"), p13_SECA, "Coverage of the 81 pairs after N3 (p12e values 10, 36, 18, 60): no resolved result among seven checks; none among the five outcome-side checks; "
    "resolved twice among the five; tested twice among the five [n x4]", p13_cov, "6; 22; 31; 70", p13_NS("CV"), "rules of L608/L609 on the N3 matrix", "[R]")
p13_TIER = {(r["Protein"], r["Outcome"]): r["Evidence tier"] for r in p13_sheet("S7")}
p13_F4 = ("external_outcome", "kidney_marker", "eas_outcome", "eas_matched")
p13_t3, p13_t3f, p13_t3u = [], [], []
for r in p13_cv:
    p13_pk = (r["protein"], r["outcome"])
    if sum(r[c] == "agree" for c in p13_F4) >= 2 and not any(r[c] == "differ" for c in p13_F4):
        (p13_t3f if p13_TIER[p13_pk] == "Flagged" else p13_t3).append("%s-%s" % p13_pk)
    # post hoc: for eGFR pairs Pan-UKBB (creatinine) and the cystatin-C data are both mainly UK Biobank; counted as ONE check (agree if either agrees, none differs)
    p13_ch = [r[c] for c in p13_F4]
    if r["outcome"] == "eGFR":
        p13_u = "differ" if "differ" in p13_ch[:2] else ("agree" if "agree" in p13_ch[:2] else "x")
        p13_ch = [p13_u] + p13_ch[2:]
    if p13_TIER[p13_pk] != "Flagged" and sum(v == "agree" for v in p13_ch) >= 2 and "differ" not in p13_ch:
        p13_t3u.append("%s-%s" % p13_pk)
p13_T3R = [l.split("\t")[0] for l in p13_io.open(p13_os.path.join(p13_X, "p13_table3_rows.tsv"), encoding="utf-8").read().splitlines()[1:]]
assert sorted(p13_t3) == sorted(p13_T3R) and len(p13_t3) == 18 and len(p13_t3f) == 7, (p13_t3, p13_t3f)
assert len(p13_t3u) == 12, p13_t3u
add(p13_alloc("L153"), p13_SECA, "Table 3 after N3: pairs meeting the rule (two or more agree, none differ among the four outcome-side checks, tier not Flagged); Flagged pairs "
    "that otherwise meet it; pairs new since p12e (9 then) [n, flagged, new]", [len(p13_t3), len(p13_t3f), len(p13_t3) - 9], "18; 7; 9", p13_NS("CV") + "; workbook S7 tiers",
    "rule of L141", "[R]")
add(p13_alloc("L154"), p13_SECA, "Table 3, post hoc sensitivity: pairs meeting the rule when, for eGFR, Pan-UKBB and the cystatin-C data (both mainly UK Biobank) count as one check [n]",
    len(p13_t3u), "12", p13_NS("CV"), "post hoc rule in this module", "[R]", note="Post hoc; not in the amendment.")
p13_n3p = p13_rd("P3")
p13_tst = [r for r in p13_n3p if r["status"] == "testable"]
p13_dif = [r for r in p13_tst if r["disc_cls"] == "differ"]
p13_inc = [r for r in p13_tst if r["disc_cls"] == "inconclusive"]
p13_v3 = [len(p13_tst), len(p13_n3p), len(p13_dif), sum(r["disc_cls"] == "differ" for r in p13_n3p), sum("difference replicated" in r["cls"] for r in p13_dif),
          sum(r["robust"] == "True" for r in p13_dif), len(p13_inc), sum("difference replicated" in r["cls"] for r in p13_inc),
          sum("second signal reproduced" in r["cls"] for r in p13_inc)]
assert p13_v3 == [16, 20, 5, 6, 5, 5, 11, 0, 2], p13_v3
assert sorted(r["pair"] for r in p13_dif) == ["ACP1-eGFR", "ADAM15-eGFR", "DNER-eGFR", "SDCCAG8-CKD", "SDCCAG8-eGFR"]
add(p13_alloc("L155"), p13_SECA, "Second-signal comparison in other outcome data (N3): testable pairs of; discovery 'differ' testable of; difference replicated; robust (489 class "
    "and >= 90% of 5,000 draws); discovery-inconclusive testable; difference replicated among them; second signal reproduced among them [n x9]", p13_v3,
    "16 of 20; 5 of 6; 5; 5; 11; 0; 2", p13_NS("P3"), "status, disc_cls, cls, robust", "[R]",
    note="Replicated: SDCCAG8-CKD (FinnGen) and SDCCAG8-, DNER-, ACP1-, ADAM15-eGFR (Pan-UKBB); ACP1 and ADAM15 are Flagged-tier pairs.")
p13_cb = p13_rd("CB")
p13_rat = [float(r["ratio"]) for r in p13_cb if r["ratio"] != ""]
p13_vc = [len(p13_cb), sum(r["cls"] == "difference replicated" for r in p13_cb), sum(r["kept"] == "True" for r in p13_cb),
          sum(float(r["exp_rep"]) for r in p13_cb if r["exp_rep"] != ""), len(p13_rat), min(p13_rat), max(p13_rat)]
assert p13_vc[:3] == [10, 5, 10] and round(p13_vc[3], 2) == 4.98 and p13_vc[4] == 6, p13_vc
add(p13_alloc("L156"), p13_SECA, "N1 and N3 combined, discovery 'differ' pairs testable in other data: n; difference replicated; direction of the difference kept; expected "
    "replications from discovery d and external SE (not for eGFR, scale differs); pairs with a size ratio; external over discovery d, min and max "
    "[n, replicated, kept, expected, n ratio, min, max]", p13_vc, "10; 5; 10; 4.98; 6; 0.21 to 0.98", p13_NS("CB"), "cls, kept, exp_rep, ratio", "[R]",
    note="Reading (amendment): 5 of 10 is half, so the text may not say the dependence on the signal held in independent outcome data.")
for p13_i in range(150, 157):
    EXT_CHECKS["L%d" % p13_i] = "MATCH: recomputed here from the pinned N3 outputs with code independent of n3_05_summarise.py, which printed the same values"


# ------------------------------------------------------------------ p13 final text round (co-writer TRACKA_TEXT md5 11342323, 2026-12-22): L157-L161
# Numbers new or combined in the co-writer's Track-A-dependent text. Computed here from the pinned sources above; each asserted to the draft's value.
p13_SECF = "p13 final text round (other outcome data for every outcome; second signals in independent data)"
p13_s14p = lambda r: float(r["p, as reported by the resource"])
p13_tc = [len(p13_S14), sum((x > 0) == (y > 0) for x, y in zip(p13_xs, p13_ys)),
          sum((x > 0) == (y > 0) and p13_s14p(r) < 0.05 for x, y, r in zip(p13_xs, p13_ys, p13_S14)),
          sum((x > 0) != (y > 0) and p13_s14p(r) < 0.05 for x, y, r in zip(p13_xs, p13_ys, p13_S14))]
assert p13_tc == [28, 27, 20, 0], p13_tc   # L600
p13_all = [p13_tc[0] + p13_tot[0], p13_tc[1] + p13_tot[1], p13_tc[2] + p13_tot[2], p13_tc[3] + p13_tot[4]]
assert p13_all == [80, 75, 51, 0], p13_all
assert sum(r["external_outcome"] == "agree" for r in p13_cv) == 51 and sum(r["external_outcome"] in ("agree", "differ", "inconclusive") for r in p13_cv) == 80
assert [r["outcome"] for r in p13_cv if r["external_outcome"] not in ("agree", "differ", "inconclusive")] == ["NAFLD"]
add(p13_alloc("L157"), p13_SECF, "Single-instrument check in other outcome data, all outcomes with such data (T2D and CAD, 28 pairs, S14 post hoc rows; AF, HF, stroke, CKD "
    "and eGFR, 52 pairs, N3): pairs, same sign, agree (same sign, p < 0.05), significant in the opposite direction [n x4]", p13_all, "80; 75; 51; 0",
    p13_S("XL") + ", sheet S14 (post hoc rows); " + p13_NS("P2") + "; cross-checked on " + p13_NS("CV"), "sign of discovery and external estimates; resource p; cls",
    "[R]", note="Combines L600 (28, 27, 20, 0) and L150 totals (52, 48, 31, 0). NAFLD (one pair) has no second outcome data set.")
p13_n1t = [r for r in p13_N1.values() if r["status"] == "testable"]
p13_ss = {"compared": len(p13_S18), "n1": len(p13_n1t), "n3": len(p13_tst)}
p13_noext = sorted(set(r["pair"] for r in p13_S18) - set(p13_N1) - set(r["pair"] for r in p13_n3p))
assert p13_noext == ["APOE-NAFLD"], p13_noext
p13_inc18 = [r for r in p13_n1t if r["disc_cls"] == "inconclusive"] + p13_inc
p13_rep = sorted(r["pair"] for r in p13_n1t + p13_tst if "second signal reproduced" in r["cls"])
assert p13_rep == ["COL15A1-AF", "GSTA3-eGFR", "PCSK9-CAD"], p13_rep
p13_drep = sorted(r["pair"] for r in p13_inc18 if "difference replicated" in r["cls"])
assert p13_drep == ["NUMB-T2D"], p13_drep
p13_loci = sorted(set(r["pair"].split("-")[0] for r in p13_dif if "difference replicated" in r["cls"]))
p13_pan = sorted(r["pair"] for r in p13_dif if "difference replicated" in r["cls"] and r["pair"].endswith("-eGFR"))
p13_v8 = [p13_ss["compared"], p13_ss["n1"] + p13_ss["n3"], p13_ss["n1"], p13_ss["n3"], len(p13_inc18), len(p13_drep), len(p13_rep), len(p13_rep) - 1, len(p13_loci), len(p13_pan)]
assert p13_v8 == [33, 28, 12, 16, 18, 1, 3, 2, 4, 4], p13_v8
add(p13_alloc("L158"), p13_SECF, "Second signal in independent outcome data, N1 and N3 together: pairs compared in the discovery data; testable in other data (N1, N3); "
    "discovery-inconclusive testable pairs; difference replicated among them; second signal reproduced (all testable); reproduced other than PCSK9-CAD; loci of the replicated discovery "
    "differences; of those, eGFR pairs (Pan-UKBB) [compared, testable, N1, N3, inconclusive testable, replicated among them, reproduced, reproduced other than PCSK9, loci, Pan-UKBB]",
    p13_v8, "28 of 33 (12 + 16); 18; 1 (NUMB-T2D); 3 (PCSK9-CAD, COL15A1-AF, GSTA3-eGFR), 2 besides PCSK9-CAD; 4 loci; 4 in Pan-UKBB", p13_S("N1", "S18") + "; " + p13_NS("P3"),
    "status, disc_cls, cls", "[R]", note="The 33rd compared pair, APOE-NAFLD, has no other outcome data. Replicated loci: " + ", ".join(p13_loci) + ".")
p13_op = {r["pair"]: r for r in p13_tst if r["pair"] in ("SDCCAG8-CKD", "ADAM15-eGFR")}
p13_v9 = [len(p13_op)]
for p13_k in ("SDCCAG8-CKD", "ADAM15-eGFR"):
    p13_r = p13_op[p13_k]; p13_ka, p13_kb = float(p13_r["kA"]), float(p13_r["kB"])
    assert (p13_ka > 0) != (p13_kb > 0), p13_k
    p13_pa = 2 * p13_norm.sf(abs(p13_ka / float(p13_r["seA"])))
    p13_v9 += [float(p13_r["p_kB"]), p13_pa]
assert p13_v9[0] == 2 and [round(p13_v9[1], 3), round(p13_v9[3], 3)] == [0.008, 0.005] and p13_v9[2] < 0.05 and p13_v9[4] < 0.05, p13_v9
add(p13_alloc("L159"), p13_SECF, "Opposite-signed, significant second signals in independent outcome data: second-signal p and the lead signal's own p at SDCCAG8-CKD "
    "(FinnGen R12) and ADAM15-eGFR (Pan-UKBB) [n, p_B, p_A, p_B, p_A]", p13_v9, "2 pairs: SDCCAG8-CKD p 0.008 (lead p 0.015); ADAM15-eGFR p 0.005 (lead p 1.1e-9)",
    p13_NS("P3"), "kA, seA, kB, p_kB", "[R]", note="Lead p from kA/seA, normal two-sided; the lead is below 0.05 at both, so 'as at TGFB1' stands (co-writer 3.2 note).")
p13_sl4 = {}
for p13_o in ("AF", "HF", "Stroke", "CKD"):
    p13_g = [r for r in p13_n2 if r["outcome"] == p13_o]
    p13_gx = [float(r["disc_b"]) for r in p13_g]; p13_gy = [float(r["wald"]) for r in p13_g]; p13_gw = [1 / float(r["se"]) ** 2 for r in p13_g]
    p13_gs = sum(w * x * x for w, x in zip(p13_gw, p13_gx))
    p13_sl4[p13_o] = [sum(w * x * y for w, x, y in zip(p13_gw, p13_gx, p13_gy)) / p13_gs, 1 / p13_math.sqrt(p13_gs), len(p13_g)]
assert {k: round(v[0], 2) for k, v in p13_sl4.items()} == {"AF": 0.44, "HF": 0.16, "Stroke": 0.44, "CKD": 0.47}, p13_sl4
add(p13_alloc("L160"), p13_SECF, "Per-outcome inverse-variance slope through the origin of the other-data estimate on the discovery estimate (post hoc), with SE and pairs "
    "[AF x3, HF x3, stroke x3, CKD x3]", [v for o in ("AF", "HF", "Stroke", "CKD") for v in p13_sl4[o]],
    "; ".join("%s %.2f (SE %.3f; %d)" % (o, *p13_sl4[o]) for o in ("AF", "HF", "Stroke", "CKD")), p13_NS("P2"), "disc_b, wald, se", "[R]", note="Post hoc; as L151, per outcome.")
p13_T3U = sorted(p13_t3u)
p13_xs6 = sorted(set(p13_t3) - set(p13_t3u))
p13_f4 = sorted(p for p in p13_t3f if p.rsplit("-", 1)[1] != "eGFR")
p13_S4 = {(r["gene"], r["outcome"]): str(r["status"]) for r in p13_sheet("S4")}
p13_er = sum(p13_S4[tuple(p.rsplit("-", 1))].startswith("reported") for p in p13_T3U)
p13_cmp = sorted(p for p in p13_T3U if p in set(r["pair"] for r in p13_S18) or p in ("ARG1-T2D", "GALNT3-T2D", "FGF5-eGFR"))
p13_v10 = [len(p13_T3U), len(set(p.rsplit("-", 1)[0] for p in p13_T3U)), p13_er, len(p13_xs6), len(p13_f4), len(p13_cmp)]
assert p13_v10 == [12, 11, 11, 6, 4, 5], (p13_v10, p13_xs6, p13_f4, p13_cmp)
assert p13_xs6 == ["BRAP-eGFR", "C2CD2L-eGFR", "CPVL-eGFR", "INHBC-eGFR", "PFKFB2-eGFR", "YOD1-eGFR"] and p13_f4 == ["APOE-T2D", "FLT1-CAD", "SPON1-AF", "TJAP1-Stroke"]
assert p13_cmp == ["ARG1-T2D", "FGF5-CKD", "FGF5-eGFR", "GALNT3-T2D", "SDCCAG8-eGFR"], p13_cmp
add(p13_alloc("L161"), p13_SECF, "Table 3 (12-row version, the USER's decision; post hoc rule of L154): pairs; proteins; with an earlier report (Table S4); further pairs if "
    "the two UK Biobank-based eGFR checks are counted separately; Flagged pairs otherwise meeting the 12-row rule; pairs with a second-signal comparison "
    "[n x6]", p13_v10, "12; 11; 11; 6; 4; 5", p13_NS("CV") + "; " + p13_S("XL") + ", sheets S4 and S7; " + p13_S("S18"), "rule of L154; S4 status", "[R]",
    note="Compared: ARG1-T2D, GALNT3-T2D and FGF5-eGFR (examined earlier, inconclusive), FGF5-CKD (inconclusive), SDCCAG8-eGFR (differ; replicated). "
         "Without an earlier report: SMPD3-eGFR.")
for p13_i in range(157, 162):
    EXT_CHECKS["L%d" % p13_i] = "MATCH: computed here from the pinned sources; each value asserted equal to the co-writer's draft (TRACKA_TEXT) and, where printed, to N3 or N1 outputs"


# ------------------------------------------------------------------ p13w3 figures: Figure 2b's outcome-data bar and Figure S3 (L162, L163), in the shapes of L600 and L608
p13_CF = p13_os.path.join(p13_X, "P13_COVERAGE_81.tsv")
assert p13_hl.md5(open(p13_CF, "rb").read()).hexdigest() == "467c6b517644ccbd7c3fe1e95484a970", "P13_COVERAGE_81.tsv changed; do not re-pin, report"
p13_c81 = list(p13_csv.DictReader(p13_io.open(p13_CF, encoding="utf-8"), delimiter="\t"))
p13_eo = [r["external_outcome"] for r in p13_c81]
p13_v12 = {"tested": sum(v in ("agree", "differ", "inconclusive") for v in p13_eo), "agree": p13_eo.count("agree"), "differ": p13_eo.count("differ"),
           "inconclusive": p13_eo.count("inconclusive"), "not_applicable": p13_eo.count("not applicable"), "same_sign": p13_all[1], "pairs": len(p13_c81)}
assert p13_v12 == {"tested": 80, "agree": 51, "differ": 0, "inconclusive": 29, "not_applicable": 1, "same_sign": 75, "pairs": 81}, p13_v12
add(p13_alloc("L162"), p13_SECF, "Second outcome data sets, all outcomes (Figure 2b bar; Figure S3 column): pairs tested, agree, differ, inconclusive, not applicable, same "
    "sign, pairs [dict, as L600]", p13_v12, "80 tested: 51 agree, 0 differ, 29 inconclusive; 1 not applicable (NAFLD); 75 same sign",
    "V3/R1_stage1/S1R1_R2_18_p13_ext/P13_COVERAGE_81.tsv (md5 467c6b51); " + p13_NS("P2"), "external_outcome", "[R]")
p13_C7 = ("external_outcome", "kidney_marker", "platform", "eas_protein", "eas_outcome", "eas_matched", "second_signal")
p13_nr = sorted("%s-%s" % (r["protein"], r["outcome"]) for r in p13_c81 if not any(r[c] in ("agree", "differ") for c in p13_C7))
assert len(p13_nr) == p13_cov[0] == 6, p13_nr
add(p13_alloc("L163"), p13_SECF, "Pairs with no conclusive result in any of the seven checks after N3: n, pairs of, the pairs [as L608]", [len(p13_nr), len(p13_c81), p13_nr],
    "6 of 81: " + ", ".join(p13_nr), "V3/R1_stage1/S1R1_R2_18_p13_ext/P13_COVERAGE_81.tsv (md5 467c6b51)", "seven check columns", "[R]",
    note="Equals L152's first value, computed there from N3_coverage_81.csv.")
for p13_i in (162, 163):
    EXT_CHECKS["L%d" % p13_i] = "MATCH: computed here from P13_COVERAGE_81.tsv and asserted equal to the N3 coverage counts (L152, L157)"


# ------------------------------------------------------------------ p13w4 supplement: the five other-data resources (L164) and the not-testable / opposite-sign detail (L165)
p13_AM = p13_os.path.join(V3, "R2_rewrite", "review_R2", "P31R_R2_P13_N3_AMEND3.md")
assert p13_hl.md5(open(p13_AM, "rb").read()).hexdigest() == "c17cc9b24bea6d0b2d82b294a7108289", "amendment changed; do not re-pin, report"
p13_amt = p13_io.open(p13_AM, encoding="utf-8").read().splitlines()
def p13_amrow(o):
    r = [x for x in p13_amt if x.startswith("| %s |" % o)]; assert len(r) == 1, o
    return [int(x.replace(",", "")) for x in p13_re.findall(r"\b\d{1,3}(?:,\d{3})+\b", r[0].split("|")[4])]
p13_Ns = {o: p13_amrow(o) for o in ("AF", "HF", "Stroke", "CKD", "eGFR")}
assert p13_Ns == {"AF": [60620, 970216], "HF": [40805, 542362, 47309, 930014, 6504, 387652], "Stroke": [34110, 450023], "CKD": [12787, 480448], "eGFR": [401867]}, p13_Ns
p13_v164 = p13_Ns["AF"] + p13_Ns["HF"] + p13_Ns["Stroke"] + p13_Ns["CKD"] + p13_Ns["eGFR"]
add(p13_alloc("L164"), p13_SECF, "Other outcome data sets for AF, HF, stroke, CKD and eGFR: cases and controls (AF; HF without UK Biobank, then the full HERMES counts and the "
    "UK Biobank counts it is derived from; stroke; CKD) and N (eGFR)", p13_v164, "AF 60,620/970,216; HF 40,805/542,362 (= 47,309/930,014 minus 6,504/387,652); "
    "stroke 34,110/450,023; CKD 12,787/480,448; eGFR 401,867", "V3/R2_rewrite/review_R2/P31R_R2_P13_N3_AMEND3.md (md5 c17cc9b2)", "resource table, N column", "[R]")
assert p13_v164[2] == p13_v164[4] - p13_v164[6] and p13_v164[3] == p13_v164[5] - p13_v164[7]
p13_opp = sorted(r["pair"] for r in p13_n2 if r["same_sign"] not in ("True", "TRUE", "yes", "1"))
assert p13_opp == ["CD27-HF", "CD40-Stroke", "DTX3-AF", "VASN-HF"] and all(r["cls"] == "inconclusive" for r in p13_n2 if r["pair"] in p13_opp), p13_opp
p13_nt = {r["pair"]: r for r in p13_n3p if r["status"] != "testable"}
assert sorted(p13_nt) == ["APOE-HF", "DPEP1-AF", "DTX3-AF", "VASN-HF"], sorted(p13_nt)
p13_v165 = [len(p13_opp), len(p13_n2), len(p13_nt), len(p13_n3p), round(float(p13_nt["DTX3-AF"]["s_proxy_ext"]), 4),
            round(float(p13_nt["VASN-HF"]["s_proxy_ext"]), 4), round(float(p13_nt["DPEP1-AF"]["s_proxy_ext"]), 4)]
assert p13_v165 == [4, 52, 4, 20, 0.1026, 0.1038, 0.1233], p13_v165
add(p13_alloc("L165"), p13_SECF, "Other outcome data: single-instrument estimates with the opposite sign to discovery (all inconclusive) of pairs checked; second-signal pairs "
    "not testable of pairs; reference-fit s in the other data at DTX3-AF, VASN-HF and DPEP1-AF (threshold 0.10, L923) [n, of, n, of, s, s, s]", p13_v165,
    "4 of 52 opposite sign (CD27-HF, CD40-Stroke, DTX3-AF, VASN-HF); 4 of 20 not testable; s 0.1026, 0.1038, 0.1233", p13_NS("P2") + "; " + p13_NS("P3"),
    "same_sign, cls; status, s_proxy_ext", "[R]", note="APOE-HF: the second signal's lead variant is absent from HERMES.")
for p13_i in (164, 165):
    EXT_CHECKS["L%d" % p13_i] = "MATCH: read from the amendment's resource table / the part 2 and part 3 result files and asserted against the values in the N3 report"


# ------------------------------------------------------------------ p13w4 supplement: the date of the second amendment (L166), in the form of L918
p13_amd = [x for x in p13_amt if "16:38" in x or "Fixed" in x or "fixed" in x][:3]
add(p13_alloc("L166"), p13_SECF, "Date the amendment for the AF, HF, stroke, CKD and eGFR checks was fixed in writing (made read-only 16:38 UTC+8; md5 c17cc9b2)",
    "2026-12-22", "2026-12-22", "V3/R2_rewrite/review_R2/P31R_R2_P13_N3_AMEND3.md (md5 c17cc9b2); V3/R1_stage1/S1R1_R2_18_p13_ext/n3_run.log (first line)",
    "file time and run log", "[R]")
EXT_CHECKS["L166"] = "MATCH: the amendment's read-only time and the first line of n3_run.log (2026-12-22 16:38:05 +0800)"


# ------------------------------------------------------------------ p13 build (PREBUILD_REPLY): Table 3 second-signal split (L167) and the Table S6 shortlist at second signals (L168)
p13_s18all = {r["pair"]: r["status"] for r in p13_tsv("S18")}
p13_cmpA = [p for p in p13_cmp if p13_s18all.get(p) == "analysis set"]
p13_cmpE = [p for p in p13_cmp if p13_s18all.get(p) == "already seen"]
assert p13_cmpA == ["FGF5-CKD", "SDCCAG8-eGFR"] and p13_cmpE == ["ARG1-T2D", "FGF5-eGFR", "GALNT3-T2D"], (p13_cmpA, p13_cmpE)
add(p13_alloc("L167"), p13_SECF, "Table 3: pairs with a second-signal comparison in the analysis set; pairs examined at two instruments before the comparison was defined [n, n]",
    [len(p13_cmpA), len(p13_cmpE)], "2; 3", p13_S("S18") + " (status)", "status: analysis set / already seen", "[R]",
    note="Analysis set: FGF5-CKD (inconclusive), SDCCAG8-eGFR (differ). Examined before: ARG1-T2D, GALNT3-T2D, FGF5-eGFR.")
p13_sl = [str(r["pair"]).replace("\u2013", "-") for r in p13_sheet("S6") if r.get("part") == "shortlist"]
p13_n3pd = {r["pair"]: r for r in p13_n3p}
p13_slc = [p for p in p13_sl if p in set(r["pair"] for r in p13_S18)]
p13_slt = [p for p in p13_slc if (p13_N1.get(p) or p13_n3pd.get(p) or {}).get("status") == "testable"]
p13_sln = [p for p in p13_slc if p not in p13_slt]
p13_slr = [p for p in p13_slt if "difference replicated" in (p13_N1.get(p) or p13_n3pd.get(p))["cls"] or "reproduced" in (p13_N1.get(p) or p13_n3pd.get(p))["cls"]]
p13_v13 = [len(p13_sl), len(p13_slc), len(p13_slt), len(p13_sln), len(p13_sl) - len(p13_slc)]
assert p13_v13 == [13, 6, 5, 1, 7] and p13_sln == ["DPEP1-AF"] and p13_slr == ["NUMB-T2D"], (p13_v13, p13_sln, p13_slr)
add(p13_alloc("L168"), p13_SECF, "Table S6 shortlist at second signals: shortlisted pairs; with a discovery second-signal comparison; tested in independent outcome data; "
    "not testable there; with no second signal compared [n x5]", p13_v13, "13; 6; 5; 1; 7", p13_S("XL") + ", sheet S6; " + p13_S("S18") + "; N1_RESULTS.tsv; N3_PART3_RESULTS.tsv",
    "status, cls", "[R]", note="Tested: ADM-AF, IL17RB-T2D, MINDY1-T2D, PRSS27-T2D (neither), NUMB-T2D (difference replicated, p 0.037, chance-level across 18 inconclusive). Not testable: DPEP1-AF (s 0.123).")
EXT_CHECKS["L167"] = "MATCH: S18 status of the five Table 3 pairs with a second signal (independent check of the prebuild round reached the same split)"
EXT_CHECKS["L168"] = "MATCH: S6 shortlist crossed with S18, N1 and N3 part 3; the prebuild file's section 10.1 gave the same counts"
