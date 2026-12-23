"""p13 N3 summary under Amendment 3 (md5 asserted). Part 2 counts and slopes from N3_PART2_RESULTS.tsv; coverage counts and the third table recomputed
with the N3 class entering the external_outcome column (old values asserted first); part 3 classes from work_n3 (Amendment 2 rules, copied from
p13_04_summarise_ext.py) and the combined reading with N1. Writes N3_PART2_SUMMARY.tsv, N3_COVERAGE.tsv, N3_THIRD_TABLE.tsv, N3_PART3_RESULTS.tsv,
N3_COMBINED.tsv. Usage: python -I -X utf8 n3_05_summarise.py"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, math, os
from scipy.stats import norm
V3 = _P31R_V3; CKM = _P31R_CKM
D = V3 + "/R1_stage1/S1R1_R2_18_p13_ext"
AM = V3 + "/R2_rewrite/review_R2/P31R_R2_P13_N3_AMEND3.md"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(AM) == open(AM + ".md5", encoding="utf-8").read().split()[0]
rd = lambda p, d="\t": list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter=d))
OUT = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)
def wr(name, rows, H):
    with io.open(os.path.join(D, name), "w", encoding="utf-8", newline="\n") as fo:
        fo.write("\t".join(H) + "\n")
        for r in rows: fo.write("\t".join(("%.6g" % r[c]) if isinstance(r.get(c), float) else str(r.get(c, "")) for c in H) + "\n")

# ------------------------------------------------------------------ part 2
P2R = rd(D + "/N3_PART2_RESULTS.tsv")
assert len(P2R) == 52
ev = [r for r in P2R if r["cls"] in ("agree", "differ", "inconclusive")]
bonf = 0.05 / len(ev)
def slope(rows):
    x = [float(r["disc_b"]) for r in rows]; y = [float(r["wald"]) for r in rows]; w = [1 / float(r["se"]) ** 2 for r in rows]
    b = sum(wi * xi * yi for wi, xi, yi in zip(w, x, y)) / sum(wi * xi * xi for wi, xi in zip(w, x))
    se1 = 1 / math.sqrt(sum(wi * xi * xi for wi, xi in zip(w, x)))
    phi = sum(wi * (yi - b * xi) ** 2 for wi, xi, yi in zip(w, x, y)) / (len(rows) - 1) if len(rows) > 1 else float("nan")
    return b, se1, se1 * math.sqrt(max(1.0, phi))
S2 = []
for lab, oc in [("AF", ["AF"]), ("HF", ["HF"]), ("Stroke", ["Stroke"]), ("CKD", ["CKD"]), ("eGFR", ["eGFR"]),
                ("binary (AF, HF, stroke, CKD)", ["AF", "HF", "Stroke", "CKD"]), ("all five", ["AF", "HF", "Stroke", "CKD", "eGFR"])]:
    a = [r for r in P2R if r["outcome"] in oc]; e = [r for r in a if r in ev]
    row = dict(group=lab, pairs=len(a), evaluable=len(e), not_evaluable="; ".join("%s (%s)" % (r["pair"], r["cls"]) for r in a if r not in ev),
               same_sign=sum(r["same_sign"] == "True" for r in e), agree=sum(r["cls"] == "agree" for r in e), differ=sum(r["cls"] == "differ" for r in e),
               inconclusive=sum(r["cls"] == "inconclusive" for r in e), bonferroni=sum(float(r["p"]) < bonf and r["same_sign"] == "True" for r in e),
               bonferroni_opposite=sum(float(r["p"]) < bonf and r["same_sign"] != "True" for r in e), het_lt05=sum(float(r["het_p"]) < 0.05 for r in e))
    if "eGFR" not in oc and len(e) >= 2:
        b, s1, s2 = slope(e); row.update(slope=b, slope_se=s1, slope_se_od=s2)
    S2.append(row)
    say("part2 %-28s pairs %2d evaluable %2d same sign %2d agree %2d differ %d inconclusive %2d | Bonferroni (p < %.2g) %d | slope %s"
        % (lab, row["pairs"], row["evaluable"], row["same_sign"], row["agree"], row["differ"], row["inconclusive"], bonf, row["bonferroni"],
           ("%.3f (SE %.3f; %.3f)" % (row["slope"], row["slope_se"], row["slope_se_od"])) if "slope" in row else "none"))
wr("N3_PART2_SUMMARY.tsv", S2, ["group", "pairs", "evaluable", "same_sign", "agree", "differ", "inconclusive", "bonferroni", "bonferroni_opposite", "het_lt05",
                                 "slope", "slope_se", "slope_se_od", "not_evaluable"])
say("Bonferroni threshold over %d evaluable N3 pairs: %.3g" % (len(ev), bonf))

# ------------------------------------------------------------------ coverage (rules of ext_r2_pathA.py L608/L609) and the third table
COV = CKM + "/github_stage/ckm-protein-evidence-map/source_data/figures/FigureS3/FigureS8__coverage_81.csv"
C = rd(COV, ","); assert len(C) == 81
RES, TST = ("agree", "differ"), ("agree", "differ", "inconclusive")
SEVEN = ("external_outcome", "kidney_marker", "platform", "eas_protein", "eas_outcome", "eas_matched", "second_signal")
FIVE = ("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "second_signal")
FOUR = ("external_outcome", "kidney_marker", "eas_outcome", "eas_matched")
def counts(C):
    n7 = sum(1 for r in C if not any(r[c] in RES for c in SEVEN))
    n5 = sum(1 for r in C if not any(r[c] in RES for c in FIVE))
    r2 = sum(1 for r in C if sum(r[c] in RES for c in FIVE) >= 2)
    t2 = sum(1 for r in C if sum(r[c] in TST for c in FIVE) >= 2)
    return dict(no_resolved_7=n7, no_resolved_5=n5, resolved_twice_5=r2, tested_twice_5=t2)
old = counts(C); say("coverage old", old)
assert (old["no_resolved_7"], old["no_resolved_5"], old["resolved_twice_5"]) == (10, 36, 18), "old coverage counts do not reproduce the text"
N3 = {(r["pair"].rsplit("-", 1)[0], r["outcome"]): r["cls"] for r in P2R}
C2 = []
for r in C:
    r = dict(r); k = (r["protein"], r["outcome"])
    if k in N3:
        assert r["external_outcome"] == "not applicable", (k, r["external_outcome"])
        r["external_outcome"] = N3[k] if N3[k] in TST else "not testable"
    C2.append(r)
assert sum(1 for k in N3) == 52 and sum(1 for r in C2 if (r["protein"], r["outcome"]) in N3) == 52
new = counts(C2); say("coverage new", new)
wr("N3_COVERAGE.tsv", [dict(measure=k, old=old[k], new=new[k]) for k in old], ["measure", "old", "new"])
with io.open(os.path.join(D, "N3_coverage_81.csv"), "w", encoding="utf-8", newline="\n") as fo:
    w = csv.DictWriter(fo, fieldnames=list(C2[0].keys())); w.writeheader(); w.writerows(C2)

import openpyxl
XL = V3 + "/R2_rewrite/review_R2/reposition_2026-11-22/pathA_package_2026-12-08p12e/Excel_Data_Set.xlsx"
wb = openpyxl.load_workbook(XL, read_only=True, data_only=True)
rows = list(wb["S7"].iter_rows(values_only=True)); hi = next(i for i, r in enumerate(rows[2:8], 2) if r and sum(c is not None for c in r) >= 3)
h = [str(c) for c in rows[hi]]; TIER = {(d["Protein"], d["Outcome"]): d["Evidence tier"] for d in (dict(zip(h, r)) for r in rows[hi + 1:] if r and r[0] is not None)}
def third(C):
    keep, flag = [], []
    for r in C:
        k = (r["protein"], r["outcome"]); no = sum(r[c] == "agree" for c in FOUR); do = any(r[c] == "differ" for c in FOUR)
        if no >= 2 and not do:
            (flag if TIER[k] == "Flagged" else keep).append("%s-%s" % k)
    return keep, flag
k0, f0 = third(C); k1, f1 = third(C2)
T9 = [r["pair"] for r in rd(D + "/s2_third_table9.tsv")]
assert sorted(k0) == sorted(T9) and len(k0) == 9, (k0, T9)
say("third table old", len(k0), k0, "| Flagged otherwise qualifying", f0)
say("third table new", len(k1), k1, "| Flagged otherwise qualifying", f1)
say("enter", sorted(set(k1) - set(k0)), "leave", sorted(set(k0) - set(k1)), "| Flagged enter", sorted(set(f1) - set(f0)), "leave", sorted(set(f0) - set(f1)))
TT = []
for r in C2:
    k = "%s-%s" % (r["protein"], r["outcome"])
    if k in k1 or k in f1:
        TT.append(dict(pair=k, tier=TIER[(r["protein"], r["outcome"])], status=("old" if k in k0 + f0 else "NEW") + (" (Flagged: footnote)" if k in f1 else ""),
                       **{c: r[c] for c in FOUR}, n3=next((x["cls"] + "; %.3g p %.2g" % (float(x["wald"]), float(x["p"]))) for x in P2R if x["pair"] == k and x["cls"] in TST)
                       if any(x["pair"] == k and x["cls"] in TST for x in P2R) else ""))
wr("N3_THIRD_TABLE.tsv", TT, ["pair", "tier", "status"] + list(FOUR) + ["n3"])

# ------------------------------------------------------------------ part 3 (Amendment 2 classes; copied from p13_04_summarise_ext.py)
S18 = {r["pair"]: r for r in rd(V3 + "/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv")}
P3 = io.open(AM, encoding="utf-8").read().split("<!-- PART3-PAIRS -->")[1].strip().strip("`").split()
def res(tree, k):
    p = os.path.join(D, tree, k, "res_main.tsv")
    return {r["field"]: r["value"] for r in rd(p)} if os.path.exists(p) else None
P2 = lambda z: 2 * norm.sf(abs(z))
def classify(dd, sd, kB, seB, disc):
    sgn_d = 1 if float(disc["d"]) > 0 else -1; sgn_a = 1 if float(disc["kA"]) > 0 else -1
    c = []
    if dd * sgn_d > 0 and P2(dd / sd) < 0.05: c.append("difference replicated")
    if kB * sgn_a > 0 and P2(kB / seB) < 0.05: c.append("second signal reproduced")
    return " + ".join(c) or "neither"
def bh(ps):
    m = len(ps); o = sorted(range(m), key=lambda i: ps[i]); q = [0] * m; prev = 1
    for j in range(m - 1, -1, -1): prev = min(prev, ps[o[j]] * m / (j + 1)); q[o[j]] = prev
    return q
R3 = []
for k in P3:
    disc = S18[k]; r = res("work_n3", k)
    row = dict(pair=k, disc_cls=disc["cls"], disc_kA=float(disc["kA"]), disc_kB=float(disc["kB"]), disc_d=float(disc["d"]), disc_se_d=float(disc["se_d"]))
    if r is None: row["status"] = "not run (join or resource)"; R3.append(row); continue
    row["s_proxy_ext"] = float(r["s_proxy"]) if r.get("s_proxy") not in (None, "", "NA") else ""
    if r.get("estimated") != "TRUE":
        row["status"] = "not testable externally (%s)" % (("s_proxy %.3f >= 0.10" % float(r["s_proxy"])) if r.get("status4") == "ok" and r.get("s_proxy") not in (None, "NA") else r.get("status4", r.get("status")))
        R3.append(row); continue
    assert r["A_rsid"] == disc["A_rsid"] and r["B_rsid"] == disc["B_rsid"], k
    g = lambda f, rr=r, tt="503_aware_2nd": float(rr["%s_%s" % (f, tt)])
    row.update(status="testable", kA=g("kA"), seA=g("seA"), kB=g("kB"), seB=g("seB"), d=g("d"), se_d=g("se_d"), p_d=g("p"), p_kB=P2(g("kB") / g("seB")))
    row["cls"] = classify(row["d"], row["se_d"], row["kB"], row["seB"], disc)
    t4 = "489_aware_2nd"; row["cls489"] = classify(g("d", r, t4), g("se_d", r, t4), g("kB", r, t4), g("seB", r, t4), disc); row["p_d_489"] = g("p", r, t4)
    bp = os.path.join(D, "work_n3", k, "boot_main.tsv")
    if os.path.exists(bp):
        same = 0
        for b in rd(bp):
            if b["valid"] in ("1", "TRUE", "1.0") and b["d"] not in ("", "NA"):
                same += classify(float(b["d"]), float(b["se_d"]), float(b["kB"]), float(b["seB"]), disc) == row["cls"]
        row["boot_same"] = same / 5000; row["robust"] = row["cls489"] == row["cls"] and same / 5000 >= 0.90
    else:
        row["boot_same"] = "pending"; row["robust"] = "pending"
    # expected replications need d_disc and se_ext on one scale: not for eGFR (discovery ln(eGFR), external irnt), as the ratio (amendment section 3)
    row["exp_rep"] = norm.cdf(abs(row["disc_d"]) / row["se_d"] - 1.959964) if disc["cls"] == "differ" and not k.endswith("-eGFR") else ""
    row["ratio"] = (row["d"] / row["disc_d"]) if not k.endswith("-eGFR") else ""
    rz = res("work_n3pz", k)   # amendment section 3 sensitivity tree (z from p), built for resources printing fewer than three significant figures
    if rz is None: row["cls_pz"] = "pz fit missing" if os.path.isdir(os.path.join(D, "work_n3pz", k)) else "no pz tree (resource prints three or more significant figures)"
    elif rz.get("estimated") != "TRUE": row["cls_pz"] = "not testable (%s)" % rz.get("status4", rz.get("status"))
    else:
        gz = lambda f: float(rz["%s_503_aware_2nd" % f])
        row["cls_pz"] = classify(gz("d"), gz("se_d"), gz("kB"), gz("seB"), disc); row["p_d_pz"] = gz("p")
    R3.append(row)
T = [r for r in R3 if r.get("status") == "testable"]
for r, q in zip(T, bh([r["p_d"] for r in T])): r["q_d"] = q
wr("N3_PART3_RESULTS.tsv", R3, ["pair", "disc_cls", "status", "disc_kA", "disc_kB", "disc_d", "disc_se_d", "kA", "seA", "kB", "seB", "p_kB", "d", "se_d", "p_d", "q_d",
                                  "cls", "p_d_489", "cls489", "boot_same", "robust", "cls_pz", "p_d_pz", "exp_rep", "ratio", "s_proxy_ext"])
for r in R3:
    if r.get("status") != "testable": say("part3 %-15s %-12s %s" % (r["pair"], r["disc_cls"], r["status"])); continue
    say("part3 %-15s %-12s kA %+.4f kB %+.4f (p %.2g) d %+.4f (%.4f) p %.2g q %.2g | %s | 489 %s | boot %s" % (
        r["pair"], r["disc_cls"], r["kA"], r["kB"], r["p_kB"], r["d"], r["se_d"], r["p_d"], r["q_d"], r["cls"], r["cls489"],
        r["boot_same"] if isinstance(r["boot_same"], str) else "%.3f" % r["boot_same"]) + " | pz %s" % r.get("cls_pz"))

# ------------------------------------------------------------------ combined with N1
N1 = rd(D + "/N1_RESULTS.tsv")
comb = []
for src, rows in (("N1 (T2D, CAD)", [r for r in N1 if r["status"] == "testable" and r["disc_cls"] == "differ"]),
                  ("N3 (AF, HF, stroke, eGFR, CKD)", [r for r in T if r["disc_cls"] == "differ"])):
    for r in rows:
        d, dd = float(r["d"]), float(r["disc_d"])
        comb.append(dict(source=src, pair=r["pair"], cls=r["cls"], kept=(d > 0) == (dd > 0), ratio=("" if r["pair"].endswith("-eGFR") else d / dd), p_d=float(r["p_d"]),
                         exp_rep=(float(r["exp_rep"]) if r["exp_rep"] not in ("", None) else "")))
wr("N3_COMBINED.tsv", comb, ["source", "pair", "cls", "kept", "ratio", "p_d", "exp_rep"])
nrep = sum("difference replicated" in r["cls"] for r in comb); n = len(comb)
rat = [r["ratio"] for r in comb if r["ratio"] != ""]
say("COMBINED testable differ %d | difference replicated %d | expected (upper bound; eGFR pairs not computed) %.2f | direction kept %d | ratio range %s" % (
    n, nrep, sum(r["exp_rep"] for r in comb if r["exp_rep"] != ""), sum(r["kept"] for r in comb), ("%.3f to %.3f" % (min(rat), max(rat))) if rat else "none"))
n3d = [r for r in comb if r["source"].startswith("N3")]
say("N3 alone: testable differ %d, replicated %d, kept %d" % (len(n3d), sum("difference replicated" in r["cls"] for r in n3d), sum(r["kept"] for r in n3d)))
say("Reading:", "more than half replicated -> the dependence on the signal held in independent outcome data" if n and nrep > n / 2 else "half or fewer -> the text may not say the dependence on the signal held in independent outcome data")
io.open(os.path.join(D, "N3_SUMMARY.log"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
