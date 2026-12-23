"""p13 step 1, section 5: regenerate the 18 planning numbers from the shipped p12e workbook and the item 10 output.
Each value is printed with its definition and source. Writes s5_numbers.tsv and s5_third_table.tsv."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, math, os, collections
import openpyxl
from scipy.stats import norm, binomtest
CKM = _P31R_CKM
XL = CKM + "/V3/R2_rewrite/review_R2/reposition_2026-11-22/pathA_package_2026-12-08p12e/Excel_Data_Set.xlsx"
S18F = CKM + "/V3/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv"
COV = CKM + "/github_stage/ckm-protein-evidence-map/source_data/figures/FigureS3/FigureS8__coverage_81.csv"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()[:8]
SRC = {"XL": md5(XL), "S18": md5(S18F), "COV": md5(COV)}
wb = openpyxl.load_workbook(XL, read_only=True, data_only=True)
def sheet(n):
    rows = list(wb[n].iter_rows(values_only=True))
    hi = next(i for i, r in enumerate(rows[2:8], 2) if r and sum(c is not None for c in r) >= 3)
    h = [str(c) for c in rows[hi]]
    return [dict(zip(h, r)) for r in rows[hi + 1:] if r and r[0] is not None]
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None
OUT = []
def rec(i, val, defn, src):
    OUT.append((i, "P13S5.%s" % i, val, defn, src)); print("%-5s %s\n      %s [%s]" % (i, val, defn, src))

S18 = [r for r in csv.DictReader(io.open(S18F, encoding="utf-8"), delimiter="\t") if r["status"] == "analysis set"]
assert len(S18) == 33
g = lambda r, c: float(r[c])
# 5.1
pw = [r for r in S18 if g(r, "mdd_over_kA") <= 1]
rec("5.1", "%d of 33: %s" % (len(pw), "; ".join("%s %s" % (r["pair"], r["cls"]) for r in pw)),
    "compared pairs with mdd_over_kA <= 1 (unadjusted test had 80% power to detect kB = 0), and their classes", "S18 tsv " + SRC["S18"])
# 5.2
p = next(r for r in S18 if r["pair"] == "PCSK9-CAD")
kB, sB = g(p, "kB"), g(p, "seB")
rec("5.2", "kB %.4f, SE %.4f, 95%% CI %.3f to %.3f, z %.2f, p %.2g; boot_same %s" % (kB, sB, kB - 1.959964 * sB, kB + 1.959964 * sB, kB / sB,
    2 * norm.sf(abs(kB / sB)), p["boot_same"]), "PCSK9-CAD second-signal estimate (503, aware, 2nd order) and its bootstrap share of the 503 class", "S18 tsv")
# 5.3, 5.4, 5.5
excl = lambda r: not (g(r, "kB") - 1.959964 * g(r, "seB") <= 0 <= g(r, "kB") + 1.959964 * g(r, "seB"))
same = lambda r: (g(r, "kA") > 0) == (g(r, "kB") > 0)
x = [r["pair"] for r in S18 if r["cls"] == "inconclusive" and same(r) and excl(r)]
rec("5.3", "%d: %s" % (len(x), ", ".join(x)), "inconclusive pairs whose kB has kA's sign with a 95% CI excluding zero", "S18 tsv")
x = [r["pair"] + " (" + r["cls"] + ")" for r in S18 if not same(r) and excl(r)]
rec("5.4", "%d: %s" % (len(x), ", ".join(x)), "compared pairs whose kB has the opposite sign to kA with a 95% CI excluding zero (any class)", "S18 tsv")
n = sum(same(r) for r in S18)
rec("5.5", "%d of 33 (two-sided binomial p %.2f)" % (n, binomtest(n, 33).pvalue), "kA and kB with the same sign", "S18 tsv")
# 5.6-5.8, 5.13: ancestry-matched (S11) vs European (S7)
S7 = {(r["Protein"], r["Outcome"]): r for r in sheet("S7")}
S11 = [r for r in sheet("S11") if r["Analysis"] == "ancestry-matched"]
mrcol = next(c for c in S11[0] if c.startswith("MR estimate"))
s7col = next(c for c in next(iter(S7.values())) if c.startswith("MR estimate"))
t = [r for r in S11 if fl(r[mrcol]) is not None]
sd = [r for r in t if (fl(r[mrcol]) > 0) == (fl(S7[(r["Protein"], r["Outcome"])][s7col]) > 0)]
sig = [r for r in t if fl(r["MR p"]) < 0.05]
sigs = [r for r in sig if r in sd]; exc = [r["Protein"] + "-" + r["Outcome"] for r in sig if r not in sd]
rec("5.6", "%d of %d same direction; among MR p < 0.05: %d of %d; exception(s): %s" % (len(sd), len(t), len(sigs), len(sig), ", ".join(exc)),
    "ancestry-matched East Asian MR (CKB instrument, East Asian outcome) vs the European MR sign", "workbook S11, S7 " + SRC["XL"])
c = collections.Counter(r["Colocalization call, default prior"] for r in sigs)
rec("5.7", "; ".join("%s %d" % kv for kv in c.most_common()), "colocalization call (default prior) of the same-direction pairs with MR p < 0.05", "workbook S11")
lead = {k: v["Lead variant"] for k, v in S7.items()}
dif = [r for r in t if r["East Asian instrument"] != lead[(r["Protein"], r["Outcome"])]]
rec("5.8", "%d of %d" % (len(dif), len(t)), "testable ancestry-matched pairs whose East Asian instrument is not the European lead variant", "workbook S11, S7")
S18all = {r["pair"]: r for r in csv.DictReader(io.open(S18F, encoding="utf-8"), delimiter="\t")}
hitB = []
for r in t:
    k = "%s-%s" % (r["Protein"], r["Outcome"])
    if k in S18all and S18all[k]["B_rsid"] == r["East Asian instrument"]:
        e = S18all[k]; hitB.append("%s (EAS MR %+.3f p %.2g; EUR kA %s kB %s)" % (k, fl(r[mrcol]), fl(r["MR p"]), e["kA"][:7], e["kB"][:7]))
rec("5.13", "%d: %s" % (len(hitB), "; ".join(hitB)), "pairs whose East Asian instrument is the European signal B variant (S18 B_rsid, exact rsID)", "workbook S11 + S18 tsv")
# 5.9, 5.10: post hoc external checks, 28 T2D/CAD pairs (S14)
S14 = [r for r in sheet("S14") if r["Analysis"] == "post hoc (all T2D and CAD pairs)"]
assert len(S14) == 28
def slope(rows):
    xs = [fl(r["Discovery estimate (log-odds per SD of protein)"]) for r in rows]; ys = [fl(r["External estimate (log-odds per SD of protein)"]) for r in rows]
    ss = [fl(r["External SE"]) for r in rows]; w = [1 / s ** 2 for s in ss]
    b = sum(wi * x * y for wi, x, y in zip(w, xs, ys)) / sum(wi * x * x for wi, x in zip(w, xs))
    se = math.sqrt(1 / sum(wi * x * x for wi, x in zip(w, xs)))
    res = [(y - b * x) / s for x, y, s in zip(xs, ys, ss)]; phi = sum(e * e for e in res) / (len(rows) - 1)
    return b, se, se * math.sqrt(max(1, phi))
b, se1, se2 = slope(S14); b2, s21, s22 = slope([r for r in S14 if r["Pair"] != "CCND2–T2D"])
rec("5.9", "%.3f (SE %.3f fixed; %.3f with overdispersion); without CCND2-T2D %.3f (SE %.3f; %.3f)" % (b, se1, se2, b2, s21, s22),
    "through-origin inverse-variance-weighted slope of external on discovery estimate, 28 pairs (weights 1/external SE^2)", "workbook S14")
pc = "p, as reported by the resource"
x = [r for r in S14 if fl(r[pc]) is not None and fl(r[pc]) < 0.05 / 28]
rec("5.10", "%d of 28 (by the resource's p); %d of 28 also with the discovery sign" % (len(x), sum(1 for r in x if (fl(r["External estimate (log-odds per SD of protein)"]) > 0) == (fl(r["Discovery estimate (log-odds per SD of protein)"]) > 0))),
    "post hoc external pairs with p < 0.05/28", "workbook S14")
# 5.11 outcome-side (S10)
S10 = [r for r in sheet("S10") if r["Testable"] == "yes"]
x = [r for r in S10 if fl(r["p"]) is not None and fl(r["p"]) < 0.05]
rec("5.11", "%d of %d with p < 0.05; %d of those with the European sign" % (len(x), len(S10), sum(1 for r in x if str(r["Direction"]).startswith("same"))),
    "outcome-side East Asian analysis (European instrument): testable pairs with unadjusted p < 0.05", "workbook S10")
# 5.15 S17/S8
S17 = sheet("S17")
rec("5.15a", "S17 rows: %s" % "; ".join("%s-%s r %.3f / random %.3f" % (r["Outcome 1"], r["Outcome 2"], fl(r["Correlation across instrumented proteins (recomputed)"]) or float("nan"), fl(r["Correlation at random variants"]) or float("nan")) for r in S17[:3]),
    "first rows only; the 0.985 summary is the correlation of these columns across outcome pairs (computed below)", "workbook S17")
pr = [(fl(r["Correlation across instrumented proteins (recomputed)"]), fl(r["Correlation at random variants"])) for r in S17]
pr = [(a, c) for a, c in pr if a is not None and c is not None]
mx, my = sum(a for a, _ in pr) / len(pr), sum(c for _, c in pr) / len(pr)
rr = sum((a - mx) * (c - my) for a, c in pr) / math.sqrt(sum((a - mx) ** 2 for a, _ in pr) * sum((c - my) ** 2 for _, c in pr))
rec("5.15", "r %.4f over %d outcome pairs" % (rr, len(pr)), "correlation, across outcome pairs, of the protein-instrument outcome correlation with the random-variant one", "workbook S17")
S8 = sheet("S8")
fold = [(r["Analysis set"], r["Null model"], r["p threshold"], r["Fold excess"], r["Fold, minimum over sets"], r["Fold, maximum over sets"]) for r in S8 if r["Fold excess"] is not None]
rec("5.15b", " | ".join("%s; %s; p<%s: fold %s (range %s-%s)" % f for f in fold[:6]), "multi-outcome excess, first six rows of S8 with a fold value", "workbook S8")
# 5.16 earlier reports vs second-data-set agreement
S4 = {(r["gene"], r["outcome"]): r["status"] for r in sheet("S4") if r.get("status")}
agree = lambda r: str(r["Classification"]).startswith("concordant") or str(r["Classification"]) == "agree"
cls = collections.Counter(str(r["Classification"]) for r in S14); print("      S14 classes:", dict(cls))
grp = collections.defaultdict(lambda: [0, 0])
for r in S14:
    gname, oc = r["Pair"].split("–"); st = S4.get((gname, oc), "missing")
    grp[st][1] += 1; grp[st][0] += (fl(r["p, as reported by the resource"]) < 0.05) and ((fl(r["External estimate (log-odds per SD of protein)"]) > 0) == (fl(r["Discovery estimate (log-odds per SD of protein)"]) > 0))
rec("5.16", "; ".join("%s: %d of %d" % (k, v[0], v[1]) for k, v in grp.items()),
    "post hoc external pairs agreeing (discovery sign, resource p < 0.05) by earlier-report status (S4)", "workbook S14 + S4")
# 5.17
S5 = sheet("S5"); mc = "Mode of action vs genetic direction"
x = [r for r in S5 if r[mc] in ("opposite", "concordant") or str(r[mc]).startswith("unknown")]
rec("5.17", "%d of %d proteins with a direct agent and a stated mode: opposite %s; concordant %s; unknown %d" % (
    sum(r[mc] == "opposite" for r in x), len(x), [r["Protein"] for r in x if r[mc] == "opposite"], [r["Protein"] for r in x if r[mc] == "concordant"],
    sum(str(r[mc]).startswith("unknown") for r in x)), "drug mode of action against the genetic direction", "workbook S5")
# 5.18
S3 = sheet("S3")
for pid, it in (("PCSK9~CAD", "LDL-C"), ("IL6R~CAD", "CRP")):
    r = next(r for r in S3 if r["pair_id"] == pid and r["intermediate"] == it)
    rec("5.18", "%s with %s: beta %.4g, SE %.4g, p %.3g, FDR %.3g, level %s, direction_consistent %s" % (pid, it, fl(r["intermediate_beta"]), fl(r["intermediate_se"]),
        fl(r["intermediate_pval"]), fl(r["intermediate_fdr"]), r["sig_level"], r["direction_consistent"]), "intermediate-trait marker", "workbook S3")
# 5.14 and the candidate third table: coverage matrix
cov = list(csv.DictReader(io.open(COV, encoding="utf-8")))
checks = ["external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein", "second_signal"]
tier = {k: v["Evidence tier"] for k, v in S7.items()}
third = []
for r in cov:
    k = (r["protein"], r["outcome"]); vals = {c: r[c] for c in checks}
    nag = sum(v == "agree" for v in vals.values()); ndf = sum(v == "differ" for v in vals.values())
    if nag >= 2 and ndf == 0 and tier.get(k) != "Flagged":
        third.append(dict(pair="%s-%s" % k, tier=tier.get(k), n_agree=nag, earlier_report=S4.get(k, "missing"),
                          **{c: vals[c] for c in checks}))
rec("5.14", "%d: %s" % (len(third), ", ".join(t["pair"] for t in third)),
    "pairs with >= 2 checks 'agree' (coverage matrix of Figure S3), none 'differ', tier not Flagged; 'differ' in second_signal counts as against",
    "coverage csv " + SRC["COV"] + " + workbook S7/S4")
D = os.path.dirname(os.path.abspath(__file__))
with io.open(D + "/s5_numbers.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("item\ttag\tvalue\tdefinition\tsource\n")
    for o in OUT: fo.write("\t".join(str(x) for x in o) + "\n")
with io.open(D + "/s5_third_table.tsv", "w", encoding="utf-8", newline="\n") as fo:
    h = list(third[0].keys()); fo.write("\t".join(h) + "\n")
    for t in third: fo.write("\t".join(str(t[c]) for c in h) + "\n")
print("sources", SRC)
