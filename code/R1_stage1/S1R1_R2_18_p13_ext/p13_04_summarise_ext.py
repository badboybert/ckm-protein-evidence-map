"""p13 step 1, N1 summary under Amendment 2 (md5 332fe099 asserted). Reads work_ext (primary) and work_extpz (sensitivity).
Classes per pair (503, aware, 2nd order): difference replicated = external d has the discovery d's sign with p < 0.05;
second signal reproduced = external kB has the discovery kA's sign with p < 0.05; neither otherwise.
Robustness: the same class on the 489 panel and in >= 90% of the 5,000 bootstrap draws (an invalid draw counts as not the same).
Expected replications (descriptive): sum over testable 'differ' pairs of Phi(|d_disc| / se_ext - 1.96).
Writes N1_RESULTS.tsv."""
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
AM = (_P31R_V3 + "/R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md")
assert hashlib.md5(open(AM, "rb").read()).hexdigest() == "332fe0993f735fda8e7255758b60989c"
D = os.path.dirname(os.path.abspath(__file__))
S18 = {r["pair"]: r for r in csv.DictReader(io.open((_P31R_V3 + "/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv"), encoding="utf-8"), delimiter="\t")}
PAIRS = ["PAM-T2D", "MINDY1-T2D", "MSRA-T2D", "LY96-T2D", "SLC16A1-CAD", "PCSK9-CAD", "FN1-CAD", "RTBDN-T2D", "PRSS27-T2D", "GRP-T2D", "IL17RB-T2D", "NUMB-T2D"]
def res(tree, k):
    p = os.path.join(D, tree, k, "res_main.tsv")
    if not os.path.exists(p): return None
    return {r["field"]: r["value"] for r in csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t")}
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
rows = []
for k in PAIRS:
    disc = S18[k]; r = res("work_ext", k); rz = res("work_extpz", k)
    row = dict(pair=k, disc_cls=disc["cls"], disc_kA=float(disc["kA"]), disc_kB=float(disc["kB"]), disc_d=float(disc["d"]), disc_se_d=float(disc["se_d"]))
    if r is None: row["status"] = "not run"; rows.append(row); continue
    row["s_proxy_ext"] = float(r["s_proxy"]); row["retained_ext"] = r["retained_rsids"]
    if r.get("estimated") != "TRUE":
        row["status"] = "not testable externally (%s)" % ("s_proxy %.3f >= 0.10" % float(r["s_proxy"]) if r.get("status4") == "ok" else r.get("status4", r.get("status")))
        rows.append(row); continue
    assert r["A_rsid"] == disc["A_rsid"] and r["B_rsid"] == disc["B_rsid"], (k, r["A_rsid"], r["B_rsid"])
    t = "503_aware_2nd"; g = lambda f, rr=r, tt=t: float(rr["%s_%s" % (f, tt)])
    row.update(status="testable", kA=g("kA"), seA=g("seA"), kB=g("kB"), seB=g("seB"), d=g("d"), se_d=g("se_d"), p_d=g("p"), p_kB=P2(g("kB") / g("seB")))
    row["cls"] = classify(row["d"], row["se_d"], row["kB"], row["seB"], disc)
    t4 = "489_aware_2nd"; row["cls489"] = classify(g("d", r, t4), g("se_d", r, t4), g("kB", r, t4), g("seB", r, t4), disc); row["p_d_489"] = g("p", r, t4)
    bp = os.path.join(D, "work_ext", k, "boot_main.tsv")
    if os.path.exists(bp):
        B = list(csv.DictReader(io.open(bp, encoding="utf-8"), delimiter="\t")); same = 0
        for b in B:
            if b["valid"] in ("1", "TRUE", "1.0") and b["d"] not in ("", "NA"):
                same += classify(float(b["d"]), float(b["se_d"]), float(b["kB"]), float(b["seB"]), disc) == row["cls"]
        row["boot_same"] = same / 5000; row["robust"] = row["cls489"] == row["cls"] and same / 5000 >= 0.90
    else:
        row["boot_same"] = "pending"; row["robust"] = "pending"
    if rz and rz.get("estimated") == "TRUE":
        gz = lambda f: float(rz["%s_503_aware_2nd" % f])
        row["cls_pz"] = classify(gz("d"), gz("se_d"), gz("kB"), gz("seB"), disc); row["p_d_pz"] = gz("p"); row["s_proxy_pz"] = float(rz["s_proxy"])
    row["exp_rep"] = norm.cdf(abs(row["disc_d"]) / row["se_d"] - 1.959964) if disc["cls"] == "differ" else ""
    rows.append(row)
T = [r for r in rows if r.get("status") == "testable"]
for r, q in zip(T, bh([r["p_d"] for r in T])): r["q_d"] = q
H = ["pair", "disc_cls", "status", "disc_kA", "disc_kB", "disc_d", "disc_se_d", "kA", "seA", "kB", "seB", "p_kB", "d", "se_d", "p_d", "q_d", "cls",
     "p_d_489", "cls489", "boot_same", "robust", "cls_pz", "p_d_pz", "s_proxy_ext", "s_proxy_pz", "exp_rep", "retained_ext"]
with io.open(os.path.join(D, "N1_RESULTS.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("\t".join(H) + "\n")
    for r in rows: fo.write("\t".join(("%.4g" % r[c]) if isinstance(r.get(c), float) else str(r.get(c, "")) for c in H) + "\n")
for r in rows:
    if r.get("status") != "testable": print("%-12s %-12s %s" % (r["pair"], r["disc_cls"], r.get("status"))); continue
    print("%-12s %-12s kA %+.3f (%.3f) kB %+.3f (%.3f, p %.2g) d %+.3f (%.3f) p %.2g q %.2g | %s | 489 %s | boot %s | pz %s | exp %s" % (
        r["pair"], r["disc_cls"], r["kA"], r["seA"], r["kB"], r["seB"], r["p_kB"], r["d"], r["se_d"], r["p_d"], r["q_d"], r["cls"], r["cls489"],
        r["boot_same"] if isinstance(r["boot_same"], str) else "%.3f" % r["boot_same"], r.get("cls_pz"), ("%.2f" % r["exp_rep"]) if r["exp_rep"] != "" else ""))
dif = [r for r in T if r["disc_cls"] == "differ"]
nrep = sum("difference replicated" in r["cls"] for r in dif)
print("\nTestable 'differ' pairs: %d; difference replicated: %d; expected (upper bound) %.2f" % (len(dif), nrep, sum(r["exp_rep"] for r in dif)))
print("Reading: %s" % ("more than half replicated -> dependence held" if dif and nrep > len(dif) / 2 else "half or fewer -> not reproduced; headline softens"))
pc = next((r for r in T if r["pair"] == "PCSK9-CAD"), None)
if pc: print("PCSK9-CAD: %s" % ("second signal reproduced" if "second signal reproduced" in pc["cls"] else "NOT reproduced"))
