# -*- coding: utf-8 -*-
"""Item 10 run, step 4 of 4: flow counts, classes, multiplicity, Rule 3(ii)/3(iv) robustness, comparator, selection checks, restricted
summaries and the section 11 wording slots, all as the FROZEN pre-declaration fixes (md5 asserted). Reads work/<pair>/res_*.tsv,
boot_*.tsv, meta.json, signals.tsv; writes ITEM10_RESULTS.tsv, ITEM10_SUMMARY.md and appends to run.log.
Usage: python -I -B -X utf8 i10_04_summarise.py [--debug-seen]   (--debug-seen: seen pairs only, writes DEBUG_SEEN_SUMMARY.md)"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, json, math, os, re, statistics, sys, time

import numpy as np

V3 = _P31R_V3
RV = os.path.join(V3, "R2_rewrite", "review_R2")
IT = os.path.join(RV, "item10_feasibility_2026-11-25")
OD = os.path.dirname(os.path.abspath(__file__))
WK = os.path.join(OD, "work")
FROZEN = os.path.join(RV, "P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md")
md5f = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5f(FROZEN) == "d363f7a16738d248b13ba983a3f77623"
AMEND1 = os.path.join(RV, "P31R_R2_ITEM10_PRESPEC_AMEND1.md")
assert md5f(AMEND1) == "8ae0b21edfc541faa61ea8f97e2db6a8" == io.open(AMEND1 + "5", encoding="utf-8").read().split()[0]
DEBUG = "--debug-seen" in sys.argv
LOG = os.path.join(OD, "run.log")


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + "[04_summarise] " + msg
    print(line, flush=True)
    with io.open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


tsv = lambda p: list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))
log("start%s; frozen md5 d363f7a1 ok; AMEND1 8ae0b21e ok; script md5 %s" % (" (debug: seen pairs only)" if DEBUG else "", md5f(os.path.abspath(__file__))))

# ------------------------------------------------------------------ seen pairs re-derived (section 5), as the filler derived them
OC = {"I9_CHD": "CAD", "T2D": "T2D", "I9_AF": "AF", "eGFR": "eGFR"}
X22 = os.path.join(V3, "R1_stage1", "S1R1_R2_02_tgfb1", "results_twobytwo.tsv")
seen = {"TGFB1-CAD", "ARG1-T2D"}
for l in io.open(X22, encoding="utf-8").read().splitlines():
    m = re.match(r"S2\.x22\.([A-Z0-9]+)\.EURinstr_EURout\.resource\t", l)
    if m:
        code = re.search(r"\[OUT_(?:FG_R10_|CKDGEN2019_)(\w+?)(?:_EA)?\]", l.split("\t")[7]).group(1)
        seen.add("%s-%s" % (m.group(1), OC[code]))
SEEN_R = {"TGFB1-CAD", "ARG1-T2D", "CELSR2-CAD", "IL6R-CAD", "ABO-T2D", "GALNT3-T2D", "SPON1-AF", "FGF5-eGFR"}
assert seen == SEEN_R, seen
assert "SEEN <- c(\"TGFB1-CAD\", \"ARG1-T2D\", \"CELSR2-CAD\", \"IL6R-CAD\", \"ABO-T2D\", \"GALNT3-T2D\", \"SPON1-AF\", \"FGF5-eGFR\")" in \
    io.open(os.path.join(OD, "i10_02_analyse.R"), encoding="utf-8").read()


# ------------------------------------------------------------------ per-pair results
def rres(k, mode):
    p = os.path.join(WK, k, "res_%s.tsv" % mode)
    if not os.path.exists(p):
        return None
    d = {r["field"]: r["value"] for r in tsv(p)}
    return d


def fl(d, f):
    v = d.get(f, "NA")
    return float("nan") if v in ("NA", "", None) else float(v)


PAIRS81 = tsv(os.path.join(IT, "pairs81_st16.tsv"))
SCREEN = {r["pair"]: r for r in tsv(os.path.join(IT, "outcome_s", "results.tsv"))}
pairs = sorted(d for d in os.listdir(WK) if os.path.isdir(os.path.join(WK, d)) and not d.endswith(".part"))
if DEBUG:
    pairs = [k for k in pairs if k in SEEN_R]
R = {k: rres(k, "main") for k in pairs}
missing = [k for k in pairs if R[k] is None]
assert not missing, ("step 2 not run for", missing)
assert all(R[k].get("ldcheck") == "z" for k in pairs if R[k].get("status") != "join failed"), "a result not computed under AMEND1 A1"
ALT = {k: rres(k, "altA") for k in pairs if rres(k, "altA") is not None}


def boot(k, mode):
    p = os.path.join(WK, k, "boot_%s.tsv" % mode)
    rows = tsv(p)
    assert len(rows) == 5000 and [int(float(r["draw"])) for r in rows] == list(range(1, 5001)), k
    g = lambda f: np.array([float(r[f]) if r[f] not in ("NA", "") else np.nan for r in rows])
    return dict(valid=g("valid") == 1, p=g("p"), d=g("d"), se_d=g("se_d"), kA=g("kA"), zA=g("zA"), H4A=g("H4A"), zB=g("zB"), H4B=g("H4B"))


# ------------------------------------------------------------------ multiplicity
def bh(p):
    p = np.asarray(p, float); m = len(p)
    if m == 0:
        return p
    o = np.argsort(p, kind="mergesort"); q = np.empty(m); prev = 1.0
    for r in range(m, 0, -1):
        i = o[r - 1]; prev = min(prev, p[i] * m / r); q[i] = prev
    return q


def by(p):
    m = len(p)
    return np.minimum(1.0, bh(p) * sum(1.0 / i for i in range(1, m + 1))) if m else np.asarray(p, float)


def holm(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p, kind="mergesort"); a = np.empty(m); run = 0.0
    for r, i in enumerate(o):
        run = max(run, min(1.0, (m - r) * p[i])); a[i] = run
    return a


def cls(p, q, mdd, kA):
    if q < 0.05:
        return "differ"
    if p >= 0.05 and mdd <= abs(kA):
        return "no detectable difference"
    return "inconclusive"


def wilson(x, n, z=1.959964):
    if n == 0:
        return (float("nan"),) * 3
    ph = x / n; den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den; h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return ph, max(0.0, c - h), min(1.0, c + h)


# ------------------------------------------------------------------ flow (sections 4 and 5)
flow = []
prot = lambda ks: len({k.split("-")[0] for k in ks})
P81 = ["%s-%s" % (p["gene"], p["outcome"]) for p in PAIRS81]
flow.append(("Map pairs", P81))
two = [k for k in P81 if int(next(p for p in PAIRS81 if "%s-%s" % (p["gene"], p["outcome"]) == k)["n_in_window_cond_F_ge_10"]) >= 2]
flow.append(("Section 4.1: two or more candidate signals", two))
cur = [k for k in two if k in R]
if not DEBUG:
    assert sorted(cur) == sorted(two) and len(two) == 59, ("prepared pairs differ from the 59", set(two) ^ set(cur))
st = {}
for k in cur:
    d = R[k]
    if d.get("status") == "join failed":
        st[k] = "join failed"
    elif d["status4"] != "ok":
        st[k] = d["status4"]
    elif int(d["n_retained"]) < 2:
        st[k] = "not testable (fewer than two retained signals)"
    elif d["A_exists"] != "TRUE":
        st[k] = "not testable (no signal A)"
    elif fl(d, "s_proxy") >= 0.10:
        st[k] = "not testable (outcome s_proxy >= 0.10)"
    elif d["extended_mhc"] == "TRUE":
        st[k] = "extended MHC: not interpretable"
    elif d["seen"] == "TRUE":
        st[k] = "already seen"
    else:
        st[k] = "analysis set"
steps = [("join check passed", lambda k: st[k] != "join failed"),
         ("section 4 steps 2-5 leave the pair testable", lambda k: st[k] not in ("join failed",) and not st[k].startswith("not testable (signal A")
          and not st[k].startswith("not testable (protein LD")),
         ("section 5.1: two or more retained signals", lambda k: R[k].get("n_retained") not in (None, "NA") and int(R[k]["n_retained"]) >= 2
          and st[k] != "join failed" and R[k].get("status4") == "ok"),
         ("section 5.2: signal A exists", lambda k: R[k].get("A_exists") == "TRUE"),
         ("section 5.3: outcome s_proxy < 0.10", lambda k: fl(R[k], "s_proxy") < 0.10),
         ("section 5.4: outside the extended MHC", lambda k: R[k].get("extended_mhc") != "TRUE"),
         ("section 5.5: not already seen", lambda k: R[k].get("seen") != "TRUE")]
left = list(cur)
for name, f in steps:
    left = [k for k in left if f(k)]
    flow.append((name, left))
AS = sorted(left)
assert AS == sorted(k for k in cur if st[k] == "analysis set"), "flow and status disagree"
log("analysis set: %d pairs, %d proteins" % (len(AS), prot(AS)))


# ------------------------------------------------------------------ classes and robustness over a family
def family(keys, mode_of=lambda k: "main", res_of=None):
    res_of = res_of or (lambda k: R[k])
    out = {}
    if not keys:
        return out, {}
    p5 = np.array([fl(res_of(k), "p_503_aware_2nd") for k in keys]); p4 = np.array([fl(res_of(k), "p_489_aware_2nd") for k in keys])
    q5, q4 = bh(p5), bh(p4)
    gq = bh([fl(res_of(k), "Q_503_aware_2nd_p") for k in keys]); iq = bh([fl(res_of(k), "Q_503_ign_1st_p") for k in keys])
    B = {k: boot(k, mode_of(k)) for k in keys}
    P = np.vstack([B[k]["p"] for k in keys])                   # pairs x draws
    Qd = np.full(P.shape, np.nan)
    for b in range(P.shape[1]):
        ok = np.isfinite(P[:, b])
        Qd[ok, b] = bh(P[ok, b])
    for i, k in enumerate(keys):
        d = res_of(k)
        kA, kB, seA, seB = (fl(d, f + "_503_aware_2nd") for f in ("kA", "kB", "seA", "seB"))
        dd, sd, mdd = fl(d, "d_503_aware_2nd"), fl(d, "se_d_503_aware_2nd"), fl(d, "MDD_503_aware_2nd")
        c5 = cls(p5[i], q5[i], mdd, kA)
        c4 = cls(p4[i], q4[i], fl(d, "MDD_489_aware_2nd"), fl(d, "kA_489_aware_2nd"))
        con5 = c5 + ((" " + ("+" if dd > 0 else "-")) if c5 == "differ" else "")
        con4 = c4 + ((" " + ("+" if fl(d, "d_489_aware_2nd") > 0 else "-")) if c4 == "differ" else "")
        bb = B[k]
        same = 0
        for b in range(5000):
            if not bb["valid"][b] or not np.isfinite(Qd[i, b]):
                continue
            cb = cls(bb["p"][b], Qd[i, b], 2.80 * bb["se_d"][b], bb["kA"][b])
            cb += (" " + ("+" if bb["d"][b] > 0 else "-")) if cb == "differ" else ""
            same += cb == con5
        frac = same / 5000.0
        robust = con4 == con5 and frac >= 0.90
        # Rule 3(iv) colocalization clause
        fires = {pn: any(d.get("coloc_%s_%s_fires" % (X, pn)) == "TRUE" for X in ("A", "B")) for pn in ("503", "489")}
        noteval = [("%s %s" % (X, pn)) for X in ("A", "B") for pn in ("503", "489") if d.get("coloc_%s_%s_H4" % (X, pn), "NA") == "NA"]
        fb = ((np.abs(bb["zA"]) >= 1.96) & (bb["H4A"] < 0.80)) | ((np.abs(bb["zB"]) >= 1.96) & (bb["H4B"] < 0.80))
        cfrac = float(np.mean(bb["valid"] & (fb == fires["503"])))     # an invalid draw counts as "not the same" (RUN_NOTES 11-12)
        crob = fires["489"] == fires["503"] and cfrac >= 0.90
        rev = c5 == "differ" and (kA > 0) != (kB > 0)
        out[k] = dict(p=p5[i], q=q5[i], q_BY=by(p5)[i], p_holm=holm(p5)[i], cls=c5, conclusion=con5, cls489=c4, conclusion489=con4, p489=p4[i],
                      q489=q4[i], boot_same=frac, robust=robust, kA=kA, kB=kB, seA=seA, seB=seB, d=dd, se_d=sd, mdd=mdd,
                      d_lo=dd - 1.959964 * sd, d_hi=dd + 1.959964 * sd, mdd_over_kA=mdd / abs(kA) if kA else float("inf"),
                      opposite=(kA > 0) != (kB > 0), reversal=rev and not (kB - 1.959964 * seB <= 0 <= kB + 1.959964 * seB),
                      rev_includes0=rev and (kB - 1.959964 * seB <= 0 <= kB + 1.959964 * seB),
                      gls_p=fl(d, "Q_503_aware_2nd_p"), gls_q=gq[i], ivw_p=fl(d, "Q_503_ign_1st_p"), ivw_q=iq[i],
                      coloc503=fires["503"], coloc489=fires["489"], coloc=fires["503"] or fires["489"], coloc_boot=cfrac, coloc_robust=crob,
                      coloc_noteval=";".join(noteval),
                      cls_kAlo=cls(p5[i], q5[i], mdd, max(0.0, abs(kA) - 1.959964 * seA)))
    return out, dict(BY=by(p5), holm=holm(p5))


def summarise(keys, title, **kw):
    F, _ = family(keys, **kw)
    N = len(keys)
    c = {x: sorted(k for k in keys if F[k]["cls"] == x) for x in ("differ", "no detectable difference", "inconclusive")}
    dN, nN, iN = (len(c[x]) for x in ("differ", "no detectable difference", "inconclusive"))
    sens = {x: sum(1 for k in c[x] if not F[k]["robust"]) for x in c}
    colo = {x: sum(1 for k in c[x] if F[k]["coloc"]) for x in c}
    s_all = sum(1 for k in keys if not F[k]["robust"]); c_all = sum(1 for k in keys if F[k]["coloc"])
    rev = [k for k in c["differ"] if F[k]["reversal"]]
    r0 = [k for k in c["differ"] if F[k]["rev_includes0"]]
    oth = [k for k in keys if F[k]["opposite"] and F[k]["cls"] != "differ"]
    g = [k for k in keys if F[k]["gls_q"] < 0.05]; iv = [k for k in keys if F[k]["ivw_q"] < 0.05]
    tab = lambda S: (sum(1 for k in keys if k in S and F[k]["cls"] == "differ"), sum(1 for k in keys if k in S and F[k]["cls"] != "differ"),
                     sum(1 for k in keys if k not in S and F[k]["cls"] == "differ"), sum(1 for k in keys if k not in S and F[k]["cls"] != "differ"))
    ratio = [F[k]["mdd_over_kA"] for k in keys]
    sel = (sum(1 for k in c["differ"] if abs(F[k]["kA"]) > abs(F[k]["kB"])), sum(1 for k in c["differ"] if abs(F[k]["kA"]) < abs(F[k]["kB"])))
    lo = {x: sum(1 for k in keys if F[k]["cls_kAlo"] == x) for x in c}
    L = ["### %s" % title, "",
         "N = %d pairs (%d proteins). Differ %d, no detectable difference %d, inconclusive %d." % (N, prot(keys), dN, nN, iN),
         "",
         "| Class | Pairs | Sensitive to the reference LD | Colocalization clause |", "|---|---|---|---|"]
    for x in c:
        L.append("| %s | %d | %d | %d |" % (x, len(c[x]), sens[x], colo[x]))
    L += ["", "- Differ: %s" % (", ".join(c["differ"]) or "none"),
          "- Sign reversals (differ, opposite sign, kB's 95%% CI excludes zero): %d%s" % (len(rev), (" (" + ", ".join(rev) + ")") if rev else ""),
          "- Opposite sign, second estimate includes zero (differ): %d%s" % (len(r0), (" (" + ", ".join(r0) + ")") if r0 else ""),
          "- Opposite signs in other classes (printed, not counted): %s" % (", ".join(oth) or "none"),
          "- MDD / |kA| (unadjusted MDD): median %.3g, range %.3g to %.3g" % (statistics.median(ratio), min(ratio), max(ratio)) if ratio else "- MDD / |kA|: none",
          "- Comparator, GLS Q rejected (BH 5%%): %d; 2 x 2 vs differ [Q+differ, Q+not, noQ+differ, noQ+not] = %s" % (len(g), list(tab(g))),
          "- Comparator, IVW + Cochran's Q rejected (BH 5%%): %d; 2 x 2 vs differ = %s" % (len(iv), list(tab(iv))),
          "- Selection check: among differ, |kA| > |kB| at %d, |kA| < |kB| at %d" % sel,
          "- Selection check: classes with |kA| replaced by max(0, |kA| - 1.96 SE(kA)): differ %d, no detectable difference %d, inconclusive %d" % (
              lo["differ"], lo["no detectable difference"], lo["inconclusive"]),
          "- Sensitive to the reference LD (any class): %d; colocalization clause fires: %d (robust %d)" % (
              s_all, c_all, sum(1 for k in keys if F[k]["coloc"] and F[k]["coloc_robust"])), ""]
    return F, dict(N=N, d=dN, n=nN, i=iN, s=s_all, c=c_all, r=len(rev), g=len(g), gd=tab(g)[0]), L


def wording(S):
    N, d, n, i = S["N"], S["d"], S["n"], S["i"]
    W = ["Of %d protein–outcome pairs in the analysis set, %d gave a detectably different estimate at a second independent signal (FDR 5%%), "
         "%d showed no detectable difference although an unadjusted test had 80%% power to detect a null second signal, and %d were inconclusive." % (N, d, n, i),
         "%d of these classifications were sensitive to the reference LD, and at %d pairs an outcome association at a signal did not colocalize with the protein." % (S["s"], S["c"])]
    if d >= 1:
        W.append("%d of the %d had a second-signal estimate of opposite sign whose 95%% CI excluded zero." % (S["r"], d))
    W.append("Pooled across all signals, heterogeneity was detected at %d pairs (GLS Q, FDR 5%%), %d of them among the %d." % (S["g"], S["gd"], d))
    ph, lo, hi = wilson(d, d + n)
    if N == 0 or d + n < 10:
        W.append("Too few pairs had enough independent signals and power to answer the question on this map.")
    elif i >= N / 2:
        W.append("At least half of the pairs were inconclusive, because a second signal was too weak or a nominal difference did not survive the FDR, "
                 "so this analysis leaves most single-instrument estimates untested.")
    elif ph < 0.20:
        W.append("Among the %d pairs the test could resolve, a second signal gave a detectably different estimate at %d (%.2f, 95%% CI %.2f–%.2f), so for "
                 "most of them the estimate did not differ detectably between instruments." % (d + n, d, ph, lo, hi))
    else:
        W.append("Among the %d pairs the test could resolve, a second signal gave a detectably different estimate at %d (%.2f, 95%% CI %.2f–%.2f), so these "
                 "single-instrument estimates often depended on the instrument chosen." % (d + n, d, ph, lo, hi))
    return W


g3 = lambda x: "%.3g" % x


def per_pair_sentence(k, f):
    P, O = k.split("-", 1)
    if f["cls"] == "differ":
        s = "%s–%s: the estimate at a second independent signal differed from the lead (difference %s, 95%% CI %s to %s; q %s)." % (
            P, O, g3(f["d"]), g3(f["d_lo"]), g3(f["d_hi"]), g3(f["q"]))
    elif f["cls"] == "no detectable difference":
        s = "%s–%s: no detectable difference between signals (difference %s, 95%% CI %s to %s); an unadjusted test could detect %s." % (
            P, O, g3(f["d"]), g3(f["d_lo"]), g3(f["d_hi"]), g3(f["mdd"]))
    else:
        s = "%s–%s: inconclusive; an unadjusted test could detect only %s against a lead estimate of %s." % (P, O, g3(f["mdd"]), g3(f["kA"]))
    q = []
    if not f["robust"]:
        q.append("sensitive to the reference LD")
    if f["coloc"]:
        q.append("an outcome association at a signal did not colocalize with the protein" + ("" if f["coloc_robust"] else " (sensitive to the reference LD)"))
    return s + ((" [" + "; ".join(q) + "]") if q else "")


# ------------------------------------------------------------------ main family and the repeats
OUTL = ["# Item 10 results%s" % (" — DEBUG (seen pairs only; not a result)" if DEBUG else ""), "",
        "Frozen pre-declaration `review_R2/P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md` (md5 d363f7a1) with Amendment 1 "
        "`review_R2/P31R_R2_ITEM10_PRESPEC_AMEND1.md` (md5 8ae0b21e). Generated by `i10_04_summarise.py`. "
        "Primary panel 503; Benjamini–Hochberg at 5% (PRDS assumed).", "", "## Flow (sections 4 and 5)", "", "| Step | Pairs | Proteins |", "|---|---|---|"]
for name, ks in flow:
    OUTL.append("| %s | %d | %d |" % (name, len(ks), prot(ks)))
OUTL += ["", "Pairs leaving, with their label:", ""]
for k in cur:
    if st[k] != "analysis set":
        OUTL.append("- %s: %s" % (k, st[k]))
OUTL.append("")
if DEBUG:
    DK = sorted(k for k in cur if R[k].get("estimated") == "TRUE")
    FAM, S, L = summarise(DK, "DEBUG mechanics test: family = the estimated seen pairs (not a declared quantity, not a result)")
    OUTL += L + ["> " + w for w in wording(S)] + [""]
else:
    FAM, S, L = summarise(AS, "Analysis set (primary)")
if not DEBUG:
    OUTL += ["## Primary summary", ""] + L + ["## Wording (section 11)", ""] + ["> " + w for w in wording(S)] + [""]
    a8 = [k for k in AS if fl(R[k], "s_proxy") < 0.08]
    _, _, La = summarise(a8, "(a) Restricted to s_proxy < 0.08")
    seen_ok = sorted(k for k in cur if st[k] == "already seen")
    _, _, Lb = summarise(sorted(AS + seen_ok), "(b) With the seen pairs included (%d added: %s)" % (len(seen_ok), ", ".join(seen_ok)))
    OUTL += ["## Restricted and extended summaries (BH rerun within each)", ""] + La + Lb
# seen pairs, MHC and alternative-A runs, printed outside the counts (each with BH within its own printed set, for display only)
SEENK = sorted(k for k in cur if k in SEEN_R and R[k].get("estimated") == "TRUE")
EARLY = {"TGFB1-CAD": (os.path.join(V3, r"R1_stage1\S1R1_R2_02_tgfb1\results.tsv"), r"^S2\.(p489\.)?het\.finngen_chd\.p_aware_2nd$"),
         "ARG1-T2D": (os.path.join(V3, r"R1_stage1\S1R1_R2_04a_arg1grid\results.tsv"), r"^S4\.grid\.FinnGen\.(marg|cond)(\.489)?\.p_aware_2nd$")}
ARG1S = (os.path.join(V3, r"R1_stage1\S1R1_R2_04b_arg1sets\results.tsv"), r"^S4\.omni\.T2D_FG\.5sig\.p_aware_2nd$")


def early_vals(k):
    out = []
    srcs = []
    if k in EARLY:
        srcs.append(EARLY[k])
    if k == "ARG1-T2D":
        srcs.append(ARG1S)
    g = k.split("-")[0]
    for path, rx in srcs:
        for r in csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"):
            qid = r["quantity_id"].strip('"')
            if re.match(rx, qid):
                out.append("%s = %s" % (qid, r["value"].strip('"')))
    if k not in EARLY:
        for r in csv.DictReader(io.open(X22, encoding="utf-8"), delimiter="\t"):
            if re.match(r"^S2\.x22\.%s\.[A-Za-z_]+\.beta$" % g, r["quantity_id"]):
                out.append("%s = %s (p %s)" % (r["quantity_id"], r["value"], r["p"]))
    return out


def raw_row(k, d, label):
    return ("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
        k, label, g3(fl(d, "kA_503_aware_2nd")), g3(fl(d, "kB_503_aware_2nd")), g3(fl(d, "d_503_aware_2nd")), g3(fl(d, "se_d_503_aware_2nd")),
        g3(fl(d, "p_503_aware_2nd")), g3(fl(d, "MDD_503_aware_2nd")), g3(fl(d, "Q_503_aware_2nd_p")), g3(fl(d, "s_proxy"))))


HDR = ["| Pair | Label | kA | kB | d | SE(d) | p (unadjusted) | MDD (unadjusted) | GLS Q p | s_proxy |", "|---|---|---|---|---|---|---|---|---|---|"]
OUTL += ["## Printed outside the counts and the families", "", "### Already seen (same code; earlier values beside)", ""] + HDR
for k in SEENK:
    OUTL.append(raw_row(k, R[k], "already seen"))
OUTL.append("")
for k in SEENK:
    OUTL.append("- %s earlier: %s" % (k, "; ".join(early_vals(k)) or "none found"))
OUTL += ["", "### Extended MHC", ""] + HDR
for k in cur:
    if R[k].get("extended_mhc") == "TRUE":
        OUTL.append(raw_row(k, R[k], "extended MHC: not interpretable" if R[k].get("estimated") == "TRUE" else st[k]))
OUTL += ["", "### Map instrument outside the fine-mapped signals (A = the highest-ranked signal)", ""] + HDR
for k, d in sorted(ALT.items()):
    OUTL.append(raw_row(k, d, "map instrument outside the fine-mapped signals" if d.get("estimated") == "TRUE" else
                        d.get("status") if d.get("status") == "join failed" else d["status4"] if d["status4"] != "ok" else
                        "not testable (fewer than two retained signals)" if int(d["n_retained"]) < 2 else
                        "not testable (no signal A)" if d["A_exists"] != "TRUE" else "not estimated"))
# near-threshold pairs
OUTL += ["", "### Outcome s_proxy: the screen against the new set", ""]
near = sorted(k for k in SCREEN if 0.08 <= float(SCREEN[k]["s_proxy"]) <= 0.12)
cross = []
for k in sorted(set(SCREEN) & set(cur)):
    a, b = float(SCREEN[k]["s_proxy"]), fl(R[k], "s_proxy")
    if np.isfinite(b) and (a < 0.10) != (b < 0.10):
        cross.append("%s (screen %.4f, new %.4f)" % (k, a, b))
OUTL.append("- Near-threshold pairs in the screen (0.08-0.12): %d" % len(near))
OUTL.append("- Pairs crossing 0.10 between the screen and the new set: %s" % (", ".join(cross) or "none"))
# per-pair table (supplement) and file
COLS = ["pair", "status", "n_candidates", "n_retained", "A_rsid", "B_rsid", "set_final", "s_protein_503", "s_protein_489", "s_outcome_503", "s_outcome_489",
        "s_proxy", "kA", "kB", "seA", "seB", "d", "se_d", "d_lo", "d_hi", "p", "q", "q_BY", "p_holm", "mdd", "mdd_over_kA", "cls", "conclusion",
        "p489", "q489", "cls489", "boot_same", "robust", "coloc503", "coloc489", "coloc", "coloc_boot", "coloc_robust", "coloc_noteval", "gls_p", "gls_q",
        "ivw_p", "ivw_q", "opposite", "reversal", "cls_kAlo", "sentence"]
rows = []
for k in cur:
    d = R[k]; f = FAM.get(k, {})
    row = dict(pair=k, status=st[k], n_candidates=d.get("n_candidates"), n_retained=d.get("n_retained"), A_rsid=d.get("A_rsid", "NA"),
               B_rsid=d.get("B_rsid", "NA"), set_final=d.get("set_final"), s_protein_503=d.get("s_protein_503"), s_protein_489=d.get("s_protein_489"),
               s_outcome_503=d.get("s_outcome_503"), s_outcome_489=d.get("s_outcome_489"), s_proxy=d.get("s_proxy"))
    for c in COLS:
        if c in f:
            row[c] = f[c]
    if f:
        row["sentence"] = per_pair_sentence(k, f)
    rows.append(row)
fmt = lambda v: "NA" if v is None else ("%.10g" % v if isinstance(v, (float, np.floating)) else str(v))
OUTF = os.path.join(OD, "DEBUG_SEEN_RESULTS.tsv" if DEBUG else "ITEM10_RESULTS.tsv")
with io.open(OUTF, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(COLS) + "\n")
    for r in rows:
        fh.write("\t".join(fmt(r.get(c)) for c in COLS) + "\n")
if not DEBUG:
    OUTL += ["", "## Per-pair sentences (supplement)", ""] + ["- " + r["sentence"] for r in rows if r.get("sentence")]
OUTS = os.path.join(OD, "DEBUG_SEEN_SUMMARY.md" if DEBUG else "ITEM10_SUMMARY.md")
io.open(OUTS, "w", encoding="utf-8", newline="\n").write("\n".join(OUTL) + "\n")
log("wrote %s (md5 %s) and %s (md5 %s)" % (os.path.basename(OUTF), md5f(OUTF)[:8], os.path.basename(OUTS), md5f(OUTS)[:8]))
