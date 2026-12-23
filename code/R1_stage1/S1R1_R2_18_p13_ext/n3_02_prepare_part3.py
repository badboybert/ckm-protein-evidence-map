"""p13 N3 part 3: build external-outcome work folders (work_n3/<pair>/) for the compared (analysis-set) Table S18 pairs whose outcome is AF, HF, stroke,
eGFR or CKD. Governed by P31R_R2_P13_N3_AMEND3.md (md5 asserted; frozen before any resource row was read) and, unchanged, Amendment 2's rules.
As p13_01_prepare_ext.py: reuses the discovery work/<pair>/ rows, dosages and signals unchanged; replaces only outcome.tsv (bY, sY) and the outcome N.
Join by chromosome, position (the resource's build) and allele pair; alignment to a1 as the discovery rules (strand complement for non-palindromic SNVs;
palindromes by direct allele only); exactly one row per variant. Absent set rows leave the s/coloc set (in_set 0). Amendment section 3: a resource
whose extracted rows print Beta or SE to fewer than three significant figures also gets the N1 sensitivity tree, work_n3pz/<pair>/, with z recovered
from the printed p (SE = |Beta| / z, as p13_01_prepare_ext.py; published values kept where p cannot be used), and the departure is stated.
(The first run stopped at an assertion here on AF, before any work folder was written; 2026-12-22, the amendment's own fallback replaced the stop.)
Resumable: per-resource extracts cached as extract_n3p3_<OUT>.tsv.
"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, gzip, hashlib, io, json, math, os, shutil
from statistics import NormalDist

V3 = _P31R_V3
OD = V3 + "/R1_stage1/S1R1_R2_18_p13_ext"
WK = V3 + "/R1_stage1/S1R1_R2_17_item10/work"
AM = V3 + "/R2_rewrite/review_R2/P31R_R2_P13_N3_AMEND3.md"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(AM) == open(AM + ".md5", encoding="utf-8").read().split()[0]
txt = io.open(AM, encoding="utf-8").read()
RES = {r["outcome"]: r for r in csv.DictReader(io.StringIO(txt.split("<!-- RESOURCE-TSV -->")[1].strip().strip("`").strip()), delimiter="\t")}
P3 = [x.strip() for x in txt.split("<!-- PART3-PAIRS -->")[1].strip().strip("`").split()]
log = io.open(OD + "/n3_run.log", "a", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
rd = lambda p: list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))
say("== n3_02 start; part 3 pairs", len(P3))

P = {}
for k in P3:
    oc = k.split("-")[-1]
    if RES[oc]["path"] == "NONE": continue
    D = os.path.join(WK, k)
    meta = json.load(open(D + "/meta.json", encoding="utf-8"))
    rm = {r["field"]: r["value"].strip() for r in rd(D + "/res_main.tsv")}
    assert rm["estimated"] == "TRUE", k
    P[k] = dict(D=D, meta=meta, sn=rd(D + "/snps.tsv"), ret=rm["retained_rsids"].split(","), oc=oc, chr=meta["chr"])

def opener(p):
    return gzip.open(p, "rt", encoding="utf-8", errors="replace") if p.endswith((".gz", ".bgz")) else io.open(p, encoding="utf-8")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def align(ea, nea, a1, a2, palin):
    if (ea, nea) == (a1, a2): return 1
    if (ea, nea) == (a2, a1): return -1
    if palin: return 0
    c = lambda a: "".join(COMP.get(x, "?") for x in a)
    if (c(ea), c(nea)) == (a1, a2): return 1
    if (c(ea), c(nea)) == (a2, a1): return -1
    return 0
def num(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None

summary = []
for oc in sorted({p["oc"] for p in P.values()}):
    r = RES[oc]; cols = dict(x.split("=") for x in r["cols"].split(","))
    pc = "pos38" if r["build"] == "GRCh38" else "pos37"
    want = {}
    for k, p in P.items():
        if p["oc"] == oc:
            for s in p["sn"]: want.setdefault((p["chr"], s[pc]), []).append(k)
    XF = OD + "/extract_n3p3_%s.tsv" % oc
    if not os.path.exists(XF + ".done"):
        n = 0; kept = 0
        with opener(r["path"]) as fh, io.open(XF + ".part", "w", encoding="utf-8", newline="\n") as fo:
            h = [x.lstrip("#") for x in fh.readline().rstrip("\n").split(None if r["sep"] == "space" else "\t")]
            ix = {k: h.index(v) for k, v in cols.items()}
            fo.write("\t".join(ix) + "\n")
            for line in fh:
                n += 1
                f = line.rstrip("\n").split(None if r["sep"] == "space" else "\t")
                key = (f[ix["chr"]].replace("chr", ""), f[ix["pos"]])
                if key in want:
                    fo.write("\t".join(f[j] for j in ix.values()) + "\n"); kept += 1
        os.replace(XF + ".part", XF); open(XF + ".done", "w").write("streamed %d kept %d\n" % (n, kept))
        say(oc, "streamed", n, "kept", kept)
    X = {}
    for x in rd(XF): X.setdefault((x["chr"].replace("chr", ""), x["pos"]), []).append(x)
    def sigfig(v):   # significant digits as printed (mantissa only; leading zeros and the sign do not count)
        m = v.strip().lower().lstrip("+-").split("e")[0].replace(".", "").lstrip("0")
        return len(m)
    xs = [x for v in X.values() for x in v if num(x["beta"]) not in (None, 0.0)]
    mb = min(sigfig(x["beta"]) for x in xs); ms = min(sigfig(x["se"]) for x in xs if num(x["se"]))
    say(oc, "precision: fewest significant figures printed, beta", mb, "se", ms, "over", len(xs), "extracted rows")
    lowp = not (mb >= 3 and ms >= 3)
    if lowp: say(oc, "DEPARTURE (amendment section 3): fewer than three significant figures; the p-recovered sensitivity tree work_n3pz is added")
    for k, p in P.items():
        if p["oc"] != oc: continue
        out, outpz, why = [], [], {}
        for s in p["sn"]:
            palin = s["palindromic"] == "1"
            c = [x for x in X.get((p["chr"], s[pc]), []) if align(x["ea"].upper(), x["oa"].upper(), s["a1"], s["a2"], palin) != 0]
            if len(c) != 1:
                why[s["rsid"]] = "absent" if not c else "multiple"; out.append((s["rsid"], None, None)); continue
            x = c[0]; sg = align(x["ea"].upper(), x["oa"].upper(), s["a1"], s["a2"], palin)
            b, se, pv = num(x["beta"]), num(x["se"]), num(x["p"])
            if r["lowconf"] == "lowconf" and str(x.get("lowconf", "")).lower() == "true": b = None
            if b is None or se is None or se <= 0:
                why[s["rsid"]] = "not numeric"; out.append((s["rsid"], None, None)); continue
            bb = sg * b * float(r["sign"]); out.append((s["rsid"], bb, se))
            if pv is not None and 0 < pv < 1 and bb != 0: outpz.append((s["rsid"], bb, abs(bb) / NormalDist().inv_cdf(1 - pv / 2)))
            else: outpz.append((s["rsid"], bb, se))
        miss_ret = [x for x in p["ret"] if x in why]
        nset = sum(1 for s in p["sn"] if s["in_set"] == "1"); nmiss = sum(1 for s in p["sn"] if s["in_set"] == "1" and s["rsid"] in why)
        summary.append(dict(pair=k, rows=len(p["sn"]), set=nset, set_absent_ext=nmiss, retained=",".join(p["ret"]), retained_absent_ext=",".join(miss_ret) or "none",
                            usable_join=not miss_ret))
        say(k, "set", nset, "absent externally", nmiss, "retained missing", miss_ret or "none")
        for tree, rows in (("work_n3", out), ("work_n3pz", None)):
          if tree == "work_n3pz":
            if not lowp: continue
            rows = [(rs, None, None) if rs in why else next(t for t in outpz if t[0] == rs) for rs, _, _ in out]
          D = os.path.join(OD, tree, k)
          if os.path.exists(os.path.join(D, "meta.json")): continue
          os.makedirs(D + ".part", exist_ok=True)
          for f in ("g503.i8", "g489.i8", "signals.tsv"): shutil.copy2(os.path.join(p["D"], f), os.path.join(D + ".part", f))
          with io.open(os.path.join(D + ".part", "snps.tsv"), "w", encoding="utf-8", newline="\n") as fo:
              hh = list(p["sn"][0].keys()); fo.write("\t".join(hh) + "\n")
              for s in p["sn"]:
                  ss = dict(s)
                  if s["rsid"] in why: ss["in_set"] = "0"
                  fo.write("\t".join(ss[c] for c in hh) + "\n")
          with io.open(os.path.join(D + ".part", "outcome.tsv"), "w", encoding="utf-8", newline="\n") as fo:
              fo.write("rsid\tbY\tsY\n")
              for rs, b, se in rows: fo.write("%s\t%s\t%s\n" % (rs, "NA" if b is None else repr(b), "NA" if se is None else repr(se)))
          m = dict(p["meta"]); m["outcome_n"] = float(r["n_for_s"]); m["outcome_label"] = r["label"] + (" (z from p)" if tree == "work_n3pz" else "")
          m["join_ok"] = not miss_ret; m["ext_absent"] = len(why); m["ext_set_absent"] = nmiss
          json.dump(m, open(os.path.join(D + ".part", "meta.json"), "w", encoding="utf-8"), indent=1)
          os.replace(D + ".part", D)
with io.open(OD + "/n3_join_summary.tsv", "w", encoding="utf-8", newline="\n") as fo:
    h = list(summary[0].keys()); fo.write("\t".join(h) + "\n")
    for s in summary: fo.write("\t".join(str(s[c]) for c in h) + "\n")
say("n3_02 done")
