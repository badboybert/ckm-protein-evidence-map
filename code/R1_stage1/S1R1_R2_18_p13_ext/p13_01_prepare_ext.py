"""p13 step 1, N1: build external-outcome work folders for the 12 compared T2D/CAD pairs.
Governed by P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md (md5 332fe0993f735fda8e7255758b60989c, asserted).
Reuses the discovery work/<pair>/ rows, dosages and signals unchanged; replaces only outcome.tsv (bY, sY) and the outcome N.
Writes work_ext/<pair>/ (published Beta/SE, primary) and work_extpz/<pair>/ (z recovered from p, sensitivity).
Resumable: the two stream extracts are cached as extract_*.tsv and reused when present.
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
import csv, gzip, hashlib, io, json, math, os, shutil, sys
from statistics import NormalDist

V3 = _P31R_V3
OD = V3 + "/R1_stage1/S1R1_R2_18_p13_ext"
WK = V3 + "/R1_stage1/S1R1_R2_17_item10/work"
AM = V3 + "/R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(AM) == "332fe0993f735fda8e7255758b60989c"
DIA = (_P31R_EXT + "/D/data/EUR_new_outcome/Mahajan_T2D/Mahajan.NatGenet2018b.T2D-noUKBB.European.txt")
CAD = (_P31R_EXT + "/D/data/EUR_new_outcome/ieu-a-7.vcf.gz")
NEFF = {"T2D": 193440.0, "CAD": 162973.0}
LABEL = {"T2D": "DIAMANTE 2018 EUR noUKB", "CAD": "CARDIoGRAMplusC4D ieu-a-7"}
PAIRS = ["PAM-T2D", "MINDY1-T2D", "MSRA-T2D", "LY96-T2D", "SLC16A1-CAD", "PCSK9-CAD", "FN1-CAD",
         "RTBDN-T2D", "PRSS27-T2D", "GRP-T2D", "IL17RB-T2D", "NUMB-T2D"]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
log = open(OD + "/run.log", "a", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()

def rd(p):
    return list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))

# discovery inputs, and the discovery retained signals (res_main.tsv)
P = {}
for k in PAIRS:
    D = os.path.join(WK, k)
    meta = json.load(open(D + "/meta.json", encoding="utf-8"))
    res = {r["field"]: r["value"] for r in rd(D + "/res_main.tsv")}
    assert res["estimated"] == "TRUE", k
    P[k] = dict(D=D, meta=meta, sn=rd(D + "/snps.tsv"), ret=res["retained_rsids"].split(","), oc=k.split("-")[1], chr=meta["chr"])
    say(k, "rows", len(P[k]["sn"]), "retained", res["retained_rsids"])

# stream-cut DIAMANTE by (chr, pos37)
want = {}
for k, p in P.items():
    if p["oc"] == "T2D":
        for r in p["sn"]: want.setdefault((p["chr"], r["pos37"]), []).append(k)
XD = OD + "/extract_DIAMANTE.tsv"
if not os.path.exists(XD):
    n = 0
    with open(DIA, encoding="utf-8") as fh, open(XD + ".part", "w", encoding="utf-8", newline="\n") as fo:
        h = fh.readline().rstrip("\n").split("\t"); assert h == ["SNP", "Chr", "Pos", "EA", "NEA", "EAF", "Beta", "SE", "Pvalue"], h
        fo.write("\t".join(h) + "\n")
        for line in fh:
            n += 1
            f = line.rstrip("\n").split("\t")
            if (f[1], f[2]) in want: fo.write("\t".join(f) + "\n")
    assert n == 21508698 - 1 or n == 21508698, n
    os.replace(XD + ".part", XD); say("DIAMANTE streamed rows", n)
# stream-cut ieu-a-7 by rsID (position checked later)
wantr = {}
for k, p in P.items():
    if p["oc"] == "CAD":
        for r in p["sn"]: wantr.setdefault(r["rsid"], []).append(k)
XC = OD + "/extract_CAD.tsv"
if not os.path.exists(XC):
    n = 0
    with gzip.open(CAD, "rt", encoding="utf-8") as fh, open(XC + ".part", "w", encoding="utf-8", newline="\n") as fo:
        fo.write("chr\tpos\trsid\tREF\tALT\tES\tSE\tLP\tAF\n")
        for line in fh:
            if line.startswith("#"): continue
            n += 1
            f = line.rstrip("\n").split("\t")
            if f[2] in wantr:
                v = dict(zip(f[8].split(":"), f[9].split(":")))
                fo.write("\t".join([f[0], f[1], f[2], f[3], f[4], v.get("ES", ""), v.get("SE", ""), v.get("LP", ""), v.get("AF", "")]) + "\n")
    assert n == 8479693, n
    os.replace(XC + ".part", XC); say("ieu-a-7 streamed records", n)

dia = {}
for r in rd(XD): dia.setdefault((r["Chr"], r["Pos"]), []).append(r)
cad = {}
for r in rd(XC): cad.setdefault(r["rsid"], []).append(r)

def num(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except ValueError:
        return None

def align(ea, nea, a1, a2, pal):
    if (ea, nea) == (a1, a2): return 1
    if (ea, nea) == (a2, a1): return -1
    if pal: return 0
    c = lambda a: "".join(COMP.get(x, "?") for x in a)
    if (c(ea), c(nea)) == (a1, a2): return 1
    if (c(ea), c(nea)) == (a2, a1): return -1
    return 0

summary = []
for k, p in P.items():
    out = {"pub": [], "pz": []}; why = {}
    for r in p["sn"]:
        pal = r["palindromic"] == "1"
        if p["oc"] == "T2D":
            c = dia.get((p["chr"], r["pos37"]), [])
            c = [x for x in c if align(x["EA"].upper(), x["NEA"].upper(), r["a1"], r["a2"], pal) != 0]
            if len(c) != 1: why[r["rsid"]] = "absent" if not c else "multiple"; b = s = pz = None
            else:
                x = c[0]; sg = align(x["EA"].upper(), x["NEA"].upper(), r["a1"], r["a2"], pal)
                b, s, pv = num(x["Beta"]), num(x["SE"]), num(x["Pvalue"])
                if b is None or s is None or s <= 0: why[r["rsid"]] = "not numeric"; b = s = pz = None
                else:
                    b = sg * b
                    pz = None
                    if pv is not None and 0 < pv < 1 and b != 0:
                        z = NormalDist().inv_cdf(1 - pv / 2); pz = (b, abs(b) / z)
        else:
            c = [x for x in cad.get(r["rsid"], []) if x["chr"] == p["chr"] and x["pos"] == r["pos37"]]
            c = [x for x in c if align(x["ALT"].upper(), x["REF"].upper(), r["a1"], r["a2"], pal) != 0]
            if len(c) != 1: why[r["rsid"]] = "absent" if not c else "multiple"; b = s = pz = None
            else:
                x = c[0]; sg = align(x["ALT"].upper(), x["REF"].upper(), r["a1"], r["a2"], pal)
                b, s = num(x["ES"]), num(x["SE"])
                if b is None or s is None or s <= 0: why[r["rsid"]] = "not numeric"; b = s = pz = None
                else: b = sg * b; pz = (b, s)
        out["pub"].append((r["rsid"], b, s)); out["pz"].append((r["rsid"], pz[0] if pz else b, pz[1] if pz else s))
    miss_ret = [x for x in p["ret"] if x in why]
    nset = sum(1 for r in p["sn"] if r["in_set"] == "1"); nset_miss = sum(1 for r in p["sn"] if r["in_set"] == "1" and r["rsid"] in why)
    summary.append(dict(pair=k, rows=len(p["sn"]), set=nset, set_absent_ext=nset_miss, retained=",".join(p["ret"]),
                        retained_absent_ext=",".join(miss_ret) or "none", usable_join=not miss_ret))
    say(k, "set", nset, "absent externally", nset_miss, "retained missing", miss_ret or "none")
    for tree, key in (("work_ext", "pub"), ("work_extpz", "pz")):
        D = os.path.join(OD, tree, k)
        if os.path.exists(os.path.join(D, "meta.json")): continue
        os.makedirs(D + ".part", exist_ok=True)
        for f in ("g503.i8", "g489.i8", "signals.tsv"): shutil.copy2(os.path.join(p["D"], f), os.path.join(D + ".part", f))
        with io.open(os.path.join(D + ".part", "snps.tsv"), "w", encoding="utf-8", newline="\n") as fo:
            h = list(p["sn"][0].keys()); fo.write("\t".join(h) + "\n")
            for r in p["sn"]:
                rr = dict(r)
                if r["rsid"] in why: rr["in_set"] = "0"
                fo.write("\t".join(rr[c] for c in h) + "\n")
        with io.open(os.path.join(D + ".part", "outcome.tsv"), "w", encoding="utf-8", newline="\n") as fo:
            fo.write("rsid\tbY\tsY\n")
            for rs, b, s in out[key]: fo.write("%s\t%s\t%s\n" % (rs, "NA" if b is None else repr(b), "NA" if s is None else repr(s)))
        m = dict(p["meta"]); m["outcome_n"] = NEFF[p["oc"]]; m["outcome_label"] = LABEL[p["oc"]] + (" (z from p)" if key == "pz" else "")
        m["join_ok"] = not miss_ret; m["ext_absent"] = len(why); m["ext_set_absent"] = nset_miss
        json.dump(m, open(os.path.join(D + ".part", "meta.json"), "w", encoding="utf-8"), indent=1)
        os.replace(D + ".part", D)
with io.open(OD + "/join_summary.tsv", "w", encoding="utf-8", newline="\n") as fo:
    h = list(summary[0].keys()); fo.write("\t".join(h) + "\n")
    for s in summary: fo.write("\t".join(str(s[c]) for c in h) + "\n")
say("done")
