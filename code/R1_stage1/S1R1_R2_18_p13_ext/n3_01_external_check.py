"""p13 N3 part 2: the external outcome check for every colocalization-supported AF, HF, stroke, eGFR and CKD pair.
Governed by P31R_R2_P13_N3_AMEND3.md (md5 asserted below; written and checksummed before this script read any resource row).
Method as SM7 / R2_rewrite/posthoc/P31R_posthoc_check.py: the discovery lead variant, no proxies; alignment by allele label (strand complement allowed for
non-palindromic SNVs); palindromes with MAF <= 0.42 AF-checked (|dEAF| > 0.10 flagged), above 0.42 'forward-strand assumption'; Wald ratio with first-order SE;
classes on each resource's own p; heterogeneity z against discovery. Resumable: each resource is streamed once into extract_n3_<RES>.tsv (lead rows only).
Usage: python -I -X utf8 n3_01_external_check.py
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
import csv, gzip, hashlib, io, json, math, os, sys
from statistics import NormalDist

V3 = _P31R_V3
OD = V3 + "/R1_stage1/S1R1_R2_18_p13_ext"
AM = V3 + "/R2_rewrite/review_R2/P31R_R2_P13_N3_AMEND3.md"
AM_MD5 = open(AM + ".md5", encoding="utf-8").read().split()[0]
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(AM) == AM_MD5, "amendment changed after freezing"
ND = NormalDist()
log = io.open(OD + "/n3_run.log", "a", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
say("== n3_01 start; amendment md5", AM_MD5)

# resources are read from the amendment's machine-readable block (between the two RESOURCE-TSV markers)
txt = io.open(AM, encoding="utf-8").read()
blk = txt.split("<!-- RESOURCE-TSV -->")[1].strip().strip("`").strip()
RES = {r["outcome"]: r for r in csv.DictReader(io.StringIO(blk), delimiter="\t")}
for k, r in RES.items():
    if r["path"] != "NONE":
        assert md5(r["path"]) == r["md5"], (k, "resource md5 differs from the amendment")
say("resources", {k: (r["label"], r["path"] != "NONE") for k, r in RES.items()})

TI = V3 + "/v3.2/_engine_root/results/phase4_annotation/table_s_pair_evidence_tiered.csv"
IN = V3 + "/V4/source_data/tables_from_rds/phase1_instruments__ukb_cis_instruments.csv"
MR = V3 + "/V4/source_data/tables_from_rds/phase2_mr_screen__mr_all_results.csv"
for p, m in ((TI, "b7f678ee986e7b57b6afb6b550725195"), (IN, "7170afca7086d63918093b445a8fe6ff"), (MR, "2d54dadda4da121a55bef600d6b00095")):
    assert md5(p) == m, p
pe = [r for r in csv.DictReader(io.open(TI, encoding="utf-8")) if r["outcome"] in RES]
ins = {(r["gene"], r["SNP"]): r for r in csv.DictReader(io.open(IN, encoding="utf-8"))}
mr = {(r["gene"], r["outcome_name"]): r for r in csv.DictReader(io.open(MR, encoding="utf-8")) if r["method"] in ("Wald ratio", "Inverse variance weighted")}
_mrk = [(r["gene"], r["outcome_name"]) for r in csv.DictReader(io.open(MR, encoding="utf-8")) if r["method"] in ("Wald ratio", "Inverse variance weighted")]
assert all(_mrk.count((r["gene"], r["outcome"])) == 1 for r in pe), "a pair has both a Wald ratio and an IVW row; the discovery estimate is ambiguous"
PAIRS = []
for r in pe:
    i = ins[(r["gene"], r["lead_snps"])]; m = mr[(r["gene"], r["outcome"])]
    c38, p38 = i["chrpos"].split(":")
    v37 = i["ukb_variant_id"].split(":")
    PAIRS.append(dict(gene=r["gene"], outcome=r["outcome"], tier=r["evidence_tier"], snp=i["SNP"], ea=i["effect_allele"], oa=i["other_allele"],
                      bx=float(i["beta"]), eaf=float(i["eaf"]), chr=c38, pos38=p38, pos37=v37[1], disc_b=float(m["b"]), disc_se=float(m["se"])))
say("pairs", len(PAIRS), {o: sum(1 for p in PAIRS if p["outcome"] == o) for o in RES})
assert len(PAIRS) == 52

# ---------------------------------------------------------------- one stream per resource; generic column mapping from the amendment
def opener(p):
    return gzip.open(p, "rt", encoding="utf-8", errors="replace") if p.endswith((".gz", ".bgz")) else io.open(p, encoding="utf-8")
def extract(oc):
    r = RES[oc]; out = OD + "/extract_n3_%s.tsv" % oc
    if os.path.exists(out + ".done"):
        return list(csv.DictReader(io.open(out, encoding="utf-8"), delimiter="\t"))
    want_rs = {p["snp"] for p in PAIRS if p["outcome"] == oc}
    poscol = "pos38" if r["build"] == "GRCh38" else "pos37"
    want_pos = {(p["chr"], p[poscol]) for p in PAIRS if p["outcome"] == oc}
    cols = dict(x.split("=") for x in r["cols"].split(","))
    n = 0; rows = []
    with opener(r["path"]) as fh:
        h = fh.readline().rstrip("\n").split(r["sep"] == "space" and None or "\t")
        h = [x.lstrip("#") for x in h]
        ix = {k: h.index(v) for k, v in cols.items()}
        for line in fh:
            n += 1
            f = line.rstrip("\n").split(None if r["sep"] == "space" else "\t")
            ch = f[ix["chr"]].replace("chr", "") if "chr" in ix else None
            ps = f[ix["pos"]] if "pos" in ix else None
            rs = f[ix["rsid"]] if "rsid" in ix else ""
            hit = any(x in want_rs for x in rs.split(",")) if rs else False
            if not hit and ch is not None and (ch, ps) in want_pos: hit = True
            if hit:
                rows.append({k: f[j] for k, j in ix.items()})
    with io.open(out, "w", encoding="utf-8", newline="\n") as fo:
        keys = list(cols.keys()); fo.write("\t".join(keys) + "\n")
        for x in rows: fo.write("\t".join(x.get(k, "") for k in keys) + "\n")
    open(out + ".done", "w").write("streamed %d rows; kept %d; resource md5 %s\n" % (n, len(rows), r["md5"]))
    say(oc, "streamed", n, "kept", len(rows))
    return list(csv.DictReader(io.open(out, encoding="utf-8"), delimiter="\t"))

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
pal = lambda a, b: "".join(sorted([a, b])) in ("AT", "CG")
def sgn(ea, oa, a1, a2, palin):
    if (ea, oa) == (a1, a2): return 1
    if (ea, oa) == (a2, a1): return -1
    if palin: return 0
    c = lambda a: "".join(COMP.get(x, "?") for x in a)
    if (c(ea), c(oa)) == (a1, a2): return 1
    if (c(ea), c(oa)) == (a2, a1): return -1
    return 0
def num(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None

res = []
for oc in RES:
    if RES[oc]["path"] == "NONE":
        for p in [q for q in PAIRS if q["outcome"] == oc]:
            res.append(dict(pair=p["gene"] + "-" + oc, outcome=oc, tier=p["tier"], instrument=p["snp"], cls="no resource (amendment)"))
        continue
    X = extract(oc); r = RES[oc]; poscol = "pos38" if r["build"] == "GRCh38" else "pos37"
    for p in [q for q in PAIRS if q["outcome"] == oc]:
        base = dict(pair=p["gene"] + "-" + oc, outcome=oc, tier=p["tier"], instrument=p["snp"], disc_b=p["disc_b"], disc_se=p["disc_se"])
        palin = pal(p["ea"], p["oa"])
        cand = []
        for x in X:
            rsok = p["snp"] in x.get("rsid", "").split(",")
            posok = x.get("chr", "").replace("chr", "") == p["chr"] and x.get("pos", "") == p[poscol]
            if not (rsok or posok): continue
            if "rsid" in x and x["rsid"] not in ("", ".") and not rsok and r["join"] == "rsid": continue
            if "pos" in x and x.get("pos") and not posok and r["join"] == "position": continue
            s = sgn(x["ea"].upper(), x["oa"].upper(), p["ea"], p["oa"], palin)
            if s != 0: cand.append((s, x))
        if len(cand) != 1:
            res.append({**base, "cls": "not evaluable (%s)" % ("instrument absent" if not cand else "multiple rows")}); continue
        s, x = cand[0]
        b, se, pv = num(x["beta"]), num(x["se"]), num(x["p"])
        if r["ptrans"] == "neglog10" and pv is not None: pv = 10 ** (-pv)
        if r["lowconf"] == "lowconf" and str(x.get("lowconf", "")).lower() == "true":
            res.append({**base, "cls": "not evaluable (low-confidence row)"}); continue
        if b is None or se is None or se <= 0 or pv is None:
            res.append({**base, "cls": "not evaluable (not numeric)"}); continue
        by = s * b * float(r["sign"])
        eafy = None
        if x.get("eaf") not in (None, "", "NA"):
            e = num(x["eaf"]); eafy = e if s == 1 else (1 - e if e is not None else None)
        flag = ""
        if palin:
            maf = min(p["eaf"], 1 - p["eaf"])
            if maf > 0.42: flag = "palindromic, forward-strand assumption"
            elif eafy is None: flag = "palindromic, no resource frequency"
            else: flag = "palindromic, AF DISCORDANT" if abs(eafy - p["eaf"]) > 0.10 else "palindromic, AF concordant"
        w = by / p["bx"]; sw = se / abs(p["bx"]); p_wald = 2 * ND.cdf(-abs(w / sw))
        same = (w > 0) == (p["disc_b"] > 0)
        cls = "agree" if same and pv < 0.05 else ("differ" if (not same) and pv < 0.05 else "inconclusive")
        hz = (w - p["disc_b"]) / math.sqrt(sw ** 2 + p["disc_se"] ** 2)
        res.append({**base, "cls": cls, "same_sign": same, "wald": w, "se": sw, "p": pv, "p_wald": p_wald, "het_p": 2 * ND.cdf(-abs(hz)),
                    "palindrome": flag, "eaf_exp": p["eaf"], "eaf_res": eafy, "row_rsid": x.get("rsid", ""), "row_pos": x.get("pos", "")})

H = ["pair", "outcome", "tier", "instrument", "disc_b", "disc_se", "cls", "same_sign", "wald", "se", "p", "p_wald", "het_p", "palindrome", "eaf_exp", "eaf_res", "row_rsid", "row_pos"]
with io.open(OD + "/N3_PART2_RESULTS.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("\t".join(H) + "\n")
    for r in res: fo.write("\t".join("" if r.get(k) is None else (repr(r[k]) if isinstance(r[k], float) else str(r[k])) for k in H) + "\n")
say("wrote N3_PART2_RESULTS.tsv", len(res), "rows")
