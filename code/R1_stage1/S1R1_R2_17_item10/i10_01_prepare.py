# -*- coding: utf-8 -*-
"""Item 10 run, step 1 of 4: per-pair SNP sets, harmonised protein and outcome columns, 503/489 dosages, signal index resolution.

Governed by the FROZEN pre-declaration review_R2/P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md (md5 asserted below), sections 2-4 (step 2).
Protein data, the panels and outcome ALLELES/FREQUENCIES are used here. Outcome effect estimates are written to a separate file per
pair (work/<pair>/outcome.tsv) that step 2 reads only after section 4 is finished for that pair.
Resumable: every outcome extract and every pair folder is written atomically and skipped when present.
Usage: python -I -B -X utf8 i10_01_prepare.py [--only=GENE-OUTCOME,...]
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
import csv, gzip, hashlib, io, json, os, re, statistics, subprocess, sys, time

import numpy as np

CKM = _P31R_CKM
V3 = os.path.join(CKM, "V3")
RV = os.path.join(V3, "R2_rewrite", "review_R2")
IT = os.path.join(RV, "item10_feasibility_2026-11-25")
RP0 = os.path.join(RV, "s10_tools", "_from_session_scratchpad_65a36875", "rp0")
OD = os.path.dirname(os.path.abspath(__file__))
WK = os.path.join(OD, "work")
REG = os.path.join(CKM, "weight-loss.omics", "data", "proteome", "pqtl_regional")
PLINK = os.path.join(CKM, r"paper 6\analysis\tools\plink19\plink.exe")
B503 = os.path.join(CKM, r"paper 6\analysis\g1000_eur\g1000_eur")
B489 = os.path.join(CKM, r"lhcmr_eas_refs\1000G_EUR_Phase3_plink\1000G.EUR.QC.%s")
RES = os.path.join(V3, r"R1_stage1\S1R1_R2_00_resources\RESOURCES.json")
FG = (_P31R_EXT + r"/D/data/paper31_v4_raw/ukbfree_outcomes")
# release copy: TR named the local session record that the go-ahead check below read; it is not in the release
FROZEN = os.path.join(RV, "P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md")
FROZEN_MD5 = "d363f7a16738d248b13ba983a3f77623"
os.makedirs(WK, exist_ok=True)
LOG = os.path.join(OD, "run.log")


def md5f(p, full=False):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 22), b""):
            h.update(ch)
    return h.hexdigest() if full else h.hexdigest()[:8]


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + "[01_prepare] " + msg
    print(line, flush=True)
    with io.open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


# ------------------------------------------------------------------ gate: frozen text and the USER go (section 0)
assert md5f(FROZEN, True) == FROZEN_MD5, "frozen pre-declaration md5 differs"
assert io.open(FROZEN + "5", encoding="utf-8").read().split()[0] == FROZEN_MD5
AMEND1 = os.path.join(RV, "P31R_R2_ITEM10_PRESPEC_AMEND1.md")
assert md5f(AMEND1, True) == "8ae0b21edfc541faa61ea8f97e2db6a8" == io.open(AMEND1 + "5", encoding="utf-8").read().split()[0], "AMEND1 md5"
# release copy: here the run read the local session record TR and required the USER's go-ahead, the message
# "Yes, start the run", exactly once among its user messages; it stopped otherwise. run.log records the result
# of that check for every run of this step ("USER go ... found once"). The session record is not in the release,
# so this copy does not run the check, and the log line below says so. The frozen pre-declaration and
# Amendment 1 are still checked above by their md5s. No value this step computes depends on the check.
# The comparison with the feasibility script below is treated the same way.
# (end of the release-copy note on the go-ahead check)
log("gate: frozen md5 %s matches; AMEND1 md5 8ae0b21e matches; USER go-ahead check not run (release copy); this script md5 %s" % (FROZEN_MD5, md5f(os.path.abspath(__file__), True)))
INPUTS = {"pairs81_st16.tsv": (os.path.join(IT, "pairs81_st16.tsv"), "7a744515"),
          "st16_cis_signals.tsv": (os.path.join(IT, "st16_cis_signals.tsv"), "549172d2"),
          "map62_instruments.tsv": (os.path.join(IT, "map62_instruments.tsv"), "b23bc3bb"),
          }  # release copy: the run also pinned item10_outcome_s.py (md5 prefix a9bdb38a), the feasibility script whose outcome and panel definitions this step repeats; it is not in the release
for k, (p, m) in INPUTS.items():
    assert md5f(p) == m, (k, md5f(p), m)
# release copy: here the run asserted that the outcome files and panels of this step are those of the feasibility
# script item10_outcome_s.py (pre-declaration section 2), by finding these definitions word for word in its text:
# the 503 and 489 panel paths (B503, B489), the FinnGen folder (FG), the five FinnGen outcomes (CAD I9_CHD, T2D,
# AF I9_AF, HF I9_HEARTFAIL, NAFLD) and the resources of MEGASTROKE EUR GCST006906, CKDGen 2019 CKD EA and
# CKDGen 2019 eGFR EA. The feasibility script is not in the release. The same definitions are written in this
# file (B503, B489 and FG above, SRC below), so this copy does not run the comparison.
# No value this step computes depends on it.
# The run's pins of the three input tables above are kept.
# (end of the release-copy note on the feasibility script)

tsv = lambda p: list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))
man = {r["phenocode"]: r for r in csv.DictReader(io.open(os.path.join(FG, "R10_manifest.tsv"), encoding="utf-8"), delimiter="\t")}
neff = lambda ca, co: 4.0 * ca * co / (ca + co)
res = json.load(io.open(RES, encoding="utf-8"))
res = res if isinstance(res, list) else res.get("resources", res)
res = {r["id"]: r for r in (res if isinstance(res, list) else res.values()) if isinstance(r, dict) and "id" in r}


def neff_from_res(rid):
    m = re.search(r"cases (\d+) / controls (\d+)", res[rid]["n_info"])
    return neff(int(m.group(1)), int(m.group(2)))


SRC = {}
for oc, code in (("CAD", "I9_CHD"), ("T2D", "T2D"), ("AF", "I9_AF"), ("HF", "I9_HEARTFAIL"), ("NAFLD", "NAFLD")):
    SRC[oc] = dict(path=os.path.join(FG, "finngen_R10_%s.gz" % code), kind="finngen", n=neff(int(man[code]["num_cases"]), int(man[code]["num_controls"])),
                   label="FinnGen R10 " + code, res=None)
SRC["Stroke"] = dict(path=res["OUT_MEGASTROKE_EUR_GCST006906"]["path"], kind="gwascat", n=neff_from_res("OUT_MEGASTROKE_EUR_GCST006906"),
                     label="MEGASTROKE EUR GCST006906", res="OUT_MEGASTROKE_EUR_GCST006906")
SRC["CKD"] = dict(path=res["OUT_CKDGEN2019_CKD_EA"]["path"], kind="ckdgen", n=neff_from_res("OUT_CKDGEN2019_CKD_EA"), label="CKDGen 2019 CKD EA",
                  res="OUT_CKDGEN2019_CKD_EA")
SRC["eGFR"] = dict(path=res["OUT_CKDGEN2019_eGFR_EA"]["path"], kind="ckdgen", n=None, label="CKDGen 2019 eGFR EA", res="OUT_CKDGEN2019_eGFR_EA")

# ------------------------------------------------------------------ inputs (section 2)
PAIRS = tsv(INPUTS["pairs81_st16.tsv"][0])
assert len(PAIRS) == 81
ST = [r for r in tsv(INPUTS["st16_cis_signals.tsv"][0]) if r["cis_trans"] == "cis"]
M62 = {r["gene"]: r for r in tsv(INPUTS["map62_instruments.tsv"][0])}
PH1 = {}
for r in csv.DictReader(io.open(os.path.join(V3, r"V4\source_data\tables_from_rds\phase1_instruments__ukb_cis_instruments.csv"), encoding="utf-8")):
    PH1.setdefault(r["gene"], []).append(r)
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
PAL = {frozenset("AT"), frozenset("CG")}
is_snv = lambda a, b: len(a) == 1 and len(b) == 1 and a in COMP and b in COMP and a != b
is_pal = lambda a, b: frozenset(a + b) in PAL

ONLY = None
for a in sys.argv:
    if a.startswith("--only="):
        ONLY = a.split("=", 1)[1].split(",")


def key(p):
    return "%s-%s" % (p["gene"], p["outcome"])


# ------------------------------------------------------------------ protein files, windows, pre-check (section 2)
PROT, NOFILE, OUTLIERS = {}, [], {}
for g in sorted({p["gene"] for p in PAIRS}):
    m = M62[g]
    c, p38 = m["chrpos"].split(":")
    f = os.path.join(REG, "%s_chr%s_cis.tsv" % (m["oid"], c))
    if not os.path.exists(f):
        NOFILE.append(g)
        continue
    rows = csv.reader(io.open(f, encoding="utf-8"), delimiter="\t")
    h = next(rows)
    assert h == ["ID", "chrom", "pos", "ALLELE0", "ALLELE1", "A1FREQ", "BETA", "SE", "LOG10P"], (g, h)
    a38, b38 = int(m["cis_start"]), int(m["cis_end"])
    allv, inw = {}, []
    lo = hi = None
    for x in rows:
        q = int(x[2])
        lo = q if lo is None or q < lo else lo
        hi = q if hi is None or q > hi else hi
        allv[x[0]] = x
        if a38 <= q <= b38:
            inw.append(x)
    inst = allv.get(m["ukb_variant_id"])
    ok = (inst is not None and int(inst[2]) == int(p38) and abs(abs(float(inst[6])) - abs(float(m["beta"]))) <= 0.005
          and abs(float(inst[7]) / float(m["se"]) - 1) <= 0.05 and (lo <= a38 or a38 == 1) and hi >= b38)
    if not ok:
        raise SystemExit("STOP: protein pre-check failed for %s (section 2)" % g)
    # AMEND1 A2: drop in-window variants whose GRCh37-GRCh38 shift differs from the window's median shift by > 100 kb
    off = sorted(int(x[0].split(":")[1]) - int(x[2]) for x in inw)
    med = off[len(off) // 2]
    out_ = [x[0] for x in inw if abs(int(x[0].split(":")[1]) - int(x[2]) - med) > 100000]
    if out_:
        OUTLIERS[g] = out_
        inw = [x for x in inw if x[0] not in out_]
    p37 = [int(x[0].split(":")[1]) for x in inw]
    assert all(x[0].split(":")[0] == c for x in inw)
    ns = sorted({int(float(r["samplesize"])) for r in PH1.get(g, []) if r["oid"] == m["oid"]})
    assert len(ns) == 1, (g, ns)
    PROT[g] = dict(oid=m["oid"], chr=c, a38=a38, b38=b38, file=f, md5=md5f(f), inw={x[0]: x for x in inw}, span37=(min(p37), max(p37)),
                   inst37=int(m["ukb_variant_id"].split(":")[1]), n=ns[0])
log("protein pre-check passed for %d proteins (regional file present, spans the window, equals map62 at the instrument)" % len(PROT))
assert sorted(OUTLIERS) == ["ACP1", "PCSK9"] and sum(len(v) for v in OUTLIERS.values()) == 4, OUTLIERS
log("AMEND1 A2: liftover outliers excluded from the window: %s" % "; ".join("%s %s" % (g, ",".join(v)) for g, v in sorted(OUTLIERS.items())))


# ------------------------------------------------------------------ candidate signals (section 4 step 1) and ranks (section 1)
def candidates(g):
    P = PROT[g]
    out = []
    for r in ST:
        if r["oid"] != P["oid"]:
            continue
        x = P["inw"].get(r["variant_id"])
        if x is None:
            continue
        b, s = float(r["beta_cond"]), float(r["se_cond"])
        F = (b / s) ** 2
        if F < 10:
            continue
        out.append(dict(variant_id=r["variant_id"], rsid_st16=r["rsid"], beta_cond=b, se_cond=s, mlog10p=float(r["mlog10p_cond"]), F=F,
                        holds=r["holds_pipeline_instrument"] == "True", alt_freq=float(r["alt_freq"]), pos37=int(r["variant_id"].split(":")[1]),
                        pos38=int(x[2])))
    out.sort(key=lambda d: (-d["mlog10p"], -d["F"], d["pos37"]))
    for i, d in enumerate(out, 1):
        d["rank"] = i
    return out


# proteins without a regional file must be exactly those whose pairs all have < 2 candidates in the gate count
assert all(int(p["n_in_window_cond_F_ge_10"]) < 2 for p in PAIRS if p["gene"] in NOFILE)
assert all(p["gene"] in PROT for p in PAIRS if int(p["n_in_window_cond_F_ge_10"]) >= 2)
log("%d proteins have no regional file; every one of their pairs has < 2 in-window candidates in the gate count: %s" % (len(NOFILE), ", ".join(NOFILE)))
CAND = {key(p): candidates(p["gene"]) for p in PAIRS if p["gene"] in PROT}
mism = [k for k in CAND if len(CAND[k]) != int(next(p for p in PAIRS if key(p) == k)["n_in_window_cond_F_ge_10"])]
assert not mism, ("candidate count differs from the gate's n_in_window_cond_F_ge_10", mism)
TWO = [key(p) for p in PAIRS if key(p) in CAND and len(CAND[key(p)]) >= 2]
assert len(TWO) == 59 and len({k.split("-")[0] for k in TWO}) == 49
log("section 4 step 1: candidates (cis, index in window by GRCh38 pos, F_ST16 >= 10) equal the gate's count at all %d pairs with a regional file; "
    ">= 2 candidates: %d pairs, %d proteins" % (len(CAND), len(TWO), len({k.split('-')[0] for k in TWO})))
keys = [k for k in TWO if ONLY is None or k in ONLY]

# ------------------------------------------------------------------ panel bims: every row in each protein's GRCh37 span, with its line number
need = {}
for k in TWO:
    g = k.split("-")[0]
    need.setdefault(PROT[g]["chr"], []).append(PROT[g]["span37"])


def scan_bim(path, chroms):
    rows = {}
    with io.open(path, encoding="utf-8") as fh:
        for i, line in enumerate(fh):
            c, sid, _, pos, a1, a2 = line.split()
            if c not in chroms:
                continue
            pos = int(pos)
            if any(a <= pos <= b for a, b in chroms[c]):
                rows.setdefault(c, []).append((i, sid, pos, a1.upper(), a2.upper()))
    return rows


bim_cache = os.path.join(WK, "bim_spans.json")
if not os.path.exists(bim_cache):
    t0 = time.time()
    BIM = {"503": scan_bim(B503 + ".bim", need), "489": {}}
    for c in need:
        BIM["489"].update(scan_bim((B489 % c) + ".bim", {c: need[c]}))
    json.dump(BIM, io.open(bim_cache + ".part", "w", encoding="utf-8"))
    os.replace(bim_cache + ".part", bim_cache)
    log("bims scanned in %.0f s: 503 %d rows, 489 %d rows in the spans" % (time.time() - t0, sum(len(v) for v in BIM["503"].values()),
                                                                          sum(len(v) for v in BIM["489"].values())))
BIM = json.load(io.open(bim_cache, encoding="utf-8"))
# Rule 6: md5 of every input, once (cached), logged in full
mcache = os.path.join(WK, "input_md5.json")
if not os.path.exists(mcache):
    files = {"frozen_prespec": FROZEN, "RESOURCES.json": RES, "R10_manifest.tsv": os.path.join(FG, "R10_manifest.tsv"),
             "phase1_instruments__ukb_cis_instruments.csv": os.path.join(V3, r"V4\source_data\tables_from_rds\phase1_instruments__ukb_cis_instruments.csv")}
    files.update({k: p for k, (p, _) in INPUTS.items()})
    files.update({"outcome_" + oc: s["path"] for oc, s in SRC.items()})
    files.update({"g1000_eur" + e: B503 + e for e in (".bed", ".bim", ".fam")})
    for c in sorted(need, key=int):
        files.update({("1000G.EUR.QC.%s" % c) + e: (B489 % c) + e for e in (".bed", ".bim", ".fam")})
    files.update({"protein_" + os.path.basename(PROT[g]["file"]): PROT[g]["file"] for g in sorted({k.split("-")[0] for k in TWO})})
    t0 = time.time()
    M = {k: dict(path=p, bytes=os.path.getsize(p), md5=md5f(p, True)) for k, p in files.items()}
    for oc, s in SRC.items():
        if s["res"] and res[s["res"]].get("md5"):
            M["outcome_" + oc]["resources_md5"] = res[s["res"]]["md5"]
            assert res[s["res"]]["md5"] == M["outcome_" + oc]["md5"], oc
    json.dump(M, io.open(mcache + ".part", "w", encoding="utf-8"), indent=1)
    os.replace(mcache + ".part", mcache)
    log("input md5 (%d files, %.0f s): %s" % (len(M), time.time() - t0, "; ".join("%s %s" % (k, v["md5"]) for k, v in M.items())))
NIND = {"503": 503, "489": 489}
for pn, fam in (("503", B503 + ".fam"), ("489", (B489 % "1") + ".fam")):
    assert sum(1 for _ in io.open(fam, encoding="utf-8")) == NIND[pn]
LUT = np.array([2, -9, 1, 0], dtype=np.int8)       # PLINK bed: 00 hom A1, 01 missing, 10 het, 11 hom A2 -> A1 dosage


def read_bed(bed, nind, lines):
    nb = (nind + 3) // 4
    out = np.empty((len(lines), nind), dtype=np.int8)
    with open(bed, "rb") as f:
        assert f.read(3) == b"\x6c\x1b\x01", bed
        for i, ln in enumerate(lines):
            f.seek(3 + ln * nb)
            b = np.frombuffer(f.read(nb), dtype=np.uint8)
            codes = ((b[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).reshape(-1)[:nind]
            out[i] = LUT[codes]
    return out


# ------------------------------------------------------------------ outcome extracts: one streaming pass per file, rows kept BY rsID (section 2)
def ofile(oc):
    return os.path.join(WK, "outcome_%s.tsv" % oc)


need_rs = {}
for k in TWO:
    g, oc = k.split("-", 1)
    c = PROT[g]["chr"]
    a, b = PROT[g]["span37"]
    need_rs.setdefault(oc, set()).update(sid for (_, sid, pos, _, _) in BIM["503"].get(c, []) if a <= pos <= b and sid.startswith("rs"))
for oc in sorted(need_rs):
    if os.path.exists(ofile(oc)):
        continue
    s = SRC[oc]
    t0 = time.time()
    want = need_rs[oc]
    got, nrow, nmulti = {}, 0, 0
    with gzip.open(s["path"], "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").lstrip("#")
        sep = "\t" if "\t" in hdr else " "
        ix = {h: i for i, h in enumerate(hdr.split(sep))}
        if s["kind"] == "finngen":
            cC, cR, cE, cO, cB, cS, cF = ix["chrom"], ix["rsids"], ix["alt"], ix["ref"], ix["beta"], ix["sebeta"], ix["af_alt"]
        elif s["kind"] == "gwascat":
            cC, cR, cE, cO, cB, cS, cF = (ix["hm_chrom"], ix["hm_rsid"], ix["hm_effect_allele"], ix["hm_other_allele"], ix["hm_beta"],
                                          ix["standard_error"], ix["hm_effect_allele_frequency"])
        else:
            cC, cR, cE, cO, cB, cS, cF = ix["Chr"], ix["RSID"], ix["Allele1"], ix["Allele2"], ix["Effect"], ix["StdErr"], ix["Freq1"]
        cN = ix.get("n_total_sum")
        for line in fh:
            nrow += 1
            f = line.rstrip("\n").split(sep)
            ids = f[cR].split(",")
            hit = [x for x in ids if x in want]
            if not hit:
                continue
            if len(ids) > 1:
                nmulti += 1
            for x in hit:
                got.setdefault(x, []).append((f[cC].replace("chr", ""), f[cE].upper(), f[cO].upper(), f[cB], f[cS], f[cF],
                                              f[cN] if cN is not None else "", "1" if len(ids) > 1 else "0"))
    with io.open(ofile(oc) + ".part", "w", encoding="utf-8", newline="\n") as g:
        g.write("rsid\tchr\tea\toa\tbeta\tse\teaf\tn\tmulti_rsid_row\tdup\n")
        for x in sorted(got):
            for r in got[x]:
                g.write("\t".join((x,) + r + (str(len(got[x])),)) + "\n")
    os.replace(ofile(oc) + ".part", ofile(oc))
    log("outcome %s (%s): %d rows read in %.0f s; %d of %d wanted rsIDs found; %d hits on multi-rsID rows" % (
        oc, s["label"], nrow, time.time() - t0, len(got), len(want), nmulti))
OUTX = {}
for oc in need_rs:
    d = {}
    for r in tsv(ofile(oc)):
        d.setdefault(r["rsid"], []).append(r)
    OUTX[oc] = d


def fnum(x):
    try:
        v = float(x)
    except ValueError:
        return None
    return v if v == v and abs(v) != float("inf") else None


def align(ea, oa, a1, a2, allow_comp=True):
    """+1 if effect allele = A1, -1 if = A2; complement only for non-palindromic SNVs; 0 otherwise (as rp0/item10_outcome_s.py)."""
    if not (is_snv(ea, oa) and is_snv(a1, a2)):
        return 0
    if (ea, oa) == (a1, a2):
        return 1
    if (ea, oa) == (a2, a1):
        return -1
    if allow_comp and not is_pal(ea, oa) and not is_pal(a1, a2):
        if (COMP[ea], COMP[oa]) == (a1, a2):
            return 1
        if (COMP[ea], COMP[oa]) == (a2, a1):
            return -1
    return 0


# ------------------------------------------------------------------ per pair: the set (section 3) and the index variants (section 4 step 2)
def prep_pair(k):
    g, oc = k.split("-", 1)
    P, s = PROT[g], SRC[oc]
    c = P["chr"]
    a37, b37 = P["span37"]
    D = os.path.join(WK, k)
    drops = {}
    dr = lambda why, n=1: drops.__setitem__(why, drops.get(why, 0) + n)
    # protein in-window variants keyed by GRCh37 position (biallelic in the protein file = one row at that position)
    ppos = {}
    for vid, x in P["inw"].items():
        ppos.setdefault(int(vid.split(":")[1]), []).append(x)
    bims = {}
    for pn in ("503", "489"):
        bp = {}
        for ln, sid, pos, a1, a2 in BIM[pn].get(c, []):
            if a37 <= pos <= b37:
                bp.setdefault(pos, []).append((ln, sid, a1, a2))
        bims[pn] = bp
    # every 503 row in the span; 503 dosages for all of them (MAF, the join-check denominator, the index variants)
    rows = [(pos, ln, sid, a1, a2, len(lst)) for pos, lst in sorted(bims["503"].items()) for ln, sid, a1, a2 in lst]
    G503 = read_bed(B503 + ".bed", 503, [r[1] for r in rows])
    assert not (G503 == -9).any(), "missing genotypes in the 503 panel"
    f503 = G503.mean(axis=1) / 2.0
    den = 0
    for i, (pos, ln, sid, a1, a2, nat) in enumerate(rows):
        if nat == 1 and is_snv(a1, a2) and not is_pal(a1, a2) and min(f503[i], 1 - f503[i]) >= 0.01:
            den += 1
    at = {}
    for i, r in enumerate(rows):
        at.setdefault(r[0], []).append(i)
    # protein in-window variant -> 503 row with the same GRCh37 position and allele pair (exactly one)
    snps = []          # dicts, one per joined protein variant
    pid = {}           # protein ID -> index in snps
    for vid, x in sorted(P["inw"].items(), key=lambda kv: int(kv[0].split(":")[1])):
        pos = int(vid.split(":")[1])
        assert vid.split(":")[2:4] == [x[3], x[4]], vid               # ID = chr:pos:ALLELE0:ALLELE1
        ref, alt = x[3].upper(), x[4].upper()
        m = [i for i in at.get(pos, []) if {rows[i][3], rows[i][4]} == {ref, alt}]
        if len(m) != 1:
            dr("protein_variant_not_in_503" if not m else "protein_variant_503_ambiguous")
            continue
        i = m[0]
        _, ln, sid, a1, a2, nat = rows[i]
        snv = is_snv(a1, a2)
        sgnP = 1 if alt == a1 else -1                                # ALLELE1 is the effect allele; same strand (GRCh37 forward)
        rec = dict(rsid=sid, pos37=pos, pos38=int(x[2]), a1=a1, a2=a2, snv=snv, pal=snv and is_pal(a1, a2), f503=f503[i],
                   maf503=min(f503[i], 1 - f503[i]), biallelic=(nat == 1 and len(ppos[pos]) == 1), ln503=ln, g503row=i, pid=vid,
                   bP=sgnP * float(x[6]), sP=float(x[7]), eafP=float(x[5]) if sgnP == 1 else 1 - float(x[5]), ln489=-1, f489=float("nan"))
        snps.append(rec)
        pid[vid] = len(snps) - 1
    # 489: same GRCh37 position and allele pair, one row, same rsID
    for r in snps:
        lst = bims["489"].get(r["pos37"], [])
        m = [t for t in lst if {t[2], t[3]} == {r["a1"], r["a2"]}]
        if len(lst) != 1 or len(m) != 1:
            continue
        if m[0][1] != r["rsid"]:
            dr("489_rsid_differs")
            continue
        r["ln489"] = m[0][0]
        r["flip489"] = 1 if m[0][2] == r["a1"] else -1
    i489 = [j for j, r in enumerate(snps) if r["ln489"] >= 0]
    G489 = read_bed((B489 % c) + ".bed", 489, [snps[j]["ln489"] for j in i489])
    assert not (G489 == -9).any(), "missing genotypes in the 489 panel"
    for t, j in enumerate(i489):
        if snps[j]["flip489"] == -1:
            G489[t] = 2 - G489[t]                     # A1 dosage of the 503 A1 allele
        snps[j]["f489"] = G489[t].mean() / 2.0
        snps[j]["g489row"] = t
    # outcome: by rsID and allele pair (alleles, frequency, sample size only; estimates go to a separate file)
    oc_rows = OUTX[oc]
    for r in snps:
        r["o"] = None
        lst = oc_rows.get(r["rsid"], [])
        if not lst:
            r["o_why"] = "outcome_absent"
            continue
        if len(lst) != 1:
            r["o_why"] = "outcome_rsid_duplicated"
            continue
        o = lst[0]
        if o["multi_rsid_row"] == "1":
            r["o_why"] = "outcome_multi_rsid_row"
            continue
        if o["chr"] not in (c, "chr" + c):
            r["o_why"] = "outcome_other_chromosome"
            continue
        b, se = fnum(o["beta"]), fnum(o["se"])
        if b is None or se is None or not se > 0:
            r["o_why"] = "outcome_beta_se_not_numeric"
            continue
        sg = align(o["ea"], o["oa"], r["a1"], r["a2"], allow_comp=True)
        if r["pal"]:
            sg = align(o["ea"], o["oa"], r["a1"], r["a2"], allow_comp=False)   # palindromic: direct allele match only (section 4 step 2)
        if sg == 0:
            r["o_why"] = "outcome_allele_mismatch"
            continue
        ef = fnum(o["eaf"])
        r["o"] = dict(b=sg * b, se=se, n=fnum(o["n"]), eaf=None if ef is None else (ef if sg == 1 else 1 - ef))
    # the set: biallelic non-palindromic SNVs, 503 MAF >= 0.01, in protein (window), both panels and the outcome
    setv = []
    for j, r in enumerate(snps):
        if not r["snv"]:
            dr("not_snv")
        elif not r["biallelic"]:
            dr("not_biallelic_in_protein_or_503")
        elif r["pal"]:
            dr("palindromic")
        elif r["maf503"] < 0.01:
            dr("maf503_lt_0.01")
        elif r["ln489"] < 0:
            dr("absent_or_not_biallelic_in_489")
        elif r["o"] is None:
            dr(r["o_why"])
        else:
            setv.append(j)
    for j in setv:
        snps[j]["in_set"] = True
    jc = len(setv) / den if den else 0.0
    join_ok = jc >= 0.5
    # index variants (section 4 step 2), in rank order: usable directly, else the proxy, else dropped
    cand = CAND[k]
    used = set()
    direct = {}
    for d in cand:
        j = pid.get(d["variant_id"])
        d["index_in_503"] = j is not None
        if j is None:
            d["status"] = "index absent from the 503 panel (no proxy): dropped"
            continue
        r = snps[j]
        # ST16 beta_cond is per alt allele (variant_id chr:pos:ref:alt); align to the 503 A1
        ref, alt = d["variant_id"].split(":")[2:4]
        d["sgn_alt_a1"] = 1 if alt == r["a1"] else -1
        assert {ref, alt} == {r["a1"], r["a2"]}
        if j in setv:
            direct[d["rank"]] = j
            d["status"] = "index in the set"
        elif r["pal"] and r["snv"] and r["biallelic"] and r["ln489"] >= 0 and r["o"] is not None:
            fa = r["f503"]
            okf = (min(fa, 1 - fa) <= 0.30 and r["o"]["eaf"] is not None and abs(r["o"]["eaf"] - fa) <= 0.10 and abs(r["eafP"] - fa) <= 0.10
                   and r["maf503"] >= 0.01)
            d["pal_check"] = "MAF503 %.4f; EAF(A1) protein %.4f, outcome %s, 503 %.4f" % (r["maf503"], r["eafP"],
                                                                                         "none" if r["o"]["eaf"] is None else "%.4f" % r["o"]["eaf"], fa)
            if okf:
                direct[d["rank"]] = j
                d["status"] = "palindromic index kept by the frequency rule"
            else:
                d["status"] = "palindromic index fails the frequency rule: proxy"
        else:
            d["status"] = "index missing from the set (%s): proxy" % ("not an SNV" if not r["snv"] else "not biallelic" if not r["biallelic"]
                                                                       else "palindromic" if r["pal"] else
                                                                       "MAF503 < 0.01" if r["maf503"] < 0.01 else "not in 489" if r["ln489"] < 0
                                                                       else r.get("o_why", "?"))
    used = set(direct.values())
    Gs = G503[[snps[j]["g503row"] for j in setv]].astype(np.float64)
    Gs_c = Gs - Gs.mean(axis=1, keepdims=True)
    Gs_n = np.sqrt((Gs_c ** 2).sum(axis=1))
    for d in cand:
        d["resolved"] = None
        if not d["index_in_503"]:
            continue
        if d["rank"] in direct:
            d["resolved"] = direct[d["rank"]]
            d["r_index"] = 1.0
            continue
        gi = G503[snps[pid[d["variant_id"]]]["g503row"]].astype(np.float64)
        gi_c = gi - gi.mean()
        r_all = (Gs_c @ gi_c) / (Gs_n * np.sqrt((gi_c ** 2).sum()))
        best = None
        for t, j in enumerate(setv):
            if j in used or not (r_all[t] ** 2 >= 0.8):
                continue
            cand_key = (-r_all[t] ** 2, abs(snps[j]["pos37"] - d["pos37"]), snps[j]["pos37"])
            if best is None or cand_key < best[0]:
                best = (cand_key, j, r_all[t])
        if best is None:
            d["status"] += "; no set SNP with 503 r2 >= 0.8: dropped"
            continue
        d["resolved"] = best[1]
        d["r_index"] = float(best[2])
        used.add(best[1])
        d["status"] += "; proxy %s (503 r %.4f)" % (snps[best[1]]["rsid"], best[2])
    # ST16 beta_cond aligned to the resolved variant's A1 (proxy: through the sign of r with the index)
    for d in cand:
        if d["resolved"] is not None:
            d["beta_cond_a1"] = d["beta_cond"] * d["sgn_alt_a1"] * (1 if d["r_index"] > 0 else -1)
            d["alt_freq_vs_protein"] = abs((d["alt_freq"] if d["sgn_alt_a1"] == 1 else 1 - d["alt_freq"]) - snps[pid[d["variant_id"]]]["eafP"])
    # rows written: the set, plus resolved variants outside it (kept palindromic index variants)
    keep = list(setv) + sorted({d["resolved"] for d in cand if d["resolved"] is not None} - set(setv))
    assert all(snps[j]["ln489"] >= 0 and snps[j]["o"] is not None for j in keep) and len({snps[j]["rsid"] for j in keep}) == len(keep)
    os.makedirs(D + ".part", exist_ok=True)
    with io.open(os.path.join(D + ".part", "snps.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("rsid\tpos37\tpos38\ta1\ta2\tin_set\tpalindromic\tf503_a1\tf489_a1\tmaf503\tbP\tsP\teafP_a1\teafY_a1\tnY\n")
        for j in keep:
            r = snps[j]
            f.write("\t".join(str(v) for v in (r["rsid"], r["pos37"], r["pos38"], r["a1"], r["a2"], int(j in setv), int(r["pal"]),
                                               "%.6f" % r["f503"], "%.6f" % r["f489"], "%.6f" % r["maf503"], "%.10g" % r["bP"], "%.10g" % r["sP"],
                                               "%.6f" % r["eafP"], "NA" if r["o"]["eaf"] is None else "%.6f" % r["o"]["eaf"],
                                               "NA" if r["o"]["n"] is None else "%.0f" % r["o"]["n"])) + "\n")
    # dosages in the order of snps.tsv, SNP-major int8 (503 x M, 489 x M), A1 dosage of the 503 A1 allele
    np.ascontiguousarray(G503[[snps[j]["g503row"] for j in keep]]).tofile(os.path.join(D + ".part", "g503.i8"))
    np.ascontiguousarray(G489[[snps[j]["g489row"] for j in keep]]).tofile(os.path.join(D + ".part", "g489.i8"))
    with io.open(os.path.join(D + ".part", "dropped.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("rsid\tpos37\tpos38\ta1\ta2\tmaf503\treason\n")
        for j, r in enumerate(snps):
            if j in setv:
                continue
            why = ("not_snv" if not r["snv"] else "not_biallelic_in_protein_or_503" if not r["biallelic"] else "palindromic" if r["pal"] else
                   "maf503_lt_0.01" if r["maf503"] < 0.01 else "absent_or_not_biallelic_in_489" if r["ln489"] < 0 else r.get("o_why", "?"))
            f.write("%s\t%d\t%d\t%s\t%s\t%.6f\t%s\n" % (r["rsid"], r["pos37"], r["pos38"], r["a1"], r["a2"], r["maf503"], why))
    with io.open(os.path.join(D + ".part", "outcome.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("rsid\tbY\tsY\n")
        for j in keep:
            f.write("%s\t%.10g\t%.10g\n" % (snps[j]["rsid"], snps[j]["o"]["b"], snps[j]["o"]["se"]))
    with io.open(os.path.join(D + ".part", "signals.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("rank\tvariant_id\trsid_st16\tmlog10p_cond\tF_st16\tbeta_cond\tse_cond\tholds_instrument\tpos37\tpos38\tresolved_rsid\tr_index_503\t"
                "beta_cond_a1\talt_freq_vs_protein_eaf\tstatus\n")
        for d in cand:
            rr = snps[d["resolved"]]["rsid"] if d["resolved"] is not None else "NA"
            f.write("\t".join(str(v) for v in (d["rank"], d["variant_id"], d["rsid_st16"], d["mlog10p"], "%.4f" % d["F"], d["beta_cond"], d["se_cond"],
                                               int(d["holds"]), d["pos37"], d["pos38"], rr, "%.6f" % d.get("r_index", float("nan")),
                                               "%.6g" % d.get("beta_cond_a1", float("nan")), "%.4f" % d.get("alt_freq_vs_protein", float("nan")),
                                               d["status"] + ("; " + d["pal_check"] if "pal_check" in d else ""))) + "\n")
    nY = s["n"]
    if nY is None:
        nY = statistics.median([snps[j]["o"]["n"] for j in setv if snps[j]["o"]["n"] is not None])
    meta = dict(pair=k, gene=g, outcome=oc, oid=P["oid"], chr=c, window38=[P["a38"], P["b38"]], span37=[a37, b37], inst37=P["inst37"],
                protein_file=os.path.basename(P["file"]), protein_md5=P["md5"], protein_n=P["n"], outcome_label=s["label"], outcome_n=nY,
                outcome_n_rule="per-SNP median n_total_sum over the set" if s["n"] is None else "N_eff from the manifest/resources (as the screen)",
                outcome_kind=s["kind"], set_size=len(setv), join_den_503=den, join_frac=jc, join_ok=join_ok, rows_written=len(keep),
                drops=drops, n_candidates=len(cand), n_resolved=sum(d["resolved"] is not None for d in cand))
    json.dump(meta, io.open(os.path.join(D + ".part", "meta.json"), "w", encoding="utf-8"), indent=1)
    os.replace(D + ".part", D)
    return meta


done = [k for k in keys if os.path.isdir(os.path.join(WK, k))]
todo = [k for k in keys if k not in done]
log("pairs to prepare: %d (%d already done)" % (len(todo), len(done)))
for i, k in enumerate(todo, 1):
    t0 = time.time()
    m = prep_pair(k)
    log("prepared %d/%d %s: set %d (join %.2f of %d 503 SNVs: %s); candidates %d, resolved %d; drops %s (%.0f s)" % (
        i, len(todo), k, m["set_size"], m["join_frac"], m["join_den_503"], "ok" if m["join_ok"] else "JOIN FAILED", m["n_candidates"],
        m["n_resolved"], ";".join("%s=%d" % kv for kv in sorted(m["drops"].items())), time.time() - t0))
log("DONE")
