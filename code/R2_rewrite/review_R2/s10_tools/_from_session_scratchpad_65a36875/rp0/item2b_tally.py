# -*- coding: utf-8 -*-
"""Item 2b: the per-pair x per-source tally of the 81 protein-outcome pairs, and the item 3 East Asian check, by the rules in
item2_tally_2026-11-26/READING_RULES.md (md5 asserted). Read-only on the sources (zips read in memory, never extracted).
Writes item2_tally_2026-11-26/tally/. Usage: python -I -B -X utf8 <this> [--mutate NAME]"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..", "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, os, re, sys, zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict, Counter
import openpyxl

RV = (_P31R_V3 + r"\R2_rewrite\review_R2")
R2 = os.path.dirname(RV)
TD = os.path.join(RV, "item2_tally_2026-11-26")
OUT = os.path.join(TD, "tally")
D = os.path.join(RV, "item2_supp_downloads_2026-11-25")
LK = os.path.join(RV, "item2_supp_lookup_2026-11-25")
TI = os.path.normpath(os.path.join(R2, "..", "v3.2", "_engine_root", "results", "phase4_annotation", "table_s_pair_evidence_tiered.csv"))
PIN = {
    os.path.join(TD, "READING_RULES.md"): "a369ac14feca76348cb7b4e6e92c58c8",
    os.path.join(TD, "ALIASES.tsv"): "659ddc01c27219e790ea9bd091b7c11e",
    os.path.join(TD, "OT_GENETIC.tsv"): "2dee4ea5f2a3c0859363a1f00a320dbb",
    TI: "b7f678ee986e7b57b6afb6b550725195",
    os.path.join(R2, "data", "P31R_eas_census_results.tsv"): "9a62d288ee4919cc6434eaaa1c62a7bc",
    os.path.join(R2, "data", "P31R_eas_census_ckbfree.tsv"): "2ae5f2f93d94467881c417fd716e174a",
    os.path.join(RV, "P31R_R2_ITEM2_SOURCES_2a_v2.md"): "80bc20c3ffb265daecdedb39ad765f88",
    os.path.join(RV, "P31R_R2_ITEM2_SOURCES_2a_v2_ADDENDUM.md"): "a00187aeb638f6964faf6578723f9a37",
    os.path.join(TD, "READING_RULES_AMEND1.md"): "acc90860e6e61341fc3730c4e16d6c04",
    os.path.join(TD, "READING_RULES_AMEND2.md"): "ba545a30d867c38b0fb27a71fc2647a0",
    os.path.join(TD, "READING_RULES_AMEND3.md"): "cd2c6ff9bfc11321a74b9b7df7bdb748",
    os.path.join(TD, "READING_RULES_AMEND4.md"): "b195e1049c1faf326219435b477433ba",
    os.path.join(RV, "P31R_R2_ITEM2_SOURCES_2a_v2_ADDENDUM2.md"): "11cf8b4e0c937bfc6391bdd1600cff0f",
    os.path.join(TD, "READING_RULES_AMEND5.md"): "4a88fc51e598cefbdccaf378db5a0531",
    os.path.join(TD, "READING_RULES_AMEND6.md"): "6de448fadafd2c4d9fadbb5b6dd0c882",
}
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
if MUT:
    OUT = os.path.join(TD, "tally_mutation_" + MUT)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


for p, m in PIN.items():
    assert md5(p) == m, ("pinned input changed", p, md5(p), m)
os.makedirs(OUT, exist_ok=True)
READ = []  # (source, path, member, md5 of the container file)
GROUPS = ["CAD", "T2D", "AF", "HF", "Stroke", "CKD", "eGFR", "NAFLD"]

# ---------------------------------------------------------------- pairs and protein terms
PAIRS = []
for r in csv.DictReader(io.open(TI, encoding="utf-8")):
    PAIRS.append(dict(gene=r["gene"], group=r["outcome"], tier=r["evidence_tier"], beta=float(r["mr_beta"]), lead=r["lead_snps"].strip()))
assert len(PAIRS) == 81 and all(p["group"] in GROUPS for p in PAIRS)
if MUT == "pair_sign":   # flips one pair's sign: the direction comparison must change for that pair
    PAIRS[0]["beta"] = -PAIRS[0]["beta"]
G62 = sorted({p["gene"] for p in PAIRS})
assert len(G62) == 62
IDX = defaultdict(set)   # TOKEN -> {(gene, kind)}
ENS = {}
for r in csv.DictReader(io.open(os.path.join(TD, "ALIASES.tsv"), encoding="utf-8"), delimiter="\t"):
    g = r["gene"]
    assert g in G62
    IDX[g.upper()].add((g, "symbol"))
    ENS[g] = r["ensembl_gene_id"]
    if r["ensembl_gene_id"]:
        IDX[r["ensembl_gene_id"].upper()].add((g, "ensembl"))
    for u in filter(None, r["uniprot_ids"].split(";")):
        IDX[u.upper()].add((g, "uniprot"))
    for t in filter(None, r["prev_symbols"].split(";")):
        IDX[t.upper()].add((g, "prev"))
    for t in filter(None, r["alias_symbols"].split(";")):
        IDX[t.upper()].add((g, "alias"))
assert set(ENS) == set(G62)
RANK = {"ensembl": 0, "uniprot": 1, "symbol": 2, "prev": 3, "alias": 4}
SPLIT = re.compile(r"[\s;,|/_.()\[\]+:]+")
REVIEW = []   # rows needing a decision by eye
DEC = {}
DECF = os.path.join(TD, "REVIEW_DECISIONS.tsv")
if os.path.exists(DECF):
    for r in csv.DictReader(io.open(DECF, encoding="utf-8"), delimiter="\t"):
        DEC[(r["source"], r["cell"], r["gene"])] = r["decision"]


def tokens(cell):
    out = []
    for t in SPLIT.split(cell.upper()):
        if t:
            out.append(t)
            m = re.fullmatch(r"([A-Z0-9]{6,10})-\d+", t)   # UniProt isoform suffix
            if m:
                out.append(m.group(1))
    return out


def match(src, cells, always_review=False, extra_tokens=()):
    """cells: candidate protein cells in order of preference. Returns {gene: kind} counted automatically; review cases are logged."""
    hits = {}
    for c in cells:
        for t in list(tokens(c or "")) + list(extra_tokens):
            cand = IDX.get(t, ())
            if not cand:
                continue
            best = min(RANK[k] for _, k in cand)   # a token that is one gene's symbol and another's alias means the symbol
            for g, k in cand:
                if RANK[k] == best and (g not in hits or RANK[k] < RANK[hits[g][0]]):
                    hits[g] = (k, t)
    if not hits:
        return {}
    cell = " || ".join(c for c in cells if c)
    auto = {}
    for g, (k, t) in hits.items():
        weak = always_review or k == "alias" or (k == "prev" and len(t) <= 3) or len(hits) > 1
        if weak:
            d = DEC.get((str(src), cell, g))
            if d is None:
                REVIEW.append((src, cell, g, k, t))
            elif d == "accept":
                auto[g] = k + "+review"
        else:
            auto[g] = k
    return auto


NA_TOK = {"NA", "N/A", "NAN", "-", "\u2013", ""}
NA_SKIP = []


def num(x, what, strict=False):
    if (x or "").strip().upper() in NA_TOK and not strict:   # READING_RULES_AMEND1: no result in this row
        return None
    s = (x or "").strip().replace("\u2212", "-").replace("\u2013", "-")
    s = re.sub(r"^([-+]?[0-9.]+)\s*[x×]\s*10\s*([-+]?\d+)$", r"\1E\2", s)
    try:
        return float(s)
    except ValueError:
        raise ValueError("non-numeric %s: %r" % (what, x))


def zread(path, member):
    z = zipfile.ZipFile(path)
    names = [n for n in z.namelist() if n == member or n.endswith("/" + member) or n.endswith(member)]
    assert len(names) == 1, (path, member, names[:4])
    READ.append((os.path.relpath(path, RV), names[0], md5(path)))
    return z.read(names[0])


def fread(path):
    READ.append((os.path.relpath(path, RV), "", md5(path)))
    return open(path, "rb").read()


def sheet(data, sh, key, header_offset=0):
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    ws = wb[sh] if sh in wb.sheetnames else wb.worksheets[int(sh)]
    R = [[("" if v is None else re.sub(r"\s+", " ", str(v)).strip()) for v in r] for r in ws.iter_rows(values_only=True)]
    wb.close()
    h = next(i for i, r in enumerate(R) if key in r)
    H = R[h]
    rows = [r + [""] * (len(H) - len(r)) for r in R[h + 1 + header_offset:]]
    assert rows, ("BLIND: no rows", sh, key)
    return H, rows


def col(H, name):
    assert name in H, ("missing column", name, H[:30])
    return H.index(name)


RECS = defaultdict(list)   # (gene, group, source) -> [record]
MODE = defaultdict(dict)   # source -> group -> "full" | "sig_only" | "listed_tested"
NOTE = {}


def lt(v, t):
    return None if v is None else v < t


def gt(v, t):
    return None if v is None else v > t


def both(*xs):
    return None if any(x is None for x in xs) else all(xs)


def add(src, gene, group, sig, est, p, thr, platform, loc, label, kind, rsid="", eas=False, extra="", pending=False, flip=True, dir_override=None):
    assert group in GROUPS
    if sig is None and not pending:
        NA_SKIP.append((src, gene, group, loc, label, p))
        return
    d = None if est is None else (1 if est > 0 else -1 if est < 0 else 0)
    if d is not None and group == "eGFR" and flip:
        d = -d   # raw eGFR -> risk-aligned (not source 24 Table S7: READING_RULES_AMEND4)
    if dir_override is not None:   # READING_RULES_AMEND5: a direction stated in an abstract
        d = dir_override
    RECS[(gene, group, src)].append(dict(sig=sig, est=est, p=p, thr=thr, dir=d, platform=platform, loc=loc, label=label, kind=kind,
                                         rsid=rsid, eas=eas, extra=extra))


def sig_lt(v, t):
    return v < t


# ---------------------------------------------------------------- S1 Zheng 2020
def s1():
    z = os.path.join(D, "src01", "europepmc_supplementaryFiles_PMC7610464.zip")
    data = zread(z, "EMS118445-supplement-Supplementary_Tables.xlsx")
    G = {"7": "CAD", "23": "T2D", "UKB-a:536": "AF", "1108": "Stroke", "1102": "CKD", "1105": "eGFR", "1106": "eGFR"}
    H, rows = sheet(data, "TableS6.outcomes-list", "Phenotype_name")
    names = {re.sub(r"\.0$", "", r[col(H, "MR-Base-id")]): r[col(H, "Phenotype_name")] for r in rows}
    for k in G:
        assert k in names, k
    NOTE[1] = "groups: " + "; ".join("%s %s -> %s" % (k, names[k], v) for k, v in G.items())
    exp2ens = {}
    for sh in ("TableS1.Instruments", "TableS3.Instruments-tier2"):
        H, rows = sheet(data, sh, "Exposure")
        for r in rows:
            if r[col(H, "Exposure")] and r[col(H, "ENSEMBL")]:
                exp2ens.setdefault(r[col(H, "Exposure")], r[col(H, "ENSEMBL")])
    for sh in ("TableS7.cis-only-coloc", "TableS8.cis-only-NO-coloc", "TableS11.cis+trans-top", "TableS12.trans-only-top",
               "TableS13-trans-no-coloc", "TableS16.tier2-no-hetero", "TableS17.tier2-no-coloc-top", "TableS9.multi-cis-top"):
        H, rows = sheet(data, sh, "Exposure")
        multi = sh.startswith("TableS9")
        io_ = col(H, "Outcome_id" if multi else "ID_outcome")
        ip, ib = (col(H, "Multi_cis_P"), col(H, "Multi_cis_beta")) if multi else (col(H, "P_value"), col(H, "Beta"))
        ie = H.index("ENSEMBL") if "ENSEMBL" in H else None
        isnp = H.index("SNP") if "SNP" in H else None
        ist = H.index("Study") if "Study" in H else (H.index("Primary_study") if "Primary_study" in H else None)
        n = 0
        anyours = sum(1 for r in rows if r[0] and any(k in ("symbol", "ensembl") for t in tokens(r[0] + " " + (r[ie] if ie is not None else ""))
                                                       for _, k in IDX.get(t, ())))
        NOTE.setdefault("1_rows_naming_ours_any_outcome", []).append("%s:%d of %d" % (sh.split(".")[0], anyours, sum(1 for r in rows if r[0])))
        for r in rows:
            oid = re.sub(r"\.0$", "", r[io_])
            if oid not in G or not r[0]:
                continue
            ens = r[ie] if ie is not None else exp2ens.get(r[0], "")
            for g, k in match(1, [ens, r[0]]).items():
                p = num(r[ip], "S1 P")
                add(1, g, G[oid], lt(p, 3.5e-7), num(r[ib], "S1 beta"), r[ip], "P<3.5e-7", "other (%s)" % (r[ist] if ist is not None else "n/a"),
                    sh, names[oid], k, rsid=r[isnp] if isnp is not None else "")
                n += 1
        NOTE.setdefault("1rows", []).append("%s:%d" % (sh.split(".")[0], n))
    for g in GROUPS:
        if g in G.values():
            MODE[1][g] = "sig_only"


# ---------------------------------------------------------------- S2 Yuan 2023
def s2():
    z = os.path.join(D, "src02", "europepmc_supplementaryFiles_PMC10518626.zip")
    H, rows = sheet(zread(z, "mmc2.xlsx"), "0", "UniProt")
    for r in rows:
        if not r[col(H, "UniProt")] and not r[col(H, "Protein")]:
            continue
        for g, k in match(2, [r[col(H, "UniProt")], r[col(H, "Protein")]]).items():
            p = num(r[col(H, "Pval")], "S2 Pval")
            add(2, g, "T2D", lt(p, 2.65e-5), num(r[col(H, "Beta")], "S2 beta"), r[col(H, "Pval")], "P<2.65e-5", "UKB-PPP or deCODE (row does not say)",
                "mmc2 Table S1 (meta)", "type 2 diabetes", k)
    MODE[2]["T2D"] = "full"
    data = zread(z, "mmc10.xlsx")
    H, rows = sheet(data, "0", "UniProt")
    sub, rows = rows[0], rows[1:]
    for lab, grp in (("Coronary artery disease", "CAD"), ("Ischemic stroke", "Stroke")):
        i = col(H, lab)
        assert sub[i:i + 4] == ["Beta", "SE", "Pval", "FDR"], sub[i:i + 4]
        for r in rows:
            if not r[0] and not r[1]:
                continue
            for g, k in match(2, [r[0], r[1]]).items():
                q = num(r[i + 3], "S2 FDR")
                add(2, g, grp, lt(q, 0.05), num(r[i], "S2 beta"), "FDR=" + r[i + 3], "FDR<0.05", "UKB-PPP or deCODE (row does not say)",
                    "mmc10 Table S9", lab, k)
        MODE[2][grp] = "full"


# ---------------------------------------------------------------- S3 Xu 2023 (East Asian)
S3G = {"Coronary artery disease": "CAD", "Type 2 diabetes": "T2D", "Atrial fibrillation": "AF", "Congestive heart failure": "HF",
       "Ischemic stroke": "Stroke", "Estimated glomerular filtration rate": "eGFR"}


def s3():
    H, rows = sheet(fread(os.path.join(D, "src03", "41467_2023_36491_MOESM10_ESM.xlsx")), "0", "Trait")
    for r in rows:
        grp = S3G.get(r[col(H, "Trait")])
        if not grp:
            continue
        for g, k in match(3, [r[col(H, "ID")].split(".")[0], r[col(H, "Protein-encoding gene")]]).items():
            p = num(r[col(H, "P")], "S3 P")
            add(3, g, grp, lt(p, 8.4e-6), num(r[col(H, "Beta")], "S3 beta"), r[col(H, "P")], "P<8.4e-6", "other (MS proteomics, Chinese)",
                "Data 9 MR", r[col(H, "Trait")], k, eas=True)
    H, rows = sheet(fread(os.path.join(D, "src03", "41467_2023_36491_MOESM9_ESM.xlsx")), "0", "Traits")
    for r in rows:
        grp = S3G.get(r[col(H, "Traits")])
        if not grp:
            continue
        for g, k in match(3, [r[col(H, "ID")]]).items():
            p, ph = num(r[col(H, "P_SMR")], "S3 P_SMR"), num(r[col(H, "P_HEIDI")], "S3 P_HEIDI")
            add(3, g, grp, both(lt(p, 1.1e-5), gt(ph, 0.05)), num(r[col(H, "b_SMR")], "S3 b_SMR"), "%s (HEIDI %s)" % (r[col(H, "P_SMR")], r[col(H, "P_HEIDI")]),
                "P_SMR<1.1e-5 & P_HEIDI>0.05", "other (MS proteomics, Chinese)", "Data 8 SMR", r[col(H, "Traits")], k,
                rsid=r[col(H, "topSNP")], eas=True)
    for grp in S3G.values():
        MODE[3][grp] = "full"


# ---------------------------------------------------------------- S4 Wang JH 2025
def s4():
    data = fread(os.path.join(D, "src04", "12933_2025_2847_MOESM2_ESM.xlsx"))
    G = {"Coronary atherosclerosis": "CAD", "Coronary Heart Disease": "CAD", "Atrial fibrillation": "AF", "Heart failure": "HF", "Any stroke": "Stroke"}
    H, rows = sheet(data, "Supplementary Table 3", "PHE")
    for r in rows:
        grp = G.get(r[col(H, "PHE")])
        if grp:
            for g, k in match(4, [r[col(H, "Protein")]]).items():
                add(4, g, grp, False, num(r[col(H, "PWAS.Z")], "S4 Z"), r[col(H, "PWAS.P")], "SMR_causal=YES", "UKB-PPP", "ST3 PWAS",
                    r[col(H, "PHE")], k, extra="PWAS row")
    H, rows = sheet(data, "Supplementary Table 7", "SMR_causal")
    for r in rows:
        grp = G.get(r[col(H, "Outcome")])
        if grp and r[col(H, "SMR_causal")].upper() == "YES":
            for g, k in match(4, [r[col(H, "Exposure")]]).items():
                add(4, g, grp, True, num(r[col(H, "SMR.BETA")], "S4 SMR beta"), r[col(H, "SMR.P")], "SMR_causal=YES", "UKB-PPP", "ST7 SMR",
                    r[col(H, "Outcome")], k)
    for grp in set(G.values()):
        MODE[4][grp] = "full"


# ---------------------------------------------------------------- S5 Ma Q 2026
def s5():
    G = {"AF": "AF", "CHD": "CAD", "T2D": "T2D", "HF": "HF", "CS": "Stroke"}
    H, rows = sheet(fread(os.path.join(D, "src05", "41467_2025_67238_MOESM3_ESM.xlsx")), "0", "Disease abbreviation")
    NOTE[5] = "Data 1 labels: " + "; ".join(" | ".join(x for x in r if x)[:160] for r in rows if r[col(H, "Disease abbreviation")] in G)
    for f, lab in (("41467_2025_67238_MOESM16_ESM.xlsx", "Data 14 (healthy)"), ("41467_2025_67238_MOESM17_ESM.xlsx", "Data 15 (disease)")):
        H, rows = sheet(fread(os.path.join(D, "src05", f)), "0", "Disease abbreviation")
        for r in rows:
            grp = G.get(r[col(H, "Disease abbreviation")])
            if grp:
                for g, k in match(5, [r[col(H, "UniProt")], r[col(H, "Protein")]]).items():
                    q = num(r[col(H, "FDR")], "S5 FDR")
                    add(5, g, grp, lt(q, 0.05), num(r[col(H, "Beta")], "S5 beta"), "FDR=" + r[col(H, "FDR")], "FDR<0.05 (table lists these only)",
                        "UKB-PPP", lab, r[col(H, "Disease abbreviation")], k)
    for grp in set(G.values()):
        MODE[5][grp] = "sig_only"


# ---------------------------------------------------------------- S6 Wang H 2025 (threshold pending)
def s6():
    z = os.path.join(RV, "reposition_2026-11-22", "dl_wangH_supp", "ijms-26-06201-s001.zip")
    data = zread(z, "Supplementary Table.xlsx")
    H, rows = sheet(data, "ST3 lead cis-pQTL instrument", "SNP")
    snp = {r[col(H, "Protein")]: r[col(H, "SNP")] for r in rows if r[col(H, "Protein")]}
    later = defaultdict(list)
    for sh, key in (("ST6 muti cis-pQTL MR result", "Protein"), ("ST7 SMR result", "protein"), ("ST9 Colocalization result", "Protein"),
                    ("ST12 Candidate target", None)):
        wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
        for r in wb[sh].iter_rows(values_only=True):
            for c in r:
                if c is not None:
                    for t in tokens(str(c)):
                        for g, k in IDX.get(t, ()):
                            if k in ("symbol", "ensembl", "uniprot"):
                                later[g].append(sh.split(" ")[0])
        wb.close()
    H, rows = sheet(data, "ST5 lead cis-pQTL MR result", "Pass muti-instrument MR")
    for r in rows:
        if not r[0]:
            continue
        for g, k in match(6, [r[col(H, "Protein")]]).items():
            add(6, g, "CAD", lt(num(r[col(H, "Pvalue")], "S6 P"), 0.05 / 1421), num(r[col(H, "Beta")], "S6 beta"), r[col(H, "Pvalue")],
                "P<0.05/1421 (Bonferroni; READING_RULES_AMEND2)", "UKB-PPP", "ST5 lead cis MR",
                "coronary atherosclerosis", k, rsid=snp.get(r[col(H, "Protein")], ""),
                extra="later tables: " + (",".join(sorted(set(later.get(g, [])))) or "none"))
    MODE[6]["CAD"] = "full"


# ---------------------------------------------------------------- S7 Yi 2025 (single protein, read at R1 and in the open search)
def s7():
    f = os.path.join(RV, "item2_open_search_2026-11-25", "OPEN_SEARCH_RESULT.md")
    txt = fread(f).decode("utf-8")
    assert re.search(r"\|\s*41063246\s*\|\s*Yi M 2025.*\|\s*T2D\s*\|\s*not stated\s*\|", txt), "open-search row for Yi 2025 not found"
    add(7, "PAM", "T2D", True, None, "", "as reported (single protein)", "not stated", "OPEN_SEARCH_RESULT.md (PMID 41063246)", "T2D", "symbol")
    MODE[7]["T2D"] = "listed_tested"


# ---------------------------------------------------------------- S10 Zhou R 2026
def s10():
    for f, plat in (("13059_2026_3962_MOESM1_ESM.xlsx", "UKB-PPP"), ("13059_2026_3962_MOESM2_ESM.xlsx", "deCODE"),
                    ("13059_2026_3962_MOESM6_ESM.xlsx", "UKB-PPP"), ("13059_2026_3962_MOESM7_ESM.xlsx", "deCODE")):
        metab = f.split("MOESM")[1].split("_")[0] in ("6", "7")
        H, rows = sheet(fread(os.path.join(D, "src10", f)), "0", "phenotype" if metab else "CVDs")
        for r in rows:
            lab = r[col(H, "phenotype")] if metab else r[col(H, "CVDs")]
            grp = ("eGFR" if lab == "eGFR" else None) if metab else {"AF": "AF", "CAD": "CAD", "HF": "HF", "Stroke": "Stroke"}.get(lab)
            if not grp:
                continue
            for g, k in match(10, [r[col(H, "probeID")], r[col(H, "Protein")]]).items():
                q, ph, pm = num(r[col(H, "FDR")], "S10 FDR"), num(r[col(H, "p_HEIDI")], "S10 HEIDI"), num(r[col(H, "p_SMR_multi")], "S10 multi")
                add(10, g, grp, both(lt(q, 0.05), gt(ph, 0.01), lt(pm, 0.05)), num(r[col(H, "b_SMR")], "S10 b"),
                    "FDR=%s HEIDI=%s multi=%s" % (r[col(H, "FDR")], r[col(H, "p_HEIDI")], r[col(H, "p_SMR_multi")]),
                    "FDR<0.05 & HEIDI>0.01 & multi<0.05", plat, "Additional file " + f.split("MOESM")[1].split("_")[0], lab, k,
                    rsid=r[col(H, "topSNP")])
    # READING_RULES_AMEND3: Additional file 11, the phenome-wide SMR in FinnGen (six candidate proteins)
    ph_map = {"finngen_R12_I9_AF": "AF", "finngen_R12_I9_AF_REIMB": "AF", "finngen_R12_I9_CHD": "CAD", "finngen_R12_I9_IHD": "CAD",
              "finngen_R12_I9_CORATHER": "CAD", "finngen_R12_I9_HEARTFAIL": "HF", "finngen_R12_I9_STR": "Stroke"}
    H, rows = sheet(fread(os.path.join(D, "src10", "13059_2026_3962_MOESM11_ESM.xlsx")), "0", "phenotype")
    n11 = 0
    for r in rows:
        grp = ph_map.get(r[col(H, "phenotype")])
        if not grp:
            continue
        n11 += 1
        for g, k in match(10, [r[col(H, "probeID")], r[col(H, "Gene")]]).items():
            p, pm, ph = num(r[col(H, "p_SMR")], "S10 PheWAS p"), num(r[col(H, "p_SMR_multi")], "S10 PheWAS multi"), num(r[col(H, "p_HEIDI")], "S10 PheWAS HEIDI")
            add(10, g, grp, both(lt(p, 0.05), lt(pm, 0.05), gt(ph, 0.01)), num(r[col(H, "b_SMR")], "S10 PheWAS b"),
                "P=%s multi=%s HEIDI=%s" % (r[col(H, "p_SMR")], r[col(H, "p_SMR_multi")], r[col(H, "p_HEIDI")]),
                "P<0.05 & multi<0.05 & HEIDI>0.01 (PheWAS)", "not stated", "Additional file 11", r[col(H, "phenotype")], k,
                rsid=r[col(H, "topSNP")])
    assert n11 == 6 * len(ph_map), ("S10 Additional file 11: rows for the mapped labels", n11)
    for grp in ("AF", "CAD", "HF", "Stroke", "eGFR"):
        MODE[10][grp] = "full"


# ---------------------------------------------------------------- S12 Zan 2026
def s12():
    data = fread(os.path.join(D, "src12", "12933_2026_3309_MOESM1_ESM.xlsx"))
    H, rows = sheet(data, "S2", "Protein")
    tested = set()
    for r in rows:
        tested |= set(match(12, [r[col(H, "ID")], r[col(H, "Protein")]]))
    NOTE[12] = "S2 tested proteins of ours: %d of 62" % len(tested)
    code = {"2": "CAD", "18": "CAD", "3": "HF", "4": "T2D", "7": "Stroke", "20": "CKD"}
    for sh in ("S6", "S7"):
        H, rows = sheet(data, sh, "GWAS")
        for r in rows:
            m = re.fullmatch(r"([Dd])(\d+)", r[col(H, "GWAS")])
            if not m or m.group(2) not in code:
                continue
            dat = r[col(H, "Data")].replace("\u2212", "-")
            eas = dat.startswith("CKB")
            assert eas == (m.group(1) == "d"), (dat, r[col(H, "GWAS")])
            plat = "UKB-PPP" if dat.startswith("UKB") else ("other (CKB Olink)" if eas else "other (FinnGen Olink)")
            for g, k in match(12, [r[col(H, "pQTL")]]).items():
                add(12, g, code[m.group(2)], sh == "S7", None, "PP.H4>=0.8",
                    "both windows (S7; READING_RULES_AMEND4)" if sh == "S7" else "one window only (S6): excluded by the source", plat, "%s %s" % (sh, dat),
                    r[col(H, "GWAS")], k, eas=eas)
    for grp in set(code.values()):
        MODE[12][grp] = ("listed_tested", tested)
    H, rows = sheet(data, "S10", "PQTL/eQTL")
    n = 0
    for r in rows:
        tr, src = r[col(H, "Trait")].replace("\u2212", "-"), r[col(H, "PQTL/eQTL")].replace("\u2212", "-")
        if tr in ("eGFRcr", "eGFRcys", "eGFRcr-cys") and src in ("UKB-EUR", "UKB-MIX", "SCALLOP", "FINNGEN"):
            p = num(r[col(H, "P")], "S12 P")
            add(12, "FGF5", "eGFR", lt(p, 0.05), num(r[col(H, "Beta")], "S12 beta"), r[col(H, "P")], "P<0.05", "UKB-PPP" if src.startswith("UKB") else "other (%s)" % src,
                "S10 FGF5 MR (%s, %s)" % (src, r[col(H, "Contion")]), tr, "legend (FGF5 only)")
            n += 1
    assert n > 0, "BLIND: no FGF5 eGFR rows in S12 S10"
    MODE[12]["eGFR"] = ("listed_tested", {"FGF5"})


# ---------------------------------------------------------------- XML helper
def xml_table(fn, idx):
    root = ET.parse(os.path.join(LK, fn)).getroot()
    READ.append((os.path.relpath(os.path.join(LK, fn), RV), "", md5(os.path.join(LK, fn))))
    tw = list(root.iter("table-wrap"))[idx]
    rows = [[re.sub(r"\s+", " ", "".join(td.itertext())).strip() for td in tr] for tr in tw.iter("tr")]
    assert len(rows) > 3, ("BLIND xml table", fn)
    return rows


def s13():
    rows = xml_table("xml_13_PMC11462259.xml", 0)
    n = 0
    for r in rows:
        if len(r) >= 5 and re.fullmatch(r"[-−]?[0-9.]+", r[1] or "x"):
            n += 1
            for g, k in match(13, [r[0]]).items():
                add(13, g, "CAD", True, num(r[1], "S13 beta"), r[3], "listed (Bonferroni P<1.13e-5)", "deCODE", "main-text Table 1", "CAD", k)
    assert n == 30, ("S13 Table 1 should list 30 proteins", n)
    MODE[13]["CAD"] = "sig_only"


def s14():
    H, rows = sheet(zread(os.path.join(D, "src14", "europepmc_supplementaryFiles_PMC11233907.zip"), "mmc6.xlsx"), "0", "Aptamer_ID")
    for r in rows:
        if not r[0]:
            continue
        for g, k in match(14, [r[col(H, "Protein")], r[0]]).items():
            p = num(r[col(H, "pval_1")], "S14 p")
            add(14, g, "CAD", lt(p, 3.0e-5), num(r[col(H, "beta_1")], "S14 beta"), r[col(H, "pval_1")], "pval_1<3.0e-5 (%s)" % r[col(H, "MR_method_1")],
                "deCODE", "Table S5 " + r[0], "CAD", k)
    MODE[14]["CAD"] = "full"


def s16():
    data = fread(os.path.join(D, "src16", "41467_2025_62463_MOESM3_ESM.xlsx"))
    H, rows = sheet(data, "SupplementaryData5", "EntrezGeneSymbol")
    t2g = {}
    for r in rows:
        t2g.setdefault(r[col(H, "Target")], (r[col(H, "EntrezGeneSymbol")], r[col(H, "UniProt")]))
    for full, nom, anc in (("SupplementaryData24", "SupplementaryData28", "EUR"), ("SupplementaryData23", "SupplementaryData27", "AFR")):
        H, rows = sheet(data, nom, "protGeneSymbol")
        nominated = {r[col(H, "Target")] for r in rows if r[col(H, "Target")]} | {r[col(H, "protGeneSymbol")] for r in rows if r[col(H, "protGeneSymbol")]}
        H, rows = sheet(data, full, "TWAS.Z")
        for r in rows:
            t = r[col(H, "Target")]
            if not t:
                continue
            sym, uni = t2g.get(t, ("", ""))
            for g, k in match(16, [uni, sym]).items():
                add(16, g, "T2D", t in nominated or sym in nominated, num(r[col(H, "TWAS.Z")], "S16 Z"), r[col(H, "TWAS.P")],
                    "nominated in %s" % nom, "other (SomaScan, Knight ADRC; %s)" % anc, full, "T2D", k)
    MODE[16]["T2D"] = "full"


def s17():
    H, rows = sheet(zread(os.path.join(D, "src17", "europepmc_supplementaryFiles_PMC11866770.zip"), "jcvtr-16-249-s001.xlsx"), "S3", "outcome")
    for r in rows:
        if r[col(H, "outcome")] != "AF":
            continue
        for g, k in match(17, [r[col(H, "exposure")]]).items():
            q = num(r[col(H, "fdr")], "S17 fdr")
            add(17, g, "AF", lt(q, 0.05), num(r[col(H, "b")], "S17 b"), "FDR=" + r[col(H, "fdr")], "FDR<0.05 (listed only)", "deCODE", "sheet S3", "AF", k)
    MODE[17]["AF"] = "sig_only"


def s19():
    data = fread(os.path.join(D, "src19", "12920_2024_1826_MOESM2_ESM.xlsx"))
    for sh, grp, lab in (("Table S6", "HF", "all-cause HF (HERMES)"), ("Table S7", "HF", "all-cause HF (FinnGen)"), ("Table S8", "HF", "HF in CHD (FinnGen)"),
                         ("Table S9", "HF", "HF on antihypertensives (FinnGen)"), ("Table S12", "CAD", "ischaemic heart disease (FinnGen)")):
        H, rows = sheet(data, sh, "Method")
        ig = col(H, "BF") + 1
        for r in rows:
            if r[col(H, "Method")] != "IVW":
                continue
            for g, k in match(19, [r[ig], r[col(H, "File")]]).items():
                bf = num(r[col(H, "BF")], "S19 BF")
                add(19, g, grp, lt(bf, 0.05), num(r[col(H, "Beta")], "S19 beta"), "P=%s BF=%s" % (r[col(H, "P_value")], r[col(H, "BF")]), "BF<0.05",
                    "other (ARIC)", sh, lab, k)
        MODE[19][grp] = "full"


def s20():
    data = fread(os.path.join(D, "src20", "12864_2022_8811_MOESM2_ESM.xlsx"))
    for sh, plat in (("ST2", "other (INTERVAL)"), ("ST6", "deCODE"), ("ST7", "deCODE")):
        H, rows = sheet(data, sh, "prot")
        for r in rows:
            if not r[0]:
                continue
            for g, k in match(20, [r[0].split(".")[0]]).items():
                q = num(r[col(H, "fdr_IVW")], "S20 fdr")
                add(20, g, "HF", lt(q, 0.05), num(r[col(H, "b_IVW")], "S20 b"), "P=%s FDR=%s" % (r[col(H, "p_IVW")], r[col(H, "fdr_IVW")]),
                    "fdr_IVW<0.05", plat, sh, "HF", k)
    MODE[20]["HF"] = "sig_only"


def bh(ps):
    n = len(ps)
    order = sorted(range(n), key=lambda i: ps[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, ps[i] * n / rank)
        q[i] = prev
    return q


S21SIG = {}


def s21():
    z = os.path.join(D, "src21", "12883_2025_4239_MOESM1_ESM.zip")
    for m, plat in (("Table 3S1. FinnGen Stroke.xlsx", "UKB-PPP"), ("Table 3S2. MEGASTROKE Stroke.xlsx", "UKB-PPP"), ("Table 3S3. Ischemic stroke.xlsx", "UKB-PPP"),
                    ("Table 4S1. FinnGen Stroke.xlsx", "deCODE"), ("Table 4S2. MEGASTROKE Stroke.xlsx", "deCODE"), ("Table 4S3. Ischemic stroke.xlsx", "deCODE")):
        H, rows = sheet(zread(z, m), "0", "id.exposure")
        byexp = defaultdict(list)
        for r in rows:
            if r[0]:
                byexp[r[0]].append(r)
        prim = []
        for e, rs in byexp.items():
            w = [r for r in rs if r[col(H, "method")] == "Wald ratio"]
            v = [r for r in rs if r[col(H, "method")].startswith("Inverse variance weighted")]
            pick = w if w else v
            assert len(pick) == 1, (m, e, [r[col(H, "method")] for r in rs])
            prim.append(pick[0])
        q = bh([num(r[col(H, "pval")], "S21 p", strict=True) for r in prim])
        S21SIG[m] = sorted(re.sub(r"^ukb-ppp-|-OID\d+$|^\d+_", "", r[0]) for r, qq in zip(prim, q) if qq < 0.05)
        for r, qq in zip(prim, q):
            gname = re.sub(r"-OID\d+$", "", re.sub(r"^ukb-ppp-", "", r[0])) if r[0].startswith("ukb-ppp-") else re.sub(r"^\d+_", "", r[0])
            for g, k in match(21, [gname]).items():
                add(21, g, "Stroke", qq < 0.05, num(r[col(H, "b")], "S21 b"), "P=%s BH=%.3g" % (r[col(H, "pval")], qq), "BH(per table)<0.05",
                    plat, m, r[col(H, "outcome")][:40], k)
    MODE[21]["Stroke"] = "full"


def s22():
    H, rows = sheet(fread(os.path.join(D, "src22", "43856_2026_1734_MOESM5_ESM.xlsx")), "0", "Outcome")
    for r in rows:
        if r[col(H, "Outcome")] != "Ischemic stroke":
            continue
        for g, k in match(22, [r[col(H, "UniProtID")], r[col(H, "Protein")]]).items():
            q = num(r[col(H, "FDR")], "S22 FDR")
            plat = {"Olink": "UKB-PPP", "SomaScan": "deCODE"}[r[col(H, "Platform")]]
            add(22, g, "Stroke", lt(q, 0.05), num(r[col(H, "Beta")], "S22 beta"), "P=%s FDR=%s" % (r[col(H, "P")], r[col(H, "FDR")]), "FDR<0.05", plat,
                "Data 2", "Ischemic stroke", k)
    MODE[22]["Stroke"] = "full"


def s23():
    for f, grp, lab in (("41598_2024_72970_MOESM4_ESM.xlsx", "CKD", "CKD"), ("41598_2024_72970_MOESM5_ESM.xlsx", "eGFR", "eGFR"),
                        ("41598_2024_72970_MOESM6_ESM.xlsx", "eGFR", "eGFRcrea")):
        H, rows = sheet(fread(os.path.join(D, "src23", f)), "0", "Rank")
        for r in rows:
            if not r[col(H, "Gene")]:
                continue
            for g, k in match(23, [r[col(H, "Gene")]]).items():
                q = num(r[col(H, "P value after FDR adjustment")], "S23 FDR")
                add(23, g, grp, lt(q, 0.05), num(r[col(H, "Beta")], "S23 beta"), "P=%s FDR=%s" % (r[col(H, "Pvalue")], r[col(H, "P value after FDR adjustment")]),
                    "FDR<0.05", "deCODE", f.split("_")[3], lab, k)
        MODE[23][grp] = "full"


def s24_tokens(name):
    t = name.replace("-", "").upper()
    return [t] + ([t[1:]] if t.startswith("S") and len(t) > 3 else [])


def s24():
    data = fread(os.path.join(D, "src24", "13073_2024_1356_MOESM2_ESM.xlsx"))
    plat = {"Iceland": "deCODE", "UK Biobank": "UKB-PPP", "Fenland": "other (Fenland)", "Combined": "combined"}
    H, rows = sheet(data, "Table S5", "Proteins")
    listed = set()
    for r in rows:
        nm = r[col(H, "Proteins")]
        if not nm or r[col(H, "dat")] not in plat:
            continue
        listed.add(nm)
        for g, k in match(24, [nm], always_review=True, extra_tokens=s24_tokens(nm)).items():
            add(24, g, "CKD", True, num(r[col(H, "b")], "S24 b"), r[col(H, "pval")], "listed (FDR, 32 proteins)", plat[r[col(H, "dat")]], "Table S5", "CKD", k)
    NOTE[24] = "Table S5 distinct protein names: %d" % len(listed)
    H, rows = sheet(data, "Table S7", "outcome")
    for r in rows:
        if r[col(H, "outcome")] not in ("log(eGFRcrea)", "log(eGFRcys)"):
            continue
        nm = r[col(H, "exposure")]
        for g, k in match(24, [nm], always_review=True, extra_tokens=s24_tokens(nm)).items():
            p = num(r[col(H, "pval")], "S24 p")
            add(24, g, "eGFR", lt(p, 0.05), num(r[col(H, "b")], "S24 b"), r[col(H, "pval")], "P<0.05 (replication)", plat.get(r[col(H, "data")], r[col(H, "data")]),
                "Table S7", r[col(H, "outcome")], k, flip=False)   # READING_RULES_AMEND4: already risk-aligned
    MODE[24]["CKD"] = "sig_only"
    MODE[24]["eGFR"] = "sig_only"


def s25():
    H, rows = sheet(fread(os.path.join(D, "src25", "13059_2023_2993_MOESM1_ESM.xlsx")), "Tab. S3", "Trait")
    iz = next(i for i, h in enumerate(H) if h.startswith("PWAS Z-score"))
    ib = next(i for i, h in enumerate(H) if h.startswith("Bonferroni significant"))
    ip = next(i for i, h in enumerate(H) if h.startswith("PWAS P-value"))
    for r in rows:
        if r[col(H, "Trait")] not in ("eGFRcr", "eGFRcys"):
            continue
        for g, k in match(25, [r[col(H, "Gene symbol")]]).items():
            assert r[ib] in ("True", "False"), r[ib]
            add(25, g, "eGFR", r[ib] == "True", num(r[iz], "S25 Z"), r[ip], "Bonferroni significant", "other (ARIC)", "Tab. S3", r[col(H, "Trait")], k)
    MODE[25]["eGFR"] = "full"


def s27():
    rows = xml_table("xml_27_PMC12571593.xml", 0)
    n = 0
    for r in rows:
        if len(r) >= 5 and r[1].startswith("Z-score in PWAS"):
            n += 1
            for g, k in match(27, [r[0]]).items():
                q = num(r[4], "S27 FDR")
                add(27, g, "NAFLD", lt(q, 0.05), num(r[2], "S27 Z"), "P=%s FDR=%s" % (r[3], r[4]), "discovery PWAS FDR<0.05", "not stated", "main-text Table 1",
                    "MASLD", k)
    assert n == 3, ("S27 Table 1 should list 3 genes", n)
    MODE[27]["NAFLD"] = "sig_only"


D2D = os.path.join(RV, "item2d_stroke_sources_2026-11-26")


# ---------------------------------------------------------------- S28-S30 (READING_RULES_AMEND5)
def s28():   # abstract only: stroke subtypes (excluded), then a 679-disease screen of its 7 biomarkers (READING_RULES_AMEND6 item 2)
    import json
    res = [x for x in json.loads(fread(os.path.join(D2D, "src28", "search.json")).decode("utf-8"))["resultList"]["result"] if x.get("pubYear") == "2019"]
    assert len(res) == 1
    a = re.sub(r"<[^>]+>", "", res[0]["abstractText"])
    assert "expanded this analysis to 679 diseases" in a and "Causal mediators for large artery atherosclerosis included ABO, cluster of differentiation 40" in a
    genes = set()
    for t in ("ABO", "F11", "SCARA5", "TNFSF12", "CD40", "LPA", "MMP12"):
        genes |= set(match(28, [t]))
    for grp in GROUPS:
        MODE[28][grp] = ("abstract_only", genes)
    NOTE[28] = "abstract only; primary screen of stroke subtypes (excluded); 679-disease screen of its 7 biomarkers, %d of ours (%s)" % (len(genes), ",".join(sorted(genes)))


def s29():
    data = zread(os.path.join(D2D, "src29", "europepmc_supplementaryFiles_PMC9576777.zip"), "41467_2022_33675_MOESM4_ESM.xlsx")
    H, rows = sheet(data, "Supplementary Data 1", "OlinkPID")
    tested, nt, gname = set(), set(), {}
    for r in rows:
        if r[col(H, "OlinkPID")]:
            gname[r[col(H, "OlinkPID")]] = r[col(H, "Gene name")]
        if r[col(H, "IV Available")] == "True":
            nt.add(r[col(H, "Gene name")])
            tested |= set(match(29, [r[col(H, "OlinkPID")].split("___")[-1], r[col(H, "Gene name")]]))
    assert len(nt) == 308, ("S29 tested proteins: the paper's 308 = distinct genes with IV Available (321 rows; some on two panels)", len(nt))
    NOTE[29] = "Supplementary Data 1: %d distinct genes with instruments, %d of ours" % (len(nt), len(tested))
    n = Counter()
    for sh, keep in (("Supplementary Data 3", {"Stroke": "Stroke", "Ischemic-stroke": "Stroke"}), ("Supplementary Data 11", {"AF": "AF", "T2D": "T2D"})):
        H, rows = sheet(data, sh, "Exposure")
        j, sub, cur = H.index("MR-IVW"), False, None
        for r in rows:
            if r[0] == "Exposure":
                j, sub, cur = r.index("MR-IVW"), False, None
                continue
            if r[j:j + 3] == ["beta", "se", "Pval"]:
                sub = True
                continue
            if "___" in r[0]:
                cur = r[0]
            elif r[0] or not r[1] or MUT == "s29_nofill":   # READING_RULES_AMEND6 item 1: a blank Exposure cell carries the protein above it
                cur = None
            if cur is None or r[1] not in keep:
                continue
            assert sub, ("S29 data row before its sub-header", sh, r[:3])
            n[(sh, r[1])] += 1
            p = num(r[j + 2], "S29 P")
            for g, k in match(29, [cur.split("___")[-1], gname[cur]]).items():   # same keys as the tested set
                add(29, g, keep[r[1]], None if p is None else p <= 1.62e-4, num(r[j], "S29 beta"), r[j + 2], "MR-IVW P<=1.62e-4", "other (INTERVAL Olink)",
                    sh, r[1], k)
    # counted per sheet and outcome, and equal to an independent reader's count (check_verifier_2d.log): a pooled n > 0 once hid a blind sheet
    assert dict(n) == {("Supplementary Data 3", "Stroke"): 16, ("Supplementary Data 3", "Ischemic-stroke"): 16,
                       ("Supplementary Data 11", "AF"): 14, ("Supplementary Data 11", "T2D"): 10}, ("S29 rows per sheet and outcome", dict(n))
    for grp in ("Stroke", "AF", "T2D"):
        MODE[29][grp] = ("listed_tested", tested)


def s30():   # abstract only: the 10 proteins named as significant for ischaemic stroke, with their directions
    import json
    res = [x for x in json.loads(fread(os.path.join(D2D, "src30", "search.json")).decode("utf-8"))["resultList"]["result"] if x.get("pubYear") == "2025"]
    assert len(res) == 1
    a = re.sub(r"<[^>]+>", "", res[0]["abstractText"])
    assert "showing positive" in a and "showing inverse associations" in a
    named = set()
    for genes, d in ((["FGF5", "TMPRSS5", "FURIN", "F11", "ALDH2", "ABO"], 1), (["GRK5", "KIAA0319", "PROCR", "MMP12"], -1)):
        for t in genes:
            assert re.search(r"\b%s\b" % t, a), t
            for g, k in match(30, [t]).items():
                named.add(g)
                add(30, g, "Stroke", True, None, "abstract", "named as significant in the abstract", "other (CKB and UKB Olink)", "abstract",
                    "ischaemic stroke", k, dir_override=d)
    MODE[30]["Stroke"] = "abstract_only"
    # READING_RULES_AMEND6 item 3: follow-up MR on T2D and AF and a phenome-wide scan, naming neither proteins nor outcomes
    assert "type 2 diabetes (2/1), or atrial fibrillation (3/1)" in a and "Phenome-wide association study analyses" in a
    for grp in GROUPS:
        if grp in ("AF", "T2D"):
            MODE[30][grp] = "abstract_only"
        elif grp != "Stroke":
            MODE[30][grp] = ("abstract_only", named)


READERS = [(1, s1), (2, s2), (3, s3), (4, s4), (5, s5), (6, s6), (7, s7), (10, s10), (12, s12), (13, s13), (14, s14), (16, s16), (17, s17),
           (19, s19), (20, s20), (21, s21), (22, s22), (23, s23), (24, s24), (25, s25), (27, s27), (28, s28), (29, s29), (30, s30)]
NOACC = [8, 9, 15, 18, 26]
NOACC_GROUP = {8: {"CAD"}, 9: set(GROUPS), 15: {"T2D"}, 18: {"AF"}, 26: {"NAFLD"}}
for s, f in READERS:
    f()
    print("read S%-2d records so far: %d" % (s, sum(len(v) for v in RECS.values())), flush=True)
if MUT == "drop_s13":   # removes a source's records: PCSK9-CAD must lose S13 as a reporting source
    for key in [k for k in RECS if k[2] == 13]:
        del RECS[key]
if MUT == "threshold_s14":   # makes every S14 row significant: the S14 'reported' count must rise
    for key in [k for k in RECS if k[2] == 14]:
        for r in RECS[key]:
            r["sig"] = True


# ---------------------------------------------------------------- status per pair and source
def status(p, s, eas_only=False):
    g, grp = p["gene"], p["group"]
    if s in NOACC:
        return "not accessible", "", []
    mode = MODE[s].get(grp)
    if mode is None:
        return "not tested (outcome group not studied)", "", []
    recs = [r for r in RECS.get((g, grp, s), []) if (r["eas"] or not eas_only)]
    sig = [r for r in recs if r["sig"] is True]
    ours = 1 if p["beta"] > 0 else -1
    if sig:
        ds = {r["dir"] for r in sig}
        if ds == {None}:
            d = "not stated"
        elif None in ds and len(ds - {None}) == 1:
            d = ("same" if (ds - {None}) == {ours} else "opposite") + " (some rows not stated)"
        elif len(ds) == 1:
            d = "same" if ds == {ours} else "opposite"
        else:
            d = "mixed"
        return "reported", d, recs
    if any(r["sig"] is None for r in recs):
        return "tested; significance pending the source's threshold", "", recs
    if recs:
        return "tested, not significant", "", recs
    if mode == "abstract_only":   # READING_RULES_AMEND5
        return "not accessible (abstract only)", "", []
    if isinstance(mode, tuple) and mode[0] == "abstract_only":   # READING_RULES_AMEND6: only the proteins the abstract names
        return ("not accessible (abstract only)" if g in mode[1] else "not tested (protein not in the source's tested set)"), "", []
    if isinstance(mode, tuple):
        mode, tested = mode
        if eas_only:
            return "not reported (tested status not determinable)", "", []
        return ("tested, not significant" if g in tested else "not tested (protein not in the source's tested set)"), "", []
    if mode in ("sig_only",):
        return "not reported (tested status not determinable)", "", []
    return "not tested (protein not in the source's tested set)", "", []


OT = {}
for r in csv.DictReader((l for l in io.open(os.path.join(TD, "OT_GENETIC.tsv"), encoding="utf-8") if not l.startswith("#")), delimiter="\t"):
    OT[(r["gene"], r["outcome"])] = ("not evaluable" if r["outcome"] == "eGFR" else r["ot_genetic_link"], r["genetic_association_score"])
assert len(OT) == 81
SRC = [s for s, _ in READERS] + NOACC
SRC.sort()


def same_instr(p, recs):
    named = {r["rsid"] for r in recs if r["rsid"].startswith("rs")}
    if not named:
        return "not stated"
    return "same" if p["lead"] in named else "different (%s)" % ",".join(sorted(named))[:60]


rows_out, summary = [], []
for p in PAIRS:
    rep = []
    for s in SRC:
        st, d, recs = status(p, s)
        sig = [r for r in recs if r["sig"] is True]
        show = sig or recs
        rows_out.append([p["gene"], p["group"], p["tier"], "%+.4g" % p["beta"], s, st, d, len(recs), len(sig),
                         "; ".join(sorted({r["p"] for r in show}))[:160], "; ".join(sorted({"%+.3g" % r["est"] for r in show if r["est"] is not None}))[:120],
                         "; ".join(sorted({r["thr"] for r in show}))[:100], same_instr(p, show) if show else "",
                         "; ".join(sorted({r["platform"] for r in show}))[:120], "; ".join(sorted({r["loc"] for r in show}))[:200],
                         "; ".join(sorted({r["kind"] for r in show})), "; ".join(sorted({r["extra"] for r in show if r["extra"]}))[:160]])
        if st == "reported":
            rep.append("S%d(%s)" % (s, d))
    pend = [s for s in SRC if status(p, s)[0].startswith("tested; significance pending")]
    noacc = ["S%d" % s for s in NOACC if p["group"] in NOACC_GROUP[s]] + ["S%d(abstract)" % s for s in sorted(MODE) if status(p, s)[0] == "not accessible (abstract only)"]   # READING_RULES_AMEND6 item 4
    summary.append([p["gene"], p["group"], p["tier"], "%+.4g" % p["beta"], len(rep), " ".join(rep),
                    "reported in >=1 source" if rep else ("not found; pending S%s" % ",".join(map(str, pend)) if pend else "not found in the sources searched"),
                    ",".join(noacc), OT[(p["gene"], p["group"])][0], OT[(p["gene"], p["group"])][1]])

H1 = ["gene", "outcome", "tier", "our_beta", "source", "status", "direction_vs_ours", "n_rows", "n_sig", "p_or_q", "estimate(s)", "threshold",
      "same_instrument", "protein_data", "evidence", "match_kind", "note"]
with io.open(os.path.join(OUT, "PAIR_SOURCE_STATUS.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(H1); w.writerows(rows_out)
H2 = ["gene", "outcome", "tier", "our_beta", "n_sources_reported", "reported_in", "verdict", "inaccessible_sources_for_group", "open_targets_genetic_link", "ot_score"]
with io.open(os.path.join(OUT, "PAIR_SUMMARY.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(H2); w.writerows(summary)
with io.open(os.path.join(OUT, "REVIEW_MATCHES.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["source", "cell", "gene", "kind", "token"])
    w.writerows(sorted(set(REVIEW)))
with io.open(os.path.join(OUT, "NA_SKIPPED.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["source", "gene", "group", "location", "label", "p_cell"]); w.writerows(NA_SKIP)
with io.open(os.path.join(OUT, "RUN_MANIFEST.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["path", "member", "md5"])
    w.writerows(sorted(set(READ)) + [[os.path.relpath(p, os.path.dirname(R2)), "", m] for p, m in PIN.items()])

# ---------------------------------------------------------------- item 3
cen = [r for r in csv.DictReader(io.open(os.path.join(R2, "data", "P31R_eas_census_results.tsv"), encoding="utf-8"), delimiter="\t") if r["call"] == "SUPPORTED"]
ckf = {(r["gene"], r["outcome"]): r for r in csv.DictReader(io.open(os.path.join(R2, "data", "P31R_eas_census_ckbfree.tsv"), encoding="utf-8"), delimiter="\t")}
assert len(cen) == 7, len(cen)
item3 = []
for r in cen:
    p = dict(gene=r["gene"], group=r["outcome"], beta=float(r["mr_beta"]), lead=r["instr"])
    cells = []
    for s in (3, 12, 8, 9):
        st, d, recs = status(p, s, eas_only=True)
        cells.append("S%d: %s%s" % (s, st, (" (" + d + ")") if d else ""))
    k = ckf.get((r["gene"], r["outcome"]))
    item3.append([r["gene"], r["outcome"], r["accession"], "%+.4g" % p["beta"]] + cells +
                 ["CKB-free: %s (%s)" % (k["call"], k["accession"]) if k else "CKB-free: not in file"])
with io.open(os.path.join(OUT, "ITEM3_EAS.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene", "outcome", "eas_accession", "eas_mr_beta", "S3 Xu 2023", "S12 Zan 2026 (CKB rows)", "S8 Mazidi 2026", "S9 Pozarickij 2025", "ckb_free_sensitivity"])
    w.writerows(item3)
ckb_extra = sorted("%s-%s" % k for k, v in ckf.items() if v["call"] == "SUPPORTED" and k not in {(r["gene"], r["outcome"]) for r in cen})

# ---------------------------------------------------------------- counts and printout
cnt = defaultdict(Counter)
for row in summary:
    v = "reported" if row[6].startswith("reported") else ("pending" if "pending" in row[6] else "not found")
    cnt[(row[2], row[1])][v] += 1
    cnt[(row[2], "all")][v] += 1
    cnt[("all", row[1])][v] += 1
    cnt[("all", "all")][v] += 1
with io.open(os.path.join(OUT, "COUNTS.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["tier", "outcome", "pairs", "reported_in_>=1_source", "not_found_pending_S6", "not_found_in_sources_searched"])
    for k in sorted(cnt):
        c = cnt[k]
        w.writerow([k[0], k[1], sum(c.values()), c["reported"], c["pending"], c["not found"]])
print("\nNOTES:", {k: v for k, v in NOTE.items()})
print("S21 recomputed-BH significant exposures per table:")
for m, l in S21SIG.items():
    print("  ", m, len(l), ", ".join(l)[:300])
print("review matches (not counted until decided):", len(set(REVIEW)))
print("NA rows skipped (AMEND1):", Counter(x[0] for x in NA_SKIP))
print("status counts:", Counter(r[5] for r in rows_out))
print("verdicts:", Counter(r[6].split(";")[0] for r in summary))
for k in sorted(cnt):
    if k[0] == "all" or k[1] == "all":
        print("  %-11s %-7s %s" % (k[0], k[1], dict(cnt[k])))
print("item 3:")
for r in item3:
    print("  ", " | ".join(r))
print("CKB-free SUPPORTED pairs not among the 7:", ckb_extra)
print("outputs in", OUT)
