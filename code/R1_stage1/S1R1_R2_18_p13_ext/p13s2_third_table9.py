"""p13 step 2a item 3 (copy of p13_s5_third_table.py; only the row rule and output name changed). Rule: >= 2 agree and no differ among the four outcome-side checks; tier Convergent or Supported; Flagged pairs that otherwise qualify are printed for a footnote.
Original docstring: p13 step 1, 5.14 candidate third table: per pair, each check's result with its estimate and p, earlier report, shared locus.
Rows: the coverage matrix (release FigureS8__coverage_81.csv) pairs with >= 2 'agree', none 'differ', tier not Flagged.
Columns name which definition each row meets (broad: any of 7 checks; outcome-side: external, kidney marker, East Asian outcome, East Asian matched).
Shared locus = the proteins with pairs in three or more outcome groups (SM13: APOE, BRAP, CCND2, FURIN) or ABO (multi-trait locus)."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, io, os, openpyxl
CKM = _P31R_CKM
XL = CKM + "/V3/R2_rewrite/review_R2/reposition_2026-11-22/pathA_package_2026-12-08p12e/Excel_Data_Set.xlsx"
COV = CKM + "/github_stage/ckm-protein-evidence-map/source_data/figures/FigureS3/FigureS8__coverage_81.csv"
S18F = CKM + "/V3/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv"
wb = openpyxl.load_workbook(XL, read_only=True, data_only=True)
def sheet(n):
    rows = list(wb[n].iter_rows(values_only=True)); hi = next(i for i, r in enumerate(rows[2:8], 2) if r and sum(c is not None for c in r) >= 3)
    h = [str(c) for c in rows[hi]]; return [dict(zip(h, r)) for r in rows[hi + 1:] if r and r[0] is not None]
f3 = lambda x: ("%.3g" % x) if isinstance(x, (int, float)) else str(x)
S7 = {(r["Protein"], r["Outcome"]): r for r in sheet("S7")}
S4 = {(r["gene"], r["outcome"]): r["status"] for r in sheet("S4") if r.get("status")}
S14 = {tuple(r["Pair"].split("–")): r for r in sheet("S14") if r["Analysis"] == "post hoc (all T2D and CAD pairs)"}
S9 = {(r["gene"], r["outcome"]): r for r in sheet("S9")}
S10 = {(r["Protein"], r["Outcome"]): r for r in sheet("S10")}
S11 = {(r["Protein"], r["Outcome"]): r for r in sheet("S11") if r["Analysis"] == "ancestry-matched"}
S18 = {r["pair"]: r for r in csv.DictReader(io.open(S18F, encoding="utf-8"), delimiter="\t")}
mr7 = next(c for c in next(iter(S7.values())) if c.startswith("MR estimate"))
mr11 = next(c for c in next(iter(S11.values())) if c.startswith("MR estimate"))
ALL = ["external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein", "second_signal"]
OUTS = ALL[:4]
SHARED = {"APOE", "BRAP", "CCND2", "FURIN", "ABO"}
rows = []; FLAG = []
for r in csv.DictReader(io.open(COV, encoding="utf-8")):
    k = (r["protein"], r["outcome"]); t = S7[k]["Evidence tier"]
    nb = sum(r[c] == "agree" for c in ALL); db = any(r[c] == "differ" for c in ALL)
    no = sum(r[c] == "agree" for c in OUTS); do = any(r[c] == "differ" for c in OUTS)
    if not (no >= 2 and not do): continue
    if t == "Flagged": FLAG.append("%s-%s" % k); continue
    e = S14.get(k); c9 = S9.get(k); c10 = S10.get(k); c11 = S11.get(k); s18 = S18.get("%s-%s" % k)
    rows.append(dict(
        pair="%s-%s" % k, tier=t, discovery_MR="%s (p %s)" % (f3(S7[k][mr7]), f3(S7[k]["MR p"])),
        meets_broad=True, meets_outcome_side=(no >= 2 and not do), n_agree_all=nb, n_agree_outcome_side=no,
        external=r["external_outcome"] + ("; %s p %s" % (f3(e["External estimate (log-odds per SD of protein)"]), f3(e["p, as reported by the resource"])) if e else ""),
        kidney_marker=r["kidney_marker"] + ("; cys %s p %s" % (f3(c9["cys_b"]), f3(c9["cys_p"])) if c9 else ""),
        eas_outcome=r["eas_outcome"] + ("; p %s, %s" % (f3(c10["p"]), c10["Direction"]) if c10 and c10["Testable"] == "yes" else ""),
        eas_matched=r["eas_matched"] + ("; %s p %s, %s" % (f3(c11[mr11]), f3(c11["MR p"]), c11["Colocalization call, default prior"]) if c11 and isinstance(c11[mr11], (int, float)) else ""),
        platform=r["platform"], eas_protein=r["eas_protein"],
        second_signal=r["second_signal"] + ("; %s q %s" % (s18["cls"], f3(float(s18["q"]))) if s18 and s18["q"] not in ("NA", "") else ""),
        earlier_report=S4.get(k, "missing"), shared_locus=r["protein"] in SHARED))
D = os.path.dirname(os.path.abspath(__file__))
with io.open(D + "/s2_third_table9.tsv", "w", encoding="utf-8", newline="\n") as fo:
    h = list(rows[0].keys()); fo.write("\t".join(h) + "\n")
    for x in rows: fo.write("\t".join(str(x[c]) for c in h) + "\n")
print(len(rows), "broad;", sum(x["meets_outcome_side"] for x in rows), "outcome-side")
for x in rows: print(x["pair"], x["tier"], x["n_agree_all"], x["n_agree_outcome_side"], x["earlier_report"][:9], "shared" if x["shared_locus"] else "")

print("Flagged pairs that otherwise qualify:", FLAG)
assert len(rows) == 9 and len(FLAG) == 2, (len(rows), FLAG)
