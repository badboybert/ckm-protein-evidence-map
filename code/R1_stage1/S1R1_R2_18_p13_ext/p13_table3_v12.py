"""p13w3 (final text round): the 12-row Table 3 (USER decision; co-writer TRACKA_TEXT 5.2). Same cells as p13_table3.py; the row rule
is the post hoc rule of L154: for eGFR pairs Pan-UKBB and the cystatin-C check (both mainly UK Biobank) count as ONE check. Writes
p13_table3_rows_v12.tsv (here) and PS_Table3.md (applied_2026-12-22p13w3). p13_table3.py and its 18-row output are left unchanged.
Original note: p13 Track B item 4: Table 3 ('Pairs with the most support in other outcome data'; draft section 5.2), built from the coverage matrix with the
N3 external class in it (N3_coverage_81.csv, written by n3_05_summarise.py) so the rows follow Track A. Rule (as p13s2_third_table9.py): two or
more 'agree' and no 'differ' among the four checks that read other outcome data (external outcome, kidney marker, East Asian outcome with the
European instrument, East Asian instrument and outcome); tier Convergent or Supported; Flagged pairs that otherwise qualify go to the footnote.
Cells: class with estimate and p, from the workbook sheets (S7, S9, S10, S11, S14) and, for the N3 external checks, N3_PART2_RESULTS.tsv.
eGFR rows print class and p only (a protective effect is positive on eGFR and negative on the log-odds scale), and the footnote says so.
Writes p13_table3_rows.tsv (here) and PS_Table3.md (applied_2026-12-22p13w). Usage: python -I -X utf8 p13_table3.py"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, os, openpyxl
CKM = _P31R_CKM; V3 = CKM + "/V3"
D = V3 + "/R1_stage1/S1R1_R2_18_p13_ext"
XL = V3 + "/R2_rewrite/review_R2/reposition_2026-11-22/pathA_package_2026-12-08p12e/Excel_Data_Set.xlsx"
COV = D + "/N3_coverage_81.csv"
OUTMD = V3 + "/R2_rewrite/review_R2/reposition_2026-11-22/pathA_supp_2026-11-29/applied_2026-12-22p13w3/PS_Table3.md"   # p13w3
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
wb = openpyxl.load_workbook(XL, read_only=True, data_only=True)
def sheet(n):
    rows = list(wb[n].iter_rows(values_only=True)); hi = next(i for i, r in enumerate(rows[2:8], 2) if r and sum(c is not None for c in r) >= 3)
    h = [str(c) for c in rows[hi]]; return [dict(zip(h, r)) for r in rows[hi + 1:] if r and r[0] is not None]
def num(x, sig=3, keep0=False):
    s = ("%#.*g" if keep0 else "%.*g") % (sig, x)
    if "e" in s:
        m, e = s.split("e"); s = "%s × 10%s" % (m, "".join("⁰¹²³⁴⁵⁶⁷⁸⁹"[int(c)] if c.isdigit() else "⁻" for c in str(int(e))))
    return s.replace("-", "−") if not s.startswith("−") else s
def pv(p):   # p13w2 (check D6): two significant figures, half-up on the printed decimal value, trailing zeros kept (0.0775 -> 0.078; 2e-07 -> 2.0)
    from decimal import Decimal, ROUND_HALF_UP
    d = Decimal(repr(float(p))); e = d.adjusted(); q = d.scaleb(-e).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    if q >= 10: q, e = q / 10, e + 1
    if e >= -3: return "p " + format(q.scaleb(e).quantize(Decimal(1).scaleb(e - 1)), "f")
    return "p %s × 10%s" % (q, "".join("⁰¹²³⁴⁵⁶⁷⁸⁹"[int(c)] if c.isdigit() else "⁻" for c in str(e)))
S7 = {(r["Protein"], r["Outcome"]): r for r in sheet("S7")}
S4 = {(r["gene"], r["outcome"]): r["status"] for r in sheet("S4") if r.get("status")}
S14 = {tuple(r["Pair"].split("–")): r for r in sheet("S14") if r["Analysis"] == "post hoc (all T2D and CAD pairs)"}
S9 = {(r["gene"], r["outcome"]): r for r in sheet("S9")}
S10 = {(r["Protein"], r["Outcome"]): r for r in sheet("S10")}
S11 = {(r["Protein"], r["Outcome"]): r for r in sheet("S11") if r["Analysis"] == "ancestry-matched"}
N3 = {r["pair"]: r for r in csv.DictReader(io.open(D + "/N3_PART2_RESULTS.tsv", encoding="utf-8"), delimiter="\t")}
mr7 = next(c for c in next(iter(S7.values())) if c.startswith("MR estimate"))
mr11 = next(c for c in next(iter(S11.values())) if c.startswith("MR estimate"))
FOUR = ["external_outcome", "kidney_marker", "eas_outcome", "eas_matched"]
COLOC = {"colocalized": "colocalized", "distinct variants favored (H3 most probable)": "distinct variants",
         "protein-only model favored (H1 most probable)": "protein signal only"}
RES3 = {"FinnGen R12 N14_CHRONKIDNEYDIS": "FinnGen R12", "Pan-UKBB eGFR irnt EUR": "Pan-UKBB"}
rows, FLAG = [], []
for r in csv.DictReader(io.open(COV, encoding="utf-8")):
    k = (r["protein"], r["outcome"]); t = S7[k]["Evidence tier"]; pair = "%s-%s" % k; eg = r["outcome"] == "eGFR"
    ch = [r[c] for c in FOUR]
    if eg:   # post hoc (L154): Pan-UKBB and cystatin C count as one check
        u = "differ" if "differ" in ch[:2] else ("agree" if "agree" in ch[:2] else "x"); ch = [u] + ch[2:]
    no = sum(v == "agree" for v in ch); do = "differ" in ch
    if not (no >= 2 and not do): continue
    if t == "Flagged": FLAG.append(pair); continue
    est = (lambda b, p: pv(p)) if eg else (lambda b, p: "%s, %s" % (num(float(b), keep0=True), pv(p)))
    def cell(cls, txt): return cls if not txt else "%s (%s)" % (cls, txt)
    e = S14.get(k); x3 = N3.get(pair)
    if e: ext = cell(r["external_outcome"], est(e["External estimate (log-odds per SD of protein)"], e["p, as reported by the resource"]))
    elif x3 and r["external_outcome"] in ("agree", "differ", "inconclusive"): ext = cell(r["external_outcome"], est(x3["wald"], x3["p"]))
    else: ext = r["external_outcome"]
    c9 = S9.get(k)
    kid = cell(r["kidney_marker"], pv(c9["cys_p"]) if c9 and r["kidney_marker"] in ("agree", "differ", "inconclusive") else "")
    second = ext if r["kidney_marker"] in ("not applicable",) else (ext + "; cystatin C: " + kid if r["external_outcome"] not in ("not applicable",) else "cystatin C: " + kid)
    c10 = S10.get(k); c11 = S11.get(k)
    eo = cell(r["eas_outcome"], pv(c10["p"]) if c10 and c10["Testable"] == "yes" else "")
    em = cell(r["eas_matched"], est(c11[mr11], c11["MR p"]) + "; " + COLOC[c11["Colocalization call, default prior"]]
              if c11 and isinstance(c11[mr11], (int, float)) and r["eas_matched"] in ("agree", "differ", "inconclusive") else "")
    rows.append(dict(pair=pair, tier=t, discovery=("%s" % pv(S7[k]["MR p"])) if eg else "%s (%s)" % (num(float(S7[k][mr7]), keep0=True), pv(S7[k]["MR p"])),
                     second=second, eas_outcome=eo, eas_matched=em, earlier=S4.get(k, "missing"), n_agree=no))
with io.open(D + "/p13_table3_rows_v12.tsv", "w", encoding="utf-8", newline="\n") as fo:
    h = list(rows[0].keys()); fo.write("\t".join(h) + "\n")
    for x in rows: fo.write("\t".join(str(x[c]) for c in h) + "\n")
gene = lambda p: tuple(p.rsplit("-", 1))
md = ["## Table 3", "", "**Table 3. Pairs with two or more agreeing results in other outcome data.**", "",
      "| Pair (tier) | Discovery estimate (p) | Second outcome data set or kidney marker | East Asian outcome data, European instrument | East Asian instrument and outcome |",
      "|---|---|---|---|---|"]
for x in rows:
    g, o = gene(x["pair"])
    md.append("| *%s*–%s (%s) | %s | %s | %s | %s |" % (g, o, x["tier"], x["discovery"], x["second"], x["eas_outcome"], x["eas_matched"]))
fl = ", ".join("%s–%s" % gene(p) for p in FLAG[:-1]) + " and " + "%s–%s" % gene(FLAG[-1]) if len(FLAG) > 1 else "%s–%s" % gene(FLAG[0])
assert [x["pair"] for x in rows] == ["CELSR2-CAD", "FURIN-CAD", "IL6R-CAD", "PECAM1-CAD", "ABO-T2D", "ARG1-T2D", "GALNT3-T2D", "FGF5-eGFR",
                                   "SDCCAG8-eGFR", "SMPD3-eGFR", "BRAP-CKD", "FGF5-CKD"], [x["pair"] for x in rows]
assert FLAG == ["FLT1-CAD", "SPON1-AF", "TJAP1-Stroke", "APOE-T2D"], FLAG
NER = sum(x["earlier"].startswith("reported") for x in rows); assert NER == 11, NER
md += ["", ("Pairs with two or more agreeing results and none differing among the checks that read other outcome data; tier Convergent or Supported. "
            "For eGFR pairs the Pan-UKBB and cystatin C checks both draw on UK Biobank and are counted as one (post hoc). Counted separately, six [[L161]] "
            "more pairs meet the rule: *BRAP*, *C2CD2L*, *CPVL*, *INHBC*, *PFKFB2* and *YOD1* with eGFR. The 12 [[L161]] pairs are 11 [[L161]] proteins. "
            "%d [[L161]] of the 12 [[L161]] had earlier reports (Excel Data Set: Table S4). Four [[L161]] Flagged pairs otherwise met the rule: FLT1–CAD, "
            "SPON1–AF, TJAP1–Stroke and APOE–T2D; counted separately, so did ACP1–eGFR, ADAM15–eGFR and GSTA3–eGFR. A second signal was compared at "
            "five [[L161]] of the 12 [[L161]]: four comparisons were inconclusive, and at *SDCCAG8*–eGFR the signals differed in the discovery and in "
            "independent data. For *SMPD3*–eGFR the cystatin C estimate was under one fifth of the creatinine estimate (Results). *BRAP* probably marks the "
            "12q24 locus, and *FURIN* is associated with three or more outcome groups (Supplemental Material: Section S-R10 and SM13). Second outcome data "
            "sets: DIAMANTE (T2D), CARDIoGRAMplusC4D (CAD), Pan-UKBB (eGFR) and FinnGen R12 (CKD); kidney marker, cystatin-C-based eGFR. Estimates are per "
            "SD of protein in each population and are not comparable in size between the European and East Asian columns; eGFR results are compared by "
            "direction and p.") % NER, ""]
io.open(OUTMD, "w", encoding="utf-8", newline="\n").write("\n".join(md))
print(len(rows), "rows:", [x["pair"] for x in rows]); print("Flagged:", FLAG); print("earlier:", [x["earlier"][:12] for x in rows]); print("wrote", OUTMD, md5(OUTMD))
