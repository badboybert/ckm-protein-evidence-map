"""p13w3: the coverage matrix in the STEP2_COVERAGE_PROPOSED.tsv format with the external-outcome column of N3_coverage_81.csv (Track A), for
Figure 2b and Figure S3. Every other column is copied unchanged and asserted equal to N3_coverage_81.csv. Writes P13_COVERAGE_81.tsv (refuses if
it exists). Usage: python -I -X utf8 p13_coverage81.py"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, os
V3 = _P31R_V3; D = V3 + "/R1_stage1/S1R1_R2_18_p13_ext"
OLD = V3 + "/R2_rewrite/review_R2/reposition_2026-11-22/pathA_step2_2026-11-28/STEP2_COVERAGE_PROPOSED.tsv"
N3, P2, OUT = D + "/N3_coverage_81.csv", D + "/N3_PART2_RESULTS.tsv", D + "/P13_COVERAGE_81.tsv"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(N3) == "6025277d5d8075cb1b608d9e0aa67cf0" and md5(P2) == "4c451a32bbd781e39895d28000366c1f" and not os.path.exists(OUT)
a = list(csv.DictReader(io.open(OLD, encoding="utf-8"), delimiter="\t")); H = list(a[0].keys())
b = {(r["protein"], r["outcome"]): r for r in csv.DictReader(io.open(N3, encoding="utf-8"))}
p2 = {r["pair"]: r for r in csv.DictReader(io.open(P2, encoding="utf-8"), delimiter="\t")}
RES = {"AF": "Nielsen 2018 meta-analysis", "HF": "HERMES 2020 without UK Biobank", "Stroke": "FinnGen R12", "CKD": "FinnGen R12", "eGFR": "Pan-UKBB"}
n = 0
for r in a:
    k = (r["protein"], r["outcome"]); x = b[k]
    for c in ("kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein", "second_signal"):
        assert r[c] == x[c], (k, c)
    if r["external_outcome"] != x["external_outcome"]:
        assert r["external_outcome"] == "not applicable" and k[1] in RES, k
        q = p2["%s-%s" % k]; assert q["cls"] == x["external_outcome"], k
        r["external_outcome"] = x["external_outcome"]
        r["external_outcome_why"] = "%s (Amendment 3): %s, p %s" % (RES[k[1]], q["cls"], q["p"]); n += 1
assert n == 52 and [r["outcome"] for r in a if r["external_outcome"] == "not applicable"] == ["NAFLD"]
with io.open(OUT, "w", encoding="utf-8", newline="\n") as fo:
    w = csv.DictWriter(fo, fieldnames=H, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(a)
print("wrote", OUT, md5(OUT), "| replaced", n)
