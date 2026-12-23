"""p13 step 2a item 5(a): do the intermediate-trait outcome effects sit on a 4-decimal grid? For each Table S3 row, implied outcome
effect = MR estimate x the pair's instrument effect (Table S7). Deviation from the 0.0001 grid in grid units; on-grid = deviation < 0.01
(chance about 2%). CRP acts as a negative control (its source prints more decimals). Writes s2_grid.tsv."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import io, os, openpyxl
XL = (_P31R_V3 + "/R2_rewrite/review_R2/reposition_2026-11-22/pathA_package_2026-12-08p12e/Excel_Data_Set.xlsx")
wb = openpyxl.load_workbook(XL, read_only=True)
def sheet(n):
    rows = list(wb[n].iter_rows(values_only=True)); hi = next(i for i, r in enumerate(rows[2:8], 2) if r and sum(c is not None for c in r) >= 3)
    h = [str(c) for c in rows[hi]]; return [dict(zip(h, r)) for r in rows[hi + 1:] if r and r[0] is not None]
bx = {}
for r in sheet("S7"): bx.setdefault(r["Protein"], r["Instrument effect (SD of protein per protein-raising allele)"])
T = {}
for r in sheet("S3"):
    b, be = r["intermediate_beta"], bx.get(r["gene"])
    if not isinstance(b, (int, float)) or not isinstance(be, (int, float)): continue
    v = b * be * 1e4; T.setdefault(r["intermediate"], []).append(abs(v - round(v)) < 0.01)
with io.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2_grid.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("trait\tn_rows\tn_on_grid\tshare\n")
    for k in sorted(T):
        n, g = len(T[k]), sum(T[k]); fo.write("%s\t%d\t%d\t%.3f\n" % (k, n, g, g / n)); print(k, n, g, round(g / n, 3))
