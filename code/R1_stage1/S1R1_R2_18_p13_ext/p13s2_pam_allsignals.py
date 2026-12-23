"""p13 step 2a item 1: r and r2 of rs6867062 with the index variant of every European PAM conditional signal (all 12 candidates in
item 10's work/PAM-T2D/signals.tsv), on the 1000 Genomes EUR 503 panel. Indexes are looked up by GRCh37 position and allele pair,
because several are not in the panel under their protein-file rsID. Same PLINK decoding and Pearson r on A1 dosage as p13_n2_pam_ld.py.
Classes as Amendment 2 section 4: r2 >= 0.8 'same signal'; 0.1 <= r2 < 0.8 'partly linked'; r2 < 0.1 'independent'.
Writes s2_pam_allsignals.tsv."""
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
import numpy as np
AM = (_P31R_V3 + "/R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md")
assert hashlib.md5(open(AM, "rb").read()).hexdigest() == "332fe0993f735fda8e7255758b60989c"
CKM = _P31R_CKM
SIG = CKM + "/V3/R1_stage1/S1R1_R2_17_item10/work/PAM-T2D/signals.tsv"
B = CKM + "/paper 6/analysis/g1000_eur/g1000_eur"
S = list(csv.DictReader(io.open(SIG, encoding="utf-8"), delimiter="\t"))
assert len(S) == 12
n = sum(1 for _ in io.open(B + ".fam", encoding="utf-8")); assert n == 503; nb = (n + 3) // 4
want = {s["pos37"]: s for s in S}
hits = {}
for i, line in enumerate(io.open(B + ".bim", encoding="utf-8")):
    f = line.split()
    if f[0] == "5" and f[3] in want: hits.setdefault(f[3], []).append((i, f[1], f[4], f[5]))
LUT = np.array([2, -9, 1, 0], dtype=np.int8)
def geno(ln):
    with open(B + ".bed", "rb") as fh:
        assert fh.read(3) == b"\x6c\x1b\x01"; fh.seek(3 + ln * nb); by = np.frombuffer(fh.read(nb), dtype=np.uint8)
    g = LUT[((by[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).reshape(-1)[:n]].astype(float); return g, g >= 0
def pick(s):
    _, _, ref, alt = s["variant_id"].split(":")[:4]
    for ln, rs, a1, a2 in hits.get(s["pos37"], []):
        if {a1, a2} == {ref, alt}: return ln, rs, a1
    return None
X = pick(next(s for s in S if s["rsid_st16"] == "rs6867062")); assert X
x, xo = geno(X[0])
out = []
for s in S:
    p = pick(s)
    if p is None:
        out.append((s["rank"], s["rsid_st16"], s["pos37"], s["mlog10p_cond"], s["holds_instrument"], "absent from the 503 panel", "", "", "", "")); continue
    g, ok = geno(p[0]); m = ok & xo; f = g[ok].mean() / 2
    xc = x[m] - x[m].mean(); yc = g[m] - g[m].mean(); den = np.sqrt((xc ** 2).sum() * (yc ** 2).sum())
    r = float(xc @ yc / den) if den > 0 else float("nan"); r2 = r * r
    cls = "same signal" if r2 >= 0.8 else ("partly linked" if r2 >= 0.1 else "independent")
    out.append((s["rank"], s["rsid_st16"], s["pos37"], s["mlog10p_cond"], s["holds_instrument"], p[1], "A1 %s %.4f" % (p[2], f), "%.4f" % r, "%.4f" % r2, cls))
H = ["rank", "rsid_protein_file", "pos37", "mlog10p_cond", "holds_instrument", "panel_id", "A1_freq_503", "r_with_rs6867062", "r2", "class"]
with io.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2_pam_allsignals.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("\t".join(H) + "\n")
    for r in out: fo.write("\t".join(r) + "\n")
for r in out: print("\t".join(r))
