"""p13 step 1, N2b: second panel named by Amendment 2 section 4 (full 1000 Genomes phase 3 EAS, 504 people, MAC>=1, held in paper 6/analysis/g1000_eas). Copy of p13_n2_pam_ld.py with only the panel, the position check and the output name changed.
Original docstring: N2 (Amendment 2 section 4): r, r2 and allele frequencies for rs6867062 against the PAM coding alleles and the
European signal leads, in the 1000 Genomes EUR 503-person panel (item 10's) and the 1000 Genomes EAS panel held locally
(LDSC 1000G.EAS.QC.5). Coding rsIDs as in rp0/gap5_pam_ld503_2026-11-27.py (from reference 39): rs35658696 p.Asp563Gly,
rs78408340 p.Ser539Trp. Same PLINK decoding and Pearson r on A1 dosage as that script. Writes n2b_pam_eas504.tsv."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import hashlib, io, os
import numpy as np
AM = (_P31R_V3 + "/R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md")
assert hashlib.md5(open(AM, "rb").read()).hexdigest() == "332fe0993f735fda8e7255758b60989c"
CKM = _P31R_CKM
PAN = {"EAS504": CKM + "/paper 6/analysis/g1000_eas/g1000_eas"}
POS = {"102199373", "102338811", "102338739", "102346866", "102409952"}
V = {"rs6867062": "East Asian instrument", "rs35658696": "p.Asp563Gly", "rs78408340": "p.Ser539Trp",
     "rs149802978": "EUR signal A lead", "rs11742506": "EUR signal B lead"}
LUT = np.array([2, -9, 1, 0], dtype=np.int8)
out = []
for pn, B in PAN.items():
    n = sum(1 for _ in io.open(B + ".fam", encoding="utf-8")); nb = (n + 3) // 4
    bim = {}
    for i, line in enumerate(io.open(B + ".bim", encoding="utf-8")):
        f = line.split()
        if f[1] in V: bim[f[1]] = (i, f[4], f[5], f[3])
        elif f[0] == "5" and f[3] in POS: print("position match under another id:", f[1], f[3])
    G = {}
    with open(B + ".bed", "rb") as fh:
        assert fh.read(3) == b"\x6c\x1b\x01"
        for rs, (ln, a1, a2, pos) in bim.items():
            fh.seek(3 + ln * nb); by = np.frombuffer(fh.read(nb), dtype=np.uint8)
            g = LUT[((by[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).reshape(-1)[:n]].astype(float)
            ok = g >= 0; G[rs] = (g, ok)
    for rs in V:
        if rs not in bim:
            out.append((pn, n, rs, V[rs], "absent from panel", "", "", "", "")); continue
        g, ok = G[rs]; a1 = bim[rs][1]
        f = g[ok].mean() / 2
        if rs == "rs6867062":
            out.append((pn, n, rs, V[rs], "pos37 " + bim[rs][3], "A1 " + a1, "%.4f" % f, "", "")); continue
        x, xo = G["rs6867062"] if "rs6867062" in G else (None, None)
        if x is None: r = float("nan")
        else:
            m = ok & xo; xc = x[m] - x[m].mean(); yc = g[m] - g[m].mean()
            den = np.sqrt((xc ** 2).sum() * (yc ** 2).sum()); r = float(xc @ yc / den) if den > 0 else float("nan")
        out.append((pn, n, rs, V[rs], "pos37 " + bim[rs][3], "A1 " + a1, "%.4f" % f, "%.4f" % r, "%.4f" % (r * r)))
with io.open(os.path.dirname(os.path.abspath(__file__)) + "/n2b_pam_eas504.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("panel\tn\trsid\trole\tposition\tcoded_allele\tfreq_coded\tr_with_rs6867062\tr2\n")
    for o in out: fo.write("\t".join(str(x) for x in o) + "\n")
for o in out: print(*o, sep=" | ")
