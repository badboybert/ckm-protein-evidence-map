"""p13 step 2a check: carrier counts on the EUR 503 panel. For each minor-allele carrier of p.Ser539Trp (rs78408340), p.Asp563Gly
(rs35658696) and PAM signal 7 (rs546506046), count how many also carry rs6867062-C. Same PLINK decoding as p13_n2_pam_ld.py
(dosage of the .bim A1 allele). Writes s2_pam_carriers.tsv."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import io, os, numpy as np
B = (_P31R_CKM + "/paper 6/analysis/g1000_eur/g1000_eur")
V = ["rs6867062", "rs78408340", "rs35658696", "rs546506046"]
LUT = np.array([2, -9, 1, 0], dtype=np.int8)
n = sum(1 for _ in io.open(B + ".fam", encoding="utf-8")); nb = (n + 3) // 4
bim = {}
for i, line in enumerate(io.open(B + ".bim", encoding="utf-8")):
    f = line.split()
    if f[1] in V: bim[f[1]] = (i, f[4], f[5])
assert set(bim) == set(V), set(V) - set(bim)
G = {}
with open(B + ".bed", "rb") as fh:
    assert fh.read(3) == b"\x6c\x1b\x01"
    for rs, (ln, a1, a2) in bim.items():
        fh.seek(3 + ln * nb); by = np.frombuffer(fh.read(nb), dtype=np.uint8)
        G[rs] = LUT[((by[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).reshape(-1)[:n]].astype(int)
def minor_dosage(rs):
    g = G[rs]; ok = g >= 0; f = g[ok].mean() / 2
    return (np.where(ok, 2 - g, -9) if f > 0.5 else g), (bim[rs][2] if f > 0.5 else bim[rs][1])
a1 = bim["rs6867062"][1]; c = G["rs6867062"] if a1 == "C" else np.where(G["rs6867062"] >= 0, 2 - G["rs6867062"], -9)
assert bim["rs6867062"][1] in ("C", "T") and bim["rs6867062"][2] in ("C", "T")
out = []
for rs in V[1:]:
    d, al = minor_dosage(rs); m = (d > 0) & (c >= 0)
    out.append((rs, al, int(m.sum()), int((m & (c > 0)).sum())))
with io.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "s2_pam_carriers.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("rsid\tminor_allele\tcarriers\tcarriers_also_rs6867062_C\n")
    for o in out: fo.write("\t".join(map(str, o)) + "\n"); print(*o)
print("n", n, "rs6867062 C freq", round(c[c >= 0].mean() / 2, 4))
