"""p13 step 1, N4 (post hoc): creatinine- vs cystatin-C-based eGFR for the 17 kidney proteins.
Source: release kidney/SuppTable_renal_cystatin_BUN_scrub.csv (one instrument per protein; Wald ratios per SD protein on ln eGFR).
SE from b and p (as cystatin_scrub.R se_from_bp). Difference test d = cys_b - crea_b; Var = se_c^2 + se_k^2 - 2 rho se_c se_k.
rho (sampling correlation from shared participants) could not be estimated: the full eGFRcys file is on an unmounted drive.
Reported at rho = 0 (conservative for finding a difference) and rho = 0.4, 0.7 (assumed). Writes n4_kidney.tsv."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, io, math, os
from statistics import NormalDist
N = NormalDist()
SRC = (_P31R_CKM + "/github_stage/ckm-protein-evidence-map/kidney/SuppTable_renal_cystatin_BUN_scrub.csv")
rows = list(csv.DictReader(io.open(SRC, encoding="utf-8")))
def se(b, p):
    z = -N.inv_cdf(max(min(p, 0.999999), 1e-300) / 2); return abs(b) / z
g = {}
for r in rows:
    k = r["gene"]
    if k in g: assert g[k]["SNP"] == r["SNP"] and g[k]["egfrcrea_b"] == r["egfrcrea_b"] and g[k]["cys_b"] == r["cys_b"], k
    else: g[k] = r
assert len(g) == 17, len(g)
from statistics import median
RATIO_MED = median(se(float(r["cys_b"]), float(r["cys_p"])) / se(float(r["egfrcrea_b"]), float(r["egfrcrea_p"])) for r in g.values() if float(r["cys_b"]) != 0.0)
print("median cys/crea SE ratio over proteins with nonzero printed cys_b:", round(RATIO_MED, 3))
out = []
for k, r in sorted(g.items()):
    bk, pk, bc, pc = float(r["egfrcrea_b"]), float(r["egfrcrea_p"]), float(r["cys_b"]), float(r["cys_p"])
    sk, sc = se(bk, pk), se(bc, pc)
    imputed = bc == 0.0
    if imputed:  # printed cys_b 0.0000: SE not recoverable from b and p; use the median cys/crea SE ratio of the other proteins (flagged)
        sc = sk * RATIO_MED
    row = dict(gene=k, tier=r["evidence_tier"], snp=r["SNP"], crea_b=bk, crea_se=sk, cys_b=bc, cys_se=sc, ratio=bc / bk, cys_se_imputed=imputed)
    for rho in (0.0, 0.4, 0.7):
        v = sc ** 2 + sk ** 2 - 2 * rho * sc * sk; z = (bc - bk) / math.sqrt(v)
        row["p_rho%.1f" % rho] = 2 * (1 - N.cdf(abs(z)))
    out.append(row)
m = len(out)
for rho in ("0.0", "0.4", "0.7"):
    ps = sorted((o["p_rho" + rho], i) for i, o in enumerate(out)); q = [0] * m; prev = 1
    for j in range(m - 1, -1, -1):
        p, i = ps[j]; prev = min(prev, p * m / (j + 1)); q[i] = prev
    for i, o in enumerate(out): o["q_rho" + rho] = q[i]; o["bonf_rho" + rho] = o["p_rho" + rho] < 0.05 / m
h = list(out[0].keys())
with io.open(os.path.dirname(os.path.abspath(__file__)) + "/n4_kidney.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("\t".join(h) + "\n")
    for o in out: fo.write("\t".join(("%.4g" % o[c]) if isinstance(o[c], float) else str(o[c]) for c in h) + "\n")
for o in out:
    print("%-8s %-10s ratio %6.2f  crea %+.4f (%.4f) cys %+.4f (%.4f)  p0 %.2g p.4 %.2g p.7 %.2g" % (
        o["gene"], o["tier"], o["ratio"], o["crea_b"], o["crea_se"], o["cys_b"], o["cys_se"], o["p_rho0.0"], o["p_rho0.4"], o["p_rho0.7"]))
for rho in ("0.0", "0.4", "0.7"):
    print("rho", rho, "Bonferroni(17) pass:", sum(o["bonf_rho" + rho] for o in out), [o["gene"] for o in out if o["bonf_rho" + rho]],
          "BH q<0.05:", sum(o["q_rho" + rho] < 0.05 for o in out))
