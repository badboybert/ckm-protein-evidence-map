"""p13 step 1, selection simulation (Amendment 2 section 3, md5 332fe099 asserted).
Null: one common theta at both signals; (kA, kB) ~ BVN((theta, theta), Sigma) with the pair's discovery seA, seB and
cov = (seA^2 + seB^2 - se_d^2) / 2 (Table S18, 503 panel, covariance-aware, second order). Selection: |kA / seA| >= thr.
kA is drawn from the normal truncated to |z| >= thr by inverse CDF (identical in distribution to the frozen text's rejection
sampling, and does not stall when acceptance is tiny), then kB from its conditional normal given kA.
Count per replicate: pairs with BH q < 0.05 across the 33 on z = (kA - kB) / se_d. 10,000 replicates, seed 20261222.
theta settings: (i) GLS common value of observed (kA, kB); (ii) the same with kA replaced by its 95% bound nearer zero.
Writes sim_selection.tsv and sim_selection_pairs.tsv."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, math, os
import numpy as np
from scipy.stats import norm
AM = (_P31R_V3 + "/R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND2_P13.md")
assert hashlib.md5(open(AM, "rb").read()).hexdigest() == "332fe0993f735fda8e7255758b60989c"
S18 = (_P31R_V3 + "/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv")
assert hashlib.md5(open(S18, "rb").read()).hexdigest().startswith("b84a5305")
R = [r for r in csv.DictReader(io.open(S18, encoding="utf-8"), delimiter="\t") if r["status"] == "analysis set"]
assert len(R) == 33
f = lambda r, c: float(r[c])
kA = np.array([f(r, "kA") for r in R]); kB = np.array([f(r, "kB") for r in R])
sA = np.array([f(r, "seA") for r in R]); sB = np.array([f(r, "seB") for r in R]); sd = np.array([f(r, "se_d") for r in R])
cov = (sA ** 2 + sB ** 2 - sd ** 2) / 2
rho = cov / (sA * sB)
assert np.all(np.abs(rho) < 1), rho

def bh(p):
    m = len(p); o = np.argsort(p); q = np.empty(m); prev = 1.0
    for j in range(m - 1, -1, -1):
        prev = min(prev, p[o[j]] * m / (j + 1)); q[o[j]] = prev
    return q

# sanity: observed count under the existing rule
pobs = 2 * norm.sf(np.abs((kA - kB) / sd)); qobs = bh(pobs)
assert np.allclose(qobs, [f(r, "q") for r in R], rtol=1e-6, atol=1e-9), "BH re-derivation does not reproduce Table S18 q"
nobs = int((qobs < 0.05).sum()); assert nobs == 11, nobs

th = {}
for lab, a in (("i_observed", kA), ("ii_kA_bound", kA - np.sign(kA) * 1.959964 * sA)):
    t = np.empty(33)
    for i in range(33):
        S = np.array([[sA[i] ** 2, cov[i]], [cov[i], sB[i] ** 2]]); Si = np.linalg.inv(S); one = np.ones(2)
        t[i] = one @ Si @ np.array([a[i], kB[i]]) / (one @ Si @ one)
    th[lab] = t

def draw(theta, thr, rng):
    mu = theta / sA  # mean of zA
    # P(zA <= -thr) and P(zA >= thr) under N(mu, 1)
    lo = norm.cdf(-thr - mu); hi = norm.sf(thr - mu); pl = lo / (lo + hi)
    u = rng.random(33); side = rng.random(33) < pl
    zl = mu + norm.ppf(np.clip(u * lo, 1e-300, None))                 # lower tail
    zh = mu + norm.isf(np.clip(u * hi, 1e-300, None))                 # upper tail
    za = np.where(side, zl, zh)
    a = za * sA
    condm = theta + cov / sA ** 2 * (a - theta); conds = np.sqrt(sB ** 2 - cov ** 2 / sA ** 2)
    b = condm + conds * rng.standard_normal(33)
    return a, b

rows = []; per = {}
for lab, t in th.items():
    for thr in (3.452, 4.657):
        rng = np.random.default_rng(20261222)
        cnt = np.empty(10000, int); hits = np.zeros(33)
        for rep in range(10000):
            a, b = draw(t, thr, rng)
            q = bh(2 * norm.sf(np.abs((a - b) / sd))); h = q < 0.05
            cnt[rep] = h.sum(); hits += h
        lo, hi = np.percentile(cnt, [2.5, 97.5])
        rows.append((lab, thr, cnt.mean(), int(lo), int(hi), float((cnt >= nobs).mean())))
        per[(lab, thr)] = hits / 10000
        print("%-12s thr %.3f: mean %.2f, 95%% range %d-%d, P(count >= %d) = %.4f" % (lab, thr, cnt.mean(), lo, hi, nobs, (cnt >= nobs).mean()))
D = os.path.dirname(os.path.abspath(__file__))
with io.open(D + "/sim_selection.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("theta_setting\tthreshold_abs_z\tmean_differ\tlo95\thi95\tP_count_ge_observed\tobserved\n")
    for r in rows: fo.write("%s\t%.3f\t%.3f\t%d\t%d\t%.4f\t%d\n" % (r + (nobs,)))
with io.open(D + "/sim_selection_pairs.tsv", "w", encoding="utf-8", newline="\n") as fo:
    keys = list(per); fo.write("pair\tcls_obs\tzA_obs\ttheta_i\ttheta_ii\t" + "\t".join("Pdiffer_%s_%.3f" % k for k in keys) + "\n")
    for i, r in enumerate(R):
        fo.write("%s\t%s\t%.3f\t%.5g\t%.5g\t%s\n" % (r["pair"], r["cls"], kA[i] / sA[i], th["i_observed"][i], th["ii_kA_bound"][i],
                                                  "\t".join("%.4f" % per[k][i] for k in keys)))
print("pairs with observed |zA| < 3.452:", [r["pair"] for i, r in enumerate(R) if abs(kA[i] / sA[i]) < 3.452])
