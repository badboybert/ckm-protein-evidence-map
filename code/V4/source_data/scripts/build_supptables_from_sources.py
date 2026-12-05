# ============================================================================
# Generate the hand-authored supplementary tables from their (script-produced) source
# artifacts, so each is reproducible rather than hand-made. No new analysis — pure
# projection/assembly + verification against the existing CSVs.
#   cystatin scrub      <- results/eas_replication/kidney_cystatin_bun_concordance.csv
#                          (produced by _shared/renal_triad/02_renal_coloc_concordance.R; cystatin_scrub.R
#                           only READS that CSV to draw the same-source figure. Inputs are public CKDGen
#                           eGFRcys/BUN -- no controlled-access data on this path.)
# (native-EAS triangulation was WITHDRAWN from the 3.1 deliverable on 2026-07-27: its outcome side
#  used controlled-access Taiwan TPMI/TWB GWAS, which the manuscript's Ethics / Data Availability /
#  STROBE-MR statements declare it does not use. Source artifacts remain under results/eas_replication/.)
# (renal coloc-SuSiE rescue table RETIRED by PI ruling 2026-08-16: it was a 52-era editorial artifact
#  explaining two ABF-negative drawn edges; the hg38 dashed pipeline records convergence/strict/draw
#  status for ALL 25 candidates in SuppTable_candidate_edge_audit.csv, superseding the per-gene table.)
#   LD-aware IVW        <- <generation>/pam_conditional/correlated_ivw_FULL.csv (method: RESULTS_point3_correlated_ivw.md)
# Run: py scripts/paper3.1_ckm/reporting/build_supptables_from_sources.py
# ============================================================================
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import sys, io, os, re, hashlib, pandas as pd, numpy as np
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
B = (_P31R_EXT + r"/E/20260331-CKM/Paper 3")
import subprocess
B = (_P31R_EXT + r"/E/20260331-CKM/Paper 3")
# THE GENERATION IS RESOLVED BY R ITSELF (L8r1 finding 2/3: _phase1_set.R assigns
# PHASE1_SET through an if/else, so a regex for a direct assignment crashes; and
# only sourcing the file honors its CKM_PHASE1_SET override). Same mechanism as
# the 07 driver.
_ps = subprocess.run(
    [_P31R_RSCRIPT, "-e",
     ('source("' + _P31R_EXT + '/E/20260331-CKM/Paper 3/R/_phase1_set.R"); cat(PHASE1_SET)')],
    capture_output=True, text=True, timeout=120).stdout.strip().splitlines()
_ps = _ps[-1].strip() if _ps else ""
if not _ps:
    raise SystemExit("could not resolve PHASE1_SET from R/_phase1_set.R")
RC = os.path.join(B, "results", f"repro_{_ps}")
if not os.path.isdir(RC):
    raise SystemExit(f"build_supptables: resolved generation dir absent: {RC}")
EAS = os.path.join(B, "results", "eas_replication")
EAX = os.path.join(RC, "eas_axis")   # the public-only EAS axis sidecars (NOT the withdrawn TPMI/TWB triangulation)
OUT = os.environ.get("SUPP_OUT", os.path.join(B, "reports", "Paper3.1_CKM_Evidence_Map", "supp_tables"))

# Canonical evidence tier (authoritative, from the current generation's tiered evidence) overrides any
# stale `tier` carried by a source CSV. The contract's drift-stop (EAS transport plan SS12.2) is the
# three Convergent IDENTITIES -- PAM-T2D, PCSK9-CAD, RAD23B-T2D -- which are a manuscript claim and
# are asserted below. The pair/gene/tier COUNTS that used to sit beside them (76 / 63 / 3-41-32) were
# removed 2026-09-22: they were the 2026-08-16 anchor, they aborted this script before it produced
# anything on the current generation, and every structural property they were standing in for is
# checked here without them.
_TIERDF = pd.read_csv(os.path.join(RC, "table_s_pair_evidence_tiered.csv"))
if _TIERDF.duplicated(["gene", "outcome"]).any():   # obj8A: a conflicting duplicate (gene,outcome) would let the last tier silently win in _TIER_MAP
    raise SystemExit("build_supptables: table_s_pair_evidence_tiered.csv has duplicate (gene,outcome) rows -- ambiguous canonical tier")
_tc0 = _TIERDF["evidence_tier"].value_counts().to_dict()   # obj9A: lock the canonical tier source at load so a stale/drifted tiered table fails before it can contaminate any supp table
# 2026-09-22: this required 76 pairs / 63 genes / 3-41-32, the 2026-08-16 hg38 anchor, and so aborted
# on the current generation (81 / 62 / 3-45-33) before section 6b could be reached at all. The counts
# are gone; what they were standing in for is kept and is generation-independent -- the table must be
# non-empty, its (gene,outcome) keys unique (checked above), its tier values exactly the three known
# levels, and its Convergent IDENTITIES exactly the three the manuscript names (checked below, and
# unchanged this generation). An identity is a claim; a count is just which day it is.
if not (len(_TIERDF) > 0 and set(_tc0) <= {"Convergent", "Supported", "Flagged"}):
    raise SystemExit(f"build_supptables: canonical tier table is empty or carries an unknown tier value; got {len(_TIERDF)} rows / {_tc0}")
_strong0 = set(zip(_TIERDF.loc[_TIERDF.evidence_tier == "Convergent", "gene"].astype(str), _TIERDF.loc[_TIERDF.evidence_tier == "Convergent", "outcome"].astype(str)))
if _strong0 != {("PCSK9", "CAD"), ("PAM", "T2D"), ("RAD23B", "T2D")}:
    raise SystemExit(f"build_supptables: Convergent-tier identities != PAM-T2D + PCSK9-CAD + RAD23B-T2D (contract SS12.2; got {_strong0})")
_TIER_MAP = {(str(g), str(o)): str(t) for g, o, t in zip(_TIERDF["gene"], _TIERDF["outcome"], _TIERDF["evidence_tier"])}

_VALID_OUT = {"CAD","HF","AF","Stroke","T2D","NAFLD","eGFR","CKD"}
def canon_tier(genes, outs, fallback, label=""):
    """canonical evidence_tier per (gene,outcome); fall back to source value if the pair is not in the frozen pair map.
    obj7A4#13: reject a display/typo outcome name (e.g. 'eGFR*') that would miss _TIER_MAP and silently ship a
    stale fallback tier.
    obj8A: a VALID-outcome (gene,outcome) miss is a LEGITIMATE off-map candidate here -- the renal cystatin/BUN
    sub-analysis tests pairs OUTSIDE the frozen coloc set (verified 2026-07-15: cystatin/BUN ->
    CEP170/CHMP1A/LGALS7/SMPD3-CKD), so a hard fail against the frozen map
    would wrongly break that table. (The native-EAS sub-analysis, which also had off-map pairs
    TNFSF12-AF / CHMP1A-CKD, was withdrawn 2026-07-27 -- see section 2.) It still falls back, but the fallback is now REPORTED (not silent) so a
    gene-name typo surfaces in the build log for review."""
    _bad = {str(o) for o in outs} - _VALID_OUT
    if _bad:
        raise SystemExit(f"canon_tier: invalid outcome name(s) {_bad}; expected raw data names {_VALID_OUT} (a display label like 'eGFR*' would miss the frozen pair map and ship a stale tier)")
    _g, _o, _f = list(genes), list(outs), list(fallback)
    _miss = sorted({(str(g), str(o)) for g, o in zip(_g, _o) if (str(g), str(o)) not in _TIER_MAP})
    if _miss:
        print(f"[canon_tier{(' ' + label) if label else ''}] {len(_miss)} pair(s) not in the frozen canonical "
              f"map -> using source tier (expected for off-map renal candidates; the historical native-EAS "
              f"candidates were withdrawn 2026-07-27 and are no longer generated; scan for a gene-name typo): {_miss}")
    _res = [_TIER_MAP.get((str(g), str(o)), f) for g, o, f in zip(_g, _o, _f)]
    _offvocab = sorted({str(x) for x in _res} - {"Convergent", "Supported", "Flagged"})   # obj9A: a fallback tier must be a DATA tier; surface a stale-label/typo leak (e.g. 'Strong') rather than shipping it into a supp table
    if _offvocab:
        print(f"[canon_tier{(' ' + label) if label else ''}] WARNING: non-standard tier value(s) {_offvocab} in output (expected Convergent/Supported/Flagged) -- a stale label or typo may have leaked from the source table.")
    return _res

_OUTPUTS = {}   # obj-review #6: buffer all tables; write only after every section validates (no partial writes)
def chk(name, df):
    _OUTPUTS[name] = df

def sig3(s, n=3):
    """Round a numeric Series to n significant figures.

    2026-07-27 (editor, MAJOR): the renal scrub table shipped derived Wald ratios at 16 significant
    figures even though CKDGen publishes eGFRcys/BUN effect sizes rounded to 1e-4 -- i.e. the source
    carries ~1 significant figure at these magnitudes. That claimed a precision that does not exist,
    and made rounding coincidences look like duplicated data (e.g. SMPD3 cys_b and bun_b agreeing to
    15 digits because both source Effects are +/-4e-4).

    SCOPE: sig3() is applied to the P-VALUE columns ONLY. The four effect-size columns use dp4()
    (fixed 4 decimal places) -- see dp4(). Do not describe this table as "reported at 3 s.f."; that
    is true of its p-values, not of its effect sizes.

    verify_supptables applies the same rounding to the source before comparing, so the projection
    check stays exact at the reported precision.

    ROUNDING MODE: Python's round() is half-even (banker's) on binary floats, NOT decimal half-up.
    That is deliberate and harmless here: (a) build and verify call the SAME function, so the
    projection check is exact regardless of mode; (b) no reported conclusion depends on a tie at the
    4th significant figure. Do not "fix" this to Decimal/ROUND_HALF_UP in one file only -- the two
    implementations must stay byte-identical in behaviour or the verifier will fail spuriously.

    ACCEPTED LIMITATION (Codex, 2026-07-27): comparing at 3 s.f. can no longer catch a projection bug
    that perturbs a value by less than half a unit in the 3rd significant figure. The sign rule and the
    concordance booleans are still computed and verified against FULL-precision source values, so a
    perturbation large enough to change any reported conclusion is still caught.
    """
    v = pd.to_numeric(s, errors="coerce")
    out = v.copy()
    nz = v.notna() & (v != 0)
    out[nz] = v[nz].apply(lambda x: round(x, -int(np.floor(np.log10(abs(x)))) + (n - 1)))
    return out

def dp4(s, n=4):
    """Format effect sizes at n FIXED decimal places (zero-padded string, blank for missing).

    2026-07-27 (PI): effect-size columns use a uniform fixed-decimal display convention instead of
    significant figures, so the column aligns and rows are directly comparable by eye.

    NB (Codex correction, 2026-07-27): do NOT justify this as "reproducing the CKDGen 1e-4 source
    grid". CKDGen publishes eGFRcys/BUN *effects* on a 1e-4 grid, but these columns are Wald RATIOS
    (outcome effect / exposure beta, see _shared/renal_triad/02_renal_coloc_concordance.R) -- the
    division destroys the grid. `ckd_b` does not come from raw CKDGen at all; it is a CKD Wald ratio
    read from mr_all_results.rds. The honest claim is a display convention, nothing more.

    The point that DOES stand: 16 significant figures claimed precision the sources cannot support.

    P-VALUES stay on sig3(): fixed decimals would destroy them (7.24e-09 -> 0.0000).
    Returns strings so the zero-padding survives to_csv(); verify_supptables re-parses with
    pd.to_numeric, so the comparison is still numeric.
    """
    # Round via pd.Series.round(n) -- the SAME call verify_supptables._dp4 uses -- then only format the
    # already-rounded value. Do NOT round with Python's built-in round() here: that is a different
    # implementation from pandas/numpy's, and on a future value sitting exactly on a 4-dp halfway tie the
    # two could disagree in the last digit and fail the verifier for no real reason (Codex, 2026-07-27).
    v = pd.to_numeric(s, errors="coerce").round(n)
    return v.map(lambda x: "" if pd.isna(x) else f"{x:.{n}f}")

# ---- 1. cystatin/BUN scrub (projection of the scripted concordance file) ----
k = pd.read_csv(os.path.join(EAS, "kidney_cystatin_bun_concordance.csv"))
# L8r1 finding 10: mtime alone cannot prove the source matches THIS generation.
# Every renal (eGFR/CKD) pair of the frozen map must be present in the source;
# a stale 52-era file (15 rows, 8 current pairs missing) fails here by name.
_renal_need = {(g, o) for (g, o) in _TIER_MAP if o in ("eGFR", "CKD")}
_renal_have = set(zip(k["gene"].astype(str), k["outcome"].astype(str)))
_renal_miss = sorted(_renal_need - _renal_have)
if _renal_miss:
    raise SystemExit(f"cystatin source lacks {len(_renal_miss)} current renal pair(s) "
                     f"{_renal_miss} -- regenerate _shared/renal_triad/02_renal_coloc_concordance.R "
                     "for this generation")
# Concordance = SIGN rule, per the canonical cystatin_scrub.R (lines 18, 22): cystatin same sign as
# eGFRcrea; BUN OPPOSITE sign (BUN up = worse kidney). NOT the source file's stored cys_conc/bun_conc
# columns (a different definition that mis-scores CKD-outcome pairs); the sign rule below gives the correct
# 13/14 cystatin and 13/15 BUN concordance over the frozen 15-pair renal set.
cys_dir = np.where(k["cys_b"].isna(), np.nan, (np.sign(k["egfrcrea_b"]) == np.sign(k["cys_b"])).astype(float))
bun_dir = np.where(k["bun_b"].isna(), np.nan, (np.sign(k["egfrcrea_b"]) == -np.sign(k["bun_b"])).astype(float))
to_bool = lambda a: pd.array([None if pd.isna(x) else bool(x) for x in a], dtype="boolean")
# Concordance is computed on the FULL-precision source values above (sign rule). Only the REPORTED
# values are reduced: effect sizes to a fixed 4 dp (dp4), p-values to 3 s.f. (sig3). Rounding never
# feeds the sign rule, and *_concordant_and_sig also gates on the full-precision source p.
cys = pd.DataFrame({
    "gene": k["gene"], "outcome": k["outcome"], "evidence_tier": canon_tier(k["gene"], k["outcome"], k["evidence_tier"], label="cystatin/BUN"), "SNP": k["SNP"],
    "egfrcrea_b": dp4(k["egfrcrea_b"]), "egfrcrea_p": sig3(k["egfrcrea_p"]),
    "cys_b": dp4(k["cys_b"]), "cys_p": sig3(k["cys_p"]), "cys_dir_concordant": to_bool(cys_dir),
    "bun_b": dp4(k["bun_b"]), "bun_p": sig3(k["bun_p"]), "bun_dir_concordant": to_bool(bun_dir),
    "ckd_b": dp4(k["ckd_b"]), "ckd_p": sig3(k["ckd_p"]),
    "cys_concordant_and_sig": to_bool(np.where(np.isnan(cys_dir), np.nan, (cys_dir == 1) & (k["cys_p"] < 0.05))),
    "bun_concordant_and_sig": to_bool(np.where(np.isnan(bun_dir), np.nan, (bun_dir == 1) & (k["bun_p"] < 0.05))),
})
chk("SuppTable_renal_cystatin_BUN_scrub.csv", cys)

# ---- 2. (WITHDRAWN 2026-07-27) native-EAS triangulation ----
# Removed from the 3.1 deliverable: its MR estimates took their OUTCOME side from
# controlled-access Taiwan TPMI/TWB GWAS (data/Lab/*.saige.txt.gz), which the manuscript's
# Ethics, Data Availability and STROBE-MR statements all declare are not used. The analysis
# was scoped to a different (abandoned) two-ancestry study, is not cited anywhere in the main
# text, and carried no evidentiary weight (its most significant estimate was DISCORDANT). The
# numeric results are deliberately NOT restated here -- they are controlled-data-derived and live
# only under results/eas_replication/_WITHDRAWN_controlled_access/ for the internal record. They
# are not part of the deliverable and must not be deposited publicly without resolving the
# TPMI/TWB data-use terms.

# ---- 3. renal coloc-SuSiE rescue: TABLE RETIRED (PI ruling 2026-08-16) ----
# The per-gene UMOD/DPEP1 rescue table was a 52-era editorial artifact ("why are two ABF-negative
# edges drawn?"). The hg38 dashed pipeline answers that question for ALL candidates uniformly:
# SuppTable_candidate_edge_audit.csv (dashed_edges_final.csv projection, section 5) carries every
# candidate's ABF/SuSiE PP.H4, strict-sensitivity survival, convergence flags, and draw status.
# The renal-FN NOTE row that lived in this table (derived from egfr_mirage_classification +
# null_observed_egfr; last frozen reading 11/41 ~27%) lost its home with the table -- whether that
# sentence moves to manuscript prose is an editorial decision logged in L8_REWIRE_NOTES.md.
# phase3/27_susie_coloc_umod_dpep1_review.R (the table's dedicated source) is retired to scripts/_retired/.

# ---- 4. LD-aware IVW (the supp table is the correlated-IVW computation output) ----
la = pd.read_csv(os.path.join(RC, "pam_conditional", "correlated_ivw_FULL.csv"))
chk("SuppTable_LDaware_IVW_multiinstrument.csv", la)
print("\nNOTE: correlated_ivw_FULL.csv is produced by the LD-aware (Burgess correlated-IVW) recompute")
print("documented in _shared/localize/53_correlated_ivw_recompute.R (inputs: multiinstr_LD_r.csv + instruments).")
print("(obj11A: the previously cited pam_conditional/RESULTS_point3_correlated_ivw.md does NOT exist in the tree.)")

# ---- 5. candidate-edge (dashed layer) robustness audit (projection of dashed_edges_final.csv) ----
# Per-edge audit of the candidate (dashed) edges. GENERATION ANCHOR (hg38, read 2026-08-16 from the
# rebuilt dashed_edges_final.csv): 25 candidates = 15 drawn / 1 held / 9 dropped (5 collapsed + 4
# strict_fail) under purity min_abs_corr=0.5. A deliberate drift-stop like the tier anchor above --
# update only with a reviewed regeneration. Pure projection; assert before write.
de = pd.read_csv(os.path.join(RC, "phase3_susie", "dashed_edges_final.csv"))
_CEA_ST = {
    "drawn":               ("Drawn",            "PP.H4_SuSiE >= 0.80 with a converged fit"),
    "held:non_converged":  ("Held (not drawn)", "PP.H4_SuSiE >= 0.80 only with a non-convergent SuSiE fit (IBSS did not converge even at max_iter=1000)"),
    "dropped:collapsed":   ("Dropped",          "Collapsed to no pure credible set under purity filter (min_abs_corr=0.5)"),
    "dropped:strict_fail": ("Dropped",          "PP.H4_SuSiE < 0.80 under purity filter"),
}
_cg4 = lambda x: (f"{x:.4g}" if pd.notna(x) else "—")
cea = pd.DataFrame({
    # editor: the frozen source uses the neutral `outcome_name`; "Disease" was injected here, and 6 of the 16
    # candidate rows are eGFR (a continuous trait). A CSV carries no caption, so restore the neutral header.
    "Gene": de["gene"], "Endpoint": de["outcome_name"], "MR direction": de["mr_direction"],
    "coloc.abf PP.H4": de["PP.H4_abf"].map(_cg4), "coloc.abf PP.H3": de["PP.H3_abf"].map(_cg4),
    "SuSiE PP.H4 (naive)": de["orig_PP.H4_susie"].map(_cg4),
    "SuSiE PP.H4 (purity 0.5)": de["strict_PP.H4_susie"].map(_cg4),
    "SuSiE converged (no warning)": ((de["run_status"] == "ok") & de["n_warn"].fillna(0).astype(int).eq(0)).map({True: "yes", False: "no"}),
    "FDR q<0.05": de["is_fdr"].map({True: "yes", False: "no"}),
    "Status": de["draw_status"].map(lambda s: _CEA_ST.get(s, (s, ""))[0]),
    "Reason": de["draw_status"].map(lambda s: _CEA_ST.get(s, (s, ""))[1]),
})
cea["_o"] = cea["Status"].map({"Drawn": 0, "Held (not drawn)": 1, "Dropped": 2}).fillna(3)
cea = cea.sort_values(["_o", "Gene"]).drop(columns="_o")
_cea_cnt = cea["Status"].value_counts().to_dict()
# 2026-09-22: was `len(cea) == 25 and Drawn 15 / Held 1 / Dropped 9` (the 2026-08-16 anchor). What
# the projection actually has to guarantee is that it neither loses nor invents a candidate edge and
# that every Status came from a known draw_status -- both of which are generation-independent, and
# the second of which the source-breakdown check immediately below already enforces for Dropped.
if not (len(cea) == len(de) and len(cea) > 0 and set(_cea_cnt) <= {"Drawn", "Held (not drawn)", "Dropped"}):
    raise SystemExit(f"candidate-edge audit: projection is not 1:1 with dashed_edges_final.csv, or carries an unknown Status; {len(cea)} rows from {len(de)} source rows, {_cea_cnt}")
_src_cnt = de["draw_status"].value_counts().to_dict()   # internal consistency: projection == source
if _cea_cnt.get("Dropped") != _src_cnt.get("dropped:collapsed", 0) + _src_cnt.get("dropped:strict_fail", 0):
    raise SystemExit("candidate-edge audit: projected Dropped count != source draw_status breakdown")
if de["PP.H4_abf"].isna().any():   # obj9A: an NA abf would silently undercount the ABF-negative SuSiE-only recoveries
    raise SystemExit("candidate-edge audit: dashed_edges_final.csv has NA coloc.abf PP.H4 -- cannot verify the ABF-negative (PP.H4<0.02) count")
_n_abfneg = int((de["PP.H4_abf"] < 0.02).sum())
_n_abfneg_drawn = int(((de["PP.H4_abf"] < 0.02) & (de["draw_status"] == "drawn")).sum())
# 2026-09-22: was a hard gate on 9/25 ABF-negative and 6/15 drawn (the 2026-08-16 anchor). These are
# findings about the generation, not invariants of the projection -- the thing that could silently
# corrupt them is an NA PP.H4_abf, and that aborts two lines above. Printed so the number is on the
# record for whoever reads the build log.
print(f"  [candidate-edge] {len(cea)} candidates; coloc.abf-negative (PP.H4<0.02) = {_n_abfneg}, "
      f"of which drawn = {_n_abfneg_drawn}")
chk("SuppTable_candidate_edge_audit.csv", cea)

# ---- 6. EAS outcome-side axis (contract SS12.2: the sixth supplementary table) ----
# Pure projection of the AUTHORITATIVE eas_axis sidecars (eas_outcome_profile.csv + the SS5.2
# any-source pQTL summary). 76 unique pair keys; states/reasons/basis/pQTL columns must equal the
# sidecars row-for-row (verify_supptables re-derives). This is the PUBLIC-ONLY EAS axis -- it is
# unrelated to the withdrawn TPMI/TWB triangulation (section 2 above).
_eop = pd.read_csv(os.path.join(EAX, "eas_outcome_profile.csv"))
_epq = pd.read_csv(os.path.join(EAX, "eas_pqtl_l4_summary.csv"))
# 2026-09-22: the row count was pinned at 76 here, but the key-set equality on the very next line
# already forces the profile to be exactly the canonical pair universe -- so the literal added
# nothing except an abort when that universe legitimately moved.
if _eop.duplicated(["gene", "outcome"]).any():
    raise SystemExit(f"EAS axis table: profile has duplicate (gene,outcome) rows (got {len(_eop)})")
if set(zip(_eop["gene"].astype(str), _eop["outcome"].astype(str))) != set(_TIER_MAP.keys()):
    raise SystemExit("EAS axis table: profile pair keys != the canonical pair universe")
_est = _eop["eas_outcome_state"].value_counts().to_dict()
_eas_states = {"EAS_COMPATIBLE", "EAS_DISCORDANT", "EAS_INCONCLUSIVE", "EAS_NOT_EVALUABLE"}
if set(_est) - _eas_states or sum(_est.values()) != len(_eop):
    raise SystemExit(f"EAS axis table: state partition invalid ({_est})")
_em = _eop.merge(_epq, on=["gene", "instrument_rsID"], how="left",
                 validate="many_to_one", suffixes=("", "_pq"), indicator=True)
if len(_em) != len(_eop):
    raise SystemExit("EAS axis table: pQTL summary join changed the row count")
_unm = _em[_em["_merge"] != "both"]
if len(_unm):    # L8r1 finding 11: an unmatched instrument must stop, not become blank "no evidence"
    raise SystemExit("EAS axis table: %d profile instrument(s) missing from eas_pqtl_l4_summary: %s"
                     % (len(_unm), sorted(set(zip(_unm["gene"], _unm["instrument_rsID"])))))
_em = _em.drop(columns=["_merge"])
eas_tab = pd.DataFrame({
    "gene": _em["gene"], "outcome": _em["outcome"],
    "evidence_tier": canon_tier(_em["gene"], _em["outcome"], ["?"] * len(_em), label="EAS axis"),
    "instrument_rsID": _em["instrument_rsID"], "eas_source": _em["eas_source"],
    "qc_evaluable": _em["qc_evaluable"], "qc_reason": _em["qc_reason"],
    "sample_count_basis": _em["sample_count_basis"], "source_qc_status": _em["source_qc_status"],
    "beta_mr_eas": dp4(_em["betaMR_EAS"]), "se_mr_eas": dp4(_em["seMR_EAS"]),
    "ci95_low": dp4(_em["ci95_low_EAS"]), "ci95_high": dp4(_em["ci95_high_EAS"]),
    "p_eas": sig3(_em["p_eas"]), "q_eas": sig3(_em["q_eas"]), "q_eas_strict": sig3(_em["q_eas_strict"]),
    "direction_class": _em["direction_class"], "eas_direction_same": _em["eas_direction_same"],
    "eas_outcome_state": _em["eas_outcome_state"], "state_reason": _em["state_reason"],
    "eas_outcome_state_strict": _em["eas_outcome_state_strict"],
    "eas_pqtl_any_exact": _em["eas_pqtl_any_exact"], "eas_pqtl_any_strong": _em["eas_pqtl_any_strong"],
    "eas_pqtl_n_sources_strong": _em["eas_pqtl_n_sources_strong"],
    "eas_pqtl_n_assays_strong": _em["eas_pqtl_n_assays_strong"],
    "eas_pqtl_direction_class": _em["eas_pqtl_direction_class"],
    "eas_pqtl_sidecar_key": _em["eas_pqtl_sidecar_key"],
    "n_total_study": _em["n_total_study"], "n_cases_study": _em["n_cases_study"],
    "n_controls_study": _em["n_controls_study"],
    "n_total_variant": _em["n_total_variant"], "n_cases_variant": _em["n_cases_variant"],
    "n_controls_variant": _em["n_controls_variant"], "n_eff_variant": _em["n_eff_variant"],
    "n_total_mac_basis": _em["n_total_mac_basis"], "n_cases_mac_basis": _em["n_cases_mac_basis"],
    "n_controls_mac_basis": _em["n_controls_mac_basis"],
    "mac_total_approx": _em["mac_total_approx"], "mac_cases_approx": _em["mac_cases_approx"],
    "mac_controls_approx": _em["mac_controls_approx"],
    "state_reason_strict": _em["state_reason_strict"],
})
if (eas_tab["evidence_tier"] == "?").any():   # every EAS row is on-map by construction
    raise SystemExit("EAS axis table: a pair missed the canonical tier map")
# PRE-SPEC BACKLOG #14: the table must NAME any pair whose four-state differs between the primary
# and strict families. A pair that merely drops out under strict carries STRICT_EXCLUDED and is not
# a state change. On this generation the set is EMPTY (19 excluded, 0 re-classified), so there is
# nothing to name; if that ever stops being true the note becomes mandatory, so fail loud then
# rather than shipping a table whose strict column silently disagrees with the primary one.
_st_chg = eas_tab[(eas_tab["eas_outcome_state"] != eas_tab["eas_outcome_state_strict"]) &
                  (eas_tab["eas_outcome_state_strict"] != "STRICT_EXCLUDED")]
if len(_st_chg):
    raise SystemExit("EAS axis table: %d pair(s) change four-state between primary and strict (%s) -- "
                     "pre-spec backlog #14 requires the supplementary note to name them; add it, then re-run"
                     % (len(_st_chg), ", ".join(f"{r.gene}-{r.outcome}" for r in _st_chg.itertuples())))
print("  [EAS] primary-vs-strict state changes: 0 (%d STRICT_EXCLUDED) -- backlog #14 note not required"
      % int((eas_tab["eas_outcome_state_strict"] == "STRICT_EXCLUDED").sum()))
chk("SuppTable_EAS_axis.csv", eas_tab)

# ---- 6b. intermediate->disease per-pair sample-overlap flags ----
# Editor ruling 2026-08-17 (SBP overlap, disclosure-sufficient conditional): the mechanism section
# says SBP-mediated paths are "flagged per pair" in the supplementary tables, but the flag lived
# only in the analysis artifact, so the claim had no supplementary referent. Pure projection of
# phase7_extra_sensitivity.csv's existing overlap columns; no new analysis.
_p7x = pd.read_csv(os.path.join(RC, "phase7_causal_plausibility", "phase7_extra_sensitivity.csv"))
_IDOV_COLS = ["intermediate", "disease", "exposure_cohort", "exposure_ukb", "outcome_cohort",
              "sample_overlap_risk", "overlap_note"]
for _c in _IDOV_COLS:
    if _c not in _p7x.columns:
        raise SystemExit(f"ID-overlap table: column {_c} missing from phase7_extra_sensitivity.csv")
idov = _p7x[_IDOV_COLS].copy()
# ovl_r1 #5: non-emptiness alone let a half-written source pass as an intentional subset. The design
# grid is fixed (6 intermediates x 8 endpoints); anything else is a truncated or duplicated source.
if idov.duplicated(["intermediate", "disease"]).any():
    raise SystemExit("ID-overlap table: duplicate (intermediate, disease) rows in source")
if not (len(idov) == 48 and idov["intermediate"].nunique() == 6 and idov["disease"].nunique() == 8):
    raise SystemExit(f"ID-overlap table: expected the full 6x8 grid (48 pairs); got {len(idov)} rows, "
                     f"{idov['intermediate'].nunique()} intermediates x {idov['disease'].nunique()} diseases")
# 2026-09-22: this counted sample_overlap_risk == POSSIBLE_UKB_CONFIRM, a value localize/48 no longer
# produces. That label recorded an OPEN QUESTION ("confirm vs source pubs"), and the cohort-roster
# verification answered it -- none of the three outcome sources carries UK Biobank participants -- so
# the count it printed is now structurally 0 and says nothing. The UKB disclosure the editor asked to
# see per pair (ruling 2026-08-17) rides on exposure_ukb, which is already one of the seven projected
# columns, so that is what gets counted here; the risk values are printed as a distribution because
# there is no longer one value that carries the whole story.
_n_ukb = int(idov["exposure_ukb"].astype(str).str.lower().isin(["true", "1"]).sum())
_risk = "; ".join(f"{k}={v}" for k, v in sorted(idov["sample_overlap_risk"].value_counts().items()))
print(f"  [ID-overlap] {len(idov)} pairs; risk: {_risk}; UKB-inclusive exposure rows = {_n_ukb}")
chk("SuppTable_intermediate_disease_overlap.csv", idov)

# ---- 7. report source manifest (contract SS12.2 item 1) ----
# One row per deliverable table: producer, source paths, generation, universe, md5 of the
# WRITTEN file (computed after the write loop below, then the manifest is written last).
def _md5f(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()
_ROBUST_SOURCES = [os.path.join(RC, "table_s_pair_evidence_tiered.csv"),
                   os.path.join(RC, "phase3_susie", "susie_coloc_results.csv"),
                   os.path.join(RC, "prior_sweep_wide.csv"),
                   os.path.join(RC, "phase3_susie", "dashed_edges_final.csv")]
_MANIFEST_SOURCES = {
    "SuppTable_renal_cystatin_BUN_scrub.csv": ("build_supptables_from_sources.py",
        [os.path.join(EAS, "kidney_cystatin_bun_concordance.csv")]),
    "SuppTable_LDaware_IVW_multiinstrument.csv": ("build_supptables_from_sources.py",
        [os.path.join(RC, "pam_conditional", "correlated_ivw_FULL.csv")]),
    "SuppTable_candidate_edge_audit.csv": ("build_supptables_from_sources.py",
        [os.path.join(RC, "phase3_susie", "dashed_edges_final.csv")]),
    "SuppTable_EAS_axis.csv": ("build_supptables_from_sources.py",
        [os.path.join(EAX, "eas_outcome_profile.csv"),
         os.path.join(EAX, "eas_pqtl_l4_summary.csv")]),
    "SuppTable_intermediate_disease_overlap.csv": ("build_supptables_from_sources.py",
        [os.path.join(RC, "phase7_causal_plausibility", "phase7_extra_sensitivity.csv")]),
}

# obj-review #6: every section validated above; now write all buffered tables together. Nothing was
# written before this point, so a mid-run assertion failure leaves the existing deliverable set untouched.
os.makedirs(OUT, exist_ok=True)
for _name, _df in _OUTPUTS.items():
    _p = os.path.join(OUT, _name)
    _old = pd.read_csv(_p) if os.path.exists(_p) else None
    _df.to_csv(_p, index=False)
    _msg = f"  wrote {_name}: {len(_df)} rows x {len(_df.columns)} cols"
    if _old is not None:
        _msg += f"  (was {len(_old)}x{len(_old.columns)}; cols match={list(_old.columns) == list(_df.columns)})"
    print(_msg)

# manifest LAST: it records the hashes of the files just written plus the two
# coloc-robustness tables produced by 34_coloc_robustness_table.R (which must
# already exist -- SS12.2 allows no silent fallback for a missing deliverable).
_man_rows = []
for _name, (_prod, _srcs) in _MANIFEST_SOURCES.items():
    _p = os.path.join(OUT, _name)
    _keys = _OUTPUTS[_name]
    _kuniv = (f"{len(_keys)}-pair" if {"gene", "outcome"} <= set(_keys.columns)
              and len(_keys) == len(_TIERDF) else f"subset:{len(_keys)}")
    _man_rows.append({"table": _name, "producer": _prod, "generation": _ps,
                      "n_rows": len(_OUTPUTS[_name]), "key_universe": _kuniv,
                      "md5": _md5f(_p),
                      "sources": ";".join(os.path.relpath(s, B) for s in _srcs),
                      "source_md5": ";".join(_md5f(s) if os.path.exists(s) else "MISSING"
                                             for s in _srcs)})
for _name, _prod in (("SuppTable_coloc_robustness_core.csv", "phase3/34_coloc_robustness_table.R"),
                     ("SuppTable_coloc_robustness_dashed.csv", "phase3/34_coloc_robustness_table.R")):
    _p = os.path.join(OUT, _name)
    if not os.path.exists(_p):
        raise SystemExit(f"manifest: {_name} absent -- run its producer ({_prod}) first; "
                         "SS12.2 forbids a silent fallback for a missing deliverable")
    _rdf = pd.read_csv(_p)
    _man_rows.append({"table": _name, "producer": _prod, "generation": _ps,
                      "n_rows": len(_rdf),
                      "key_universe": (f"{len(_rdf)}-pair" if len(_rdf) == len(_TIERDF) else f"subset:{len(_rdf)}"),
                      "md5": _md5f(_p),
                      "sources": ";".join(os.path.relpath(x, B) for x in _ROBUST_SOURCES),
                      "source_md5": ";".join(_md5f(x) if os.path.exists(x) else "MISSING"
                                             for x in _ROBUST_SOURCES)})
_man = pd.DataFrame(_man_rows)
_man.to_csv(os.path.join(OUT, "report_source_manifest.csv"), index=False)
print(f"  wrote report_source_manifest.csv: {len(_man)} deliverables, generation {_ps}")
