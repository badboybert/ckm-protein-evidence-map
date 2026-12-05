# -*- coding: utf-8 -*-
"""Stage 7 A2.2 (written 2026-10-21; S2-D47, S2-D48, S2-D50, S2-D54, S2-D55): ledger rows L543-L548.

Executed by S1R1_build_ledger.py in ITS namespace (add, rel, ROWS, pd, np, V3, CKM, HERE, EXT_CHECKS ... are available). Every name defined here starts with s7_.
Registered AFTER ext_r2_stage6.py (EXT_RANGES order = execution order): it reads rows built earlier, namely L010, L011, L252, L326 (base), L668 (ext_r2_release.py) and L970 (ext_r2_stage1.py).
Rows (ids allocated in this order and asserted):
  L543 proxy pairs among the 81 [count, min r2, max r2]          <- R1_stage1/S1R1_R2_08_proxy_record/proxy_record.tsv (written by w8_proxy_record.py, which asserts the Wald ratios against mr_all_results)
  L544 ABO-T2D Wald ratio at the lead and at the proxy            <- proxy_record.tsv (own-derived ratios; no provider beta is read here)
  L545 CCND2-T2D Steiger variance explained [r2_exp, r2_out]      <- paper3_deposit_request_v5/.../steiger_results.csv (z and p asserted equal to L970)
  L546 post hoc extension: two exploratory Fisher tests + 2x2     <- R2_rewrite/posthoc/P31R_posthoc_results.tsv (the tables) with the log's printed p asserted equal to the recomputed p
  L547 Wang JH 2025 overlap counts                                <- R1_stage1/S1R1_R2_09_wang2025_overlap/wang2025_overlap.tsv
  L548 CLSA per-file sample size [arginine, ornithine]            <- R2_rewrite/review_R2/ext_gcst_meta/GCST90200372 / GCST90200404 main-meta.yaml (+ harmonised)
NOTHING IS TYPED: every value is read (or recomputed from read values by the function the generating script used) from a source whose md5 is pinned here; a changed md5 stops the build ("do not re-pin,
report"). Each display is built from the value. No row is load-bearing (the flag is left empty, as for the Stage 6 new rows); the independent check of each is stated in EXT_CHECKS.
"""
import csv as s7_csv, io as s7_io, json as s7_json, os as s7_os, re as s7_re, hashlib as s7_hl

s7_csv.field_size_limit(10 ** 9)
s7_LED = {r["id"]: r for r in ROWS}
s7_val = lambda i: s7_json.loads(s7_LED[i]["value"])
s7_P = lambda *a: s7_os.path.join(V3, *a)


def s7_rows(p, delim=","):
    with s7_io.open(p, encoding="utf-8", newline="") as fh:
        return list(s7_csv.DictReader(fh, delimiter=delim))


def s7_pin(path, want):
    h = s7_hl.md5(open(path, "rb").read()).hexdigest()
    assert h == want, "source md5 differs from the pinned one (%s): %s vs %s; do not re-pin, report" % (path, h, want)
    return h


def s7_alloc(expected):
    cid = "L%d" % s7_next[0]
    s7_next[0] += 1
    assert cid == expected, "allocated %s, expected %s" % (cid, expected)
    return cid


s7_next = [543]

# ---------------------------------------------------------------------------------------------------------------- L543, L544: the proxy record
s7_PR = s7_P("R1_stage1", "S1R1_R2_08_proxy_record", "proxy_record.tsv")
s7_hpr = s7_pin(s7_PR, "ef2af6e512db8981924edd72d1efe724")
s7_TI = s7_P("v3.2", "_engine_root", "results", "phase4_annotation", "table_s_pair_evidence_tiered.csv")
s7_MR = s7_P("V4", "source_data", "tables_from_rds", "phase2_mr_screen__mr_all_results.csv")
s7_hti, s7_hmr = s7_pin(s7_TI, "b7f678ee986e7b57b6afb6b550725195"), s7_pin(s7_MR, "2d54dadda4da121a55bef600d6b00095")
s7_pr = s7_rows(s7_PR, "\t")
s7_tier = s7_rows(s7_TI)
s7_mrm = {}
for s7_r in s7_rows(s7_MR):
    s7_mrm.setdefault((s7_r["gene"], s7_r["outcome_name"]), []).append(s7_r)
assert len(s7_tier) == s7_val("L010") == 81
assert all(len(s7_mrm.get((s7_r["gene"], s7_r["outcome"]), [])) == 1 for s7_r in s7_tier)
s7_anyp = sorted("%s-%s" % (s7_r["gene"], s7_r["outcome"]) for s7_r in s7_tier if s7_mrm[(s7_r["gene"], s7_r["outcome"])][0]["any_proxy"] == "TRUE")
assert sorted(s7_r["pair"] for s7_r in s7_pr) == s7_anyp, (sorted(s7_r["pair"] for s7_r in s7_pr), s7_anyp)
assert len(s7_pr) == len(s7_anyp) == s7_val("L668") == 5, "the proxy record, the 81-pair any_proxy count and L668 differ"
s7_r2 = [float(s7_r["r2_with_lead"]) for s7_r in s7_pr]
s7_v543 = [len(s7_pr), min(s7_r2), max(s7_r2)]
s7_src_pr = "V3/R1_stage1/S1R1_R2_08_proxy_record/proxy_record.tsv (md5 %s), written by w8_proxy_record.py from the saved LD-proxy table, the instruments file and the outcome files" % s7_hpr
s7_chk_pr = ("DERIVED: proxy_record.tsv is written by w8_proxy_record.py, which asserts each proxy Wald ratio equals the executed MR estimate in mr_all_results within 1e-6 (observed 1e-16), equals the earlier hand-typed "
             "draft, and that the proxy ids and r2 equal the screen's own proxy_snps; the count is asserted here equal to L668 and to the any_proxy count among the 81 pairs (tiered table x mr_all_results); one build reader")
s7_id = s7_alloc("L543")
add(s7_id, "R2 Stage 7 A2.2 proxy record (S2-D47; used in AF1 Table S3, Methods)",
    "pairs of the 81 whose outcome association was read at an LD proxy of the lead [count; smallest and largest r2 between lead and proxy]",
    s7_v543, "%d (r2 %.3f to %.3f)" % (s7_v543[0], s7_v543[1], s7_v543[2]), s7_src_pr, "row count; min and max of column r2_with_lead", "[D]", "",
    note="Asserted equal to L668 and to the any_proxy count among the 81 pairs. The pairs are listed in proxy_record.tsv. r2 is the 1000 Genomes European (503) PLINK in-phase value of the saved LD table.")
EXT_CHECKS[s7_id] = s7_chk_pr
s7_abo = next(s7_r for s7_r in s7_pr if s7_r["pair"].startswith("ABO-") and s7_r["wald_at_lead"] != "" and "T2D" in s7_r["pair"])
assert s7_abo["lead_in_outcome_file"].startswith("yes, as ")
s7_v544 = [float(s7_abo["wald_at_lead"]), float(s7_abo["wald_at_proxy"])]
s7_id = s7_alloc("L544")
add(s7_id, "R2 Stage 7 A2.2 proxy record (S2-D47; used in AF1 Table S3, Methods)",
    "ABO-T2D Wald ratio from the outcome association at the lead (read under the label %s) and at the proxy %s [log-odds of T2D per SD of protein; FinnGen R10]" % (s7_abo["lead_in_outcome_file"][len("yes, as "):], s7_abo["proxy_rsid"]),
    s7_v544, "%.4f at the lead, %.4f at the proxy" % (s7_v544[0], s7_v544[1]), s7_src_pr, "pair == ABO-T2D; columns wald_at_lead, wald_at_proxy", "[D]", "",
    note="Own-derived ratios (outcome association aligned to the protein-raising allele, divided by the UKB-PPP effect of the lead). The lead rs505922 is in the FinnGen T2D file under another rsID, so the screen's rsID match missed it; the MEGASTROKE file lacks it (ABO-Stroke wald_at_lead is blank).")
EXT_CHECKS[s7_id] = s7_chk_pr

# ---------------------------------------------------------------------------------------------------------------- L545: CCND2-T2D Steiger
s7_ST = s7_P("paper3_deposit_request_v5", "files", "results", "repro_phase1_hg38", "steiger_results.csv")
s7_hst = s7_pin(s7_ST, "786a53ae83b183e4e0d8dba54f5a21e7")
s7_s = [s7_r for s7_r in s7_rows(s7_ST) if s7_r["gene"] == "CCND2" and s7_r["outcome_name"] == "T2D"]
assert len(s7_s) == 1
s7_s = s7_s[0]
assert s7_s["outcome_id"] == "FinnGen_R10_T2D" and s7_s["flag_reverse"] == "TRUE" and s7_s["steiger_class"] == "reverse"
s7_l970 = s7_val("L970")
assert [float(s7_s["steiger_z"]), float(s7_s["steiger_p"])] == s7_l970, (s7_s["steiger_z"], s7_s["steiger_p"], s7_l970)       # z -3.407, p 0.0007 as printed by L970
s7_v545 = [float(s7_s["r2_exp"]), float(s7_s["r2_out"])]
assert s7_v545[0] < s7_v545[1], "CCND2-T2D is the reverse-leaning pair: r2_exp must be below r2_out"
s7_id = s7_alloc("L545")
add(s7_id, "SM: grading (Steiger direction of CCND2-T2D)",
    "Steiger variance explained for CCND2-T2D [FinnGen R10 T2D, single-variant Wald ratio]: r2 of the instrument in the protein (UKB-PPP) and in T2D",
    s7_v545, "%s in the protein, %s in T2D" % (s7_s["r2_exp"], s7_s["r2_out"]),
    "V3/paper3_deposit_request_v5/files/results/repro_phase1_hg38/steiger_results.csv (md5 %s); row gene == CCND2, outcome_name == T2D" % s7_hst, "r2_exp, r2_out", "[R]", "",
    note="Saved precision (6 decimals, as the script rounds). z and p of the same row equal the values L970 prints (asserted). Settings record: V3/R1_stage1/S1R1_R2_10_steiger_record/steiger_settings.md.")
EXT_CHECKS[s7_id] = ("MATCH: r2_exp recomputed from the instrument's beta, SE and sample size with TwoSampleMR::get_r_from_bsen (steiger_settings.md section 3: 0.000729 equals the saved value); the same row's z and p equal L970 "
                     "(asserted here); one build reader for r2_out")

# ---------------------------------------------------------------------------------------------------------------- L546: post hoc, exploratory Fisher tests
from scipy.stats import fisher_exact as s7_fisher
s7_PH = s7_P("R2_rewrite", "posthoc", "P31R_posthoc_results.tsv")
s7_PL = s7_P("R2_rewrite", "posthoc", "P31R_posthoc.log")
s7_hph, s7_hpl = s7_pin(s7_PH, "f0b702a8c0cc00d51a1a198266db815e"), s7_pin(s7_PL, "0859524f580fc2e2dd3b987b71556b82")
s7_ev = s7_rows(s7_PH, "\t")
assert {"tier", "prior_robust", "same_sign", "cls"} <= set(s7_ev[0]) and len(s7_ev) == 28
s7_b = lambda x: {"True": True, "False": False}[x]
s7_ss = lambda rows: int(sum(s7_b(r["same_sign"]) for r in rows))
s7_nf = [r for r in s7_ev if r["tier"] != "Flagged"]
s7_fl = [r for r in s7_ev if r["tier"] == "Flagged"]
s7_rb = [r for r in s7_ev if s7_b(r["prior_robust"])]
s7_nr = [r for r in s7_ev if not s7_b(r["prior_robust"])]
s7_tab1 = [[s7_ss(s7_nf), len(s7_nf) - s7_ss(s7_nf)], [s7_ss(s7_fl), len(s7_fl) - s7_ss(s7_fl)]]
s7_tab2 = [[s7_ss(s7_rb), len(s7_rb) - s7_ss(s7_rb)], [s7_ss(s7_nr), len(s7_nr) - s7_ss(s7_nr)]]
s7_p1, s7_p2 = float(s7_fisher(s7_tab1)[1]), float(s7_fisher(s7_tab2)[1])             # the function and tables of P31R_posthoc_check.py l.110-115 (scipy fisher_exact, two-sided)
s7_log = s7_io.open(s7_PL, encoding="utf-8").read().splitlines()
s7_m1 = [s7_re.fullmatch(r"exploratory Fisher \(not Flagged vs Flagged, same sign\): (\[\[.*\]\]) p (\S+)", l) for l in s7_log]
s7_m2 = [s7_re.fullmatch(r"exploratory Fisher \(prior-robust vs not, same sign\): (\[\[.*\]\]) p (\S+)", l) for l in s7_log]
s7_m1, s7_m2 = [m for m in s7_m1 if m], [m for m in s7_m2 if m]
assert len(s7_m1) == len(s7_m2) == 1
assert s7_json.loads(s7_m1[0].group(1)) == s7_tab1 and s7_json.loads(s7_m2[0].group(1)) == s7_tab2, "the 2x2 tables read from the results table differ from the tables the log printed"
assert "%.3g" % s7_p1 == s7_m1[0].group(2) and "%.3g" % s7_p2 == s7_m2[0].group(2), "the recomputed p differs from the log's printed p (%.3g, %.3g vs %s, %s)" % (s7_p1, s7_p2, s7_m1[0].group(2), s7_m2[0].group(2))
s7_l252 = s7_val("L252")                                                               # ["Convergent", n, same sign, concordant, "Supported", ..., "Flagged", ...]
s7_tc = {}
for s7_t in ("Convergent", "Supported", "Flagged"):
    s7_d = [r for r in s7_ev if r["tier"] == s7_t]
    s7_tc[s7_t] = [len(s7_d), s7_ss(s7_d), sum(1 for r in s7_d if r["cls"] == "concordant")]
assert s7_l252 == ["Convergent"] + s7_tc["Convergent"] + ["Supported"] + s7_tc["Supported"] + ["Flagged"] + s7_tc["Flagged"], (s7_l252, s7_tc)
# D1 (main session, 2026-10-22): the display prints only stored leaves, in stored order, so the two p values come first; the per-group counts the
# text needs are in L252 (asserted above), and the 2x2 tables stay in the value as the record of what was tested.
s7_v546 = [s7_p1, s7_p2, s7_tab1, s7_tab2]
s7_id = s7_alloc("L546")
add(s7_id, "Results: external outcome checks (post hoc)",
    "Post hoc extension, exploratory Fisher tests on same sign in the external check (%d pairs): not Flagged vs Flagged, and prior-robust (conservative-prior PP.H4 >= 0.80) vs not [p by tier, p by prior band, then the two 2x2 tables (same sign, opposite sign) per group]" % len(s7_ev),
    s7_v546, "p = %.3g by tier; p = %.3g by conservative-prior band" % (s7_p1, s7_p2),
    "V3/R2_rewrite/posthoc/P31R_posthoc_results.tsv (md5 %s) with P31R_posthoc.log (md5 %s); tables and test as P31R_posthoc_check.py l.110-115" % (s7_hph, s7_hpl), "tier, prior_robust, same_sign; scipy.stats.fisher_exact two-sided", "[D]", "",
    note="Declared exploratory and post hoc. The log prints p at three significant figures only (%s, %s); the full-precision values are recomputed here by the generating script's own call from the results table and the log's printed p and tables are asserted equal. Per-tier counts equal L252 (asserted)." % (s7_m1[0].group(2), s7_m2[0].group(2)))
EXT_CHECKS[s7_id] = "MATCH: p recomputed with scipy.stats.fisher_exact from the saved results table and asserted equal to the log's printed p (3 s.f.) and tables; per-tier counts asserted equal to L252; one build reader"

# ---------------------------------------------------------------------------------------------------------------- L547: Wang JH 2025 overlap
s7_WG = s7_P("R1_stage1", "S1R1_R2_09_wang2025_overlap", "wang2025_overlap.tsv")
s7_hwg = s7_pin(s7_WG, "41fd32fbdc66ca89ff8b88fa98517b60")
s7_w = {r["key"]: int(r["value"]) for r in s7_rows(s7_WG, "\t")}
assert s7_w["our_pairs"] == s7_val("L010") and s7_w["our_proteins"] == s7_val("L011"), (s7_w["our_pairs"], s7_w["our_proteins"])
s7_wk = ["our_cv_pairs", "matched_pairs_strict", "matched_pairs_loose", "matched_convergent_loose", "kept_candidates_matched_yes", "shared_proteins_yes", "our_proteins_not_tested"]
s7_v547 = [s7_w[k] for k in s7_wk]
s7_id = s7_alloc("L547")
add(s7_id, "R2 Stage 7 A2.1 prior art (S2-D55; used in Background, Discussion)",
    "Wang JH 2025 (Cardiovasc Diabetol 24:312) SMR-supported rows against our map [our cardiovascular pairs; matched pairs strict; matched pairs loose; matched Convergent pairs (loose); kept candidates matched; our proteins also SMR-supported there; our proteins Wang did not test]",
    s7_v547, "%d cardiovascular pairs; %d strict, %d loose matches; %d Convergent; %d of the kept candidates; %d shared proteins; %d of our proteins not tested" % tuple(s7_v547),
    "V3/R1_stage1/S1R1_R2_09_wang2025_overlap/wang2025_overlap.tsv (md5 %s), written by w9_wang2025_overlap.R from Wang et al. Supplementary Table 7 (ext_wang2025/PROVENANCE.md)" % s7_hwg, "keys " + ", ".join(s7_wk), "[R]", "",
    note="Matching rule: gene symbol exact; CAD = CHD, MI or coronary atherosclerosis; stroke = any stroke, subtypes labelled; strict excludes ABO-Stroke (any-stroke row fails HEIDI), loose includes it through stroke subtypes. Wang JH 2025 shares the UKB-PPP protein data and, for CAD, the FinnGen I9_CHD outcome file, so agreement there is shared data, not corroboration. our_pairs and our_proteins equal L010 and L011 (asserted).")
EXT_CHECKS[s7_id] = "MATCH: R re-count (w9_wang2025_overlap.R) = independent Python re-count of the A2.1 agent (wf_facdd38d-f6d), 2026-10-21"

# ---------------------------------------------------------------------------------------------------------------- L548: CLSA per-file N
s7_GD = s7_P("R2_rewrite", "review_R2", "ext_gcst_meta")
s7_YM = {"GCST90200372_main-meta.yaml": "bbd9a334ebaaded1d62b73d7addf0c9d", "GCST90200372_harmonised-meta.yaml": "b9f6ced2fe26d60f6cf4536f3abe2b6f",
         "GCST90200404_main-meta.yaml": "580e6bf326c1e931c286c96eab4dde0f", "GCST90200404_harmonised-meta.yaml": "d4ea28f383635f4313af9d9a63ced13d"}
for s7_f, s7_h in s7_YM.items():
    s7_pin(s7_os.path.join(s7_GD, s7_f), s7_h)


def s7_ssz(f):
    t = s7_io.open(s7_os.path.join(s7_GD, f), encoding="utf-8").read()
    m = s7_re.findall(r"^\s*sample_size:\s*(\d+)\s*$", t, s7_re.M)
    assert len(m) == 1, (f, m)
    return int(m[0])


s7_n = {a: (s7_ssz("%s_main-meta.yaml" % a), s7_ssz("%s_harmonised-meta.yaml" % a)) for a in ("GCST90200372", "GCST90200404")}
assert all(v[0] == v[1] for v in s7_n.values()), s7_n                                    # main and harmonised metadata agree
s7_v548 = [s7_n["GCST90200372"][0], s7_n["GCST90200404"][0]]
assert max(s7_v548) <= s7_val("L326"), (s7_v548, s7_val("L326"))                         # per-file N does not exceed the cohort N the manuscript prints
s7_id = s7_alloc("L548")
add(s7_id, "Table S2: metabolites (CLSA, S2-D50)",
    "CLSA metabolite GWAS per-file sample size from the GWAS Catalog metadata [arginine GCST90200372; ornithine GCST90200404]",
    s7_v548, "%s (arginine), %s (ornithine)" % ("{:,}".format(s7_v548[0]), "{:,}".format(s7_v548[1])),
    "V3/R2_rewrite/review_R2/ext_gcst_meta/GCST90200372_main-meta.yaml (md5 %s) and GCST90200404_main-meta.yaml (md5 %s); harmonised files agree" % (s7_YM["GCST90200372_main-meta.yaml"], s7_YM["GCST90200404_main-meta.yaml"]),
    "sample_size", "[R]", "",
    note="Both at most the cohort N of L326 (asserted). The yaml files carry no unit or transformation field: the scale (ln, trimmed at 3 SD, standardised) rests on Chen et al. 2023 Methods (A2.1 record).")
EXT_CHECKS[s7_id] = "MATCH: main and harmonised GWAS Catalog metadata, raw bytes"
assert s7_next[0] == 549 and s7_next[0] - 1 <= 599
