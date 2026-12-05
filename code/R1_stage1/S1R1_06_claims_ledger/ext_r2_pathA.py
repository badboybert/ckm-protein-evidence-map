# -*- coding: utf-8 -*-
"""Path A step 4a ledger rows (written 2026-11-28; USER "Yes, start 4a"): rows L600-L649, the counts and values the Path A text will print.

Executed by S1R1_build_ledger.py in ITS namespace (add, ROWS, V3, EXT_CHECKS, sci ... are available). Every name defined here starts with pA_.
Registered AFTER ext_r2_item10.py: it reads base rows (L010, L011, L014, L076, L080, L208, L245, L250), ext_r2_stage1.py rows (L731-L734, L805, L806,
L896-L903, L915, L941, L985, L987) and ext_r2_item10.py rows (L549-L552, L562).
Scope (USER step 3 message and the change map cowriter/in/S2_DRAFTS_2026-11-28_CHANGE_MAP.md md5 e8ffc208): the coverage counts under the seven cell rules the
USER confirmed (U39), each check's sign-agreement count beside its resolved count, the pairs with no resolved result under three column sets, the per-signal
ratios at DPEP1 and UMOD, TGFB1's standard errors and p values, the second-signal instrument strengths, the ARG1 ornithine rows, the PAM rows, and the novelty,
shortlist and intermediate-trait rows the facts table (r3) had as "none yet".
Sources, md5 pinned below (a changed md5 stops the build: do not re-pin, report). Every value is read from its source here; where a second copy exists (the step 2
coverage table, an existing ledger row, the facts table r3, the figure data file) the two are asserted equal.
Rows marked "post hoc, descriptive" were tabulated after the results they describe were read (U32). No row is load-bearing (as for the item 10 rows).
"""
import csv as pA_csv, io as pA_io, json as pA_json, os as pA_os, re as pA_re, hashlib as pA_hl, math as pA_math, statistics as pA_stat
import collections as pA_col
import openpyxl as pA_xl

pA_LED = {r["id"]: r for r in ROWS}
pA_val = lambda i: pA_json.loads(pA_LED[i]["value"])
pA_Z = 1.959964                                     # the constant of item 10 (i10_04_summarise.py) and of the UMOD figure frame
pA_RV = pA_os.path.join(V3, "R2_rewrite", "review_R2")
pA_I10 = pA_os.path.join(V3, "R1_stage1", "S1R1_R2_17_item10")
pA_G5 = pA_os.path.join(pA_RV, "reposition_2026-11-22", "facts_r3_build_2026-11-27", "gap5_2026-11-27")
pA_SRCS = {
    "AF1": (("R2_rewrite", "submission_2026-11-14", "Additional_file_1.xlsx"), "c5b7a43d3fc36a538cfac010bf98d238"),
    "KID": (("V4", "supp_tables", "SuppTable_renal_cystatin_BUN_scrub.csv"), "1bf2bb67225d1b7381fef813a3ed984e"),
    "EAS": (("V4", "supp_tables", "SuppTable_EAS_axis.csv"), "ec9ac5c43b5439e6c9ea55d67c497d5b"),
    "I10": (("R1_stage1", "S1R1_R2_17_item10", "ITEM10_RESULTS.tsv"), "778d74dda39ea0980a3b40080656a958"),
    "I10PY": (("R1_stage1", "S1R1_R2_17_item10", "i10_04_summarise.py"), "f5979f846798b09451f08ff12ce48021"),
    "COV": (("R2_rewrite", "review_R2", "reposition_2026-11-22", "pathA_step2_2026-11-28", "STEP2_COVERAGE_PROPOSED.tsv"), "29e1ace718ee4bcc2347d114ab683eaf"),
    "R3": (("R2_rewrite", "review_R2", "reposition_2026-11-22", "cowriter", "out", "FACTS_FROZEN_EVIDENCE_2026-11-27_r3.tsv"), "a4fcabb5460f9783bab3810bc01de825"),
    "TG": (("R1_stage1", "S1R1_R2_02_tgfb1", "results.tsv"), "306bf3a7821495f1b3f7369d73df81e7"),
    "DP": (("R1_stage1", "S1R1_R2_05_dpep1", "results.tsv"), "ef11ffa688693bd6ef4528fcb8a5f412"),
    "UM": (("R1_stage1", "S1R1_R2_06b_renal_d_umod", "work", "umod", "umod_signal_se.tsv"), "80d6986b4ff3cb97a26efa9a27194b1a"),
    "UMF": (("R2_rewrite", "figures", "data", "Figure_3", "umod_signal_ratios_se.tsv"), "b3a2589f187166b2a74a4b4b1ef68562"),
    "BR": (("V4_local", "source_data", "l3_metabolite", "bridge_screen_results.csv"), "98026ff43a10a2e7b3f3b79467577b57"),
    "ARG": (("R1_stage1", "S1R1_R2_04a_arg1grid", "results.tsv"), "f4c5104dce1f1822448a6a7bdced1636"),
    "TC": (("R2_rewrite", "review_R2", "item2_tally_2026-11-26", "tally", "COUNTS.tsv"), "1ca4ab1361af96cf7b9bfc118e2829a4"),
    "TP": (("R2_rewrite", "review_R2", "item2_tally_2026-11-26", "tally", "PAIR_SUMMARY.tsv"), "4d2ef965dc37221edb1b426fcc3f4d92"),
    "TR": (("R2_rewrite", "review_R2", "item2_tally_2026-11-26", "TALLY_RESULT.md"), "81bbc402053756f1cd0b97241ebc9115"),
    "SL": (("R2_rewrite", "review_R2", "item4_druggability_2026-11-26", "ITEM4_SHORTLIST.tsv"), "c47eead34d683d42887d77a95e4e8e80"),
    "IT": (("paper3_deposit_request_v4", "files", "results", "repro_phase1_hg38", "_fig_results", "phase6_integration", "strong_hits_intermediate.csv"),
           "973649da9f32b2aed5880e8bd84152f1"),
    "LD": (("R2_rewrite", "review_R2", "reposition_2026-11-22", "facts_r3_build_2026-11-27", "gap5_2026-11-27", "pam_ld503_2026-11-27.tsv"),
           "9f6835f8d26c5b91c10f950e446fb713"),
    "XML": (("R2_rewrite", "review_R2", "reposition_2026-11-22", "facts_r3_build_2026-11-27", "gap5_2026-11-27", "net", "pmc_efetch_PMC6237273.xml"),
            "1ea7c925d180a704ea80456635d25683"),
    "PS": (("R1_stage1", "S1R1_R2_17_item10", "work", "PAM-T2D", "signals.tsv"), "ad2be644ab382e159588f67531d15961"),
    "PR": (("R1_stage1", "S1R1_R2_17_item10", "work", "PAM-T2D", "res_main.tsv"), "203861484a66cfe632f6f1b5dc70b0dc"),
    # the 503-person panel's person list (its .bed, md5 543f92fb as the LD file's header names, is 2.9 GB: checked once on 2026-11-28, not at each build)
    "FAM": (("..", "paper 6", "analysis", "g1000_eur", "g1000_eur.fam"), "6935b96c7e6f2a8f6122a049969bd0b8"),
}
for pA_rs, pA_m in [("rs78408340", "2476062966b356165162b7998f42f303"), ("rs35658696", "cf8bb0bb6bf5bb2c257941500a12a516"),
                    ("rs149802978", "e0803354bca806f21adb673167efd996"), ("rs11742506", "8b24e967b1c62188aebf9db6a9f85e99"),
                    ("rs28794027", "b6ecb26604fe0a11cf245c4bb54b84c8")]:
    pA_SRCS["VEP_" + pA_rs] = (("R2_rewrite", "review_R2", "reposition_2026-11-22", "facts_r3_build_2026-11-27", "gap5_2026-11-27", "net",
                                "ens_vep_%s.json" % pA_rs), pA_m)
pA_P = {k: pA_os.path.join(V3, *p) for k, (p, m) in pA_SRCS.items()}
pA_H = {}
for pA_k, (pA_p, pA_m) in pA_SRCS.items():
    pA_h = pA_hl.md5(open(pA_P[pA_k], "rb").read()).hexdigest()
    assert pA_h == pA_m, "source md5 differs from the pinned one (%s): %s vs %s; do not re-pin, report" % (pA_P[pA_k], pA_h, pA_m)
    pA_H[pA_k] = pA_h[:8]
pA_S = lambda *ks: "; ".join("V3/%s (md5 %s)" % ("/".join(pA_SRCS[k][0]), pA_H[k]) for k in ks)
pA_SEC = "R2 Path A step 4a (counts and values for the Path A text; U34-U39)"
pA_next = [600]


def pA_alloc(expected):
    cid = "L%d" % pA_next[0]
    pA_next[0] += 1
    assert cid == expected, "allocated %s, expected %s" % (cid, expected)
    return cid


def pA_close(a, b, rel=1e-6, ab=0.0):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), ab)


def pA_tsv(p, delim="\t"):
    with pA_io.open(p, encoding="utf-8-sig", newline="") as fh:
        return list(pA_csv.DictReader(fh, delimiter=delim))


def pA_fmt(x, d):                                    # ASCII minus, as the existing displays (L731 "-0.332")
    return ("%." + str(d) + "f") % x


def pA_pair(s):                                      # "PAM–T2D", "PAM-T2D", "ABO~Stroke" -> ("PAM", "T2D")
    s = str(s).strip()
    for sep in ("–", "~"):
        if sep in s:
            a, b = s.split(sep)
            return (a.strip(), b.strip())
    a, b = s.rsplit("-", 1)
    return (a.strip(), b.strip())


pA_ps = lambda k: "%s-%s" % k
pA_R3 = {r["id"]: r for r in pA_tsv(pA_P["R3"])}


def pA_r3(fid, *subs):                               # the facts table r3 row carries each expected substring
    v = pA_R3[fid]["value"]
    for s in subs:
        assert s in v, ("facts r3 %s does not carry %r: %s" % (fid, s, v))


# ================================================================================================ coverage under the U39 cell rules
pA_wb = pA_xl.load_workbook(pA_P["AF1"], read_only=True, data_only=True)


def pA_sheet(s, first):
    rows = [list(r) for r in pA_wb[s].iter_rows(values_only=True)]
    hdr = rows[3]
    assert hdr[0] == first, (s, hdr[:3])
    return [dict(zip(hdr, r)) for r in rows[4:] if any(c not in (None, "") for c in r)]


pA_S3, pA_S5 = pA_sheet("S3", "Protein"), pA_sheet("S5", "Analysis")
pA_S7A, pA_S7B = pA_sheet("S7a", "Protein"), pA_sheet("S7b", "Analysis")
pA_MAP = [(r["Protein"], r["Outcome"]) for r in pA_S3]
assert len(pA_MAP) == len(set(pA_MAP)) == pA_val("L010") == 81 and len({g for g, _ in pA_MAP}) == pA_val("L011") == 62
pA_MS = set(pA_MAP)
pA_TIER = {(r["Protein"], r["Outcome"]): r["Evidence tier"] for r in pA_S3}
assert dict(pA_col.Counter(pA_TIER.values())) == pA_val("L014"), (pA_col.Counter(pA_TIER.values()), pA_val("L014"))
pA_BETA = {(r["Protein"], r["Outcome"]): float(r["MR estimate (log-odds per SD of protein; eGFR: eGFR*)"]) for r in pA_S3}
pA_ST = ("agree", "differ", "inconclusive", "not testable", "not applicable", "seen")
pA_COLS = ("external_outcome", "kidney_marker", "platform", "eas_protein", "eas_outcome", "eas_matched", "second_signal")
pA_C = {k: {} for k in pA_MAP}
pA_SIGN = {c: {} for c in pA_COLS}                   # pair -> True (same sign as discovery / as signal A) / False, where the check has a sign


def pA_put(col, k, st):
    assert k in pA_MS and st in pA_ST and col not in pA_C[k], (col, k, st)
    pA_C[k][col] = st


# C1 second outcome dataset: sheet S5 post hoc rows (all T2D and CAD pairs)
pA_ph = {pA_pair(r["Pair"]): r for r in pA_S5 if r["Analysis"] == "post hoc (all T2D and CAD pairs)"}
assert len(pA_ph) == 28 and set(pA_ph) <= pA_MS
pA_C1 = {"concordant": "agree", "directionally concordant": "inconclusive", "inconclusive": "inconclusive", "discordant": "differ"}
for pA_k in pA_MAP:
    if pA_k[1] not in ("T2D", "CAD"):
        pA_put("external_outcome", pA_k, "not applicable")
        continue
    pA_r = pA_ph[pA_k]                               # every T2D or CAD pair has a post hoc row (KeyError otherwise)
    pA_put("external_outcome", pA_k, pA_C1[pA_r["Classification"]])
    pA_s = (float(pA_r["External estimate (log-odds per SD of protein)"]) > 0) == (float(pA_r["Discovery estimate (log-odds per SD of protein)"]) > 0)
    assert pA_s == (pA_r["Classification"] in ("concordant", "directionally concordant")), (pA_k, pA_r["Classification"])
    assert pA_close(float(pA_r["Discovery estimate (log-odds per SD of protein)"]), pA_BETA[pA_k], 1e-9), pA_k
    pA_SIGN["external_outcome"][pA_k] = pA_s

# C2 second kidney marker: the current kidney file, cystatin C (same sign with p < 0.05 = agree; opposite with p < 0.05 = differ; else inconclusive)
pA_kr = pA_tsv(pA_P["KID"], ",")
pA_kp = {(r["gene"], r["outcome"]): r for r in pA_kr}
assert len(pA_kp) == len(pA_kr) and set(pA_kp) <= pA_MS
pA_TT = lambda v: str(v).strip().lower() == "true"
for pA_k in pA_MAP:
    if pA_k[1] not in ("eGFR", "CKD"):
        pA_put("kidney_marker", pA_k, "not applicable")
        continue
    pA_r = pA_kp[pA_k]                               # every kidney map pair is in the current file (KeyError otherwise)
    pA_same, pA_sig = pA_TT(pA_r["cys_dir_concordant"]), float(pA_r["cys_p"]) < 0.05
    assert pA_TT(pA_r["cys_concordant_and_sig"]) == (pA_same and pA_sig), pA_k
    pA_put("kidney_marker", pA_k, "agree" if pA_same and pA_sig else "differ" if pA_sig else "inconclusive")
    pA_SIGN["kidney_marker"][pA_k] = pA_same
pA_kg = pA_col.defaultdict(list)
for pA_r in pA_kr:
    pA_kg[pA_r["gene"]].append(pA_r)
pA_kprot = [len(pA_kg), sum(all(pA_TT(r["cys_dir_concordant"]) for r in v) for v in pA_kg.values()),
            sum(all(pA_TT(r["cys_concordant_and_sig"]) for r in v) for v in pA_kg.values())]

# C3 second platform: sheet S3 'Exposure-side corroboration'
pA_C3 = {"same direction": "agree", "opposite direction": "differ", "cohorts disagree": "inconclusive"}
pA_nt3 = pA_col.Counter()
for pA_r in pA_S3:
    pA_v = pA_r["Exposure-side corroboration"]
    pA_put("platform", (pA_r["Protein"], pA_r["Outcome"]), pA_C3.get(pA_v, "not testable"))
    if pA_v not in pA_C3:
        pA_nt3[pA_v] += 1
assert set(pA_nt3) == {"weak instrument", "not assayed", "no usable variant", "assays disagree"}, pA_nt3

# C4 East Asian pQTL lookup (instrument): the current East Asian axis table
pA_ev = {(r["gene"], r["outcome"]): r for r in pA_tsv(pA_P["EAS"], ",")}
assert set(pA_ev) == pA_MS
pA_LEAD = {(r["Protein"], r["Outcome"]): r["Lead variant"] for r in pA_S3}
assert all(pA_ev[k]["instrument_rsID"] == pA_LEAD[k] for k in pA_MAP)
for pA_k in pA_MAP:
    pA_r = pA_ev[pA_k]
    if not pA_TT(pA_r["eas_pqtl_any_exact"]) or not pA_TT(pA_r["eas_pqtl_any_strong"]):
        pA_put("eas_protein", pA_k, "not testable")
        continue
    pA_c = pA_r["eas_pqtl_direction_class"]
    assert pA_c in ("ALL_SAME", "ALL_OPPOSITE"), (pA_k, pA_c)
    pA_put("eas_protein", pA_k, "agree" if pA_c == "ALL_SAME" else "differ")
    pA_SIGN["eas_protein"][pA_k] = pA_c == "ALL_SAME"
pA_eg = pA_col.defaultdict(set)
for pA_k in pA_MAP:
    pA_r = pA_ev[pA_k]
    pA_eg[pA_k[0]].add((pA_r["eas_pqtl_any_exact"], pA_r["eas_pqtl_any_strong"], pA_r["eas_pqtl_direction_class"]))
assert all(len(v) == 1 for v in pA_eg.values()), "the lookup is protein-level: one state per protein"
pA_eg = {g: next(iter(v)) for g, v in pA_eg.items()}
pA_eprot = [len(pA_eg), sum(pA_TT(v[0]) for v in pA_eg.values()), sum(pA_TT(v[0]) and pA_TT(v[1]) for v in pA_eg.values()),
            sum(pA_TT(v[0]) and pA_TT(v[1]) and v[2] == "ALL_SAME" for v in pA_eg.values()),
            sum(pA_TT(v[0]) and pA_TT(v[1]) and v[2] == "ALL_OPPOSITE" for v in pA_eg.values())]
pA_epair_exact = sum(pA_TT(pA_ev[k]["eas_pqtl_any_exact"]) for k in pA_MAP)

# C5 East Asian outcome data: sheet S7a
pA_C5 = {"compatible": "agree", "discordant": "differ", "not significant": "inconclusive", "not evaluable": "not testable"}
pA_7a = {(r["Protein"], r["Outcome"]): r for r in pA_S7A}
pA_withheld = []
assert set(pA_7a) == pA_MS
for pA_k in pA_MAP:
    pA_r = pA_7a[pA_k]
    pA_put("eas_outcome", pA_k, pA_C5[pA_r["Outcome-side state"]])
    if pA_r["Evaluable"] == "yes":
        assert pA_r["Direction"] in ("same as European", "opposite to European"), (pA_k, pA_r["Direction"])
        pA_SIGN["eas_outcome"][pA_k] = pA_r["Direction"] == "same as European"
        pA_e = str(pA_r["East Asian estimate (log-odds per SD of protein; eGFR: eGFR*-oriented)"])
        if pA_e.startswith("withheld"):              # a restricted estimate (Section S-R13): the sign is the Direction column's alone
            pA_withheld.append(pA_k)
        else:
            assert ((float(pA_e) > 0) == (pA_BETA[pA_k] > 0)) == pA_SIGN["eas_outcome"][pA_k], (pA_k, pA_e, pA_BETA[pA_k], pA_r["Direction"])
    else:
        assert pA_r["Outcome-side state"] == "not evaluable", pA_k

# C6 East Asian instrument and outcome: sheet S7b ancestry-matched rows
pA_7b = {(r["Protein"], r["Outcome"]): r for r in pA_S7B if r["Analysis"] == "ancestry-matched"}
assert len(pA_7b) == 48 and set(pA_7b) <= pA_MS
pA_EST7B = [h for h in pA_7b[next(iter(pA_7b))] if str(h).startswith("MR estimate (per CKB protein unit")]
assert len(pA_EST7B) == 1
pA_calls = pA_col.Counter()
for pA_k in pA_MAP:
    pA_r = pA_7b.get(pA_k)
    if pA_r is None:
        pA_put("eas_matched", pA_k, "not testable")
        continue
    pA_c = pA_r["Colocalization call, default prior"]
    pA_calls[pA_c] += 1
    if pA_c.startswith("not testable"):
        pA_put("eas_matched", pA_k, "not testable")
        continue
    pA_s = (float(pA_r[pA_EST7B[0]]) > 0) == (pA_BETA[pA_k] > 0)
    pA_SIGN["eas_matched"][pA_k] = pA_s
    pA_put("eas_matched", pA_k, ("agree" if pA_s else "differ") if pA_c == "colocalized" else "inconclusive")

# C7 second signal: item 10
pA_I = {pA_pair(r["pair"]): r for r in pA_tsv(pA_P["I10"])}
assert len(pA_I) == 59 and set(pA_I) <= pA_MS
pA_C7 = {"differ": "differ", "no detectable difference": "agree", "inconclusive": "inconclusive"}
for pA_k in pA_MAP:
    pA_r = pA_I.get(pA_k)
    if pA_r is None:
        pA_put("second_signal", pA_k, "not testable")
    elif pA_r["status"] == "analysis set":
        pA_put("second_signal", pA_k, pA_C7[pA_r["cls"]])
        pA_SIGN["second_signal"][pA_k] = pA_r["opposite"] != "True"
        assert (pA_r["opposite"] == "True") == ((float(pA_r["kA"]) > 0) != (float(pA_r["kB"]) > 0)), pA_k
    elif pA_r["status"] == "already seen":
        pA_put("second_signal", pA_k, "seen")
    else:
        pA_put("second_signal", pA_k, "not testable")
assert all(len(v) == len(pA_COLS) for v in pA_C.values())

# the same cells as the step 2 coverage table (a separate implementation of the same rules, from the same sources)
pA_cov = {(r["protein"], r["outcome"]): r for r in pA_tsv(pA_P["COV"])}
assert set(pA_cov) == pA_MS
pA_diff = [(k, c, pA_C[k][c], pA_cov[k][c]) for k in pA_MAP for c in pA_COLS if pA_C[k][c] != pA_cov[k][c]]
assert not pA_diff, ("cells differ from the step 2 coverage table", pA_diff[:5])

pA_N = {c: pA_col.Counter(pA_C[k][c] for k in pA_MAP) for c in pA_COLS}
pA_RES = ("agree", "differ")
pA_TST = ("agree", "differ", "inconclusive")


def pA_cnt(c):
    n = pA_N[c]
    d = {s: n.get(s, 0) for s in pA_ST}
    d["tested"] = sum(n.get(s, 0) for s in pA_TST)
    d["resolved"] = sum(n.get(s, 0) for s in pA_RES)
    sg = pA_SIGN[c]
    d["sign_known"], d["same_sign"] = len(sg), sum(sg.values())
    return d


pA_CN = {c: pA_cnt(c) for c in pA_COLS}
# existing rows that count the same things
assert pA_val("L250")[:3] == [pA_CN["external_outcome"]["tested"], pA_CN["external_outcome"]["same_sign"], pA_CN["external_outcome"]["agree"]], pA_val("L250")
assert pA_val("L076")[:2] == [pA_CN["kidney_marker"]["tested"], pA_CN["kidney_marker"]["same_sign"]], pA_val("L076")
assert pA_val("L208")[:2] == [pA_kprot[1], pA_kprot[0]] and pA_val("L245") == [pA_kprot[2], pA_kprot[0]], (pA_val("L208"), pA_val("L245"), pA_kprot)
assert pA_LED["L080"]["display"] == "%d / %d / %d / %d / %d" % (pA_CN["eas_outcome"]["tested"], pA_CN["eas_outcome"]["agree"],
                                                                pA_CN["eas_outcome"]["inconclusive"], pA_CN["eas_outcome"]["differ"],
                                                                pA_CN["eas_outcome"]["not testable"]), pA_LED["L080"]["display"]
assert pA_LED["L987"]["display"].startswith("%d evaluable: %d same sign, %d opposite" % (pA_CN["eas_outcome"]["sign_known"], pA_CN["eas_outcome"]["same_sign"],
                                                                                         pA_CN["eas_outcome"]["sign_known"] - pA_CN["eas_outcome"]["same_sign"])), pA_LED["L987"]["display"]
assert [pA_val("L549")[0], pA_val("L550"), pA_val("L551"), pA_val("L552")] == [pA_CN["second_signal"]["tested"], pA_N["second_signal"]["differ"],
                                                                               pA_N["second_signal"]["agree"], pA_N["second_signal"]["inconclusive"]]
assert pA_val("L562")[5] == pA_N["second_signal"]["seen"]
pA_COVSRC = pA_S("AF1", "KID", "EAS", "I10") + "; asserted cell by cell equal to " + pA_S("COV")
pA_RULE = "U39 cell rules (step 2 note section 5; agree / differ / inconclusive / not testable / not applicable; item 10's already-seen pairs marked apart)"
pA_lst = lambda ks: [pA_ps(k) for k in sorted(ks)]
pA_CHK_COV = ("re-derived here from the source sheets and files under U39 and asserted equal, cell by cell, to the step 2 coverage table "
              "(a separate implementation from the same sources); counts asserted equal to the existing rows named in the note")

# L600 second outcome dataset
pA_c = pA_CN["external_outcome"]
add(pA_alloc("L600"), pA_SEC, "Coverage, second outcome dataset (association; sheet S5 post hoc rows, all T2D and CAD map pairs) under the %s: tested; agree; differ; "
    "inconclusive; not applicable (outcome not T2D or CAD); same sign as discovery among the tested" % pA_RULE,
    {"tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "inconclusive": pA_c["inconclusive"],
     "not_applicable": pA_c["not applicable"], "same_sign": pA_c["same_sign"], "pairs": 81},
    "%d tested: %d agree, %d differ, %d inconclusive (%d not applicable); %d of %d same sign" % (pA_c["tested"], pA_c["agree"], pA_c["differ"],
                                                                                              pA_c["inconclusive"], pA_c["not applicable"], pA_c["same_sign"], pA_c["tested"]),
    pA_COVSRC, "S5 Classification: concordant = agree; directionally concordant or inconclusive = inconclusive; discordant = differ; sign from the two estimate columns",
    "[R]", note="Same counts as L250 (asserted). 'Inconclusive' keeps the discovery sign at all but one pair (L253).")
# L601 second kidney marker
pA_c = pA_CN["kidney_marker"]
# verifier 4a Q11 point 2: CKD pairs repeat their eGFR pair's cystatin-C result; the one pair without the same sign
pA_kdup = sorted(g for g, v in pA_kg.items() if sorted(r["outcome"] for r in v) == ["CKD", "eGFR"])
for pA_g_ in pA_kdup:
    pA_kd2 = {r["outcome"]: r for r in pA_kg[pA_g_]}
    assert all(pA_kd2["CKD"][c] == pA_kd2["eGFR"][c] for c in ("SNP", "cys_b", "cys_p", "cys_dir_concordant", "egfrcrea_b")), pA_g_
assert pA_c["tested"] - len(pA_kdup) == pA_kprot[0], (pA_c["tested"], pA_kdup, pA_kprot)
pA_kopp = [r for r in pA_kr if not pA_TT(r["cys_dir_concordant"])]
assert len(pA_kopp) == pA_c["tested"] - pA_c["same_sign"] == 1 and float(pA_kopp[0]["cys_p"]) > 0.05, pA_kopp
add(pA_alloc("L601"), pA_SEC, "Coverage, second kidney marker (association; cystatin-C eGFR, current kidney file) under the %s: tested; agree (same sign, p < 0.05); "
    "differ (opposite sign, p < 0.05); inconclusive; not applicable (not an eGFR or CKD pair); same sign among the tested; by protein: proteins, same sign, "
    "same sign with p < 0.05" % pA_RULE,
    {"tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "inconclusive": pA_c["inconclusive"], "not_applicable": pA_c["not applicable"],
     "same_sign": pA_c["same_sign"], "proteins": pA_kprot[0], "proteins_same_sign": pA_kprot[1], "proteins_same_sign_p05": pA_kprot[2]},
    "%d tested: %d agree, %d differ, %d inconclusive; %d of %d same sign; by protein %d of %d same sign, %d of %d with p < 0.05" % (
        pA_c["tested"], pA_c["agree"], pA_c["differ"], pA_c["inconclusive"], pA_c["same_sign"], pA_c["tested"], pA_kprot[1], pA_kprot[0], pA_kprot[2], pA_kprot[0]),
    pA_COVSRC, "cys_dir_concordant, cys_p, cys_concordant_and_sig", "[R]",
    note="Pair counts equal L076; protein counts equal L208 and L245 (asserted). U39 decision 2: the cell uses same sign with p < 0.05, not SM11's sign-only rule; "
         "the cystatin-C GWAS draws mainly on UK Biobank, so it overlaps the protein data (step 2 note section 7 point 2). The %d CKD pairs (%s) repeat their "
         "eGFR pair's cystatin-C result (same SNP, cys_b and cys_p; asserted), so the %d tested pairs are %d independent results, one per protein; for a CKD "
         "pair, 'same sign' is the file's comparison of cystatin-C eGFR with creatinine eGFR, not with the CKD estimate. The one pair without the same sign, "
         "%s-%s, has cys_b %s (p %s): no detectable association, not an opposite estimate." % (
             len(pA_kdup), ", ".join(pA_kdup), pA_c["tested"], pA_kprot[0], pA_kopp[0]["gene"], pA_kopp[0]["outcome"], pA_kopp[0]["cys_b"], pA_kopp[0]["cys_p"]))
# L602 second platform
pA_c = pA_CN["platform"]
pA_dp = pA_lst(k for k in pA_MAP if pA_C[k]["platform"] == "differ")
add(pA_alloc("L602"), pA_SEC, "Coverage, second platform (instrument; sheet S3 'Exposure-side corroboration', deCODE and ARIC) under the %s: tested; agree (same direction); "
    "differ (opposite direction); inconclusive (cohorts disagree); not testable by reason; the 'differ' pairs" % pA_RULE,
    {"tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "inconclusive": pA_c["inconclusive"], "not_testable": pA_c["not testable"],
     "not_testable_by_reason": dict(sorted(pA_nt3.items())), "differ_pairs": pA_dp},
    "%d tested: %d agree, %d differ (%s), %d inconclusive; %d not testable" % (pA_c["tested"], pA_c["agree"], pA_c["differ"], ", ".join(pA_dp),
                                                                             pA_c["inconclusive"], pA_c["not testable"]),
    pA_COVSRC, "Exposure-side corroboration", "[R]",
    note="Sign agreement is the 'agree' cell here: the class needs F >= 10, and every assay row at F >= 10 had p <= 0.0137 (L031's note). U39 decision 3: "
         "'assays disagree' (ADAM15-eGFR) is not testable, as Section S-R10 counts it. Counted in pairs; L030-L032 count deCODE alone.")
# L603 East Asian pQTL lookup
pA_c = pA_CN["eas_protein"]
pA_de = pA_lst(k for k in pA_MAP if pA_C[k]["eas_protein"] == "differ")
add(pA_alloc("L603"), pA_SEC, "Coverage, East Asian pQTL lookup (instrument; JCTF or CKB Olink, current East Asian axis table) under the %s: pairs with the instrument in "
    "at least one source; pairs tested (F >= 10); agree (UKB-PPP direction in every source); differ (opposite in every source); not testable; and the same by "
    "protein [proteins; instrument present; F >= 10; same direction; opposite]" % pA_RULE,
    {"pairs_present": pA_epair_exact, "tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "not_testable": pA_c["not testable"],
     "differ_pairs": pA_de, "proteins": pA_eprot},
    "%d pairs tested (%d with the instrument present): %d agree, %d differ (%s), %d not testable; by protein: %d tested of %d (%d present), %d same direction, "
    "%d opposite" % (pA_c["tested"], pA_epair_exact, pA_c["agree"], pA_c["differ"], ", ".join(pA_de), pA_c["not testable"], pA_eprot[2], pA_eprot[0],
                     pA_eprot[1], pA_eprot[3], pA_eprot[4]),
    pA_COVSRC, "eas_pqtl_any_exact, eas_pqtl_any_strong, eas_pqtl_direction_class", "[R]",
    note="A protein-level result repeated on each of the protein's pairs (asserted: one state per protein). It tests the instrument, not the outcome; its CKB "
         "source is also the instrument source of the ancestry-matched analysis (L605). Sheet S7a printed none of these columns (step 2 note section 3).")
# L604 East Asian outcome data
pA_c = pA_CN["eas_outcome"]
add(pA_alloc("L604"), pA_SEC, "Coverage, East Asian outcome data (association; sheet S7a) under the %s: tested (evaluable); agree (compatible); differ (discordant); "
    "inconclusive (not significant); not testable (not evaluable); same sign as the European estimate among the tested" % pA_RULE,
    {"tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "inconclusive": pA_c["inconclusive"], "not_testable": pA_c["not testable"],
     "same_sign": pA_c["same_sign"]},
    "%d tested: %d agree, %d differ, %d inconclusive; %d not testable; %d of %d same sign" % (pA_c["tested"], pA_c["agree"], pA_c["differ"], pA_c["inconclusive"],
                                                                                        pA_c["not testable"], pA_c["same_sign"], pA_c["tested"]),
    pA_COVSRC, "Outcome-side state; Direction", "[R]",
    note="Same counts as L080 and L987 (asserted). Sign from S7a's Direction column; it was checked against the printed estimate at every evaluable pair "
         "except the %d whose estimate S7a withholds (Section S-R13: %s)." % (len(pA_withheld), ", ".join(pA_lst(pA_withheld))))
# L605 East Asian instrument and outcome (ancestry-matched)
pA_c = pA_CN["eas_matched"]
pA_inc = [k for k in pA_MAP if pA_C[k]["eas_matched"] == "inconclusive"]
pA_incc = pA_col.Counter(pA_7b[k]["Colocalization call, default prior"] for k in pA_inc)
pA_dm = pA_lst(k for k in pA_MAP if pA_C[k]["eas_matched"] == "differ")
add(pA_alloc("L605"), pA_SEC, "Coverage, East Asian instrument and outcome (association; sheet S7b ancestry-matched rows) under the %s: rows; tested; agree (colocalized, "
    "European sign); differ (colocalized, opposite sign); inconclusive by colocalization call; not testable; same sign as the European estimate among the tested; "
    "inconclusive pairs with the opposite sign" % pA_RULE,
    {"rows": len(pA_7b), "tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "differ_pairs": pA_dm, "inconclusive": pA_c["inconclusive"],
     "inconclusive_by_call": dict(sorted(pA_incc.items())), "not_testable": pA_c["not testable"], "same_sign": pA_c["same_sign"],
     "inconclusive_opposite_sign": sum(1 for k in pA_inc if not pA_SIGN["eas_matched"][k])},
    "%d tested: %d agree, %d differ (%s, colocalized with the opposite sign), %d inconclusive (%d of them with the opposite sign); %d not testable; %d of %d same sign" % (
        pA_c["tested"], pA_c["agree"], pA_c["differ"], ", ".join(pA_dm), pA_c["inconclusive"], sum(1 for k in pA_inc if not pA_SIGN["eas_matched"][k]),
        pA_c["not testable"], pA_c["same_sign"], pA_c["tested"]),
    pA_COVSRC, "Colocalization call, default prior; MR estimate (per CKB protein unit ...) against sheet S3's MR estimate", "[R]",
    note="U39 decision 4: a pair whose data favored distinct variants is inconclusive, not differ. Sign: S7b's estimate (eGFR sign-reversed) against S3's (eGFR*).")
# L606 second signal
pA_c = pA_CN["second_signal"]
pA_nt7 = pA_col.Counter("one candidate signal" if k not in pA_I else pA_I[k]["status"] for k in pA_MAP if pA_C[k]["second_signal"] == "not testable")
add(pA_alloc("L606"), pA_SEC, "Coverage, second signal (dependence on the instrument; item 10) under the %s: tested (analysis set); agree (no detectable difference); "
    "differ; inconclusive; not testable by reason; already seen (outside the counts); signal B with the same sign as signal A among the tested" % pA_RULE,
    {"tested": pA_c["tested"], "agree": pA_c["agree"], "differ": pA_c["differ"], "inconclusive": pA_c["inconclusive"], "not_testable": pA_c["not testable"],
     "not_testable_by_reason": dict(sorted(pA_nt7.items())), "seen": pA_c["seen"], "same_sign": pA_c["same_sign"]},
    "%d tested: %d agree, %d differ, %d inconclusive; %d not testable; %d already seen; signal B with signal A's sign at %d of %d" % (
        pA_c["tested"], pA_c["agree"], pA_c["differ"], pA_c["inconclusive"], pA_c["not testable"], pA_c["seen"], pA_c["same_sign"], pA_c["tested"]),
    pA_COVSRC + "; class rule " + pA_S("I10PY"), "status, cls, opposite", "[R]",
    note="Classes equal L549-L552 and the seen count L562 (asserted). U39 decision 5: here 'differ' means the estimate depends on the instrument, not an opposite sign.")

# L607-L609 pairs with no resolved (agree or differ) result
pA_SIX = ("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein")
pA_FIVE = ("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "second_signal")
pA_none = lambda cols: sorted(k for k in pA_MAP if not any(pA_C[k][c] in pA_RES for c in cols))
pA_n6, pA_n7, pA_n5 = pA_none(pA_SIX), pA_none(pA_COLS), pA_none(pA_FIVE)
add(pA_alloc("L607"), pA_SEC, "Map pairs with no resolved (agree or differ) result across the six association and instrument columns (second outcome dataset, second kidney "
    "marker, second platform, East Asian pQTL lookup, East Asian outcome data, East Asian instrument and outcome) [pairs; of; the pairs]",
    [len(pA_n6), 81, pA_lst(pA_n6)], "%d of 81" % len(pA_n6), pA_COVSRC, "no cell in agree or differ over the six columns", "[R]",
    note="One of three definitions (step 3 note section 4); the co-writer names the one the text uses.")
add(pA_alloc("L608"), pA_SEC, "Map pairs with no resolved (agree or differ) result across all seven coverage columns (the six of L607 and the second signal) [pairs; of; the pairs]",
    [len(pA_n7), 81, pA_lst(pA_n7)], "%d of 81" % len(pA_n7), pA_COVSRC, "no cell in agree or differ over the seven columns", "[R]",
    note="Item 10's already-seen pairs count as not resolved. Item 10's 'differ' counts as resolved here, and there it means the estimate depends on the "
         "instrument, not an opposite sign (L606).")
pA_t2 = sum(1 for k in pA_MAP if sum(pA_C[k][c] in pA_TST for c in pA_FIVE) >= 2)
pA_r2 = sum(1 for k in pA_MAP if sum(pA_C[k][c] in pA_RES for c in pA_FIVE) >= 2)
add(pA_alloc("L609"), pA_SEC, "The five coverage columns that read outcome data (second outcome dataset, second kidney marker, East Asian outcome data, East Asian instrument "
    "and outcome, second signal; already-seen pairs not counted): pairs with no resolved result; pairs tested at least twice (inconclusive counted); pairs with two "
    "or more resolved results",
    {"no_resolved": len(pA_n5), "tested_twice": pA_t2, "resolved_twice": pA_r2, "pairs": 81},
    "%d of 81 with no resolved result; %d tested at least twice; %d with two or more resolved results" % (len(pA_n5), pA_t2, pA_r2),
    pA_COVSRC, "cells over the five outcome-reading columns", "[R]", note="The step 2 note's point 6 (section 7) counts.")

# ================================================================================================ item 10: instrument strength of the two signals (post hoc)
pA_AS = [k for k in pA_MAP if k in pA_I and pA_I[k]["status"] == "analysis set"]
pA_FA, pA_FB, pA_SA, pA_SB, pA_out, pA_rk = {}, {}, {}, {}, [], 0
pA_wmd5 = pA_hl.md5()
for pA_k in sorted(pA_AS):
    pA_d = pA_os.path.join(pA_I10, "work", pA_ps(pA_k))
    pA_rm = {r["field"]: r["value"].strip() for r in pA_tsv(pA_os.path.join(pA_d, "res_main.tsv"))}
    pA_sg = {int(r["rank"]): r for r in pA_tsv(pA_os.path.join(pA_d, "signals.tsv"))}
    for pA_f in ("res_main.tsv", "signals.tsv"):
        pA_wmd5.update(open(pA_os.path.join(pA_d, pA_f), "rb").read())
    assert pA_rm["pair"] == pA_ps(pA_k) and pA_rm["A_rsid"] == pA_I[pA_k]["A_rsid"] and pA_rm["B_rsid"] == pA_I[pA_k]["B_rsid"], pA_k
    pA_rr = [int(x) for x in pA_rm["retained_ranks"].split(",")]
    pA_F5 = [float(x) for x in pA_rm["protein_F_503"].split(",")]
    pA_a, pA_b = int(pA_rm["A_rank"]), int(pA_rm["B_rank"])
    assert len(pA_rr) == len(pA_F5) == int(pA_rm["n_retained"]) >= 2 and pA_a in pA_rr and pA_b in pA_rr and pA_a != pA_b, pA_k
    pA_FA[pA_k], pA_FB[pA_k] = pA_F5[pA_rr.index(pA_a)], pA_F5[pA_rr.index(pA_b)]
    pA_SA[pA_k], pA_SB[pA_k] = float(pA_sg[pA_a]["F_st16"]), float(pA_sg[pA_b]["F_st16"])
    pA_rk += pA_b < pA_a
assert len(pA_FA) == pA_CN["second_signal"]["tested"]
pA_DIF = sorted(k for k in pA_AS if pA_I[k]["cls"] == "differ")
pA_lo = lambda F1, F2, ks: sum(1 for k in ks if F2[k] < F1[k])
pA_med = lambda F, ks: pA_stat.median([F[k] for k in ks])
pA_v = {"joint_F_503": {"B_below_A": pA_lo(pA_FA, pA_FB, pA_AS), "of": len(pA_AS), "median_A": pA_med(pA_FA, pA_AS), "median_B": pA_med(pA_FB, pA_AS),
                        "differ_B_below_A": pA_lo(pA_FA, pA_FB, pA_DIF), "differ_of": len(pA_DIF), "differ_median_A": pA_med(pA_FA, pA_DIF),
                        "differ_median_B": pA_med(pA_FB, pA_DIF)},
        "conditional_F_ukbppp": {"B_below_A": pA_lo(pA_SA, pA_SB, pA_AS), "median_A": pA_med(pA_SA, pA_AS), "median_B": pA_med(pA_SB, pA_AS)},
        "B_ranked_above_A": pA_rk}
pA_j = pA_v["joint_F_503"]
add(pA_alloc("L610"), pA_SEC, "Item 10 post hoc, descriptive: instrument strength of signal B against signal A in the 33-pair analysis set and among the 11 'differ' pairs "
    "[joint protein F of each signal in the pair's fit, 503 panel: pairs with F(B) < F(A), medians; UKB-PPP conditional F of each signal; pairs where B "
    "outranks A in the conditional ranking]", pA_v,
    "F(B) < F(A) at %d of %d pairs (median F %.0f vs %.0f); among the 'differ' pairs %d of %d (median %.0f vs %.0f)" % (
        pA_j["B_below_A"], pA_j["of"], pA_j["median_A"], pA_j["median_B"], pA_j["differ_B_below_A"], pA_j["differ_of"], pA_j["differ_median_A"],
        pA_j["differ_median_B"]),
    pA_S("I10") + "; work/<pair>/res_main.tsv and signals.tsv of the 33 analysis-set pairs (combined md5 %s)" % pA_wmd5.hexdigest()[:8],
    "res_main.tsv protein_F_503 at A_rank and B_rank (retained_ranks order); signals.tsv F_st16 at the same ranks", "[R]",
    note="Post hoc, descriptive (U32): tabulated after item 10's results were read, for the 'second signals are weaker instruments' sentence. Every pair's "
         "A_rsid and B_rsid in res_main.tsv equal ITEM10_RESULTS.tsv (asserted). Signal B is not the weaker instrument everywhere: F(B) >= F(A) at %d of %d "
         "pairs, and B outranks A in the conditional ranking at %d, so a sentence must say 'at %d of %d', not 'always'." % (
             pA_j["of"] - pA_j["B_below_A"], pA_j["of"], pA_v["B_ranked_above_A"], pA_j["B_below_A"], pA_j["of"]))

# ================================================================================================ TGFB1: the four conditional ratios with SE and p
pA_tg = {r["quantity_id"]: r for r in pA_tsv(pA_P["TG"])}
pA_TGR = [("L732", "finngen_chd", "rs73045269"), ("L731", "finngen_chd", "rs12983775"), ("L734", "ieu_a_7", "rs73045269"), ("L733", "ieu_a_7", "rs12983775")]
pA_RN = {"finngen_chd": "FinnGen CHD", "ieu_a_7": "ieu-a-7 (CARDIoGRAMplusC4D)"}
pA_zs = []
for pA_i, (pA_lid, pA_res, pA_rs) in enumerate(pA_TGR):
    pA_q = "S2.ratio.%s.%s.value" % (pA_res, pA_rs)
    pA_r = pA_tg[pA_q]
    pA_x, pA_se, pA_l, pA_h, pA_p = (float(pA_r[c]) for c in ("value", "se", "ci_lo", "ci_hi", "p"))
    assert pA_LED[pA_lid]["key"].startswith("quantity_id=%s;" % pA_q) and pA_close(pA_val(pA_lid), pA_x, 1e-12), pA_lid
    assert pA_close(float(pA_tg["S2.ratio.%s.%s.se" % (pA_res, pA_rs)]["value"]), pA_se, 1e-12)
    pA_zz = pA_x / pA_se
    assert pA_close(pA_p, pA_math.erfc(abs(pA_zz) / pA_math.sqrt(2)), 1e-3), (pA_q, pA_p)   # the file's p is the two-sided normal p of value/se
    assert pA_close(pA_l, pA_x - pA_Z * pA_se, 1e-4) and pA_close(pA_h, pA_x + pA_Z * pA_se, 1e-4), pA_q
    pA_zs.append((abs(pA_zz), pA_p, pA_res, pA_rs))
    add(pA_alloc("L%d" % (611 + pA_i)), pA_SEC, "TGFB1-CAD conditional ratio at %s (mutually conditioned; %s; panel 503; aware; 2nd-order SE) with its SE, 95%% CI, z and p "
        "[ratio (= %s); SE; CI low; CI high; z; p]" % (pA_rs, pA_RN[pA_res], pA_lid),
        [pA_x, pA_se, pA_l, pA_h, pA_zz, pA_p], "%s (SE %s; 95%% CI %s to %s; p %s)" % (pA_fmt(pA_x, 3), pA_fmt(pA_se, 3), pA_fmt(pA_l, 3), pA_fmt(pA_h, 3), sci(pA_p)),
        pA_S("TG"), "quantity_id=%s; columns value, se, ci_lo, ci_hi, p" % pA_q, "[R]",
        note="The value equals %s (asserted); the file's p equals the two-sided normal p of value/SE (asserted to 1e-3 relative)." % pA_lid)
pA_zmin = min(pA_zs)
add(pA_alloc("L615"), pA_SEC, "TGFB1-CAD, the four conditional ratios of L611-L614 (two instruments of opposite sign, two datasets): smallest |z| and largest p",
    [pA_zmin[0], max(z[1] for z in pA_zs)], "smallest |z| %.2f; largest p %s" % (pA_zmin[0], sci(max(z[1] for z in pA_zs))), pA_S("TG"),
    "min |value/se|, max p over the four S2.ratio rows", "[R]",
    note="Supports 'significant estimates of opposite sign in two datasets' (step 3 note point 8). Item 10's TGFB1 signal B is rs12462166, not rs12983775 (F49).")

# ================================================================================================ DPEP1 and UMOD: per-signal ratios
pA_dp = {r["quantity_id"]: r for r in pA_tsv(pA_P["DP"])}
pA_rx = pA_re.compile(r"S5\.persig\.(cysgly|eGFR)\.s(\d)_(rs\d+)\.(503|489)\.ratio")
pA_D = pA_col.defaultdict(dict)
for pA_q, pA_r in pA_dp.items():
    pA_m = pA_rx.fullmatch(pA_q)
    if pA_m:
        pA_x, pA_se, pA_l, pA_h = (float(pA_r[c]) for c in ("value", "se", "ci_lo", "ci_hi"))
        assert pA_close(pA_l, pA_x - pA_Z * pA_se, 1e-4, 1e-9) and pA_close(pA_h, pA_x + pA_Z * pA_se, 1e-4, 1e-9), pA_q
        pA_D[(pA_m.group(1), int(pA_m.group(2)), pA_m.group(3))][pA_m.group(4)] = [pA_x, pA_se, pA_l, pA_h]
pA_ns = pA_val("L941")
assert pA_ns == 5 and sorted({k[1] for k in pA_D}) == list(range(1, pA_ns + 1)) and len(pA_D) == 2 * pA_ns and all(set(v) == {"503", "489"} for v in pA_D.values())
pA_DRS = {k[1]: k[2] for k in pA_D}
assert len(pA_DRS) == pA_ns and all(pA_DRS[k[1]] == k[2] for k in pA_D)
pA_r3("F98", *["%d %s" % (i, pA_DRS[i]) for i in range(1, 6)])
for pA_fid, pA_s, pA_pn in [("F55", 1, "503"), ("F56", 2, "503"), ("F57", 3, "503"), ("F92", 1, "489"), ("F93", 2, "489"), ("F94", 3, "489")]:
    pA_x = pA_D[("cysgly", pA_s, pA_DRS[pA_s])][pA_pn]
    pA_r3(pA_fid, "%s (95%% CI %s to %s)" % (pA_fmt(pA_x[0], 3), pA_fmt(pA_x[2], 3), pA_fmt(pA_x[3], 3)))
pA_TN = {"cysgly": ("cysteinylglycine (CLSA GCST90200364) per SD of DPEP1", 3), "eGFR": ("ln eGFR (CKDGen 2019 EA) per SD of DPEP1", 4)}
pA_rng = {}
for pA_t in ("cysgly", "eGFR"):
    for pA_s in range(1, pA_ns + 1):
        pA_v = pA_D[(pA_t, pA_s, pA_DRS[pA_s])]
        pA_dd = pA_TN[pA_t][1]
        add(pA_alloc("L%d" % ((616 if pA_t == "cysgly" else 621) + pA_s - 1)), pA_SEC,
            "DPEP1 signal %d (%s): joint five-signal Wald ratio, %s (five-SNP joint model, 2nd-order delta SE) [panel: ratio; SE; CI low; CI high]" % (
                pA_s, pA_DRS[pA_s], pA_TN[pA_t][0]),
            {"503": pA_v["503"], "489": pA_v["489"], "rsid": pA_DRS[pA_s], "signal": pA_s},
            "%s (95%% CI %s to %s)" % (pA_fmt(pA_v["503"][0], pA_dd), pA_fmt(pA_v["503"][2], pA_dd), pA_fmt(pA_v["503"][3], pA_dd)),
            pA_S("DP"), "quantity_id=S5.persig.%s.s%d_%s.{503,489}.ratio; columns value, se, ci_lo, ci_hi" % (pA_t, pA_s, pA_DRS[pA_s]), "[R]",
            note="Display: the 503 panel (primary). Signal order and identity from the Stage 1 pre-declaration (facts r3 F98; L941 counts five)." +
                 (" Sign as stored (ln eGFR, not risk-aligned, unlike sheet S3's eGFR*): a negative ratio means higher DPEP1, lower eGFR." if pA_t == "eGFR" else "") +
                 (" Facts r3 %s (503) and %s (489) carry the same values (asserted)." % ({1: "F55", 2: "F56", 3: "F57"}[pA_s], {1: "F92", 2: "F93", 3: "F94"}[pA_s])
                  if pA_t == "cysgly" and pA_s <= 3 else ""))
    pA_rng[pA_t] = {pn: [min(pA_D[(pA_t, s, pA_DRS[s])][pn][0] for s in range(1, 6)), max(pA_D[(pA_t, s, pA_DRS[s])][pn][0] for s in range(1, 6))]
                    for pn in ("503", "489")}
    pA_rng[pA_t]["ci_includes_0_503"] = sum(1 for s in range(1, 6) if pA_D[(pA_t, s, pA_DRS[s])]["503"][2] <= 0 <= pA_D[(pA_t, s, pA_DRS[s])]["503"][3])
for pA_t, pA_lid in (("cysgly", "L626"), ("eGFR", "L627")):
    pA_g = pA_rng[pA_t]
    pA_dd = pA_TN[pA_t][1]
    add(pA_alloc(pA_lid), pA_SEC, "DPEP1, %s across the five declared signals (L616-L625): range of the five point estimates on each panel; signals whose 95%% CI "
        "includes 0 (503 panel)" % pA_TN[pA_t][0], pA_g,
        "%s to %s; CI includes 0 at %d of 5" % (pA_fmt(pA_g["503"][0], pA_dd), pA_fmt(pA_g["503"][1], pA_dd), pA_g["ci_includes_0_503"]),
        pA_S("DP"), "min and max of S5.persig.%s.s1-s5.{503,489}.ratio value" % pA_t, "[R]",
        note="A description of the five estimates, not a test: the test of a common ratio is L826-L828 (cysteinylglycine) and L836 (eGFR); no interval for a "
             "difference between signals exists (step 3 note section 1)." +
             (" Sign as stored (ln eGFR, not risk-aligned): a negative ratio means higher DPEP1, lower eGFR." if pA_t == "eGFR" else ""))
pA_um = pA_tsv(pA_P["UM"])
pA_uf = {(r["panel"], int(r["signal"])): r for r in pA_tsv(pA_P["UMF"])}
assert len(pA_um) == 10 and len(pA_uf) == 10
pA_U = pA_col.defaultdict(dict)
pA_URS, pA_UPAL = {}, {}
for pA_r in pA_um:
    pA_key = (pA_r["panel"], int(pA_r["signal"]))
    pA_x, pA_se = float(pA_r["ratio"]), float(pA_r["se_2nd"])
    pA_l, pA_h = pA_x - pA_Z * pA_se, pA_x + pA_Z * pA_se
    pA_f = pA_uf[pA_key]
    assert pA_f["rsid"] == pA_r["rsid"] and pA_f["snp"] == pA_r["snp"], pA_key
    assert all(pA_close(float(pA_f[c]), v, 1e-6) for c, v in (("ratio", pA_x), ("se", pA_se), ("ci_lo", pA_l), ("ci_hi", pA_h))), pA_key
    pA_al = set(pA_r["snp"].split(":")[2:4])
    pA_pal = pA_al in ({"A", "T"}, {"C", "G"})
    assert pA_pal == (pA_f["palindromic"] == "1"), pA_key
    pA_U[pA_key[1]][pA_key[0]] = [pA_x, pA_se, pA_l, pA_h]
    assert pA_URS.setdefault(pA_key[1], pA_r["rsid"]) == pA_r["rsid"]
    pA_UPAL[pA_key[1]] = pA_pal
assert sorted(pA_U) == [1, 2, 3, 4, 5] and all(set(v) == {"503", "489"} for v in pA_U.values()) and sum(pA_UPAL.values()) == 1
for pA_s in range(1, 6):
    pA_v = pA_U[pA_s]
    add(pA_alloc("L%d" % (627 + pA_s)), pA_SEC, "UMOD signal %d (%s%s): ln eGFR per SD of UMOD, joint effects from marginal z (2nd-order delta SE; CI = ratio +/- 1.959964 SE, "
        "as the submitted Figure 3a) [panel: ratio; SE; CI low; CI high]" % (pA_s, pA_URS[pA_s], ", palindromic" if pA_UPAL[pA_s] else ""),
        {"503": pA_v["503"], "489": pA_v["489"], "rsid": pA_URS[pA_s], "signal": pA_s, "palindromic": pA_UPAL[pA_s]},
        "%s (95%% CI %s to %s)" % (pA_fmt(pA_v["503"][0], 4), pA_fmt(pA_v["503"][2], 4), pA_fmt(pA_v["503"][3], 4)),
        pA_S("UM") + "; equal to the figure data file " + pA_S("UMF"), "panel, signal; columns ratio, se_2nd", "[R]",
        note="Display: the 503 panel (primary). Sign as stored (ln eGFR, not risk-aligned): a negative ratio means higher UMOD, lower eGFR. The interval is "
             "derived (ratio +/- 1.959964 SE), as in the submitted Figure 3a's data file (asserted equal).")
pA_ur = {pn: [min(pA_U[s][pn][0] for s in pA_U), max(pA_U[s][pn][0] for s in pA_U)] for pn in ("503", "489")}
pA_un = [s for s in pA_U if not pA_UPAL[s]]
pA_ur["503_without_palindromic"] = [min(pA_U[s]["503"][0] for s in pA_un), max(pA_U[s]["503"][0] for s in pA_un)]
pA_ur["ci_includes_0_503"] = sum(1 for s in pA_U if pA_U[s]["503"][2] <= 0 <= pA_U[s]["503"][3])
add(pA_alloc("L633"), pA_SEC, "UMOD, ln eGFR per SD of UMOD across the five signals (L628-L632): range of the point estimates on each panel and without the palindromic "
    "signal (503); signals whose 95% CI includes 0 (503)", pA_ur,
    "%s to %s; CI includes 0 at %d of 5" % (pA_fmt(pA_ur["503"][0], 4), pA_fmt(pA_ur["503"][1], 4), pA_ur["ci_includes_0_503"]),
    pA_S("UM"), "min and max of ratio by panel", "[R]", note="A description, not a test: the test of a common ratio is L876-L878 and, without the palindromic signal, L965.")

# ================================================================================================ ARG1: ornithine
pA_br = [r for r in pA_tsv(pA_P["BR"], ",") if r["protein"] == "ARG1" and r["metabolite"] == "ornithine"]
assert len(pA_br) == 1
pA_b = pA_br[0]
add(pA_alloc("L634"), pA_SEC, "Enzyme-metabolite screen, ARG1-ornithine (whole-locus colocalization of ARG1 protein with ornithine; UKB-PPP OID21445, CLSA GCST90200404) "
    "[PP.H4; PP.H3, as stored in the file (rounded); variants; support]",
    [float(pA_b["H4"]), float(pA_b["H3"]), int(pA_b["nsnp"]), pA_b["support"] == "True"],
    "PP.H4 %s, PP.H3 %s (%s variants)" % (pA_b["H4"], pA_b["H3"], "{:,}".format(int(pA_b["nsnp"]))), pA_S("BR"),
    "row protein=ARG1, metabolite=ornithine; columns H4, H3, nsnp, support", "[R]",
    note="The whole-locus test favors distinct variants. Step 2 note loose end B: the grid file's class 'shared variant, mediation uncertain' "
         "(bridge_class_summary.csv) is a different method and does not travel with this row. Denominator of the screen: L209.")
pA_ar = {r["quantity_id"]: r for r in pA_tsv(pA_P["ARG"])}
pA_o = pA_ar["S4.orn.503.diff"]
pA_ov = [float(pA_o[c]) for c in ("value", "se", "ci_lo", "ci_hi", "p")]
assert pA_close(pA_ov[0], pA_val("L805") - pA_val("L806"), 1e-6) and pA_close(pA_ov[4], float(pA_ar["S4.orn.503.p_aware_2nd"]["value"]), 1e-9)
assert pA_close(pA_ov[2], pA_ov[0] - pA_Z * pA_ov[1], 1e-4) and pA_close(pA_ov[3], pA_ov[0] + pA_Z * pA_ov[1], 1e-4)
pA_r3("F08", "%s (SE %s; 95%% CI %s to %s)" % (pA_fmt(pA_ov[0], 3), pA_fmt(pA_ov[1], 3), pA_fmt(pA_ov[2], 3), pA_fmt(pA_ov[3], 3)))
add(pA_alloc("L635"), pA_SEC, "ARG1-ornithine, signal A minus signal B (marginal; A=rs2781668 B=rs17788484; panel 503; aware; 2nd-order SE) [difference; SE; CI low; "
    "CI high; p]", pA_ov, "%s (SE %s; 95%% CI %s to %s; p %s)" % (pA_fmt(pA_ov[0], 3), pA_fmt(pA_ov[1], 3), pA_fmt(pA_ov[2], 3), pA_fmt(pA_ov[3], 3), sci(pA_ov[4])),
    pA_S("ARG"), "quantity_id=S4.orn.503.diff; columns value, se, ci_lo, ci_hi, p", "[R]",
    note="Equals L805 - L806 (asserted); its Holm-adjusted p is L897. Facts r3 F08 carries the same values (asserted).")
pA_HO = {"L896": "ARG1-arginine", "L897": "ARG1-ornithine", "L898": "ARG1-T2D", "L899": "ARG1 test (iii)", "L900": "DPEP1-cysteinylglycine",
         "L901": "DPEP1-eGFR", "L902": "TGFB1-CAD", "L903": "UMOD-eGFR"}
assert len(pA_HO) == pA_val("L915") == 8 and all("Holm-adjusted over m = 8" in pA_LED[i]["claim"] for i in pA_HO)
pA_surv = [pA_HO[i] for i in sorted(pA_HO, key=lambda i: pA_val(i)) if pA_val(i) < 0.05]
pA_r3("F09", "tgfb1_cad and arg1_ornithine survive", "rank 2 of 8")
add(pA_alloc("L636"), pA_SEC, "Holm family of 8 (Rule 4; L896-L903): members with a Holm-adjusted p < 0.05, in order of p [count; of; members]",
    [len(pA_surv), 8, pA_surv], "%d of 8 (%s)" % (len(pA_surv), "; ".join(pA_surv)), "ledger rows L896-L903 (V3/R1_stage1/S1R1_R2_10_integration/results.tsv)",
    "value < 0.05 over L896-L903", "[R]", note="Facts r3 F09 says the same (asserted).")

# ================================================================================================ item 10: DPEP1-AF, the 'differ' pairs by tier, externally corroborated
pA_r = pA_I[("DPEP1", "AF")]
pA_dv = {"class": pA_r["cls"], "A_rsid": pA_r["A_rsid"], "B_rsid": pA_r["B_rsid"]}
pA_dv.update({c: float(pA_r[c]) for c in ("kA", "seA", "kB", "seB", "d", "d_lo", "d_hi", "q", "mdd")})
pA_r3("F67", "%s; kA %.4f (SE %.4f" % (pA_dv["class"], pA_dv["kA"], pA_dv["seA"]), "kB %.4f (SE %.4f" % (pA_dv["kB"], pA_dv["seB"]),
      "difference %.4f (95%% CI %.4f to %.3f); q %.3f" % (pA_dv["d"], pA_dv["d_lo"], pA_dv["d_hi"], pA_dv["q"]))
add(pA_alloc("L637"), pA_SEC, "Item 10, DPEP1-AF (DPEP1's map pair; outcome side; A and B as named) [class; A; B; kA; SE(kA); kB; SE(kB); difference A - B; CI low; "
    "CI high; q; minimum detectable difference]", pA_dv,
    "%s; kA %.4f (SE %.4f), kB %.4f (SE %.4f); difference %.4f (95%% CI %.4f to %.3f); q %.3f" % (pA_dv["class"], pA_dv["kA"], pA_dv["seA"], pA_dv["kB"], pA_dv["seB"],
                                                                                         pA_dv["d"], pA_dv["d_lo"], pA_dv["d_hi"], pA_dv["q"]),
    pA_S("I10"), "pair=DPEP1-AF; columns cls, A_rsid, B_rsid, kA, seA, kB, seB, d, d_lo, d_hi, q, mdd", "[R]",
    note="For the DPEP1 disease panel if the co-writer chooses AF (step 3 note section 3). Facts r3 F67 carries the same values (asserted).")
pA_bt = {t: sorted(pA_ps(k) for k in pA_DIF if pA_TIER[k] == t) for t in ("Convergent", "Supported", "Flagged")}
assert sum(len(v) for v in pA_bt.values()) == len(pA_DIF) == pA_val("L550")
pA_r3("F120", *["%s %d (%s)" % (t, len(v), ", ".join(v)) for t, v in pA_bt.items()])
add(pA_alloc("L638"), pA_SEC, "Item 10 'differ' pairs by the map's evidence tier (sheet S3) [Convergent; Supported; Flagged: count and pairs] (post hoc, descriptive)",
    pA_bt, "; ".join("%s %d (%s)" % (t, len(v), ", ".join(v)) for t, v in pA_bt.items()), pA_S("I10", "AF1"), "cls == 'differ' joined to sheet S3 'Evidence tier'",
    "[R]", note="Post hoc, descriptive (U32). PAM-T2D is the only Convergent pair among them. Facts r3 F120 carries the same (asserted).")
pA_ec = [p for p in pA_val("L985")["pairs"] if pA_pair(p) in pA_DIF]
pA_r3("F121", "%d of %d (%s)" % (len(pA_ec), len(pA_DIF), ", ".join(pA_ec)))
add(pA_alloc("L639"), pA_SEC, "Item 10 'differ' pairs externally corroborated under the corroboration rule fixed in advance (L985) [count; of; pairs] (post hoc, descriptive)",
    [len(pA_ec), len(pA_DIF), pA_ec], "%d of %d (%s)" % (len(pA_ec), len(pA_DIF), ", ".join(pA_ec)), pA_S("I10") + "; ledger row L985",
    "L985 pairs among cls == 'differ'", "[R]",
    note="Post hoc, descriptive. L985's other pairs: ARG1-T2D is an item 10 already-seen pair (outside the counts) and FGFR4-T2D is outside the map.")

# ================================================================================================ PAM
pA_pr = {r["field"]: r["value"].strip() for r in pA_tsv(pA_P["PR"])}
pA_pg = {int(r["rank"]): r for r in pA_tsv(pA_P["PS"])}
assert pA_pr["A_rsid"] == pA_I[("PAM", "T2D")]["A_rsid"] == pA_LEAD[("PAM", "T2D")] and pA_pr["B_rsid"] == pA_I[("PAM", "T2D")]["B_rsid"]
pA_A, pA_B = pA_pr["A_rsid"], pA_pr["B_rsid"]
pA_bidx = pA_pg[int(pA_pr["B_rank"])]
assert pA_bidx["resolved_rsid"] == pA_B and pA_bidx["rsid_st16"] != pA_B and pA_pg[int(pA_pr["A_rank"])]["rsid_st16"] == pA_A
pA_rk2 = pA_pg[2]
assert pA_rk2["rsid_st16"] == "rs78408340" and "dropped" in pA_rk2["status"] and "palindromic" in pA_rk2["status"]
pA_pv = {"candidates": int(pA_pr["n_candidates"]), "signals_listed": len(pA_pg), "retained_ranks": [int(x) for x in pA_pr["retained_ranks"].split(",")],
         "retained_rsids": pA_pr["retained_rsids"].split(","), "A": [pA_A, int(pA_pr["A_rank"]), float(pA_pg[int(pA_pr["A_rank"])]["mlog10p_cond"])],
         "B": [pA_B, int(pA_pr["B_rank"]), pA_bidx["rsid_st16"], float(pA_bidx["r_index_503"])],
         "rank2": [pA_rk2["rsid_st16"], float(pA_rk2["mlog10p_cond"]), pA_rk2["status"]]}
assert pA_pv["candidates"] == pA_pv["signals_listed"] == 12
pA_r3("F125", "A %s" % pA_A, "B %s" % pA_B)
pA_r3("F131", "%s: rank 1 of 12, conditional −log10 p %.2f" % (pA_A, pA_pv["A"][2]), "rs78408340 (p.Ser539Trp): rank 2 of 12, conditional −log10 p %.2f" % pA_pv["rank2"][1])
add(pA_alloc("L640"), pA_SEC, "PAM-T2D in item 10: candidate signals; retained ranks; signal A [rsid; rank; conditional -log10 p]; signal B [rsid; rank; the index variant "
    "it stands in for; 503-panel r with it]; the rank 2 signal [rsid; conditional -log10 p; status] (post hoc, descriptive)", pA_pv,
    "12 signals; A %s (rank 1, conditional -log10 p %.2f); B %s (proxy for the rank %d index %s, r %.3f); rank 2 %s (conditional -log10 p %.2f) dropped: "
    "palindromic, no proxy" % (pA_A, pA_pv["A"][2], pA_B, pA_pv["B"][1], pA_pv["B"][2], pA_pv["B"][3], pA_pv["rank2"][0], pA_pv["rank2"][1]),
    pA_S("PR", "PS", "I10"), "res_main.tsv n_candidates, retained_ranks, A_rank, B_rank, A_rsid, B_rsid; signals.tsv rank, rsid_st16, resolved_rsid, r_index_503, "
    "mlog10p_cond, status", "[R]", note="Post hoc, descriptive. Signal A is the map's lead in sheet S3 (asserted). Facts r3 F125 and F131. Signal A is itself "
    "palindromic; signals.tsv status of rank %d reads '%s', and of rank 2 '%s'. So the display's 'palindromic' names why rank 2 left the set, not a rule that "
    "excludes palindromes." % (pA_pv["A"][1], pA_pg[pA_pv["A"][1]]["status"].split(";")[0], pA_rk2["status"]))
assert pA_pg[pA_pv["A"][1]]["status"].startswith("palindromic index kept by the frequency rule"), pA_pg[pA_pv["A"][1]]["status"]
import html as pA_html
pA_xml = pA_re.sub(r"\s+", " ", pA_html.unescape(pA_re.sub(r"<[^>]+>", "", pA_io.open(pA_P["XML"], encoding="utf-8").read())))   # the reference's text, tags stripped
pA_VEP = {rs: pA_json.load(pA_io.open(pA_P["VEP_" + rs], encoding="utf-8"))[0] for rs in ("rs78408340", "rs35658696", "rs149802978", "rs11742506", "rs28794027")}
pA_CA = {}
for pA_rs, pA_cdna in (("rs78408340", "c.1616C>G"), ("rs35658696", "c.1688A>G")):
    assert "%s, NM_000919.3" % pA_rs in pA_xml and pA_cdna in pA_xml, pA_rs
    pA_tc = [t for t in pA_VEP[pA_rs]["transcript_consequences"] if t.get("canonical") == 1 and str(t.get("hgvsc", "")).endswith(pA_cdna)]
    assert len(pA_tc) == 1 and pA_tc[0]["gene_symbol"] == "PAM" and "missense_variant" in pA_tc[0]["consequence_terms"], pA_rs
    pA_CA[pA_rs] = pA_tc[0]["hgvsp"].split(":")[1]
assert pA_CA == {"rs78408340": "p.Ser539Trp", "rs35658696": "p.Asp563Gly"}, pA_CA
assert "rs78408340, p.Ser539Trp; rs35658696, p.Asp563Gly" in pA_xml   # the reference pairs each rsid with the same protein change
pA_r3("F128", "rs78408340 (NM_000919.3:c.1616C>G; p.Ser539Trp)", "rs35658696 (NM_000919.3:c.1688A>G; p.Asp563Gly)")
add(pA_alloc("L641"), pA_SEC, "PAM coding alleles named by reference 39 (Thomsen 2018), with the protein change Ensembl VEP gives in the canonical PAM transcript "
    "[rsid: cDNA change; protein change] (post hoc, descriptive)", {k: [c, pA_CA[k]] for k, c in (("rs78408340", "c.1616C>G"), ("rs35658696", "c.1688A>G"))},
    "rs78408340 (p.Ser539Trp); rs35658696 (p.Asp563Gly)", pA_S("XML", "VEP_rs78408340", "VEP_rs35658696"),
    "reference text '<rsid>, NM_000919.3:c.'; VEP canonical transcript hgvsc ending in the reference's cDNA change, hgvsp", "[R]",
    note="Post hoc, descriptive (made after item 10's results were read). Network files fetched on 2026-11-27 (step B gap 5). Facts r3 F128.")
pA_ldt = pA_io.open(pA_P["LD"], encoding="utf-8").read()
pA_ld = list(pA_csv.DictReader([l for l in pA_ldt.splitlines() if not l.startswith("#")], delimiter="	"))
pA_ldd = {(r["var1"], r["var2"]): r for r in pA_ld}
pA_freq = pA_re.search(r"A1 frequency in the panel: (.+)", pA_ldt).group(1)
pA_af = {m.group(1): float(m.group(3)) for m in pA_re.finditer(r"(rs\d+) ([ACGT]) ([0-9.]+)", pA_freq)}
assert "g1000_eur.bed md5 543f92fba6ffe987dabf848b169c968d" in pA_ldt   # the panel whose .fam is pinned above
pA_nfam = sum(1 for l in pA_io.open(pA_P["FAM"], encoding="utf-8") if l.strip())
pA_nchr = 2 * pA_nfam
assert pA_nfam == 503, pA_nfam                      # the "503 panel" of item 10 and of every row here
pA_cop = {rs: pA_af[rs] * pA_nchr for rs in ("rs78408340", "rs35658696")}
assert all(abs(v - round(v)) < 0.01 for v in pA_cop.values()), pA_cop
pA_LDV = {}
for pA_s1 in (pA_A, pA_B):
    for pA_s2 in ("rs78408340", "rs35658696"):
        pA_r = pA_ldd[(pA_s1, pA_s2)]
        pA_LDV["%s-%s" % (pA_s1, pA_s2)] = [float(pA_r["r2_503"]), int(pA_r["distance_bp_grch37"])]
pA_r3("F129", "r² 0.946 (8,055 bp apart, GRCh37)")
assert round(pA_LDV["%s-rs35658696" % pA_A][0], 3) == 0.946 and pA_LDV["%s-rs35658696" % pA_A][1] == 8055
add(pA_alloc("L642"), pA_SEC, "PAM-T2D: r2 in the 503-person 1000G EUR panel between item 10's signals (A, B) and reference 39's coding alleles (p.Ser539Trp rs78408340; "
    "p.Asp563Gly rs35658696) [pair: r2; distance bp, GRCh37]; carrier chromosomes of each coding allele of {:,} (post hoc, descriptive)".format(pA_nchr),
    {"r2": pA_LDV, "copies_of_1006": {k: int(round(v)) for k, v in pA_cop.items()}, "proxy_rule_r2": 0.8},
    "A with p.Asp563Gly r2 %.3f (%s bp), with p.Ser539Trp r2 %.4f; B with p.Asp563Gly r2 %.3f, with p.Ser539Trp r2 %.4f" % (
        pA_LDV["%s-rs35658696" % pA_A][0], "{:,}".format(pA_LDV["%s-rs35658696" % pA_A][1]), pA_LDV["%s-rs78408340" % pA_A][0],
        pA_LDV["%s-rs35658696" % pA_B][0], pA_LDV["%s-rs78408340" % pA_B][0]),
    pA_S("LD", "FAM"), "rows var1-var2; columns r2_503, distance_bp_grch37; header A1 frequencies x 2 x the panel's persons (.fam lines)", "[R]",
    note="Post hoc, descriptive: an LD value, not an estimate. By item 10's own proxy rule (503-panel r2 >= 0.8), signal A would stand in for p.Asp563Gly. "
         "p.Ser539Trp is carried on %d of %s chromosomes, so its r2 rests on %d copies. Chromosomes = 2 x the %d persons of the panel's .fam; carriers = the "
         "LD file header's A1 frequency x that (the header names the panel by its .bed md5 543f92fb, which the .fam sits beside). Facts r3 F129, F130." % (
             round(pA_cop["rs78408340"]), "{:,}".format(pA_nchr), round(pA_cop["rs78408340"]), pA_nfam))
pA_cq = {}
for pA_rs in ("rs149802978", "rs11742506", "rs28794027"):
    pA_x = pA_VEP[pA_rs]
    pA_tc = [t for t in pA_x.get("transcript_consequences", []) if t.get("canonical") == 1]
    pA_cq[pA_rs] = sorted({(",".join(t["consequence_terms"]), t.get("gene_symbol") or t.get("gene_id"), t.get("biotype"), t["transcript_id"]) for t in pA_tc}) or \
        [(pA_x["most_severe_consequence"], None, None, None)]
assert pA_cq["rs149802978"] == [("intron_variant", "PAM", "protein_coding", "ENST00000438793")], pA_cq
assert pA_cq["rs11742506"] == [("intergenic_variant", None, None, None)], pA_cq
assert pA_cq["rs28794027"] == [("intron_variant,non_coding_transcript_variant", "ENSG00000307497", "lncRNA", "ENST00000826594")], pA_cq
pA_r3("F132", "rs149802978: intron_variant (PAM protein_coding, ENST00000438793)", "rs11742506: intergenic_variant",
      "rs28794027: intron_variant, non_coding_transcript_variant (ENSG00000307497 lncRNA, ENST00000826594)")
add(pA_alloc("L643"), pA_SEC, "Ensembl VEP consequence (canonical transcript where the variant lies in one, else the most severe consequence; GRCh38) of PAM-T2D's signal A, "
    "signal B and B's index variant (post hoc, descriptive)", {k: [list(x) for x in v] for k, v in pA_cq.items()},
    "A %s: intron (PAM); B %s: intergenic; B's index rs28794027: intron of a lncRNA" % (pA_A, pA_B), pA_S("VEP_rs149802978", "VEP_rs11742506", "VEP_rs28794027"),
    "transcript_consequences with canonical == 1, else most_severe_consequence", "[R]",
    note="Post hoc, descriptive. Network files fetched on 2026-11-27 (step B gap 5). Facts r3 F132.")

# ================================================================================================ novelty tally, shortlist, intermediate traits
pA_tc = {(r["tier"], r["outcome"]): r for r in pA_tsv(pA_P["TC"])}
pA_tp = pA_tsv(pA_P["TP"])
assert len(pA_tp) == 81 and {(r["gene"], r["outcome"]) for r in pA_tp} == pA_MS
pA_rep = {(r["gene"], r["outcome"]) for r in pA_tp if r["verdict"] == "reported in >=1 source"}
pA_tr = pA_io.open(pA_P["TR"], encoding="utf-8").read()
pA_nov = lambda t, o: [int(pA_tc[(t, o)][c]) for c in ("pairs", "reported_in_>=1_source", "not_found_pending_S6", "not_found_in_sources_searched")]
pA_all = pA_nov("all", "all")
assert pA_all == [81, len(pA_rep), 0, 81 - len(pA_rep)], pA_all
for pA_t in ("Convergent", "Supported", "Flagged"):
    assert pA_nov(pA_t, "all")[1] == sum(1 for k in pA_rep if pA_TIER[k] == pA_t) and pA_nov(pA_t, "all")[0] == sum(1 for k in pA_MAP if pA_TIER[k] == pA_t)
pA_OUT = sorted({o for _, o in pA_MAP})
for pA_o in pA_OUT:
    assert pA_nov("all", pA_o)[1] == sum(1 for k in pA_rep if k[1] == pA_o) and pA_nov("all", pA_o)[0] == sum(1 for k in pA_MAP if k[1] == pA_o), pA_o
pA_r3("F11", "%d of 81 reported; %d not found" % (pA_all[1], pA_all[3]))
pA_r3("F12", "%d of %d reported" % tuple(pA_nov("Convergent", "all")[1::-1]))
pA_r3("F18", "%d of %d reported" % tuple(pA_nov("all", "HF")[1::-1]))
add(pA_alloc("L644"), pA_SEC, "Novelty tally (item 2, run 6): map pairs reported in at least one source; not found in the sources searched; pending [reported; not found; "
    "pending; of]", [pA_all[1], pA_all[3], pA_all[2], 81], "%d of 81 reported; %d not found in the sources searched" % (pA_all[1], pA_all[3]),
    pA_S("TC", "TP", "TR"), "tier=all, outcome=all", "[R]",
    note="'Not found in the sources searched' is the standing wording. Run 6 (item 2d). PAIR_SUMMARY.tsv's verdicts give the same counts (asserted). Facts r3 F11.")
add(pA_alloc("L645"), pA_SEC, "Novelty tally by evidence tier [tier: reported; of]", {t: [pA_nov(t, "all")[1], pA_nov(t, "all")[0]] for t in ("Convergent", "Supported", "Flagged")},
    "; ".join("%s %d of %d" % (t, pA_nov(t, "all")[1], pA_nov(t, "all")[0]) for t in ("Convergent", "Supported", "Flagged")),
    pA_S("TC", "TP"), "tier=<tier>, outcome=all", "[R]", note="Facts r3 F12-F14.")
add(pA_alloc("L646"), pA_SEC, "Novelty tally by outcome [outcome: reported; of]", {o: [pA_nov("all", o)[1], pA_nov("all", o)[0]] for o in pA_OUT},
    "; ".join("%s %d of %d" % (o, pA_nov("all", o)[1], pA_nov("all", o)[0]) for o in pA_OUT),
    pA_S("TC", "TP"), "tier=all, outcome=<outcome>", "[R]", note="Facts r3 F15-F22 (heart failure: none of its pairs reported).")
pA_sl = pA_tsv(pA_P["SL"])
pA_sp = [r for r in pA_sl if r["part"] == "shortlist"]
pA_cx = [r for r in pA_sl if r["part"] == "context"]
assert len(pA_sp) + len(pA_cx) == len(pA_sl)
for pA_r in pA_sp:
    pA_k = pA_pair(pA_r["pair"])
    assert pA_k not in pA_rep and pA_r["item2"] == "not found in the sources searched" and pA_TIER[pA_k] == pA_r["tier"] in ("Convergent", "Supported"), pA_k
for pA_r in pA_cx:
    assert pA_pair(pA_r["pair"]) in pA_rep, pA_r["pair"]
pA_ag = [r for r in pA_sp if r["stage"] in ("approved", "in clinical development")]
pA_r3("F26", str(len(pA_sp)))
pA_r3("F28", ", ".join(r["pair"] for r in pA_cx))
add(pA_alloc("L647"), pA_SEC, "Druggability shortlist (item 4): shortlisted pairs (not found in the sources searched; Convergent or Supported; an agent or tractability); "
    "those with an approved or clinical-stage agent [pair: stage; agent]; context rows (already reported, with agents)",
    {"shortlisted": len(pA_sp), "with_agent": [[pA_ps(pA_pair(r["pair"])), r["stage"], r["agents"]] for r in pA_ag], "context": [pA_ps(pA_pair(r["pair"])) for r in pA_cx]},
    "%d shortlisted, %d with an approved or clinical-stage agent (%s); %d context rows" % (len(pA_sp), len(pA_ag), ", ".join(pA_ps(pA_pair(r["pair"])) for r in pA_ag), len(pA_cx)),
    pA_S("SL", "TP"), "part, stage, agents", "[R]",
    note="Every shortlisted pair is 'not found' in the run 6 tally and every context pair is reported (asserted). No efficacy claim. Facts r3 F26-F28.")
pA_scl = pA_col.OrderedDict()
for pA_r in pA_sp:
    pA_k = pA_pair(pA_r["pair"])
    pA_x = pA_I.get(pA_k)
    pA_c = "not in item 10" if pA_x is None else pA_x["cls"] if pA_x["status"] == "analysis set" else pA_x["status"]
    pA_scl.setdefault(pA_c, []).append(pA_ps(pA_k))
pA_r3("F29", "differ 1 (MINDY1–T2D)", "not in item 10 3 (CCND2–AF, RAD23B–T2D, SMPD3–eGFR)")
assert sum(len(v) for v in pA_scl.values()) == len(pA_sp)
pA_scl = pA_col.OrderedDict(sorted(pA_scl.items(), key=lambda kv: (["differ", "no detectable difference", "inconclusive"] + sorted(k for k in pA_scl if k.startswith("not testable")) + ["already seen", "join failed", "not in item 10"]).index(kv[0])))
add(pA_alloc("L648"), pA_SEC, "Item 10 class (or status) of the shortlisted pairs [class or status: pairs]", dict(pA_scl),
    "; ".join("%s %d (%s)" % (c, len(v), ", ".join(v)) for c, v in pA_scl.items()), pA_S("SL", "I10"), "cls / status joined on pair", "[R]",
    note="Facts r3 F29.")
pA_it = pA_tsv(pA_P["IT"], ",")
pA_ip = {pA_pair(r["pair_id"]) for r in pA_it}
pA_tr_ = sorted({r["intermediate"] for r in pA_it})
assert pA_ip == pA_MS and len(pA_it) == len(pA_ip) * len(pA_tr_)
pA_miss = {t: sum(1 for r in pA_it if r["intermediate"] == t and r["sig_level"] == "missing") for t in pA_tr_}
assert pA_miss == {t: sum(1 for r in pA_it if r["intermediate"] == t and r["intermediate_beta"].strip() in ("", "NA", "nan")) for t in pA_tr_}, pA_miss
pA_ukb = sorted({r["intermediate"] for r in pA_it if pA_TT(r["intermediate_ukb_overlap"])})
pA_mprot = {t: len({r["pair_id"].split("~")[0] for r in pA_it if r["intermediate"] == t and r["sig_level"] == "missing"}) for t in pA_tr_}
assert all("~" in r["pair_id"] for r in pA_it)
add(pA_alloc("L649"), pA_SEC, "Intermediate-trait table (S-M18; the 81 map pairs against each trait): rows; pairs; traits; pairs with no Phase 6 MR result for the "
    "protein on the trait (sig_level 'missing': not tested, not a null), by trait, and the proteins among them; traits whose resource overlaps UK Biobank",
    {"rows": len(pA_it), "pairs": len(pA_ip), "traits": pA_tr_, "missing": pA_miss, "missing_proteins": pA_mprot, "ukb_overlap": pA_ukb},
    "%d pairs x %d traits; pairs with no result: %s; UK Biobank overlap: %s" % (len(pA_ip), len(pA_tr_), "; ".join("%s %d" % (t, n) for t, n in pA_miss.items()),
                                                                                ", ".join(pA_ukb)),
    pA_S("IT"), "pair_id, intermediate, sig_level == 'missing', intermediate_beta, intermediate_ukb_overlap", "[R]",
    note="Structure only: the significance labels (bonf_proteome, bonf_targeted, fdr, suggestive) are to be traced to the script that made them before any "
         "result is printed (step 2 note loose end A). The file is from an older deposit folder and is in neither the release nor the workbook. In the deposit's "
         "scripts/scripts/paper3.1_ckm/phase6/05_integrate_strong_hits.R, 'missing' is a cell with no Phase 6 Wald-ratio or IVW row after a left join of the "
         "pairs-by-trait grid to Phase 6 by gene and trait: Phase 6's instrument need not be the map's, and whether that script made this file is not checked. "
         "The counts are per pair; a protein with two map pairs is counted twice (missing_proteins counts each protein once).")
assert pA_next[0] == 650, pA_next

pA_VR = pA_os.path.join(V3, "R1_stage1", "S1R1_06_claims_ledger", "_verify_pathA_4a", "verifier_files", "VERIFIER_4A_REPORT.md")
pA_vrm = pA_hl.md5(open(pA_VR, "rb").read()).hexdigest()
assert pA_vrm == "730f65ffbc18dae1928c1496ad53cc45", pA_vrm
pA_vrt = pA_io.open(pA_VR, encoding="utf-8").read()
assert pA_vrt.startswith("Verdicts on ledger rows L600-L649") and "REFUTED" not in pA_vrt.replace("no refuted row", "")
pA_vmp = pA_re.search(r"unique genes are fewer \(([^)]*)\)", pA_vrt).group(1)        # the verifier's own per-protein counts (its Q11 point 1)
pA_vmp = {m.group(1): int(m.group(2)) for m in pA_re.finditer(r"([A-Za-z][A-Za-z0-9-]*) (\d+)(?=,| of)", pA_vmp)}
assert pA_vmp == pA_mprot, (pA_vmp, pA_mprot)
pA_CHK = ("Fresh R verifier (Sonnet, 2026-11-28; briefed with paths, the U39 rule definitions and questions only, no values): re-derived from the source files "
          "in R, no row refuted. Report _verify_pathA_4a/verifier_files/VERIFIER_4A_REPORT.md (md5 %s; its R scripts and outputs in verifier_files/work/). "
          "Mutation test _verify_pathA_4a/pathA_ledger_mutate.py." % pA_vrm[:8])
pA_REV = {"L601": 2, "L608": 7, "L610": 6, "L621": 8, "L622": 8, "L623": 8, "L624": 8, "L625": 8, "L627": 8, "L640": 4, "L642": 5, "L649": 1}
for pA_i in range(600, 650):
    pA_id = "L%d" % pA_i
    EXT_CHECKS[pA_id] = pA_CHK + (" Wording revised after the check, per its Q11 point %d (values unchanged%s)." % (
        pA_REV[pA_id], "; 'missing_proteins' added, equal to the verifier's per-protein counts" if pA_id == "L649" else "") if pA_id in pA_REV else "")
