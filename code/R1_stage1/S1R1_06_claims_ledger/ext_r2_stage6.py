# -*- coding: utf-8 -*-
"""Stage 6.3b part 1 (written 2026-10-20): ledger rows L521-L537 = the 11 new rows of Stage 6 (S2-D37..S2-D39) and the six successor rows.

Executed by S1R1_build_ledger.py in ITS namespace (add, rel, ROWS, pd, np, V3, CKM, HERE, EXT_CHECKS ... are available). Every name defined here starts with s6_.
The module must run AFTER ext_r2_stage1.py and ext_r2_release.py (it reads the rows L663, L676 and L967 they build), so it is registered last in EXT_RANGES.
Specs: V3/R2_rewrite/review_R2/STAGE6_NEW_ROW_SPECS.tsv (S6N01-S6N07, S6N10-S6N12, S6N30, in file order) then STAGE6_SUCCESSOR_SPECS.tsv (L048, L676, L208, L329, L967, L419).
NOTHING IS TYPED: every value is read from the source named in the spec (a file, a line, a column) or from the ledger row the spec names; the structural anchors of each
source (md5, line, verbatim token, column, count) are asserted; each display is built from the value read and then asserted equal to the display the spec prints.
The spec's own expected numbers (37, 15, 10, 81, ...) are compared with the re-derived ones, never copied. A file whose md5 the spec pins is re-pinned to nothing here:
a changed md5 stops the build ("do not re-pin, report").
Successors are NEW rows: the predecessor stays (its generator still reads it). Ids are allocated consecutively from L521 and checked against the spec's expected id.
Exception: the leaves of the L676 successor are read from release/inputs/PROVIDERS.tsv and are NOT pinned to the spec's numbers, because that file changes at the
Declarations step (the row exists to follow it); the harness checks the current values.
"""
import csv as s6_csv, io as s6_io, json as s6_json, os as s6_os, re as s6_re, hashlib as s6_hl
from collections import Counter as s6_Counter

s6_csv.field_size_limit(10 ** 9)
s6_LED = {r["id"]: r for r in ROWS}                       # rows built so far (base rows and every earlier extension module)
s6_val = lambda i: s6_json.loads(s6_LED[i]["value"])
s6_P = lambda *a: s6_os.path.join(V3, *a)


def s6_tsv(p):
    with s6_io.open(p, encoding="utf-8", newline="") as fh:
        return list(s6_csv.DictReader(fh, delimiter="\t"))


def s6_csvrows(p):
    with s6_io.open(p, encoding="utf-8", newline="") as fh:
        return list(s6_csv.DictReader(fh))


def s6_md5(p):
    return s6_hl.md5(open(p, "rb").read()).hexdigest()


def s6_lines(p):
    with s6_io.open(p, encoding="utf-8", newline="") as fh:
        return [x.rstrip("\r") for x in fh.read().split("\n")]


s6_NIDS = ["S6N01", "S6N02", "S6N03", "S6N04", "S6N05", "S6N06", "S6N07", "S6N10", "S6N11", "S6N12", "S6N30"]
s6_NSPEC = s6_tsv(s6_P("R2_rewrite", "review_R2", "STAGE6_NEW_ROW_SPECS.tsv"))
assert [r["placeholder"] for r in s6_NSPEC] == s6_NIDS, [r["placeholder"] for r in s6_NSPEC]
s6_NS = {r["placeholder"]: r for r in s6_NSPEC}
s6_SSPEC = s6_tsv(s6_os.path.join(HERE, "STAGE6_SUCCESSOR_SPECS.tsv"))
assert [r["predecessor"] for r in s6_SSPEC] == ["L048", "L676", "L208", "L329", "L967", "L419"], [r["predecessor"] for r in s6_SSPEC]
assert all(r["status"] == "NEW ROW REQUIRED" for r in s6_SSPEC)
s6_SS = {r["predecessor"]: r for r in s6_SSPEC}
s6_next = [521]
s6_idmap = []
s6_N = {}                                                 # placeholder -> ledger id
s6_S = {}                                                 # predecessor -> id of its successor
s6_WORDS = "one two three four five six seven eight nine".split()


def s6_word(n):
    """A spelled integer for one to nine (the house rule), the numeral otherwise."""
    return s6_WORDS[n - 1] if 1 <= n <= 9 else str(n)


def s6_alloc(spec_key, expected):
    cid = "L%d" % s6_next[0]
    s6_next[0] += 1
    assert cid == expected, "allocated %s, the spec expects %s (%s)" % (cid, expected, spec_key)
    s6_idmap.append((spec_key, cid))
    return cid


def s6_new(ph, value, display, section, source, key, tag, note, check):
    """Add the row of placeholder `ph`. The value is checked against the first token of the spec's value_read_from_source (a re-derivation must agree with the
    reading the spec records, not copy it) and the display against the spec's printed display (the case of a spelled integer is folded: 'Five' / 'five')."""
    sp = s6_NS[ph]
    want = sp["printed_display"]
    if want.startswith("the count, as an integer"):
        want = s6_re.match(r"\d+", sp["value_read_from_source"]).group(0)
    want = s6_re.sub(r"\s*\(.*\)\s*$", "", want)
    assert display.lower() == want.lower(), "display of %s differs from the spec's printed display:\n  built: %r\n  spec : %r" % (ph, display, want)
    tok = sp["value_read_from_source"].split(" ")[0]
    assert str(value) == tok, "%s: the re-derived value %r differs from the reading the spec records (%r): report, do not copy" % (ph, value, tok)
    cid = s6_alloc(ph, "L%d" % (521 + s6_NIDS.index(ph)))
    s6_N[ph] = cid
    surf = sp["surfaces_to_resolve_in_1c"]
    if surf.startswith("as S6N"):
        surf = s6_NS[surf[3:].strip()]["surfaces_to_resolve_in_1c"]
    add(cid, section + " (placeholder %s)" % ph, sp["claim"], value, display, source, key, tag, "",
        note="Stage 6.3b, placeholder {{%s}}. Surfaces to resolve: %s. %s | Spec note: %s" % (ph, surf, note, sp["notes"]))
    EXT_CHECKS[cid] = check
    return cid


def s6_pin(path, *md5s):
    """The file's md5 equals every md5 given (the spec's, the v5 delivery manifest's); a mismatch stops the build."""
    h = s6_md5(path)
    for m in md5s:
        assert h == m, "source md5 differs from the pinned one (%s): %s vs %s; do not re-pin, report" % (path, h, m)
    return h


# ======================================================================================================== S6N01-S6N03: purity sensitivity (S2-D38)
s6_m = s6_re.fullmatch(r"grid ([0-9a-f]{32}); tiered ([0-9a-f]{32}); script S6_purity_check\.py ([0-9a-f]{32})", s6_NS["S6N01"]["source_md5"])
assert s6_m, s6_NS["S6N01"]["source_md5"]
s6_GR = s6_P("V4", "source_data", "tables_from_rds", "phase3_susie__susie_grid_results.csv")
s6_TI = s6_P("v3.2", "_engine_root", "results", "phase4_annotation", "table_s_pair_evidence_tiered.csv")
s6_PC = s6_P("R2_rewrite", "review_R2", "S6_purity_check.py")
s6_hg, s6_ht = s6_pin(s6_GR, s6_m.group(1)), s6_pin(s6_TI, s6_m.group(2))
s6_pin(s6_PC, s6_m.group(3))                              # the logic below re-implements this script (not imported), so the script it follows is pinned
s6_grid = s6_csvrows(s6_GR)
assert len(s6_grid) == s6_val("L663") == 256
s6_SET = ["strict", "relaxed", "exploratory", "robustness"]
s6_by = {}
for s6_r in s6_grid:
    s6_k = (s6_r["gene"], s6_r["outcome_name"])
    assert s6_r["setting"] not in s6_by.setdefault(s6_k, {}), "duplicate grid row %s %s" % (s6_k, s6_r["setting"])
    s6_by[s6_k][s6_r["setting"]] = s6_r
assert len(s6_by) == 64 and all(sorted(v) == sorted(s6_SET) for v in s6_by.values()), "the grid is not 64 pairs x 4 settings"
assert s6_Counter((s6_r["setting"], s6_r["min_abs_corr"], s6_r["L"]) for s6_r in s6_grid) == {("strict", "0.5", "10"): 64, ("relaxed", "0.2", "10"): 64, ("exploratory", "0.1", "10"): 64, ("robustness", "0.2", "5"): 64}


def s6_ncs(r):
    try:
        return int(float(r["n_cs_out"]))
    except (ValueError, KeyError):
        return None


s6_tirows = s6_csvrows(s6_TI)
s6_tier = {(s6_r["gene"], s6_r["outcome"]): s6_r for s6_r in s6_tirows}
assert len(s6_tier) == len(s6_tirows) == s6_val("L010") == 81
s6_sup = sorted(k for k, v in s6_tier.items() if v["susie_class"] == "supportive")
assert len(s6_sup) == s6_val("L017")["supportive"] == 47
s6_cov = [k for k in s6_sup if k in s6_by]
s6_unc = [k for k in s6_sup if k not in s6_by]
s6_zero = lambda k, sts: all(s6_ncs(s6_by[k][st]) == 0 for st in sts)       # n_cs_out is present and 0 in every named setting (a blank is not a zero)
s6_lost = [k for k in s6_cov if s6_zero(k, ("strict", "relaxed"))]
s6_n01, s6_n02, s6_n03 = len(s6_cov), len(s6_lost), len(s6_unc)
assert s6_n01 + s6_n03 == len(s6_sup)
assert all(k[1] == "eGFR" for k in s6_unc), "an uncovered supportive pair is not an eGFR pair: %s" % [k for k in s6_unc if k[1] != "eGFR"]
s6_m = s6_re.search(r"purity_xcheck\.py \(([A-Za-z0-9, ]+)\)", s6_NS["S6N03"]["value_read_from_source"])
assert s6_m and set(s6_m.group(1).split(", ")) == {k[0] for k in s6_unc} and len(s6_unc) == len(s6_m.group(1).split(", ")), "the ten uncovered genes differ from the spec's list"
# the notes of S6N02: tiers of the lost pairs, the robustness and four-setting counts, the pairs that differ, RAD23B-T2D
s6_m = s6_re.search(r"tiers (\d+) Flagged, (\d+) Supported, (\d+) Convergent = (\S+)\)", s6_NS["S6N02"]["value_read_from_source"])
assert s6_m
s6_tc = s6_Counter(s6_tier[k]["evidence_tier"] for k in s6_lost)
assert s6_tc == {"Flagged": int(s6_m.group(1)), "Supported": int(s6_m.group(2)), "Convergent": int(s6_m.group(3))}, s6_tc
s6_rb = tuple(s6_m.group(4).split("-"))
assert s6_tier[s6_rb]["evidence_tier"] == "Convergent" and s6_zero(s6_rb, s6_SET) and s6_rb in s6_lost
s6_m = s6_re.search(r"gives (\d+), because TGFB2-AF keeps one outcome credible set there; requiring all four settings gives (\d+)\.", s6_NS["S6N02"]["notes"])
assert s6_m
s6_n02_rob = sum(1 for k in s6_lost if s6_zero(k, ("robustness",)))
s6_n02_all = sum(1 for k in s6_lost if s6_zero(k, s6_SET))
assert (s6_n02_rob, s6_n02_all) == (int(s6_m.group(1)), int(s6_m.group(2))) and s6_ncs(s6_by[("TGFB2", "AF")]["robustness"]) == 1 and ("TGFB2", "AF") in s6_lost
s6_chk_pur = ("DERIVED: counted from the grid and the canonical tiered table by re-implementing S6_purity_check.py (md5 pinned to the spec); totals asserted (256 grid rows = L663, 64 pairs x 4 settings, "
              "47 supportive = L017, 81 pairs = L010); the spec's earlier counts (S6_purity_check.py, then the 6.2 writer's purity_xcheck.py) are compared, not copied; one build reader")
s6_src_pur = "V3/V4/source_data/tables_from_rds/phase3_susie__susie_grid_results.csv (md5 %s) JOIN V3/v3.2/_engine_root/results/phase4_annotation/table_s_pair_evidence_tiered.csv (md5 %s); logic of V3/R2_rewrite/review_R2/S6_purity_check.py" % (s6_hg, s6_ht)
s6_new("S6N01", s6_n01, str(s6_n01), "SM / Results: SuSiE purity sensitivity (S2-D38)", s6_src_pur, "derived: " + s6_NS["S6N01"]["source_quantity_id"], "[D]",
       "Re-derived at this build: %d canonical supportive pairs (L017), %d in the grid, %d not." % (len(s6_sup), s6_n01, s6_n03), s6_chk_pur)
s6_new("S6N02", s6_n02, str(s6_n02), "SM / Results: SuSiE purity sensitivity (S2-D38)", s6_src_pur, "derived: " + s6_NS["S6N02"]["source_quantity_id"], "[D]",
       "Re-derived at this build: %d of the %d covered pairs have n_cs_out == 0 in the strict and the relaxed setting (tiers %s; %s is one of them); adding robustness gives %d, requiring all four settings gives %d."
       % (s6_n02, s6_n01, ", ".join("%d %s" % (v, k) for k, v in sorted(s6_tc.items())), "-".join(s6_rb), s6_n02_rob, s6_n02_all), s6_chk_pur)
s6_new("S6N03", s6_n03, str(s6_n03), "SM / Results: SuSiE purity sensitivity (S2-D38)", s6_src_pur, "derived: " + s6_NS["S6N03"]["source_quantity_id"] + "; every uncovered pair's outcome == eGFR (asserted)", "[D]",
       "Re-derived at this build: %d supportive pairs are not in the grid; all %d have outcome eGFR (asserted, genes: %s)." % (s6_n03, s6_n03, ", ".join(sorted(k[0] for k in s6_unc))), s6_chk_pur)

# ======================================================================================================== S6N04: the executed class rule reproduces the 81 labels
s6_RB = s6_P("paper3_deposit_request_v4", "scripts", "scripts", "paper3.1_ckm", "phase4", "12_rebuild_pair_evidence.R")
s6_B1 = s6_P("paper3_deposit_request_v5", "files", "results", "repro_phase1_hg38", "phase3_susie", "susie_coloc_results.csv")
s6_V5 = s6_P("paper3_deposit_request_v5")
s6_MAN = {r["relative_path"]: r for r in s6_tsv(s6_os.path.join(s6_V5, "MANIFEST.tsv"))}
s6_RC = s6_P("R2_rewrite", "review_R2", "S6_classrule_recon.py")
s6_pin(s6_RC, s6_NS["S6N04"]["source_md5"])
s6_hb1 = s6_pin(s6_B1, s6_MAN["files/results/repro_phase1_hg38/phase3_susie/susie_coloc_results.csv"]["md5_copy"])
s6_rl = s6_lines(s6_RB)
assert s6_rl[517].startswith("susie_classify <- function(g, o) {") and s6_rl[560] == "}", "susie_classify is no longer on lines 518-561 of 12_rebuild_pair_evidence.R"
s6_body = "\n".join(s6_rl[517:561])
for s6_t in ('sub <- susie[gene == g & outcome_name == o]', 'rel <- sub[1]', 'all(c("converged_exp", "converged_out") %in% names(rel))',
             '!(isTRUE(rel$converged_exp[1]) && isTRUE(rel$converged_out[1]))', 'return("not_evaluable")', 'if ("classification" %in% names(rel) && !is.na(rel$classification[1])) {',
             'if (is.na(h4)) return("not_evaluable")'):
    assert s6_t in s6_body, "12_rebuild_pair_evidence.R l.518-561 no longer holds: %s" % s6_t
s6_m4 = s6_re.fullmatch(r"\s*if \(h4 >= (\d\.\d+)\) return\(\"supportive\"\)", s6_rl[557])
s6_m3 = s6_re.fullmatch(r"\s*if \(!is\.na\(h3\) && h3 > (\d\.\d+)\) return\(\"discordant\"\)", s6_rl[558])
assert s6_m4 and s6_m3 and s6_rl[559].strip() == 'return("inconclusive")', (s6_rl[557], s6_rl[558], s6_rl[559])
s6_H4, s6_H3 = float(s6_m4.group(1)), float(s6_m3.group(1))
assert s6_H4 == s6_val("L236"), (s6_H4, s6_val("L236"))     # the supportive level of the rule is the PP.H4 level of L236 (0.80)


def s6_isT(x):
    return x.strip() in ("TRUE", "True", "true", "T")      # a logical as data.table::fread reads it; an empty cell is NA, and isTRUE(NA) is FALSE


def s6_num(x):
    try:
        return float(x)
    except ValueError:
        return None                                        # empty or NA


def s6_susie_classify(sub, cols):
    """susie_classify() of 12_rebuild_pair_evidence.R l.518-561 on the rows `sub` (dicts, file order) of one gene x outcome; `cols` = the table's column names."""
    if not sub:
        return None
    if len(sub) > 1 and "classification" in cols and len({r["classification"] for r in sub}) > 1:
        raise AssertionError("conflicting duplicate SuSiE rows (the rule stops here)")
    if "setting" in cols and any(r["setting"] not in ("", "NA") for r in sub):
        rl_ = [r for r in sub if r["setting"] == "relaxed"]
        rel_ = rl_[0] if rl_ else sub[0]
    else:
        rel_ = sub[0]
    if "converged_exp" in cols and "converged_out" in cols and not (s6_isT(rel_["converged_exp"]) and s6_isT(rel_["converged_out"])):
        return "not_evaluable"
    if "classification" in cols and rel_["classification"] not in ("", "NA"):
        return rel_["classification"]
    h4, h3 = s6_num(rel_["PP.H4_susie"]), s6_num(rel_["PP.H3_susie"])
    if h4 is None:
        return "not_evaluable"
    if h4 >= s6_H4:
        return "supportive"
    if h3 is not None and h3 > s6_H3:
        return "discordant"
    return "inconclusive"


s6_b1rows = s6_csvrows(s6_B1)
s6_b1cols = list(s6_b1rows[0].keys())
assert "setting" not in s6_b1cols and "classification" not in s6_b1cols and {"converged_exp", "converged_out", "PP.H4_susie", "PP.H3_susie"} <= set(s6_b1cols)
s6_grp = {}
for s6_r in s6_b1rows:
    s6_grp.setdefault((s6_r["gene"], s6_r["outcome_name"]), []).append(s6_r)
assert len(s6_b1rows) == len(s6_grp) == len(s6_tier) == s6_val("L010") and set(s6_grp) == set(s6_tier)
s6_lab = {k: s6_susie_classify(v, s6_b1cols) for k, v in s6_grp.items()}
s6_diff = sorted(k for k in s6_grp if s6_lab[k] != s6_tier[k]["susie_class"])
s6_n04 = len(s6_grp) - len(s6_diff)
assert not s6_diff, "the executed rule does not reproduce susie_class for %s" % s6_diff
assert s6_n04 == len(s6_b1rows) == 81
assert s6_Counter(s6_lab.values()) == {k: v for k, v in s6_val("L017").items()}, s6_Counter(s6_lab.values())
assert s6_re.search(r"fallback-on-B1 vs susie_class, (\d+) differences over (\d+) pairs", s6_NS["S6N04"]["value_read_from_source"]).groups() == (str(len(s6_diff)), str(len(s6_grp)))
s6_ne = sorted("-".join(k) for k, v in s6_lab.items() if v == "not_evaluable")
s6_dc = sorted("-".join(k) for k, v in s6_lab.items() if v == "discordant")
s6_new("S6N04", s6_n04, str(s6_n04), "SM: grading (SuSiE class rule)",
       "V3/R2_rewrite/review_R2/S6_classrule_recon.py (md5 %s); rule: V3/paper3_deposit_request_v4/scripts/scripts/paper3.1_ckm/phase4/12_rebuild_pair_evidence.R l.518-561 (md5 %s); input: V3/paper3_deposit_request_v5/files/results/repro_phase1_hg38/phase3_susie/susie_coloc_results.csv (v5 B1, md5 %s); compared with susie_class of V3/v3.2/_engine_root/results/phase4_annotation/table_s_pair_evidence_tiered.csv (md5 %s)"
       % (s6_md5(s6_RC), s6_md5(s6_RB), s6_hb1, s6_ht),
       "quantity_id=%s; pairs whose label equals susie_class" % s6_NS["S6N04"]["source_quantity_id"], "[R]",
       "Re-implemented at this build (not imported): first row per pair; either fit not converged -> not_evaluable; PP.H4_susie NA -> not_evaluable; PP.H4_susie >= %.2f -> supportive; PP.H3_susie > %.2f -> discordant; else inconclusive "
       "(the thresholds are parsed from l.558-559). B1 has no setting or classification column, so those branches do not fire. %d of %d labels reproduced, 0 differences; classes %s; not evaluable: %s; discordant: %s."
       % (s6_H4, s6_H3, s6_n04, len(s6_grp), ", ".join("%s %d" % kv for kv in sorted(s6_Counter(s6_lab.values()).items())), ", ".join(s6_ne), ", ".join(s6_dc)),
       "DERIVED: the executed rule re-implemented in Python from the R source lines and applied to v5 B1; 81 of 81 labels equal susie_class; the spec records an independent R reproduction (6.1b verifier) and the orchestrator's Python script (md5 pinned); one build reader")

# ======================================================================================================== S6N05-S6N07: SuSiE engine settings, quoted from the v5 code
s6_PH3 = s6_os.path.join(s6_V5, "scripts", "scripts", "paper3.1_ckm", "phase3")
s6_F15, s6_F26, s6_F29 = [s6_os.path.join(s6_PH3, n) for n in ("15_susie_coloc.R", "26_susie_coloc_egfr.R", "29_candidate_susie.R")]
s6_m26 = s6_re.search(r"26 md5 ([0-9a-f]{32})", s6_NS["S6N05"]["notes"])
assert s6_m26
s6_h15 = s6_pin(s6_F15, s6_NS["S6N05"]["source_md5"], s6_NS["S6N06"]["source_md5"], s6_MAN["scripts/scripts/paper3.1_ckm/phase3/15_susie_coloc.R"]["md5_copy"])
s6_h26 = s6_pin(s6_F26, s6_m26.group(1), s6_MAN["scripts/scripts/paper3.1_ckm/phase3/26_susie_coloc_egfr.R"]["md5_copy"])
s6_h29 = s6_pin(s6_F29, s6_NS["S6N07"]["source_md5"], s6_MAN["scripts/scripts/paper3.1_ckm/phase3/29_candidate_susie.R"]["md5_copy"])
s6_l15, s6_l26, s6_l29 = s6_lines(s6_F15), s6_lines(s6_F26), s6_lines(s6_F29)


def s6_Lcalls(lines, linenos):
    """The L of every susie_rss(...) call of an engine file, read from the line that follows each call opener; the openers are exactly the lines named."""
    opens = [i + 1 for i, l in enumerate(lines) if s6_re.match(r"\s*susieR::susie_rss\(", l)]
    assert opens == [n - 1 for n in linenos], "susie_rss calls are no longer on the lines the spec names: %s vs %s" % (opens, [n - 1 for n in linenos])
    out = []
    for n in linenos:
        m = s6_re.fullmatch(r"\s*L = (\d+), min_abs_corr = 0, verbose = FALSE, check_LD = FALSE, max_iter = SUSIE_MAX_ITER\),", lines[n - 1])
        assert m, "line %d is not the L / min_abs_corr / max_iter line of a susie_rss call: %r" % (n, lines[n - 1])
        out.append(int(m.group(1)))
    return out


s6_N15 = [int(s6_NS["S6N05"]["source_line"]), int(s6_re.search(r"15 L(\d+)", s6_NS["S6N05"]["notes"]).group(1))]      # the two L lines of engine 15 (spec: l.466; notes: l.473)
s6_L15 = s6_Lcalls(s6_l15, s6_N15)
s6_m = s6_re.search(r"26 L(\d+)/L(\d+)", s6_NS["S6N05"]["notes"])
s6_L26 = s6_Lcalls(s6_l26, [int(s6_m.group(1)), int(s6_m.group(2))])
assert "L = 10" in s6_NS["S6N05"]["source_column"] and len(set(s6_L15 + s6_L26)) == 1
s6_Lmain = s6_L15[0]
s6_new("S6N05", s6_Lmain, str(s6_Lmain), "SM / Methods: SuSiE engine settings (v5 code)",
       "V3/paper3_deposit_request_v5/scripts/scripts/paper3.1_ckm/phase3/15_susie_coloc.R; line %d (and %d); md5 %s; 26_susie_coloc_egfr.R lines %s and %s; md5 %s" % (s6_N15[0], s6_N15[1], s6_h15, s6_m.group(1), s6_m.group(2), s6_h26),
       "quantity_id=%s; token L = %d inside susieR::susie_rss(...)" % (s6_NS["S6N05"]["source_quantity_id"], s6_Lmain), "[R]",
       "Quoted at this build: line %d of 15 reads \"%s\" (the call opens on line %d); the same L is on 15 l.%d and on 26 l.%s and %s; the four calls are the only susie_rss calls of the two files and all pass max_iter = SUSIE_MAX_ITER. "
       "The run-time md5 of 15 is recorded by the 15 checkpoint (v5 REPORT Rule 6); this row pins the delivered bytes." % (s6_N15[0], s6_l15[s6_N15[0] - 1].strip(), s6_N15[0] - 1, s6_N15[1], s6_m.group(1), s6_m.group(2)),
       "SRC-QUOTE: read from 15_susie_coloc.R l.%d (and l.%d; 26 l.%s, %s); the md5 of both files (the spec's and the v5 manifest's) and the verbatim call structure are asserted at every build; one reader, not independently re-derived" % (s6_N15[0], s6_N15[1], s6_m.group(1), s6_m.group(2)))
s6_m = s6_re.search(r"SUSIE_MAX_ITER <- (\d+)L\s*$", s6_l15[int(s6_NS["S6N06"]["source_line"]) - 1])
assert s6_m and s6_NS["S6N06"]["source_column"] in s6_l15[int(s6_NS["S6N06"]["source_line"]) - 1] and s6_l15[int(s6_NS["S6N06"]["source_line"]) - 1].startswith('if (!exists("SUSIE_MAX_ITER")) ')
s6_it = int(s6_m.group(1))
assert s6_re.search(r"SUSIE_MAX_ITER <- (\d+)L\s*$", s6_l26[54]).group(1) == s6_m.group(1), "26 l.55 no longer carries the same default ceiling"
assert {r["max_iter_used"] for r in s6_b1rows} == {str(s6_it)}, "max_iter_used in v5 B1 is not the default ceiling in every row"
s6_new("S6N06", s6_it, "{:,}".format(s6_it), "SM / Methods: SuSiE engine settings (v5 code)",
       "V3/paper3_deposit_request_v5/scripts/scripts/paper3.1_ckm/phase3/15_susie_coloc.R; line %s; md5 %s" % (s6_NS["S6N06"]["source_line"], s6_h15),
       "quantity_id=%s; token %s" % (s6_NS["S6N06"]["source_quantity_id"], s6_NS["S6N06"]["source_column"]), "[R]",
       "Quoted at this build: line %s reads \"%s\" (a default: the cascade may set SUSIE_MAX_ITER before sourcing, so the ceiling the fits RAN under is the max_iter_used column of v5 B1, asserted to be %d in all %d rows; 26 l.55 carries the same default)."
       % (s6_NS["S6N06"]["source_line"], s6_l15[int(s6_NS["S6N06"]["source_line"]) - 1].strip(), s6_it, len(s6_b1rows)),
       "SRC-QUOTE: read from 15_susie_coloc.R l.%s; the verbatim token, the line and the md5 are asserted at every build; confirmed by max_iter_used == %d in all %d rows of v5 B1; one reader" % (s6_NS["S6N06"]["source_line"], s6_it, len(s6_b1rows)))
# S6N07: 29 evaluates 15's lines a..z (non-eGFR) or 26's head (eGFR): the L = 10 calls lie inside those ranges
s6_a = 1 + next(i for i, l in enumerate(s6_l15) if "Helper: LD matrix" in l)
s6_z = next(i for i, l in enumerate(s6_l15) if "Main loop" in l)                                 # 0-based index of the 'Main loop' line = 1-based z (= that line - 1)
s6_cut26 = 1 + next(i for i, l in enumerate(s6_l26) if "Main loop" in l)
s6_m = s6_re.search(r"15 lines (\d+)-(\d+) / 26 lines (\d+)-(\d+)", s6_NS["S6N07"]["claim"])
assert s6_m and (s6_a, s6_z, 1, s6_cut26 - 1) == tuple(int(x) for x in s6_m.groups()), (s6_a, s6_z, s6_cut26 - 1, s6_m.groups())
assert all(s6_a <= n <= s6_z for n in s6_N15) and all(1 <= int(n) <= s6_cut26 - 1 for n in s6_re.search(r"26 L(\d+)/L(\d+)", s6_NS["S6N05"]["notes"]).groups())
s6_lnum = lambda lines, pat: [i + 1 for i, l in enumerate(lines) if pat in l]
s6_e15 = s6_lnum(s6_l29, 'eng <- file.path(B, "scripts/paper3.1_ckm/phase3/15_susie_coloc.R")')
s6_ab = s6_lnum(s6_l29, 'a <- grep("Helper: LD matrix", src)[1]; z <- grep("Main loop", src)[1] - 1L')
s6_ev = s6_lnum(s6_l29, 'eval(parse(text = paste(src[a:z], collapse = "\\n")), envir = globalenv())')
s6_e26 = s6_lnum(s6_l29, 'eng <- file.path(B, "scripts/paper3.1_ckm/phase3/26_susie_coloc_egfr.R")')
s6_c26 = s6_lnum(s6_l29, 'src <- readLines(eng); cut <- grep("Main loop", src)[1]')
s6_v26 = s6_lnum(s6_l29, 'eval(parse(text = paste(src[seq_len(cut - 1)], collapse = "\\n")), envir = globalenv())')
assert len(s6_e15) == len(s6_ab) == len(s6_ev) == len(s6_e26) == len(s6_c26) == len(s6_v26) == 1 and s6_e15[0] < s6_ab[0] < s6_ev[0], "29_candidate_susie.R no longer evaluates the engine ranges as the spec says"
assert not [l for l in s6_l29 if s6_re.search(r"\bL\s*=\s*\d", l) and not l.lstrip().startswith("#")], "29_candidate_susie.R sets an L of its own"
assert len(set(s6_L15 + s6_L26)) == 1
s6_new("S6N07", s6_Lmain, str(s6_Lmain), "SM / Methods: SuSiE engine settings (v5 code)",
       "V3/paper3_deposit_request_v5/scripts/scripts/paper3.1_ckm/phase3/29_candidate_susie.R; lines %d-%d (md5 %s) evaluating 15_susie_coloc.R lines %d-%d (md5 %s) and 26_susie_coloc_egfr.R lines 1-%d (md5 %s); the L = %d calls are 15 l.%d, l.%d and 26 l.%s, l.%s"
       % (s6_e15[0], s6_ev[0], s6_h29, s6_a, s6_z, s6_h15, s6_cut26 - 1, s6_h26, s6_Lmain, s6_N15[0], s6_N15[1], s6_re.search(r"26 L(\d+)/L(\d+)", s6_NS["S6N05"]["notes"]).group(1), s6_re.search(r"26 L(\d+)/L(\d+)", s6_NS["S6N05"]["notes"]).group(2)),
       "quantity_id=%s; L = %d inside the evaluated range" % (s6_NS["S6N07"]["source_quantity_id"], s6_Lmain), "[R]",
       "Quoted at this build: 29 l.%d names engine 15, l.%d computes a = first 'Helper: LD matrix' line and z = the 'Main loop' line - 1, l.%d evaluates src[a:z] (non-eGFR); for eGFR l.%d names engine 26, l.%d takes cut = the 'Main loop' line and l.%d evaluates lines 1 to cut - 1. "
       "Ranges re-computed from the engine files (%d-%d and 1-%d) and compared with the ranges in the spec; both ranges contain the L = %d calls; 29 sets no L of its own (the spec cites lines 110-114; the engine-path line is %d). "
       "The strict refit (31) patches min_abs_corr only, with L unchanged (closure section 3)." % (s6_e15[0], s6_ab[0], s6_ev[0], s6_e26[0], s6_c26[0], s6_v26[0], s6_a, s6_z, s6_cut26 - 1, s6_Lmain, s6_e15[0]),
       "SRC-QUOTE: read from 29_candidate_susie.R l.%d-%d and the L lines of 15 and 26; the md5 of the three files and the evaluated ranges are asserted at every build; one reader, not independently re-derived" % (s6_e15[0], s6_ev[0]))

# ======================================================================================================== S6N10, S6N11: Supplementary Note, quoted from the topology scripts
s6_CF = s6_P("R1_stage1", "S1R1_02_topology_note", "S1R1_topo_config.R")
s6_h = s6_pin(s6_CF, s6_NS["S6N10"]["source_md5"])
s6_cl = s6_lines(s6_CF)
s6_m = s6_re.fullmatch(r'FG\s*<-\s*c\((.*)\)\s*#\s*FinnGen R10 outcomes', s6_cl[17])
assert s6_m and s6_NS["S6N10"]["source_line"].startswith("18"), s6_cl[17]
s6_FG = s6_re.findall(r'"([^"]+)"', s6_m.group(1))
s6_SO = dict(s6_re.findall(r'(\w+) = "([^"]+)"', " ".join(s6_cl[19:21])))
s6_OUT8 = s6_re.findall(r'"([^"]+)"', s6_re.fullmatch(r'OUT8\s*<-\s*c\((.*)\)', s6_cl[16].split("#")[0].strip()).group(1))
assert s6_cl[19].lstrip().startswith("SOURCE_OF <- c(") and len(s6_FG) == len(set(s6_FG)) and set(s6_SO) == set(s6_OUT8) and len(s6_OUT8) == s6_val("L002") == 8
assert all(s6_SO[g] == "FinnGen R10" for g in s6_FG) and sorted(g for g in s6_SO if s6_SO[g] == "FinnGen R10") == sorted(s6_FG), "the FinnGen outcomes of FG and SOURCE_OF differ"
assert {s6_SO[g] for g in s6_OUT8 if g not in s6_FG} == {"MEGASTROKE", "CKDGen"}
s6_new("S6N10", len(s6_FG), s6_word(len(s6_FG)), "SM: Supplementary Note (shared signals)",
       "V3/R1_stage1/S1R1_02_topology_note/S1R1_topo_config.R; line 18 (FG), lines 20-21 (SOURCE_OF); md5 %s" % s6_h,
       "quantity_id=%s; token FG <- c(%s)" % (s6_NS["S6N10"]["source_quantity_id"], ", ".join('"%s"' % g for g in s6_FG)), "[R]",
       "Quoted at this build: line 18 reads \"%s\"; the five elements (%s) all map to FinnGen R10 in SOURCE_OF (lines 20-21), the other %d of the %d outcomes (L002) to MEGASTROKE and CKDGen. The ledger display is the lower-case word; "
       "the Note's first sentence prints it with a capital." % (s6_cl[17].strip(), ", ".join(s6_FG), len(s6_OUT8) - len(s6_FG), len(s6_OUT8)),
       "SRC-QUOTE: read from S1R1_topo_config.R l.18 and l.20-21; the md5, the verbatim token and the SOURCE_OF mapping of every FG element are asserted at every build; one reader, not independently re-derived")
s6_RM = s6_P("R1_stage1", "S1R1_02_topology_note", "S1R1_topo_s10_random_matched.R")
s6_h = s6_pin(s6_RM, s6_NS["S6N11"]["source_md5"])
s6_rm = s6_lines(s6_RM)
assert s6_NS["S6N11"]["source_column"] in s6_rm[28], s6_rm[28]
s6_m = s6_re.fullmatch(r"mb <- c\(([0-9., ]+)\)", s6_rm[28].split("#")[0].strip())
s6_edges = [float(x) for x in s6_m.group(1).split(",")]
s6_m = s6_re.search(r"qs <- quantile\(ii\$LDSC, seq\(0, 1, (0\.\d+)\)\)", s6_rm[27])
assert s6_m and s6_edges == sorted(set(s6_edges)) and "cut(mafUK10K, mb, include.lowest = TRUE)" in s6_rm[29] and "cut(LDSC, qs)" in s6_rm[29] and "cut(mafUK10K, mb, include.lowest = TRUE)" in s6_rm[30]
s6_dec = int(round(1 / float(s6_m.group(1))))
s6_m = s6_re.search(r"lapply\(1:(\d+), function\(s\)", s6_rm[41])
assert s6_m and int(s6_m.group(1)) == s6_val("L507")[4] == 30 and "sample.int(length(p), need$N[k])" in s6_rm[42], "the 30 sets differ from L507"
s6_nb = len(s6_edges) - 1
s6_new("S6N11", s6_nb, s6_word(s6_nb), "SM: Supplementary Note (shared signals)",
       "V3/R1_stage1/S1R1_02_topology_note/S1R1_topo_s10_random_matched.R; line 29 (mb), lines 28 (deciles), 30-32 (strata), 42-43 (30 sets); md5 %s" % s6_h,
       "quantity_id=%s; token %s" % (s6_NS["S6N11"]["source_quantity_id"], s6_NS["S6N11"]["source_column"]), "[R]",
       "Quoted at this build: line 29 reads \"%s\" (%d edges, so %d bins; include.lowest = TRUE at lines 30-31); line 28 cuts the instruments' LD scores at deciles (seq(0, 1, 0.1), %d strata of LD score) and line 42 draws %d sets (= L507 leaf [4]). "
       "No bin edge is printed in the Note." % (s6_rm[28].strip(), len(s6_edges), s6_nb, s6_dec, s6_val("L507")[4]),
       "SRC-QUOTE: read from S1R1_topo_s10_random_matched.R l.29 (and l.28, l.30-31, l.42); the md5, the verbatim token and the 30 sets (= L507) are asserted at every build; one reader, not independently re-derived")

# ======================================================================================================== S6N12: Open Targets release of the 6 October audit
s6_OJ = s6_P("R2_rewrite", "tables", "P31R_Table2_provenance", "devstage_opentargets_20261006.json")
s6_h = s6_pin(s6_OJ, s6_NS["S6N12"]["source_md5"])
s6_oj = s6_json.load(s6_io.open(s6_OJ, encoding="utf-8"))
s6_mt = s6_oj["meta"]["data"]["meta"]
s6_dv, s6_av = s6_mt["dataVersion"], s6_mt["apiVersion"]
assert s6_re.fullmatch(r"\d\d", s6_dv["year"]) and s6_re.fullmatch(r"\d\d", s6_dv["month"]) and s6_dv["iteration"] is None, s6_dv
assert s6_av["x"] == s6_dv["year"] and int(s6_av["y"]) == int(s6_dv["month"]), "apiVersion and dataVersion disagree: %s %s" % (s6_av, s6_dv)
assert s6_oj["queried"] == s6_val("L500") == "2026-10-06", (s6_oj["queried"], s6_val("L500"))   # the audit date of L500
s6_rel = "%s.%s" % (s6_dv["year"], s6_dv["month"])
s6_new("S6N12", s6_rel, s6_rel, "SM: development stage (Open Targets release)",
       "V3/R2_rewrite/tables/P31R_Table2_provenance/devstage_opentargets_20261006.json; key meta.data.meta.dataVersion; md5 %s" % s6_h,
       "quantity_id=%s; dataVersion.year, dataVersion.month" % s6_NS["S6N12"]["source_quantity_id"], "[D]",
       "Read at this build: dataVersion year '%s', month '%s' (iteration null), apiVersion %s.%s.%s; the file's 'queried' key is %s (the audit date, L500). Stored as the string so that the month keeps its leading zero."
       % (s6_dv["year"], s6_dv["month"], s6_av["x"], s6_av["y"], s6_av["z"], s6_oj["queried"]),
       "DERIVED: read from the meta block of the Open Targets response file (md5 pinned to the spec); year, month and the API version are cross-checked and the query date is asserted equal to L500; one reader")

# ======================================================================================================== S6N30: DNER's cystatin-C Effect (and the Figure S3 frame, read once for S6N30 and the L208 successor)
s6_FR = s6_P("R2_rewrite", "figures", "af3", "source_data", "FigureS3__renal_proteins.csv")
s6_hfr = s6_md5(s6_FR)
s6_fr = pd.read_csv(s6_FR)
assert len(s6_fr) == s6_val("L208")[1] == 17 and not s6_fr.gene.duplicated().any()
s6_EX = s6_P("paper3_deposit_request_v5", "extracts", "C1_CKDGen_eGFRcys_Stanzick2021_rows_at_89_rsids.tsv")
s6_m = s6_re.fullmatch(r"([0-9a-f]{32}) \(the extract\)", s6_NS["S6N30"]["source_md5"].split(";")[0].strip())
s6_hx = s6_pin(s6_EX, s6_m.group(1), s6_MAN["extracts/C1_CKDGen_eGFRcys_Stanzick2021_rows_at_89_rsids.tsv"]["md5_copy"])
s6_xl = s6_lines(s6_EX)
s6_xh = next(s6_csv.reader([s6_xl[0]], delimiter="\t"))
s6_xr = dict(zip(s6_xh, next(s6_csv.reader([s6_xl[int(s6_NS["S6N30"]["source_line"].split(" ")[0]) - 1]], delimiter="\t"))))
s6_m = s6_re.search(r"MarkerName (\S+), RSID (\w+)\)", s6_NS["S6N30"]["source_line"])
s6_dn = s6_fr[s6_fr.gene == "DNER"].iloc[0]
assert s6_xh.index("Effect") + 1 == 6 and s6_NS["S6N30"]["source_column"] == "Effect (column 6)"
assert s6_xr["MarkerName"] == s6_m.group(1) and s6_xr["RSID"] == s6_m.group(2) == s6_dn.SNP, "the extract line is not DNER's instrument"
assert s6_re.fullmatch(r"-?\d+", s6_xr["Effect"]) and float(s6_xr["Effect"]) == 0 and s6_dn.cys_b == 0
s6_effdp = max(len(s6_x["Effect"].split(".")[1]) if "." in s6_x["Effect"] else 0 for s6_x in (dict(zip(s6_xh, next(s6_csv.reader([l], delimiter="\t")))) for l in s6_xl[1:] if l.strip()))
assert s6_effdp == s6_val("L505")[8] == 4, "the extract's Effect is not printed to the four decimals of L505"
assert float(s6_xr["P.value"]) == s6_dn.cys_p and float(s6_xr["StdErr"]) == float(s6_re.search(r"StdErr (\S+),", s6_NS["S6N30"]["value_read_from_source"]).group(1))
assert [g for g in s6_fr.gene if s6_fr[s6_fr.gene == g].cys_b.iloc[0] == 0] == ["DNER"]
s6_new("S6N30", int(s6_xr["Effect"]), str(int(s6_xr["Effect"])), "Figures: kidney (Figure S3)",
       "V3/paper3_deposit_request_v5/extracts/C1_CKDGen_eGFRcys_Stanzick2021_rows_at_89_rsids.tsv; line %s; column Effect; md5 %s; cross-checked against the Figure S3 frame V3/R2_rewrite/figures/af3/source_data/FigureS3__renal_proteins.csv (md5 %s)"
       % (s6_NS["S6N30"]["source_line"].split(" ")[0], s6_hx, s6_hfr),
       "quantity_id=%s; column Effect (column 6)" % s6_NS["S6N30"]["source_quantity_id"], "[D]",
       "Read at this build: the extract's Effect field for %s (%s) is the printed \"%s\", StdErr %s, P.value %s, P.value.GC %s; the extract prints Effect to at most %d decimals (= L505 leaf [8]). The frame's instrument-scaled cys_b is also exactly 0 for DNER and for no other protein "
       "(the generator asserts the same, P31R_FigS3.R l.53). The quantity is the CKDGen file's Effect field; the frame's cys_b is a second reading of the same zero."
       % (s6_xr["RSID"], s6_xr["MarkerName"], s6_xr["Effect"], s6_xr["StdErr"], s6_xr["P.value"], s6_xr["P.value.GC"], s6_effdp),
       "DERIVED: read from the CKDGen cystatin-C extract line (md5 pinned to the spec and the v5 manifest) and cross-checked against the Figure S3 frame (cys_b == 0 for DNER only; cys_p equals the extract's P.value); one reader")
assert s6_next[0] == 532 and len(s6_idmap) == 11, (s6_next, s6_idmap)


# ======================================================================================================== successors
def s6_succ(pred, value, display, claim, source, key, note, check, tag=None, pin=True):
    """Add the successor of `pred` (a new row; the predecessor stays). The display is checked against the spec's printed display (for an unchanged text, also against the
    predecessor's) and the leaves against the spec's leaves; pin=False skips the two spec comparisons for a row that follows its input (L676)."""
    sp = s6_SS[pred]
    sd = sp["successor_display"]
    unchanged = "identical text" in sd or "unchanged text" in sd
    want = sp["predecessor_display"] if unchanged else sd
    want = s6_re.sub(r"\s*\((?:unchanged text|identical text)\)\s*$", "", want)
    if pin:
        assert display == want, "display of the successor of %s differs from the spec's printed display:\n  built: %r\n  spec : %r" % (pred, display, want)
        assert value == s6_json.loads(sp["successor_value_leaves_in_stored_order"]), "leaves of the successor of %s differ from the spec:\n  built: %r\n  spec : %r" % (pred, value, sp["successor_value_leaves_in_stored_order"])
    if unchanged:
        assert display == s6_LED[pred]["display"], "the successor of %s must print the predecessor's text unchanged" % pred
    cid = s6_alloc(pred, s6_re.search(r"expected (L\d+)", sp["successor_id"]).group(1))
    s6_S[pred] = cid
    add(cid, s6_LED[pred]["section"] + " (successor of %s)" % pred, claim + " [successor of %s: %s]" % (pred, note[0]), value, display,
        source + "; the old row %s is unchanged" % pred, key, tag or s6_LED[pred]["tag"], s6_LED[pred]["load_bearing"], note=note[1])
    EXT_CHECKS[cid] = check
    return cid


# ---------------------------------------------------------------------------------------------------- successor of L048
s6_oc = pd.read_csv(s6_P("R1_stage1", "S1R1_05b_outcome_checks", "S1R1_outcome_checks.tsv"), sep="\t")
s6_excl = s6_oc[s6_oc.pair.str.endswith("signal B")]
assert len(s6_oc) == 7 and list(s6_excl.index) == [6] and s6_excl.pair.iloc[0] == "ARG1-T2D signal B", "the ARG1 signal-B sensitivity row is not the seventh row"
s6_six = s6_oc[~s6_oc.pair.str.endswith("signal B")]
assert len(s6_six) == s6_val("L268") == 6 and list(s6_six.index) == list(range(6)) and s6_six.bonferroni_6.dtype == bool
s6_v048 = [int((s6_six["class"] == "concordant").sum()), len(s6_six), int(s6_six.bonferroni_6.sum())]
assert [s6_v048[0], s6_v048[2]] == s6_val("L048"), (s6_v048, s6_val("L048"))
s6_succ("L048", s6_v048, "%d of %d / %d of %d" % (s6_v048[0], s6_v048[1], s6_v048[2], s6_v048[1]),
        "Pre-declared pairs concordant in the external resource (p < 0.05), pairs checked, and pairs passing p < 0.05/6; the six pre-declared pairs only (the ARG1 signal-B locus test is not a pre-declared pair and is excluded)",
        "V3/R1_stage1/S1R1_05b_outcome_checks/S1R1_outcome_checks.tsv", "rows 1-6 (pair not ending in 'signal B'): class == concordant; number of rows; bonferroni_6",
        ("the same counts with the number of pairs checked stored as its own leaf",
         "Stage 6.3b. Leaves: concordant, pairs checked, Bonferroni-passing. The six rows are those whose pair does not end in 'signal B' (asserted: the seventh and only other row is '%s', class %s, not counted); 6 = L268; "
         "[concordant, Bonferroni] equal L048's two leaves. FLAG: the display reads the pairs-checked leaf twice, so D1 reports [POSITION] on this row until R2_d1_display_order.tsv declares the order (0 1 2 1)."
         % (s6_excl.pair.iloc[0], s6_excl["class"].iloc[0])),
        "DERIVED: re-counted from S1R1_outcome_checks.tsv over the six pre-declared rows, the signal-B row asserted excluded by name, and L048's two leaves and L268 asserted equal; one build reader")

# ---------------------------------------------------------------------------------------------------- successor of L676
s6_PV = s6_P("R2_rewrite", "release", "inputs", "PROVIDERS.tsv")
s6_prv = s6_tsv(s6_PV)
assert set(s6_prv[0]) >= {"provider_id", "in_declarations", "terms_status"} and len({r["provider_id"] for r in s6_prv}) == len(s6_prv)
s6_v676 = [len(s6_prv), sum(1 for r in s6_prv if r["in_declarations"] == "yes")]
s6_ts = s6_Counter(r["terms_status"] for r in s6_prv)
s6_succ("L676", s6_v676, "%d providers, %d named in the Declarations acknowledgements" % tuple(s6_v676),
        "Data providers in the release provider list (Table 1 resources, Declarations acknowledgements, providers named in the operative surfaces and in the licence classes), and how many of them the Declarations acknowledgements already name",
        rel(s6_PV), "rows of PROVIDERS.tsv; rows with in_declarations yes (columns provider_id, in_declarations only)",
        ("the providers recounted from the current PROVIDERS.tsv",
         "Stage 6.3b. Recounted exactly as L676 is: rows of PROVIDERS.tsv (provider_id unique) and rows with in_declarations yes. The old row L676 stores %s at the time of this build. "
         "The display drops 'terms read for none': PROVIDERS.tsv now records terms_status %s, so that clause is no longer true, and the old row's code assertion (all terms_status == not_read) no longer holds on this file. "
         "The leaves are not pinned to the spec's numbers because the file changes at the Declarations step (%d providers are still pending_step5)."
         % (s6_LED["L676"]["value"], dict(sorted(s6_ts.items())), sum(1 for r in s6_prv if r["in_declarations"] == "pending_step5"))),
        "DERIVED: recounted from PROVIDERS.tsv as the old row does; one build reader (the release gate's R10 recount is a second reader of the same file)", pin=False)

# ---------------------------------------------------------------------------------------------------- successor of L208
s6_fr["x_"] = -s6_fr.egfrcrea_b
s6_fr["ycys_"] = -s6_fr.cys_b
s6_fr["ybun_"] = s6_fr.bun_b
assert (s6_fr.x_ != 0).all() and np.allclose(s6_fr.x_, s6_fr.x) and np.allclose(s6_fr.ycys_, s6_fr.y_cys) and np.allclose(s6_fr.ybun_.dropna(), s6_fr.y_bun.dropna()) and s6_fr.ybun_.isna().equals(s6_fr.y_bun.isna())
s6_sx = np.sign(s6_fr.x_)
s6_cat = {}
for s6_mk, s6_y in (("cys", s6_fr.ycys_), ("bun", s6_fr.ybun_)):
    s6_has = s6_y.notna()
    s6_cat[s6_mk] = dict(has=list(s6_fr.gene[s6_has]),
                         conc=list(s6_fr.gene[s6_has & (np.sign(s6_y) == s6_sx)]),                         # same sign as eGFR*, nonzero (x is never 0)
                         opp=list(s6_fr.gene[s6_has & (np.sign(s6_y) == -s6_sx)]),
                         zero=list(s6_fr.gene[s6_has & (s6_y == 0)]))
    s6_cat[s6_mk]["nonconc"] = [g for g in s6_cat[s6_mk]["has"] if g not in s6_cat[s6_mk]["conc"]]
    assert sorted(s6_cat[s6_mk]["nonconc"]) == sorted(s6_cat[s6_mk]["opp"] + s6_cat[s6_mk]["zero"])
assert list(s6_fr.gene[s6_fr.agree_cys == True]) == s6_cat["cys"]["conc"] and [g for g, a in zip(s6_fr.gene, s6_fr.agree_bun) if a is True or a == True] == s6_cat["bun"]["conc"]   # noqa: E712
assert list(s6_fr.gene[s6_fr.bun_b.isna()]) == ["PLAU"] and s6_cat["cys"]["zero"] == ["DNER"] and not s6_cat["cys"]["opp"]
s6_o208 = s6_val("L208")
s6_v208 = [len(s6_cat["cys"]["conc"]), len(s6_cat["cys"]["has"]), len(s6_cat["bun"]["conc"]), len(s6_cat["bun"]["has"]), s6_cat["cys"]["nonconc"], s6_cat["bun"]["nonconc"],
           s6_cat["cys"]["zero"], s6_cat["cys"]["opp"], s6_cat["bun"]["opp"]]
assert s6_v208[:5] == s6_o208, (s6_v208[:5], s6_o208)


def s6_names(lst):
    if len(lst) <= 2:
        return " and ".join(lst)
    return ", ".join(lst[:-1]) + " and " + lst[-1]


def s6_why(mk):
    c = s6_cat[mk]
    return ", ".join("%s (%s)" % (s6_names(g), w) for g, w in ((sorted(c["zero"]), "zero effect"), (sorted(c["opp"]), "opposite sign")) if g)


s6_succ("L208", s6_v208, "%d of %d; %d of %d; not concordant on cystatin C: %s; on BUN: %s" % (tuple(s6_v208[:4]) + (s6_why("cys"), s6_why("bun"))),
        "Renal proteins of the Figure S3 frame (the colocalization-supported kidney proteins): concordant with the creatinine-based eGFR* effect on cystatin C / with a cystatin-C estimate; concordant on BUN / with a BUN estimate; "
        "the proteins not concordant on each marker, then those with a zero cystatin-C effect, those opposite on cystatin C and those opposite on BUN. Concordant = the sign of the creatinine-based eGFR* effect and not exactly 0 at the file's precision; "
        "an effect of exactly 0 is neither concordant nor opposite",
        "V3/R2_rewrite/figures/af3/source_data/FigureS3__renal_proteins.csv (md5 %s; egfrcrea_b, cys_b, bun_b; the frame is written by P31R_FigS3.R)" % s6_hfr,
        "sign(-egfrcrea_b) vs sign(-cys_b) and sign(bun_b), per protein; leaves in the order: cys concordant, with cys, BUN concordant, with BUN, cys non-concordant, BUN non-concordant, cys zero, cys opposite, BUN opposite",
        ("the same four counts and the cystatin-C exception, with the BUN exceptions and the zero / opposite split added after them",
         "Stage 6.3b. Recomputed from the signs of the frame's own effects (eGFR* = -egfrcrea_b, cystatin-C eGFR* = -cys_b, ln BUN = bun_b, as P31R_FigS3.R l.50-51) and asserted equal to the frame's x, y_cys, y_bun, agree_cys and agree_bun columns; "
         "leaves 0-4 are asserted equal to L208's, so the generator P31R_FigS3.R, which still reads L208, needs no change (its leaves 0-4 are identical). On cystatin C %s is the one non-concordant protein and its effect is exactly 0 (neither concordant nor opposite; the CKDGen Effect is the printed 0 of %s); "
         "on BUN %s are not concordant and both are opposite; %s has no BUN estimate. Surfaces: S-R12 (SM_ResultsDetail l.45) prints the two cystatin-C counts only; SM_kidney l.7 prints all four counts and names DNER, C2CD2L and DNER untagged; "
         "Legend S3 l.3 prints the four counts and names the same three, including 'neither concordant nor opposite' and 'both have opposite signs'."
         % (s6_names(s6_cat["cys"]["nonconc"]), s6_N["S6N30"], s6_names(s6_cat["bun"]["nonconc"]), s6_names(list(s6_fr.gene[s6_fr.bun_b.isna()])))),
        "DERIVED: signs recomputed from the Figure S3 frame and asserted equal to the frame's own agree/x/y columns and to L208's first five leaves; one build reader (P31R_FigS3.R asserts the same counts in R)", tag="[D]")

# ---------------------------------------------------------------------------------------------------- successor of L329
s6_ea = pd.read_csv(s6_P("V4", "source_data", "supp_tables", "SuppTable_EAS_axis.csv"))
s6_g = s6_ea[s6_ea.eas_source == "EGFR_EAS_2P2M"]
s6_u = sorted(set(s6_g.n_total_study.dropna().astype(int)))
assert len(s6_g) > 0 and len(s6_u) == 1 and s6_g.n_total_variant.dropna().astype(int).max() == s6_u[0] and not s6_g.n_cases_study.notna().any() and not s6_g.n_controls_study.notna().any()
assert s6_u[0] == s6_val("L329")
s6_cl5 = s6_io.open(s6_P("R2_rewrite", "review_R2", "STAGE6_1B_V5_INTAKE_AND_CLOSURE_2026-10-19.md"), encoding="utf-8").read()
s6_sec5 = s6_cl5.split("## 5. H9")[1].split("## 6.")[0]
for s6_t in ("PMID 39913582", "Liu H *et al.*", "sample size-weighted meta-analysis of z-scores using METAL", "N = 282,852", "the file's BETA is a z-derived standardized effect", "**Identity and N: closed.**", "TWB", "BBJ"):
    assert s6_t in s6_sec5, "section 5 of the Stage 6.1b closure no longer says: %s" % s6_t
assert "{:,}".format(s6_u[0]) in s6_sec5
s6_succ("L329", s6_u[0], "{:,}".format(s6_u[0]),
        "East Asian outcome-side eGFR file EGFR_EAS_2P2M, the East Asian stratum of the Liu 2025 multi-ancestry eGFR meta-analysis (PMID 39913582; sample-size-weighted meta-analysis of z-scores, so the effects are standardized): study-level N (equal to the largest per-variant N at the instruments)",
        "V3/V4/source_data/supp_tables/SuppTable_EAS_axis.csv; identity and scale: V3/R2_rewrite/review_R2/STAGE6_1B_V5_INTAKE_AND_CLOSURE_2026-10-19.md section 5", "n_total_study; n_total_variant",
        ("the same N, with the file now identified as the East Asian stratum of Liu 2025 and its effects as standardized",
         "Stage 6.3b. Same value as L329, read as L329 reads it (the single n_total_study of the " + str(len(s6_g)) + " EGFR_EAS_2P2M rows, equal to the largest n_total_variant). Identity and scale from the source-matched check of 2026-10-19 (closure section 5): the Susztak lab page lists the "
         "East Asian ancestry meta-analysis (N 282,852, GRCh37) and cites Liu H et al., Science 2025 (PMID 39913582); the paper's text describes a sample size-weighted meta-analysis of z-scores in METAL, so the file's BETA is a z-derived standardized effect. "
         "Section 5 holds these statements (asserted). The file includes TWB and BBJ samples and so overlaps substantially with the ancestry-matched Taiwan-Japan eGFR meta-analysis (TWB2 + BBJ): declare the overlap wherever both are cited for one pair. "
         "Comparisons stay sign-only, so no withheld magnitude is restored. The reference record for PMID 39913582 is to be resolved by refcheck at step 6.4."),
        "SRC-QUOTE + DERIVED: N counted from the table as the old row does; the identity, PMID and scale statements are asserted present in section 5 of the closure record (a record of a source-matched check, one reader); not re-derived from the publication here")

# ---------------------------------------------------------------------------------------------------- successor of L967
s6_ev52 = s6_ea[s6_ea.qc_evaluable == True]   # noqa: E712
assert len(s6_ev52) == s6_val("L080")[0] == 52
s6_gg = s6_ev52[s6_ev52.eas_source == "EGFR_EAS_2P2M"]
s6_st = s6_gg.eas_outcome_state.value_counts().to_dict()
s6_ti = s6_gg.evidence_tier.value_counts().to_dict()
s6_stx = s6_ea[s6_ea.eas_outcome_state_strict.isin(["EAS_COMPATIBLE", "EAS_INCONCLUSIVE", "EAS_DISCORDANT"])]
assert len(s6_stx) == s6_val("L081")[0] == 27 and bool(s6_gg.eas_direction_same.all()) and (s6_gg.outcome == "eGFR").all()
s6_v967 = {"evaluable": len(s6_gg), "compatible": s6_st["EAS_COMPATIBLE"], "inconclusive": s6_st["EAS_INCONCLUSIVE"], "supported": s6_ti["Supported"], "flagged": s6_ti["Flagged"],
           "same_sign": int(s6_gg.eas_direction_same.sum()), "in_strict_subset": int((s6_stx.eas_source == "EGFR_EAS_2P2M").sum())}
assert s6_v967 == s6_val("L967"), (s6_v967, s6_val("L967"))
s6_succ("L967", s6_v967, s6_LED["L967"]["display"],
        s6_LED["L967"]["claim"].replace(" (identity and sample size unconfirmed)", ""),
        "V3/V4/source_data/supp_tables/SuppTable_EAS_axis.csv (eas_source, eas_outcome_state, evidence_tier, eas_direction_same, eas_outcome_state_strict)", "eas_source == EGFR_EAS_2P2M among qc_evaluable pairs",
        ("the same counts, with the identity-and-sample-size parenthetical dropped from the claim",
         "Stage 6.3b. Counts only, re-counted as L967 is (R2_derived_rows.py), with the totals of L080 (%d) and L081 (%d) asserted and every leaf asserted equal to L967's. The file is now identified (successor of L329, id %s; closure section 5): "
         "sign and p only are compared, so no count changes and no magnitude or scale statement is derived from these pairs." % (s6_val("L080")[0], s6_val("L081")[0], s6_S["L329"])),
        "DERIVED: counted from SuppTable_EAS_axis.csv with the totals of L080 and L081 and every leaf of L967 asserted; one build reader")
assert "unconfirmed" not in ROWS[-1]["claim"] and ROWS[-1]["id"] == s6_S["L967"]

# ---------------------------------------------------------------------------------------------------- successor of L419
s6_sg = pd.read_csv(s6_GR)
s6_gs = s6_sg.groupby("setting")[["L", "min_abs_corr"]].agg(lambda x: sorted(set(x)))
s6_gsd = {s: (int(s6_gs.loc[s, "L"][0]), float(s6_gs.loc[s, "min_abs_corr"][0])) for s in s6_gs.index}
assert all(len(s6_gs.loc[s, c]) == 1 for s in s6_gs.index for c in ("L", "min_abs_corr"))
s6_v419 = {s: {"L": v[0], "purity": v[1]} for s, v in s6_gsd.items()}
assert s6_v419 == s6_val("L419"), (s6_v419, s6_val("L419"))
s6_succ("L419", s6_v419, s6_LED["L419"]["display"], s6_LED["L419"]["claim"],
        "V3/V4/source_data/tables_from_rds/phase3_susie__susie_grid_results.csv", "setting, L, min_abs_corr",
        ("the same grid settings, with the note now saying which fits the grid is and is not",
         "Stage 6.3b. Same value as L419, re-read from the grid table. The grid is a sensitivity analysis (non-eGFR pairs outside the extended MHC, four settings); it carries its own per-setting labels, which are not the source of susie_class and enter no tier: susie_class comes from the main fits, "
         "which use L = %d, min_abs_corr = 0 and a ceiling of %s iterations with no purity filter (rows %s and %s; 12_rebuild_pair_evidence.R susie_classify reproduces all %d labels from the v5 main-fit table, row %s). "
         "The candidate SuSiE's L = %d comes from the v5 code (29_candidate_susie.R evaluating engines 15 and 26; row %s). Closes the old note that the class setting and the candidate L were not local."
         % (s6_Lmain, "{:,}".format(s6_it), s6_N["S6N05"], s6_N["S6N06"], s6_n04, s6_N["S6N04"], s6_Lmain, s6_N["S6N07"])),
        "DERIVED: per-setting L and min_abs_corr read from the grid table, one value per setting asserted, and L419's value asserted equal; one build reader", tag=None)
assert s6_next[0] == 538 and len(s6_idmap) == 17, (s6_next, len(s6_idmap))

# ---------------------------------------------------------------------------------------------------- Stage 6.6 (S2-D45): kidney comparison without the purity filter
# DECLARED POST HOC (written 2026-10-21 after the primary and the Stage 6.6 checker's note M3). Candidates defined by the first SuSiE fit without the credible-set
# purity filter (PP.H4 >= 0.80, converged): 25 pairs. The primary is reproduced exactly by the script before the sensitivity is computed (its own asserts).
s6_PH_TSV = s6_P("R1_stage1", "S1R1_R2_06a_renal", "w6a_posthoc_nopurity.tsv")
s6_PH_R = s6_P("R1_stage1", "S1R1_R2_06a_renal", "w6a_posthoc_nopurity.R")
s6_hph = s6_pin(s6_PH_TSV, "a8d805aeec31e7d260eb930a2b7e6a34")
s6_hphr = s6_pin(s6_PH_R, "37f031e4b39407d8faca159c852b79f1")
s6_ph = {r["quantity_id"]: r for r in s6_csv.DictReader(s6_io.open(s6_PH_TSV, encoding="utf-8"), delimiter="\t")}
s6_phv = lambda q, c="value": float(s6_ph["S6.posthoc_nopurity." + q][c])
s6_a, s6_b, s6_c, s6_d = (int(s6_phv(q)) for q in "abcd")
assert (s6_a + s6_b, s6_c + s6_d, s6_a + s6_b + s6_c + s6_d) == (25, 135, 160) and s6_a + s6_c == 11 + 57, (s6_a, s6_b, s6_c, s6_d)   # kidney pairs in the pool: the primary's 11 + 57
s6_src_ph = "V3/R1_stage1/S1R1_R2_06a_renal/w6a_posthoc_nopurity.tsv (md5 %s), written by w6a_posthoc_nopurity.R (md5 %s)" % (s6_hph, s6_hphr)
s6_sec_ph = "R2 Stage 6.6 post hoc sensitivity, kidney comparison without the purity filter (S2-D45; used in Results, Table 3)"
s6_claim_ph = ("kidney (eGFR or CKD) share among multi-signal candidates defined without the credible-set purity filter (first SuSiE fit PP.H4 >= 0.80, converged; "
               "25 pairs) vs the other pairs of the 160-pair pool; declared post hoc")
s6_chk_ph = ("DERIVED: the script reproduces the primary exactly (11/16 vs 57/144; OR, CI and p equal results.tsv S6.primary.*) before computing; "
             "same pool, kidney flag and estimator (exact_cond_or.R); one build reader")
for s6_q, s6_disp, s6_what in (("counts", "14 of 25; 54 of 135", "kidney pairs among the candidates; among the other pool pairs"),
                                 ("or_mle", "%.2f" % s6_phv("or_mle"), "conditional-MLE odds ratio"),
                                 ("or_lo", "%.3g" % s6_phv("or_mle", "ci_lo"), "exact 95% CI lower bound"),
                                 ("or_hi", "%.3g" % s6_phv("or_mle", "ci_hi"), "exact 95% CI upper bound"),
                                 ("p", "%.2g" % s6_phv("p"), "Fisher's exact two-sided p")):
    s6_cid = s6_alloc("S2-D45 " + s6_q, "L%d" % s6_next[0])
    if s6_q == "counts":
        s6_value = [s6_a, s6_a + s6_b, s6_c, s6_c + s6_d]
        assert s6_disp == "%d of %d; %d of %d" % tuple(s6_value), s6_disp
    else:
        s6_value = s6_phv("or_mle", {"or_lo": "ci_lo", "or_hi": "ci_hi"}[s6_q]) if s6_q in ("or_lo", "or_hi") else s6_phv(s6_q)
    add(s6_cid, s6_sec_ph, s6_claim_ph + ": " + s6_what, s6_value, s6_disp, s6_src_ph,
        "quantity_id=S6.posthoc_nopurity.%s" % {"counts": "a,b,c,d", "or_mle": "or_mle", "or_lo": "or_mle (ci_lo)", "or_hi": "or_mle (ci_hi)", "p": "p"}[s6_q], "[R]",
        note="Stage 6.6 (S2-D45, USER 2026-10-21). Declared post hoc sensitivity; reported beside the primary (L860-L863) and sensitivities (a)-(d).")
    EXT_CHECKS[s6_cid] = s6_chk_ph
assert s6_next[0] == 543 and len(s6_idmap) == 22, (s6_next, len(s6_idmap))
print("ext_r2_stage6 id map: " + "; ".join("%s=%s" % kv for kv in s6_idmap))
