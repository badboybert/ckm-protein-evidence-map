# -*- coding: utf-8 -*-
"""Item 10 ledger entry (written 2026-11-26; USER "make the ledger entry"): rows L549-L582, the map-wide second-signal test.

Executed by S1R1_build_ledger.py in ITS namespace (add, ROWS, V3, EXT_CHECKS ... are available). Every name defined here starts with i10_.
Registered AFTER ext_r2_stage7.py; it reads L010 and L011 (base rows: the 81 map pairs and their 62 proteins).
Rules: the frozen pre-declaration R2_rewrite/review_R2/P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md with Amendment 1 (md5s pinned below).
Sources, md5 pinned (a changed md5 stops the build: do not re-pin, report):
  B   R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS.tsv            the builder's per-pair table (i10_04_summarise.py)
  V   .../_verify/verifier_files/verifier_results.tsv           the independent Python verifier's own table, written before it opened B
  S   .../ITEM10_SUMMARY.md                                     the builder's printed summary: its lines are ASSERTED against the values here
  VS, VT .../_verify/verifier_files/summary_robust.txt, summary_tierA.txt   the verifier's own printed summaries
  work/<pair>/res_main.tsv, res_altA.tsv, meta.json             step 2 outputs for the pairs printed outside the counts
Every count is computed from B AND from V and asserted equal, and the summary's printed line is asserted equal. The restricted and extended
summaries' LD-sensitivity counts need per-draw Benjamini-Hochberg and are read from S and VS (asserted equal); their classes are recomputed here.
Rows whose claim says "post hoc, descriptive" are not pre-declared outputs: they are the discussion brief's (ITEM10_DISCUSSION_BRIEF.md section 7).
No row is load-bearing (flag empty, as for the Stage 6 and Stage 7 new rows); the independent check of each is stated in EXT_CHECKS.
"""
import csv as i10_csv, io as i10_io, json as i10_json, os as i10_os, re as i10_re, hashlib as i10_hl, statistics as i10_stat

i10_LED = {r["id"]: r for r in ROWS}
i10_val = lambda i: i10_json.loads(i10_LED[i]["value"])
i10_OD = i10_os.path.join(V3, "R1_stage1", "S1R1_R2_17_item10")
i10_RV = i10_os.path.join(V3, "R2_rewrite", "review_R2")
i10_P = lambda *a: i10_os.path.join(i10_OD, *a)
i10_Z = 1.959964                                    # the run's constant (i10_04_summarise.py)
i10_CL = ("differ", "no detectable difference", "inconclusive")


def i10_pin(path, want):
    h = i10_hl.md5(open(path, "rb").read()).hexdigest()
    assert h == want, "source md5 differs from the pinned one (%s): %s vs %s; do not re-pin, report" % (path, h, want)
    return h[:8]


def i10_alloc(expected):
    cid = "L%d" % i10_next[0]
    i10_next[0] += 1
    assert cid == expected, "allocated %s, expected %s" % (cid, expected)
    return cid


def i10_tsv(p):
    with i10_io.open(p, encoding="utf-8", newline="") as fh:
        return list(i10_csv.DictReader(fh, delimiter="\t"))


def i10_res(p):                                      # a step 2 output: one field per line
    return {r["field"]: r["value"].strip() for r in i10_tsv(p)}


def i10_close(a, b, rel=1e-6):
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


def i10_line(text, start):                           # exactly one line of text starts with start
    L = [l for l in text.splitlines() if l.startswith(start)]
    assert len(L) == 1, (start, L)
    return L[0]


def i10_sec(text, a, b):
    i = text.index(a)
    return text[i:text.index(b, i)]


i10_next = [549]
i10_h = {k: i10_pin(i10_P(*p), m) for k, (p, m) in {
    "B": (("ITEM10_RESULTS.tsv",), "778d74dda39ea0980a3b40080656a958"),
    "S": (("ITEM10_SUMMARY.md",), "5e9e7ef536e2b253fa46ae49580f66c1"),
    "V": (("_verify", "verifier_files", "verifier_results.tsv"), "d685815c97660429dc589fd16616fc10"),
    "VS": (("_verify", "verifier_files", "summary_robust.txt"), "4f14ecba879938b6f276e411292ead0c"),
    "VT": (("_verify", "verifier_files", "summary_tierA.txt"), "00d531a7a7d3191c7ffea4da2812fb85"),
    "REP": (("_verify", "VERIFIER_REPORT.md"), "018d30ee5727354aaf972f98919e9d82"),
    "TG": (("work", "TGFB1-CAD", "res_main.tsv"), "7e7afe418844a49c6a8a100655733ac3"),
    "FES": (("work", "FES-AF", "res_altA.tsv"), "54e447e8608592ec2ebd2a030bfff8e0"),
    "NCAN": (("work", "NCAN-CAD", "res_altA.tsv"), "f5a42543cf2165b82712285e7e21e00d"),
    "AG": (("work", "AGER-HF", "meta.json"), "cb553deb35ec6a2b8d4ed56cd556f6f4"),
    "AGV": (("_verify", "verifier_files", "ager_hf_ignoring_join.json"), "c21522dc9258241d9f88c1e75f0ed91a"),
    "PY": (("i10_04_summarise.py",), "f5979f846798b09451f08ff12ce48021"),
}.items()}
i10_h["SPEC"] = i10_pin(i10_os.path.join(i10_RV, "P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md"), "d363f7a16738d248b13ba983a3f77623")
i10_h["AM1"] = i10_pin(i10_os.path.join(i10_RV, "P31R_R2_ITEM10_PRESPEC_AMEND1.md"), "8ae0b21edfc541faa61ea8f97e2db6a8")
i10_B = i10_tsv(i10_P("ITEM10_RESULTS.tsv"))
i10_V = i10_tsv(i10_P("_verify", "verifier_files", "verifier_results.tsv"))
i10_S = i10_io.open(i10_P("ITEM10_SUMMARY.md"), encoding="utf-8").read()
i10_VS = i10_io.open(i10_P("_verify", "verifier_files", "summary_robust.txt"), encoding="utf-8").read()
i10_VT = i10_io.open(i10_P("_verify", "verifier_files", "summary_tierA.txt"), encoding="utf-8").read()
i10_SPEC = i10_io.open(i10_os.path.join(i10_RV, "P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md"), encoding="utf-8").read()
i10_VM = {r["pair"]: r for r in i10_V if r["run"] == "main"}
i10_VA = {r["pair"]: r for r in i10_V if r["run"] == "altA"}
assert len(i10_B) == 59 and sorted(r["pair"] for r in i10_B) == sorted(i10_VM), "the builder's and the verifier's pair lists differ"

i10_SRC = ("V3/R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS.tsv (md5 %s; i10_04_summarise.py md5 %s) and the verifier's own table "
           "_verify/verifier_files/verifier_results.tsv (md5 %s); printed in ITEM10_SUMMARY.md (md5 %s); rules: frozen pre-declaration "
           "review_R2/P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md (md5 %s) + AMEND1 (md5 %s)" % (i10_h["B"], i10_h["PY"], i10_h["V"], i10_h["S"], i10_h["SPEC"], i10_h["AM1"]))
i10_SEC = "R2 item 10 second-signal test (frozen pre-declaration + AMEND1; placement undecided)"
i10_CHK = ("MATCH: computed at build time from the builder's ITEM10_RESULTS.tsv and from the independent Python verifier's own table "
           "(_verify/verifier_files/verifier_results.tsv, written before it opened the builder's files; report _verify/VERIFIER_REPORT.md md5 %s) and "
           "asserted equal; the summary's printed line asserted equal" % i10_h["REP"])
i10_CHKP = ("MATCH: the builder's values asserted equal to the independent Python verifier's own estimates (verifier_results.tsv) within 1e-6 relative; "
            "the summary's printed line asserted equal at 3 significant digits (report _verify/VERIFIER_REPORT.md md5 %s)" % i10_h["REP"])


# ------------------------------------------------------------------------------------------------ one record shape from each table
def i10_rec_B(r):
    f = lambda c: float(r[c])
    return dict(pair=r["pair"], cls=r["cls"], p=f("p"), q=f("q"), mdd=f("mdd"), kA=f("kA"), kB=f("kB"), seA=f("seA"), seB=f("seB"), d=f("d"),
                se_d=f("se_d"), robust=r["robust"] == "True", coloc=r["coloc"] == "True", coloc_robust=r["coloc_robust"] == "True",
                reversal=r["reversal"] == "True", opposite=r["opposite"] == "True", gls_q=f("gls_q"), ivw_q=f("ivw_q"), cls_lb=r["cls_kAlo"],
                ratio=f("mdd_over_kA"), s_proxy=f("s_proxy"))


def i10_rec_V(r):
    f = lambda c: float(r[c])
    return dict(pair=r["pair"], cls=r["class"], p=f("p"), q=f("q"), mdd=f("mdd"), kA=f("kA"), kB=f("kB"), seA=f("seA"), seB=f("seB"), d=f("d"),
                se_d=f("se_d"), robust=r["robust"] == "True", coloc=r["clause"] == "True", coloc_robust=r["clause_robust"] == "True",
                reversal=r["reversal"] == "True", opposite=r["opp_sign"] == "True", gls_q=f("q_gls"), ivw_q=f("q_ivw"), cls_lb=r["class_lb"],
                ratio=f("mdd_over_kA"), s_proxy=f("s_proxy"))


def i10_bh(p):                                       # Benjamini-Hochberg, as i10_04_summarise.bh
    m = len(p); o = sorted(range(m), key=lambda i: p[i]); q = [0.0] * m; prev = 1.0
    for r in range(m, 0, -1):
        i = o[r - 1]; prev = min(prev, p[i] * m / r); q[i] = prev
    return q


def i10_cls(p, q, mdd, kA):                          # the frozen classes, as i10_04_summarise.cls
    if q < 0.05:
        return "differ"
    if p >= 0.05 and mdd <= abs(kA):
        return "no detectable difference"
    return "inconclusive"


def i10_summ(R):
    c = {x: [r for r in R if r["cls"] == x] for x in i10_CL}
    assert sum(len(v) for v in c.values()) == len(R)
    dif = c["differ"]
    tab = lambda g: [sum(1 for r in dif if r["pair"] in g), sum(1 for r in R if r["pair"] in g and r["cls"] != "differ"),
                     sum(1 for r in dif if r["pair"] not in g), sum(1 for r in R if r["pair"] not in g and r["cls"] != "differ")]
    g = {r["pair"] for r in R if r["gls_q"] < 0.05}
    iv = {r["pair"] for r in R if r["ivw_q"] < 0.05}
    ratio = [r["ratio"] for r in R]
    nd = [r for r in R if r["cls"] != "differ"]
    qmin = min(r["q"] for r in nd)
    near = [r for r in nd if i10_close(r["q"], qmin, 1e-12)]
    return dict(N=len(R), prot=len({r["pair"].split("-")[0] for r in R}), d=len(dif), n=len(c["no detectable difference"]), i=len(c["inconclusive"]),
                s=sum(1 for r in R if not r["robust"]), s_cls=[sum(1 for r in c[x] if not r["robust"]) for x in i10_CL],
                c=sum(1 for r in R if r["coloc"]), c_cls=[sum(1 for r in c[x] if r["coloc"]) for x in i10_CL],
                c_rob=sum(1 for r in R if r["coloc"] and r["coloc_robust"]),
                r=sum(1 for r in dif if r["reversal"]), opp=sum(1 for r in dif if r["opposite"]),
                kb0=sum(1 for r in dif if abs(r["kB"]) <= i10_Z * r["seB"]),
                g=[len(g)] + tab(g), iv=[len(iv)] + tab(iv),
                sel=[sum(1 for r in dif if abs(r["kA"]) > abs(r["kB"])), sum(1 for r in dif if abs(r["kA"]) < abs(r["kB"]))],
                lb=[sum(1 for r in R if r["cls_lb"] == x) for x in i10_CL],
                ratio=[i10_stat.median(ratio), min(ratio), max(ratio)],
                near=[qmin, len(near), sum(1 for r in near if not r["robust"])], near_pairs=sorted(r["pair"] for r in near),
                tmpl=sorted(r["pair"] for r in c["inconclusive"] if r["p"] < 0.05 and r["mdd"] <= abs(r["kA"])),
                differ=sorted(r["pair"] for r in dif), sens=sorted(r["pair"] for r in R if not r["robust"]))


i10_AB = [i10_rec_B(r) for r in i10_B if r["status"] == "analysis set"]
i10_AV = [i10_rec_V(i10_VM[r["pair"]]) for r in i10_B if r["status"] == "analysis set"]
assert sorted(r["pair"] for r in i10_AV) == sorted(k for k, r in i10_VM.items() if r["status"] == "analysis set")
for i10_b, i10_v in zip(i10_AB, i10_AV):             # per pair: same class and flags, same estimates
    for i10_k in ("cls", "robust", "coloc", "coloc_robust", "reversal", "opposite", "cls_lb"):
        assert i10_b[i10_k] == i10_v[i10_k], (i10_b["pair"], i10_k, i10_b[i10_k], i10_v[i10_k])
    for i10_k in ("p", "q", "mdd", "kA", "kB", "seA", "seB", "d", "se_d", "gls_q", "ivw_q", "ratio"):
        assert i10_close(i10_b[i10_k], i10_v[i10_k]), (i10_b["pair"], i10_k, i10_b[i10_k], i10_v[i10_k])
    assert i10_cls(i10_b["p"], i10_b["q"], i10_b["mdd"], i10_b["kA"]) == i10_b["cls"], i10_b["pair"]
i10_qB = i10_bh([r["p"] for r in i10_AB])            # the q column is the 33-pair family's BH
assert all(i10_close(a, r["q"], 1e-9) for a, r in zip(i10_qB, i10_AB))
i10_s, i10_sv = i10_summ(i10_AB), i10_summ(i10_AV)
for i10_k in i10_s:
    if i10_k in ("ratio", "near"):
        assert all(i10_close(a, b) for a, b in zip(i10_s[i10_k], i10_sv[i10_k])), (i10_k, i10_s[i10_k], i10_sv[i10_k])
    else:
        assert i10_s[i10_k] == i10_sv[i10_k], (i10_k, i10_s[i10_k], i10_sv[i10_k])

# ------------------------------------------------------------------------------------------------ the summary's printed lines
i10_PRIM = i10_sec(i10_S, "## Primary summary", "## Wording (section 11)")
i10_line(i10_PRIM, "N = %d pairs (%d proteins). Differ %d, no detectable difference %d, inconclusive %d." % (i10_s["N"], i10_s["prot"], i10_s["d"], i10_s["n"], i10_s["i"]))
i10_line(i10_PRIM, "- Differ: %s" % ", ".join(i10_s["differ"]))
i10_line(i10_PRIM, "- Sign reversals (differ, opposite sign, kB's 95%% CI excludes zero): %d" % i10_s["r"])
i10_line(i10_PRIM, "- Opposite sign, second estimate includes zero (differ): %d (" % i10_s["opp"])
i10_line(i10_PRIM, "- MDD / |kA| (unadjusted MDD): median %.3g, range %.3g to %.3g" % tuple(i10_s["ratio"]))
i10_line(i10_PRIM, "- Comparator, GLS Q rejected (BH 5%%): %d; 2 x 2 vs differ [Q+differ, Q+not, noQ+differ, noQ+not] = %s" % (i10_s["g"][0], i10_s["g"][1:]))
i10_line(i10_PRIM, "- Comparator, IVW + Cochran's Q rejected (BH 5%%): %d; 2 x 2 vs differ = %s" % (i10_s["iv"][0], i10_s["iv"][1:]))
i10_line(i10_PRIM, "- Selection check: among differ, |kA| > |kB| at %d, |kA| < |kB| at %d" % tuple(i10_s["sel"]))
i10_line(i10_PRIM, "- Selection check: classes with |kA| replaced by max(0, |kA| - 1.96 SE(kA)): differ %d, no detectable difference %d, inconclusive %d" % tuple(i10_s["lb"]))
i10_line(i10_PRIM, "- Sensitive to the reference LD (any class): %d; colocalization clause fires: %d (robust %d)" % (i10_s["s"], i10_s["c"], i10_s["c_rob"]))
for i10_x, i10_ns, i10_nc in zip(i10_CL, i10_s["s_cls"], i10_s["c_cls"]):
    i10_line(i10_PRIM, "| %s | %d | %d | %d |" % (i10_x, len([r for r in i10_AB if r["cls"] == i10_x]), i10_ns, i10_nc))
# the frozen sentences, filled with these values, are the summary's (section 11 of the pre-declaration)
i10_tm = lambda lab: i10_re.search(r"\*\*%s[^*]*:\*\* \"([^\"]+)\"" % i10_re.escape(lab), i10_SPEC).group(1)
i10_fill = {"{N}": i10_s["N"], "{d}": i10_s["d"], "{n}": i10_s["n"], "{i}": i10_s["i"], "{s}": i10_s["s"], "{c}": i10_s["c"], "{r}": i10_s["r"],
            "{g}": i10_s["g"][0], "{gd}": i10_s["g"][1]}
for i10_lab in ("Map sentence", "Qualifier sentence", "Reversals", "Comparator"):
    i10_t = i10_tm(i10_lab)
    for i10_k in sorted(i10_fill, key=len, reverse=True):
        i10_t = i10_t.replace(i10_k, str(i10_fill[i10_k]))
    assert "{" not in i10_t and i10_t in i10_S, (i10_lab, i10_t)
# the verifier's own printed summary
i10_line(i10_VT, "ANALYSIS SET N = %d proteins %d" % (i10_s["N"], i10_s["prot"]))
i10_line(i10_VT, "classes (503): differ %d, no detectable difference %d, inconclusive %d" % (i10_s["d"], i10_s["n"], i10_s["i"]))
i10_line(i10_VT, "sign reversals among differ: %d; opposite sign, second estimate includes zero: %d" % (i10_s["r"], i10_s["opp"]))
i10_line(i10_VT, "selection: among differ |kA|>|kB| %d, |kA|<|kB| %d" % tuple(i10_s["sel"]))

# ------------------------------------------------------------------------------------------------ L549-L561: the analysis set
i10_id = i10_alloc("L549")
add(i10_id, i10_SEC, "Item 10 analysis set: protein-outcome pairs and their proteins [pairs; proteins]", [i10_s["N"], i10_s["prot"]],
    "%d pairs (%d proteins)" % (i10_s["N"], i10_s["prot"]), i10_SRC, "status == 'analysis set'; proteins = gene before the first '-'", "[R]", "",
    note="Map sentence slot {N}. The flow from the 81 map pairs is L561; the reasons for leaving, L562.")
EXT_CHECKS[i10_id] = i10_CHK
for i10_e, i10_k, i10_x, i10_slot in (("L550", "d", "differ", "{d}"), ("L551", "n", "no detectable difference", "{n}"), ("L552", "i", "inconclusive", "{i}")):
    i10_id = i10_alloc(i10_e)
    add(i10_id, i10_SEC, "Item 10 analysis set: pairs classed '%s' (Benjamini-Hochberg over the %d-pair family; frozen section 9)" % (i10_x, i10_s["N"]), i10_s[i10_k],
        "%d" % i10_s[i10_k], i10_SRC, "cls == '%s'" % i10_x, "[R]", "",
        note="Map sentence slot %s.%s" % (i10_slot, (" Pairs: " + ", ".join(i10_s["differ"]) + ".") if i10_k == "d" else ""))
    EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L553")
add(i10_id, i10_SEC, "Item 10 analysis set: classifications sensitive to the reference LD (Rule 3(ii): class not held on the 489 panel or in < 90% of 5,000 draws)",
    i10_s["s"], "%d" % i10_s["s"], i10_SRC, "robust == False", "[R]", "",
    note="Qualifier sentence slot {s}. By class [differ, no detectable difference, inconclusive]: %s. Pairs: %s." % (i10_s["s_cls"], ", ".join(i10_s["sens"])))
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L554")
add(i10_id, i10_SEC, "Item 10 analysis set: pairs where an outcome association at a signal did not colocalize with the protein (Rule 3(iv) clause, either panel)",
    i10_s["c"], "%d" % i10_s["c"], i10_SRC, "coloc == True", "[R]", "",
    note="Qualifier sentence slot {c}. By class [differ, no detectable difference, inconclusive]: %s; %d of the %d hold in the colocalization bootstrap (coloc_robust)." % (
        i10_s["c_cls"], i10_s["c_rob"], i10_s["c"]))
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L555")
add(i10_id, i10_SEC, "Item 10: sign reversals among the 'differ' pairs (kA and kB of opposite sign and kB's 95% CI excluding zero)", i10_s["r"], "%d" % i10_s["r"],
    i10_SRC, "reversal == True among cls == 'differ'", "[R]", "", note="Reversal sentence slot {r}. With the seen pairs included it is 1 pair (L564, L565).")
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L556")
add(i10_id, i10_SEC, "Item 10: 'differ' pairs whose kA and kB have opposite signs (all with kB's 95% CI including zero)", i10_s["opp"], "%d" % i10_s["opp"],
    i10_SRC, "opposite == True among cls == 'differ'", "[R]", "", note="Printed in the summary beside the reversal count; read with L559 (selection check).")
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L557")
add(i10_id, i10_SEC, "Item 10 comparator, GLS Q (pooled across all retained signals; BH 5%) [pairs where Q is rejected; 2 x 2 against differ: Q and differ, Q and not, no Q and differ, no Q and not]",
    i10_s["g"], "%d rejected; 2 x 2 %s" % (i10_s["g"][0], i10_s["g"][1:]), i10_SRC, "gls_q < 0.05, crossed with cls == 'differ'", "[R]", "",
    note="Comparator sentence slots {g} (first) and {gd} (second).")
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L558")
add(i10_id, i10_SEC, "Item 10 comparator, IVW + Cochran's Q (BH 5%) [pairs where Q is rejected; 2 x 2 against differ: Q and differ, Q and not, no Q and differ, no Q and not]",
    i10_s["iv"], "%d rejected; 2 x 2 %s" % (i10_s["iv"][0], i10_s["iv"][1:]), i10_SRC, "ivw_q < 0.05, crossed with cls == 'differ'", "[R]", "")
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L559")
add(i10_id, i10_SEC, "Item 10 selection check among the 'differ' pairs [|kA| > |kB|; |kA| < |kB|]", i10_s["sel"],
    "|kA| > |kB| at %d, |kA| < |kB| at %d" % tuple(i10_s["sel"]), i10_SRC, "abs(kA) vs abs(kB) among cls == 'differ'", "[R]", "",
    note="Frozen section 10 selection check (the map chose each pair on its association at the instrument, so kA may be inflated).")
EXT_CHECKS[i10_id] = i10_CHK
i10_id = i10_alloc("L560")
add(i10_id, i10_SEC, "Item 10 selection check: classes recomputed with |kA| replaced by its lower 95% bound, max(0, |kA| - 1.96 SE(kA)) [differ; no detectable difference; inconclusive]",
    i10_s["lb"], "differ %d, no detectable difference %d, inconclusive %d" % tuple(i10_s["lb"]), i10_SRC, "cls_kAlo", "[R]", "",
    note="Unchanged from L550-L552 when equal.")
EXT_CHECKS[i10_id] = i10_CHK

# ------------------------------------------------------------------------------------------------ L561, L562: the flow and the reasons
i10_FL = i10_sec(i10_S, "| Step | Pairs | Proteins |", "\n\nPairs leaving")
i10_flow = [[int(x), int(y)] for x, y in i10_re.findall(r"^\| [^|]+ \| (\d+) \| (\d+) \|$", i10_FL, i10_re.M)]
assert len(i10_flow) == 9 and i10_flow[0] == [i10_val("L010"), i10_val("L011")] and i10_flow[-1] == [i10_s["N"], i10_s["prot"]], i10_flow
i10_m59 = i10_re.search(r"^pairs (\d+) proteins (\d+)$", i10_VT, i10_re.M)
i10_rem = [[int(x), int(y)] for x, y in i10_re.findall(r"\| remaining (\d+) pairs, (\d+) proteins", i10_VT)]
i10_dd = lambda L: [x for j, x in enumerate(L) if j == 0 or x != L[j - 1]]
assert i10_flow[1] == [int(i10_m59.group(1)), int(i10_m59.group(2))], (i10_flow[1], i10_m59.groups())
assert i10_dd(i10_flow[2:]) == i10_dd([x for x in i10_rem if x != [0, 0]]), (i10_flow, i10_rem)   # the verifier's steps run in another order; the distinct remaining counts agree
i10_id = i10_alloc("L561")
add(i10_id, i10_SEC, "Item 10 flow [pairs, proteins] at: map pairs; two or more candidate signals; join check passed; section 4 steps 2-5 leave the pair testable; two or more "
    "retained signals; signal A exists; outcome s_proxy < 0.10; outside the extended MHC; not already seen",
    i10_flow, " -> ".join("%d (%d)" % tuple(x) for x in i10_flow), i10_SRC + "; the verifier's own flow in summary_tierA.txt (md5 %s)" % i10_h["VT"],
    "ITEM10_SUMMARY.md flow table; first row asserted equal to L010, L011; the rest to the verifier's remaining counts", "[R]", "")
EXT_CHECKS[i10_id] = ("MATCH: the summary's flow table asserted equal, row by row (distinct remaining counts; its steps run in another order), to the verifier's own flow "
                      "(summary_tierA.txt, written before it opened the builder's files); the first row equals L010/L011 and the last the analysis set of both tables")
i10_LAB = [("analysis set", "analysis set"), ("not testable (fewer than two retained signals)",) * 2, ("not testable (protein LD mismatch)",) * 2,
           ("not testable (no signal A)",) * 2, ("not testable (outcome s_proxy >= 0.10)",) * 2, ("already seen", "seen"), ("join failed",) * 2]
i10_st = [sum(1 for r in i10_B if r["status"] == b) for b, v in i10_LAB]
assert i10_st == [sum(1 for r in i10_VM.values() if r["status"] == v) for b, v in i10_LAB] and sum(i10_st) == len(i10_B) == i10_flow[1][0], i10_st
i10_id = i10_alloc("L562")
add(i10_id, i10_SEC, "Item 10 status of the %d pairs with two or more candidate signals [analysis set; fewer than two retained signals; protein LD mismatch; no signal A; "
    "outcome s_proxy >= 0.10; already seen; join failed]" % len(i10_B), i10_st, "; ".join("%s %d" % (b, n) for (b, v), n in zip(i10_LAB, i10_st)), i10_SRC,
    "status column", "[R]", "", note="No pair left at the extended MHC step: the one MHC pair (AGER-HF) had already failed the join check (L568).")
EXT_CHECKS[i10_id] = i10_CHK


# ------------------------------------------------------------------------------------------------ L563, L564: restricted and extended summaries
def i10_resum(R):                                    # BH rerun within the subset, then the frozen classes
    q = i10_bh([r["p"] for r in R])
    c = [i10_cls(r["p"], qq, r["mdd"], r["kA"]) for r, qq in zip(R, q)]
    return [len(R), len({r["pair"].split("-")[0] for r in R})] + [c.count(x) for x in i10_CL], c


def i10_seen_B(k):                                   # a seen pair from its step 2 output, in the builder's record shape (fields as i10_04_summarise)
    d = i10_res(i10_P("work", k, "res_main.tsv"))
    f = lambda c: float(d[c])
    return dict(pair=k, p=f("p_503_aware_2nd"), mdd=f("MDD_503_aware_2nd"), kA=f("kA_503_aware_2nd"), kB=f("kB_503_aware_2nd"), seB=f("seB_503_aware_2nd"),
                coloc=any(d.get("coloc_%s_%s_fires" % (X, pn)) == "TRUE" for X in ("A", "B") for pn in ("503", "489")))


def i10_printed(sec):
    m = i10_re.search(r"^N = (\d+) pairs \((\d+) proteins\)\. Differ (\d+), no detectable difference (\d+), inconclusive (\d+)\.$", sec, i10_re.M)
    m2 = i10_re.search(r"^- Sensitive to the reference LD \(any class\): (\d+); colocalization clause fires: (\d+) \(robust (\d+)\)$", sec, i10_re.M)
    m3 = i10_re.search(r"^- Sign reversals \(differ, opposite sign, kB's 95% CI excludes zero\): (\d+)", sec, i10_re.M)
    return [int(x) for x in m.groups()], int(m2.group(1)), int(m2.group(2)), int(m3.group(1))


def i10_vprinted(lab):
    m = i10_re.search(r"^%s: N (\d+); classes \{([^}]*)\}; 489 classes \{[^}]*\}; sensitive to the reference LD: (\d+)" % i10_re.escape(lab), i10_VS, i10_re.M)
    cc = dict((a, int(b)) for a, b in i10_re.findall(r"'([a-z ]+)': np\.int64\((\d+)\)", m.group(2)))
    return int(m.group(1)), [cc.get(x, 0) for x in i10_CL], int(m.group(3))


i10_RA = [r for r in i10_AB if r["s_proxy"] < 0.08]
i10_RAv = [r for r in i10_AV if r["s_proxy"] < 0.08]
assert [r["pair"] for r in i10_RA] == [r["pair"] for r in i10_RAv]
i10_va, i10_ca = i10_resum(i10_RA)
assert i10_va == i10_resum(i10_RAv)[0]
i10_pa, i10_sa, i10_cola, i10_reva = i10_printed(i10_sec(i10_S, "### (a) Restricted", "### (b) With the seen"))
i10_vNa, i10_vca, i10_vsa = i10_vprinted("(a) s_proxy < 0.08")
i10_cola_B, i10_cola_V = sum(1 for r in i10_RA if r["coloc"]), sum(1 for r in i10_RAv if r["coloc"])
assert i10_pa == i10_va and [i10_vNa] + i10_vca == [i10_va[0]] + i10_va[2:] and i10_sa == i10_vsa and i10_cola == i10_cola_B == i10_cola_V, (i10_pa, i10_va, i10_vca, i10_sa, i10_vsa)
i10_v563 = i10_va + [i10_sa, i10_cola]
i10_id = i10_alloc("L563")
add(i10_id, i10_SEC, "Item 10 summary restricted to outcome s_proxy < 0.08 (BH rerun within) [pairs; proteins; differ; no detectable difference; inconclusive; sensitive to the reference LD; colocalization clause]",
    i10_v563, "%d pairs (%d proteins): differ %d, no detectable difference %d, inconclusive %d; LD-sensitive %d; colocalization clause %d" % tuple(i10_v563), i10_SRC,
    "s_proxy < 0.08; BH and classes recomputed here; LD-sensitivity read from the summary", "[R]", "")
EXT_CHECKS[i10_id] = ("MATCH: classes recomputed here from both tables (BH within the subset) and asserted equal to the summary's section (a) and to the verifier's own "
                      "re-summary (summary_robust.txt, md5 %s); the LD-sensitivity count needs per-draw BH and is read from both summaries, asserted equal" % i10_h["VS"])
i10_SEEN = sorted(k for k, r in i10_VM.items() if r["status"] == "seen")
assert i10_SEEN == sorted(r["pair"] for r in i10_B if r["status"] == "already seen")
i10_XB = [dict(r) for r in i10_AB] + [i10_seen_B(k) for k in i10_SEEN]
i10_XV = [dict(r) for r in i10_AV] + [dict(pair=k, p=float(i10_VM[k]["p"]), mdd=float(i10_VM[k]["mdd"]), kA=float(i10_VM[k]["kA"]), kB=float(i10_VM[k]["kB"]),
                                          seB=float(i10_VM[k]["seB"]), coloc=i10_VM[k]["clause"] == "True") for k in i10_SEEN]
i10_vb, i10_cb = i10_resum(i10_XB)
assert i10_vb == i10_resum(i10_XV)[0]
i10_revb = [r["pair"] for r, c in zip(i10_XB, i10_cb) if c == "differ" and (r["kA"] > 0) != (r["kB"] > 0) and abs(r["kB"]) > i10_Z * r["seB"]]
i10_pb, i10_sb, i10_colb, i10_rb = i10_printed(i10_sec(i10_S, "### (b) With the seen", "## Printed outside"))
i10_vNb, i10_vcb, i10_vsb = i10_vprinted("(b) seen included (s<0.10)")
i10_colb_B, i10_colb_V = sum(1 for r in i10_XB if r["coloc"]), sum(1 for r in i10_XV if r["coloc"])
assert i10_pb == i10_vb and [i10_vNb] + i10_vcb == [i10_vb[0]] + i10_vb[2:] and i10_sb == i10_vsb and i10_colb == i10_colb_B == i10_colb_V and i10_rb == len(i10_revb), (
    i10_pb, i10_vb, i10_vcb, i10_sb, i10_vsb, i10_colb, i10_colb_B, i10_colb_V, i10_rb, i10_revb)
i10_v564 = i10_vb + [i10_sb, i10_colb, len(i10_revb)]
i10_id = i10_alloc("L564")
add(i10_id, i10_SEC, "Item 10 summary with the %d seen pairs included (BH rerun within) [pairs; proteins; differ; no detectable difference; inconclusive; sensitive to the "
    "reference LD; colocalization clause; sign reversals]" % len(i10_SEEN), i10_v564,
    "%d pairs (%d proteins): differ %d, no detectable difference %d, inconclusive %d; LD-sensitive %d; colocalization clause %d; reversals %d" % tuple(i10_v564), i10_SRC,
    "analysis set + status 'already seen' (estimates from work/<pair>/res_main.tsv); BH and classes recomputed here; LD-sensitivity read from the summary", "[R]", "",
    note="Seen pairs: %s. The reversal: %s (L565)." % (", ".join(i10_SEEN), ", ".join(i10_revb)))
EXT_CHECKS[i10_id] = ("MATCH: classes recomputed here from the builder's step 2 outputs and from the verifier's own table (BH within the 38) and asserted equal to the "
                      "summary's section (b) and to the verifier's re-summary (summary_robust.txt, md5 %s); the LD-sensitivity count is read from both, asserted equal" % i10_h["VS"])


# ------------------------------------------------------------------------------------------------ L565-L567: printed outside the counts
def i10_outside(k, path, label, vrow):
    d = i10_res(path)
    keys = ("kA_503_aware_2nd", "kB_503_aware_2nd", "d_503_aware_2nd", "se_d_503_aware_2nd", "p_503_aware_2nd", "MDD_503_aware_2nd", "Q_503_aware_2nd_p")
    v = [float(d[x]) for x in keys]
    for a, c in zip(v, ("kA", "kB", "d", "se_d", "p", "mdd", "gls_p")):
        assert i10_close(a, float(vrow[c])), (k, c, a, vrow[c])
    sp = float(next(r for r in i10_B if r["pair"] == k)["s_proxy"])
    i10_line(i10_S, "| %s | %s | %s |" % (k, label, " | ".join("%.3g" % x for x in v + [sp])))
    return v


i10_tg = i10_outside("TGFB1-CAD", i10_P("work", "TGFB1-CAD", "res_main.tsv"), "already seen", i10_VM["TGFB1-CAD"])
i10_tgr = i10_tg[1] < 0 < i10_tg[0] and abs(i10_tg[1]) > i10_Z * float(i10_res(i10_P("work", "TGFB1-CAD", "res_main.tsv"))["seB_503_aware_2nd"])
assert i10_tgr and i10_revb == ["TGFB1-CAD"]
i10_id = i10_alloc("L565")
add(i10_id, i10_SEC, "Item 10, TGFB1-CAD (already seen; printed outside the counts) [kA; kB; d; SE(d); p unadjusted; MDD unadjusted; GLS Q p]", i10_tg,
    "kA %.3g, kB %.3g; d %.3g (SE %.3g), p %.3g; MDD %.3g; GLS Q p %.3g" % tuple(i10_tg), i10_SRC + "; work/TGFB1-CAD/res_main.tsv (md5 %s)" % i10_h["TG"],
    "fields *_503_aware_2nd and Q_503_aware_2nd_p", "[R]", "",
    note="The only sign reversal when the seen pairs are added (kB's 95% CI excludes zero). The paper's earlier TGFB1 analysis is a different estimate; never call this a replication of it.")
EXT_CHECKS[i10_id] = i10_CHKP
for i10_e, i10_k, i10_hk in (("L566", "FES-AF", "FES"), ("L567", "NCAN-CAD", "NCAN")):
    i10_v = i10_outside(i10_k, i10_P("work", i10_k, "res_altA.tsv"), "map instrument outside the fine-mapped signals", i10_VA[i10_k])
    i10_id = i10_alloc(i10_e)
    add(i10_id, i10_SEC, "Item 10, %s (map instrument outside the fine-mapped signals; A = the highest-ranked signal; printed only) [kA; kB; d; SE(d); p unadjusted; "
        "MDD unadjusted; GLS Q p]" % i10_k, i10_v, "kA %.3g, kB %.3g; d %.3g (SE %.3g), p %.3g; MDD %.3g; GLS Q p %.3g" % tuple(i10_v),
        i10_SRC + "; work/%s/res_altA.tsv (md5 %s)" % (i10_k, i10_h[i10_hk]), "fields *_503_aware_2nd and Q_503_aware_2nd_p", "[R]", "")
    EXT_CHECKS[i10_id] = i10_CHKP

# ------------------------------------------------------------------------------------------------ L568: AGER-HF
i10_ag = i10_json.load(i10_io.open(i10_P("work", "AGER-HF", "meta.json"), encoding="utf-8"))
i10_agv = i10_json.load(i10_io.open(i10_P("_verify", "verifier_files", "ager_hf_ignoring_join.json"), encoding="utf-8"))
assert i10_ag["join_ok"] is False and i10_ag["join_frac"] < 0.5 and i10_close(i10_ag["join_frac"], i10_agv["join_frac"], 1e-12) and i10_VM["AGER-HF"]["status"] == "join failed"
i10_id = i10_alloc("L568")
add(i10_id, i10_SEC, "Item 10, AGER-HF (extended MHC): join fraction against the frozen 0.50 rule, so the pair failed the join check and was not analysed",
    i10_ag["join_frac"], "%.2f" % i10_ag["join_frac"], i10_SRC + "; work/AGER-HF/meta.json (md5 %s)" % i10_h["AG"], "join_frac", "[R]", "",
    note="Why the summary's extended-MHC table is empty (verifier point 1).")
EXT_CHECKS[i10_id] = ("MATCH: the verifier's own join fraction (_verify/verifier_files/ager_hf_ignoring_join.json, md5 %s) asserted equal to 1e-12; status 'join failed' in both tables" % i10_h["AGV"])

# ------------------------------------------------------------------------------------------------ L569-L571: post hoc, descriptive (the discussion brief)
i10_id = i10_alloc("L569")
add(i10_id, i10_SEC, "Item 10 post hoc, descriptive: the smallest q among the pairs not classed 'differ' [q; pairs at that q; of them sensitive to the reference LD]",
    i10_s["near"], "q %.3g at %d pairs (%d sensitive to the reference LD)" % tuple(i10_s["near"]), i10_SRC, "min(q) over cls != 'differ'; pairs tied at it", "[R]", "",
    note="Not a pre-declared output. Pairs: %s. They stay inconclusive under the frozen rule." % ", ".join(i10_s["near_pairs"]))
EXT_CHECKS[i10_id] = i10_CHK.replace("; the summary's printed line asserted equal", "")
i10_id = i10_alloc("L570")
add(i10_id, i10_SEC, "Item 10 post hoc, descriptive: inconclusive pairs where the unadjusted test had power (MDD <= |kA|) and p < 0.05 but q >= 0.05, so the frozen "
    "'inconclusive' template ('could detect only') misreads them", len(i10_s["tmpl"]), "%d" % len(i10_s["tmpl"]), i10_SRC, "cls == 'inconclusive' and p < 0.05 and mdd <= abs(kA)",
    "[R]", "", note="Not a pre-declared output (verifier point 4). Pairs: %s." % ", ".join(i10_s["tmpl"]))
EXT_CHECKS[i10_id] = i10_CHK.replace("; the summary's printed line asserted equal", "")
i10_id = i10_alloc("L571")
add(i10_id, i10_SEC, "Item 10 post hoc, descriptive: 'differ' pairs whose second-signal estimate kB has a 95% CI including zero", i10_s["kb0"], "%d" % i10_s["kb0"],
    i10_SRC, "abs(kB) <= 1.959964 * seB among cls == 'differ'", "[R]", "", note="Not a pre-declared output (discussion brief section 4).")
EXT_CHECKS[i10_id] = i10_CHK.replace("; the summary's printed line asserted equal", "")

# ------------------------------------------------------------------------------------------------ L572-L582: the 'differ' pairs, by q
i10_DF = sorted((r for r in i10_B if r["status"] == "analysis set" and r["cls"] == "differ"), key=lambda r: float(r["q"]))
assert [r["pair"] for r in i10_DF] == ["SDCCAG8-CKD", "PAM-T2D", "MSRA-T2D", "LY96-T2D", "ACP1-eGFR", "ADAM15-eGFR", "DNER-eGFR", "SDCCAG8-eGFR", "DTX3-AF",
                                       "MINDY1-T2D", "SLC16A1-CAD"], "the 'differ' pairs or their q order changed: the ids L572-L582 would move; report"
for i10_j, i10_r in enumerate(i10_DF):
    i10_v = [float(i10_r[c]) for c in ("kA", "kB", "d", "d_lo", "d_hi", "q")]
    assert i10_close(i10_v[3], i10_v[2] - i10_Z * float(i10_r["se_d"]), 1e-9) and i10_close(i10_v[4], i10_v[2] + i10_Z * float(i10_r["se_d"]), 1e-9)
    i10_line(i10_S, "- %s: the estimate at a second independent signal differed from the lead (difference %.3g, 95%% CI %.3g to %.3g; q %.3g)." % (
        i10_r["pair"].replace("-", "–", 1), i10_v[2], i10_v[3], i10_v[4], i10_v[5]))
    i10_id = i10_alloc("L%d" % (572 + i10_j))
    add(i10_id, i10_SEC, "Item 10, %s (classed 'differ') [kA; kB; d = kA - kB; d 95%% CI low; high; q (BH)]" % i10_r["pair"], i10_v,
        "kA %.3g, kB %.3g; difference %.3g (95%% CI %.3g to %.3g); q %.3g" % tuple(i10_v), i10_SRC, "row pair == '%s': kA, kB, d, d_lo, d_hi, q" % i10_r["pair"], "[R]", "",
        note="Colocalization clause: %s; sensitive to the reference LD: %s." % ("yes" if i10_r["coloc"] == "True" else "no", "no" if i10_r["robust"] == "True" else "yes"))
    EXT_CHECKS[i10_id] = i10_CHKP
assert i10_next[0] == 583
