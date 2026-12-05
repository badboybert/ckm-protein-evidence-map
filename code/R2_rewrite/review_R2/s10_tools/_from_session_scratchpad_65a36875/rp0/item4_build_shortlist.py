# -*- coding: utf-8 -*-
"""Item 4: builds the druggability shortlist (split table, Open Targets tractability grade) by ITEM4_GRADE_RULES.md, from tally run 6,
Additional file 1 Table S4 and the saved Open Targets response. Re-derives the filter and asserts it gives exactly the pairs of the
approved draft. Every value read from the files here. Writes ITEM4_SHORTLIST.md and .tsv. Usage: python -I -B -X utf8 <this>"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..", "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, io, json, os, re
import openpyxl

R2 = (_P31R_V3 + r"\R2_rewrite")
RV = os.path.join(R2, "review_R2")
TD = os.path.join(RV, "item2_tally_2026-11-26")
D4 = os.path.join(RV, "item4_druggability_2026-11-26")
OTD = os.path.join(D4, "ot_tractability_20261126")
AF1 = os.path.join(R2, "build", "P31R_Additional_file_1.xlsx")
PS = os.path.join(TD, "tally", "PAIR_SUMMARY.tsv")
DRAFT, RULES = os.path.join(D4, "ITEM4_FILTER_DRAFT.md"), os.path.join(D4, "ITEM4_GRADE_RULES.md")
OUTM, OUTT = os.path.join(D4, "ITEM4_SHORTLIST.md"), os.path.join(D4, "ITEM4_SHORTLIST.tsv")
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(DRAFT) == "7a9599d0ef1f4a2338ed9a99e228e5f1" and md5(RULES) == "82448c99245a932d3cc9eb4c86267ac9"
meta = json.load(open(os.path.join(OTD, "meta.json"), encoding="utf-8"))
assert md5(os.path.join(OTD, "response.json")) == meta["response_md5"]
assert not os.path.exists(OUTM) and not os.path.exists(OUTT)

# ---- inputs
wb = openpyxl.load_workbook(AF1, read_only=True, data_only=True)
R = [[("" if v is None else str(v)) for v in r] for r in wb["S4"].iter_rows(values_only=True)]
wb.close()
H = R[3]
S4 = {r[0]: dict(zip(H, r)) for r in R[4:] if r and r[0]}
P = list(csv.DictReader(io.open(PS, encoding="utf-8"), delimiter="\t"))
assert len(S4) == 62 and len(P) == 81
STG, MOA, PAIRS = "Development stage (direct agents)", "Mode of action vs genetic direction", "Colocalization-supported pairs: outcome, genetic direction (tier)"
AGENTS = ["approved", "approved (agent listed as withdrawn)", "in clinical development"]
ORDER = AGENTS + ["tractable"]

# ---- grade (ITEM4_GRADE_RULES.md)
G = {"SM": [("clinical precedence", {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}),
            ("discovery precedence", {"Structure with Ligand", "High-Quality Ligand"}),
            ("predicted tractable", {"High-Quality Pocket", "Med-Quality Pocket", "Druggable Family"})],
     "AB": [("clinical precedence", {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}),
            ("predicted, high confidence", {"UniProt loc high conf", "GO CC high conf"}),
            ("predicted, medium-low confidence", {"UniProt loc med conf", "UniProt SigP or TMHMM", "GO CC med conf", "Human Protein Atlas loc"})]}
j = json.load(open(os.path.join(OTD, "response.json"), encoding="utf-8"))["data"]
OT = {}
for i, g in enumerate(meta["genes"]):
    t = j["t%d" % i]
    assert t["id"] == meta["ensembl"][i] and t["approvedSymbol"] == g
    gr, other = {}, sorted({"%s:%s" % (b["modality"], b["label"]) for b in t["tractability"] if b["value"] and b["modality"] not in G})
    for mod, groups in G.items():
        labels = {b["label"] for b in t["tractability"] if b["modality"] == mod}
        known = set().union(*(s for _, s in groups))
        assert labels <= known, ("unknown %s bucket(s), rules need revisiting" % mod, g, sorted(labels - known))
        true = {b["label"] for b in t["tractability"] if b["modality"] == mod and b["value"]}
        k = next((n for n, (name, s) in enumerate(groups) if true & s), len(groups))
        gr[mod] = (k, groups[k][0] if k < len(groups) else "none", sorted(true))
    OT[g] = (gr, other)


def direction(g, outcome):
    segs = [s for s in S4[g][PAIRS].split("; ") if s.startswith(outcome + ":")]
    assert len(segs) == 1, (g, outcome, S4[g][PAIRS])
    return re.match(r"[^:]+: (.*?) \(", segs[0]).group(1)


# ---- filter (as approved) and check against the draft
rows = []
for p in P:
    if p["tier"] not in ("Convergent", "Supported") or S4[p["gene"]][STG] == "no known agent or tractability":
        continue
    found = p["verdict"].startswith("reported")
    if found and S4[p["gene"]][STG] not in AGENTS:
        continue
    rows.append(p)
draftpairs = {m.group(1) for m in re.finditer(r"^\| ([A-Z0-9]+–[A-Za-z0-9]+) \|", io.open(DRAFT, encoding="utf-8").read(), re.M)}
assert {"%s–%s" % (p["gene"], p["outcome"]) for p in rows} == draftpairs, "filter does not reproduce the approved draft"
out = []
for p in rows:
    g, s = p["gene"], S4[p["gene"]]
    gr, other = OT[g]
    out.append(dict(part="shortlist" if not p["verdict"].startswith("reported") else "context", pair="%s–%s" % (g, p["outcome"]), tier=p["tier"],
                    direction=direction(g, p["outcome"]), item2=p["verdict"], reported_in=p["reported_in"], not_checked=p["inaccessible_sources_for_group"],
                    stage=s[STG], agents=s["Direct agent(s) at that stage"] if s[STG] in AGENTS else "–", moa=s[MOA] if s[STG] in AGENTS else "–",
                    sm=gr["SM"][1], ab=gr["AB"][1], best=min(gr["SM"][0], gr["AB"][0]), s4=("SM %s, AB %s" % (s["Small-molecule tractable"], s["Antibody tractable"])),
                    sm_buckets="; ".join(gr["SM"][2]), ab_buckets="; ".join(gr["AB"][2]), other="; ".join(other), outcome=p["outcome"], gene=g))
out.sort(key=lambda r: (r["part"] != "shortlist", ORDER.index(r["stage"]), r["best"], r["outcome"], r["gene"]))
dis = [r for r in out if (r["sm"] != "none") != r["s4"].startswith("SM yes") or (r["ab"] != "none") != r["s4"].endswith("AB yes")]

cols = ["part", "pair", "tier", "direction", "item2", "reported_in", "not_checked", "stage", "agents", "moa", "sm", "ab", "s4", "sm_buckets", "ab_buckets", "other"]
with io.open(OUTT, "w", encoding="utf-8", newline="") as f:
    wr = csv.writer(f, delimiter="\t")
    wr.writerow(cols)
    wr.writerows([[r[c] for c in cols] for r in out])

sh = [r for r in out if r["part"] == "shortlist"]
cx = [r for r in out if r["part"] == "context"]
sm = re.sub(r"\s*\[\[L\d+\]\]", "", io.open(os.path.join(R2, "supplement", "P31R_SM_devstage.md"), encoding="utf-8").read())
CAV = {r["pair"]: [s for s in re.split(r"(?<=[.;])\s+", sm) if r["pair"] in s] for r in out}
CAV = {k: v for k, v in CAV.items() if v}
assert set(CAV) == {"DPEP1–AF", "TGFB1–CAD"}, sorted(CAV)
for r in out:
    r["shown"] = r["pair"] + ("†" if r["pair"] in CAV else "")
L = []
w = L.append
w("# Item 4: druggability shortlist (2026-11-26)\n")
w("Filter approved by the USER on 2026-11-26 (\"split table, and finer grade\"): `ITEM4_FILTER_DRAFT.md` (md5 %s); grade rules `ITEM4_GRADE_RULES.md` (md5 %s), written before the fetch. "
  "Inputs: tally run 6 `PAIR_SUMMARY.tsv` (md5 %s); Additional file 1 Table S4 as submitted (md5 %s); one Open Targets request, %s (`ot_tractability_20261126/`, response md5 %s). "
  "Built by `rp0/item4_build_shortlist.py`; full columns in `ITEM4_SHORTLIST.tsv`.\n"
  % (md5(DRAFT)[:8], md5(RULES)[:8], md5(PS)[:8], md5(AF1)[:8], meta["queried_utc"], meta["response_md5"][:8]))
w("This table makes no efficacy claim. \"Not found\" means not found in the sources searched.\n")
w("## Shortlist: %d pairs not found in the sources searched\n" % len(sh))
w("| Pair | Tier | Genetic direction | Table S4 stage | Agent(s) | Agent vs genetics | Small molecule (Open Targets) | Antibody (Open Targets) | Sources not checked |")
w("|---|---|---|---|---|---|---|---|---|")
for r in sh:
    w("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (r["shown"], r["tier"], r["direction"], r["stage"], r["agents"], r["moa"], r["sm"], r["ab"], r["not_checked"]))
w("\n## Context: %d pairs already reported that have an approved or clinical-stage agent\n" % len(cx))
w("Known drug targets the screen recovers; not candidates.\n")
w("| Pair | Tier | Genetic direction | Table S4 stage | Agent(s) | Agent vs genetics | Small molecule (Open Targets) | Antibody (Open Targets) | Reported in |")
w("|---|---|---|---|---|---|---|---|---|")
for r in cx:
    w("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (r["shown"], r["tier"], r["direction"], r["stage"], r["agents"], r["moa"], r["sm"], r["ab"], r["reported_in"]))
nrest = sum(1 for p in P if p["tier"] in ("Convergent", "Supported") and p["verdict"].startswith("reported") and S4[p["gene"]][STG] == "tractable")
w("\n## Notes\n")
w("- **† The manuscript gives a caveat for this pair** (quoted at the end of these notes).")
w("- **Order.** Both tables are ordered by Table S4 stage (approved; approved with the agent listed as withdrawn; in clinical development; tractable), then by the better of the two "
  "Open Targets grades, then by outcome and protein. The grade groups rank equally across modalities, by their column in `ITEM4_GRADE_RULES.md`: clinical precedence first; "
  "then small-molecule discovery precedence or antibody high-confidence prediction; then the third group.")
w("- **–** means no agent at this stage (Table S4 gives \"--\" and \"no agent\").")
w("- **Not listed:** %d pairs that pass the tier and tractability filters but are already reported and tractable only." % nrest)
w("- **Two kinds of tractability.** Table S4's stage counts only agents acting on the single protein, as queried for S4 (17 September 2026; audited in Open Targets on 6 October 2026). "
  "Open Targets' grade counts any agent on the target, including family or complex agents, and was queried on %s. "
  "%s"
  % (meta["queried_utc"][:10], ("Open Targets' yes/no agrees with Table S4's for all %d proteins." % len(out)) if not dis else
     ("Open Targets' yes/no differs from Table S4's for %d of the %d proteins: %s." % (len(dis), len(out), "; ".join("%s (S4: %s; now SM %s, AB %s)" % (r["gene"], r["s4"], r["sm"], r["ab"]) for r in dis)))))
w("- **Agent vs genetics.** \"Opposite\" means the existing agent moves the protein the way the genetics links to higher risk. An agent shows the protein can be targeted, not that it would help.")
w("- **Sources not checked.** Source 9 could not be read for any outcome group, so it is unchecked for %d of the %d shortlisted pairs. %d list source 30, read from its abstract only. "
  "A \"not found\" with more unchecked sources is weaker." % (sum("S9" in r["not_checked"].split(",") for r in sh), len(sh), sum("S30(abstract)" in r["not_checked"] for r in sh)))
w("- **Table S4 audit notes for the proteins with an agent:**")
for r in out:
    if r["stage"] in AGENTS:
        w("  - %s: %s" % (r["gene"], S4[r["gene"]]["Audit note"]))
w("- **† Caveats the manuscript gives for listed pairs** (Additional file 2, development stage section, `supplement/P31R_SM_devstage.md`):")
for r in out:
    for s in CAV.get(r["pair"], []):
        w("  - %s: %s" % (r["pair"], s))
io.open(OUTM, "w", encoding="utf-8", newline="\n").write("\n".join(L) + "\n")
print("\n".join(L))
print("md5 md", md5(OUTM), "tsv", md5(OUTT))
