# -*- coding: utf-8 -*-
"""Table S4 source key (Excel Data Set, the rows below the 81 pairs) as a file: TABLE_S4_SOURCE_KEY.tsv, one row per source S1-S30 with the
study or resource as listed when the search was fixed, its identifiers, and whether it could be read.
Built from the item 2 records, pinned by md5: the source list P31R_R2_ITEM2_SOURCES_2a_v2.md with its two addenda, the PMID lookup
supp_lookup.tsv and the DOI keys P7_REFERENCE_KEYS.tsv (the key logic of build_excel_dataset_2026-11-29.py, lines 180-218, unchanged);
the 'Read' marks from PAIR_SOURCE_STATUS.tsv and the Open Targets release of source S11 from the saved meta responses (the rules of
s8c_apply_excel_2026-11-29.py, lines 186-204, unchanged). The project root is derived from this file's place; no absolute path.
Usage: python -I <this> <output folder that does not exist yet>"""
import csv, hashlib, io, json, re, sys
from pathlib import Path
V3 = Path(__file__).resolve().parents[5]
RV = V3 / "R2_rewrite" / "review_R2"
RP = RV / "reposition_2026-11-22"
P = dict(
    src0=(RV / "P31R_R2_ITEM2_SOURCES_2a_v2.md", "80bc20c3"),
    src1=(RV / "P31R_R2_ITEM2_SOURCES_2a_v2_ADDENDUM.md", "a00187ae"),
    src2=(RV / "P31R_R2_ITEM2_SOURCES_2a_v2_ADDENDUM2.md", "11cf8b4e"),
    lookup=(RV / "item2_supp_lookup_2026-11-25" / "supp_lookup.tsv", "9d76b841"),
    refkeys=(RP / "pathA_step7_2026-11-29" / "P7_REFERENCE_KEYS.tsv", "9c0fe436"),
    earlier=(RV / "item2_tally_2026-11-26" / "tally" / "PAIR_SUMMARY.tsv", "4d2ef965"),
    status=(RV / "item2_tally_2026-11-26" / "tally" / "PAIR_SOURCE_STATUS.tsv", None),
    ms=(RV / "item2_tally_2026-11-26" / "opentargets" / "meta_start.json", None),
    me=(RV / "item2_tally_2026-11-26" / "opentargets" / "meta_end.json", None),
)
md5 = lambda p: hashlib.md5(Path(p).read_bytes()).hexdigest()
for k, (p, h) in P.items():
    assert h is None or md5(p).startswith(h), ("pinned input changed", k, md5(p))
OUTD = Path(sys.argv[1])
assert not OUTD.exists(), OUTD
def rd(p): return io.open(p, encoding="utf-8-sig").read()
# ---- key (build_excel_dataset_2026-11-29.py lines 180-218)
look = {}
for r in csv.DictReader(io.open(P["lookup"][0], encoding="utf-8"), delimiter="\t"):
    look.setdefault(int(r["num"]), set()).add(r["pmid"])
refk = list(csv.DictReader(io.open(P["refkeys"][0], encoding="utf-8"), delimiter="\t"))
KEY = {}
for line in rd(P["src0"][0]).splitlines():
    m = re.match(r"^\| *(\d+) *\| *([^|]+?) *\| *([^|]+?) *\|", line)
    if m:
        n, s, cited = int(m.group(1)), m.group(2), m.group(3)
        ids = []
        if n in look:
            (pm,) = look[n]; ids.append(("PMID %s" % pm) if pm.isdigit() else ("Europe PMC %s" % pm))
        elif re.fullmatch(r"\[\d+\]", cited):
            pos = int(cited.strip("[]"))
            hit = [r for r in refk if r["source"] == "R2 preview build (14 Nov), position %d" % pos]
            assert len(hit) == 1, ("KEY: no unique reference at preview position", n, pos)
            assert hit[0]["entry"].startswith(s.split(",")[0].split(" 20")[0].strip()), ("KEY: reference author differs from the source list", n, s, hit[0]["entry"][:60])
            assert re.search(r"\b%s\b" % s.split(",")[0][-4:], hit[0]["entry"]), ("KEY: reference year differs from the source list", n, s)
            ids.append("DOI " + re.search(r"doi:(\S+?)\.?$", hit[0]["entry"]).group(1))
        mm = re.search(r"\(PMID (\d+)\)", s)
        if mm: assert ids == ["PMID " + mm.group(1)], ("KEY: PMID in the source list differs from the lookup", n)
        KEY[n] = (s, "; ".join(ids))
for line in rd(P["src1"][0]).splitlines():
    m = re.match(r"^\| *(\d+) *\| *[^|]+? *\| *([^|]+?) *\| *(\d+) *\| *([^|]+?) *\|", line)
    if m:
        n, s = int(m.group(1)), m.group(2)
        val = (s, "PMID %s; DOI %s" % (m.group(3), m.group(4)))
        assert KEY.get(n, val) == val, ("KEY: a source listed twice with different details", n)
        if n in look: assert look[n] == {m.group(3)}, ("KEY: addendum PMID differs from the lookup", n)
        KEY[n] = val
for line in rd(P["src2"][0]).splitlines():
    m = re.match(r"^\| *(\d+) *\| *([^|]+?) *\| *([^|]+?) *\|", line)
    if m and m.group(1).isdigit():
        n = int(m.group(1)); ids = re.findall(r"(PMID \d+|DOI \S+?)(?:,|$)", m.group(3))
        KEY[n] = (m.group(2), "; ".join(ids))
assert sorted(KEY) == list(range(1, 31)), sorted(KEY)
raw = list(csv.reader(io.open(P["earlier"][0], encoding="utf-8-sig"), delimiter="\t"))[1:]
used = {int(x) for r in raw for x in re.findall(r"S(\d+)", " ".join(r))}
assert used <= set(KEY), ("KEY: a source code in the table has no key row", used - set(KEY))
# ---- 'Read' marks and the S11 identifier (s8c_apply_excel_2026-11-29.py lines 186-204)
st = {}
for row in csv.DictReader(io.open(P["status"][0], encoding="utf-8"), delimiter="\t"):
    if row["status"].startswith("not accessible"): st.setdefault(int(row["source"]), set()).add(row["status"])
mark = {n: ("abstract only" if v == {"not accessible (abstract only)"} else "not accessible") for n, v in st.items() if len(v) == 1}
assert set(mark) == set(st) and sorted(mark) == [8, 9, 15, 18, 26, 28, 30], mark
ms, me = json.load(open(P["ms"][0], encoding="utf-8")), json.load(open(P["me"][0], encoding="utf-8"))
assert ms["data"]["meta"]["dataVersion"] == me["data"]["meta"]["dataVersion"]
rel = "%s.%s" % (ms["data"]["meta"]["dataVersion"]["year"], ms["data"]["meta"]["dataVersion"]["month"])
assert KEY[11][1] == "", KEY[11]
KEY[11] = (KEY[11][0], "https://platform.opentargets.org (release %s, queried on 26 November 2026)" % rel)
assert all(KEY[n][1] for n in KEY), [n for n in KEY if not KEY[n][1]]
# ---- write
OUTD.mkdir(parents=True)
out = OUTD / "TABLE_S4_SOURCE_KEY.tsv"
with open(out, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["Source", "Study or resource (as listed when the search was fixed)", "Identifiers", "Read"])
    for n in sorted(KEY):
        w.writerow(["S%d" % n, KEY[n][0], KEY[n][1], mark.get(n, "")])
print("wrote %s (%d rows) md5 %s" % (out.name, len(KEY), md5(out)))
