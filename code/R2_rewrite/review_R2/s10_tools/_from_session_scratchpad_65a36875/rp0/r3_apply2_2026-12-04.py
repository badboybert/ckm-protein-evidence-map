# -*- coding: utf-8 -*-
"""R3 part 2: Table S18 has TWO sources, and its README row names only the first.
 1 R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS.tsv (md5 778d74dd) gives sheet columns 1-46. The builder refuses to ship it as is (check Q2: its 'sentence'
   column is verbatim template text), and the sheet does not carry that column (ledger L570: the frozen template misreads some inconclusive pairs). So the
   release input becomes ITEM10_RESULTS_TableS18.tsv in the same folder (new; refuses if it exists) = the source without 'sentence', i.e. the sheet's own
   columns 1-46. Asserted equal to the sheet cell by cell.
 2 R2_rewrite/review_R2/reposition_2026-11-22/vep_secondsignal_2026-11-30/VEP_SECOND_SIGNAL_33.tsv (md5 3bfa2255) gives columns 47-48 (A_VEP_post_hoc,
   B_VEP_post_hoc; figure step F12b, USER 2026-11-30): its 'canonical' field, verbatim. Asserted: each analysis-set row's two cells equal the field of the
   VEP row with the same pair and signal and an rsID equal to A_rsid / B_rsid; every other row's cells are empty; every VEP row is used once; the VEP
   file's cls equals the sheet's. Shipped verbatim as finemapping/VEP_SECOND_SIGNAL_33.tsv (RI131) under a new declaration D_S18V (Ensembl, already a
   declared provider, so the provider count is unchanged), inserted before D52 (else D67 'planning text' would match it first).
Writes PROVIDER_DECLARATIONS.tsv and RELEASE_INPUTS.tsv after backing both up to CKM papers/_pre_R3_apply2_20261204 (outside V3). Truth checks: each
new file's declaration is the first match; every other input's derived licence class is unchanged; the provider set is unchanged."""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..", "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import csv, hashlib, importlib.util, io, shutil, sys
from pathlib import Path
import openpyxl
V3 = Path(_P31R_V3)
REL = V3 / "R2_rewrite/release"
INP = REL / "inputs"
BK = Path((_P31R_CKM + r"\_pre_R3_apply2_20261204"))
SRC = V3 / "R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS.tsv"
DST = V3 / "R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS_TableS18.tsv"
VEP = V3 / "R2_rewrite/review_R2/reposition_2026-11-22/vep_secondsignal_2026-11-30/VEP_SECOND_SIGNAL_33.tsv"
XL = V3 / "R2_rewrite/review_R2/reposition_2026-11-22/pathA_package_2026-12-01p5/Excel_Data_Set.xlsx"
md5 = lambda b: hashlib.md5(b).hexdigest()
csv.field_size_limit(10 ** 9)
rt = lambda b: list(csv.DictReader(io.StringIO(b.decode("utf-8")), delimiter="\t"))
assert not DST.exists() and not BK.exists(), (DST, BK)
FILES = ["PROVIDER_DECLARATIONS.tsv", "RELEASE_INPUTS.tsv"]
old = {f: (INP / f).read_bytes() for f in FILES}

# ---- source 1: the item 10 results without 'sentence'
sb = SRC.read_bytes()
assert md5(sb).startswith("778d74dd") and b"\r" not in sb and b'"' not in sb and sb.endswith(b"\n")
rows = [l.split("\t") for l in sb.decode("utf-8").split("\n")[:-1]]
hdr = rows[0]
assert hdr.count("sentence") == 1 and all(len(r) == len(hdr) for r in rows)
k = hdr.index("sentence")
red = [r[:k] + r[k + 1:] for r in rows]
nb = ("\n".join("\t".join(r) for r in red) + "\n").encode("utf-8")
nh = len(red[0])

# ---- the sheet
ws = openpyxl.load_workbook(XL, data_only=True)["S18"]
sh = [c.value for c in ws[4] if c.value is not None]
assert sh[:nh] == red[0] and sh[nh:] == ["A_VEP_post_hoc", "B_VEP_post_hoc"], sh[nh:]
srows = []
for r in ws.iter_rows(min_row=5, values_only=True):
    if r[0] is None:
        break
    srows.append(list(r[:len(sh)]))
assert len(srows) == len(red) - 1, (len(srows), len(red) - 1)
assert all(c is None for r in ws.iter_rows(min_row=5 + len(srows), values_only=True) for c in r), "cells below the table"


def same(a, b):
    if b is None:
        return a in ("", "NA")
    if isinstance(b, bool):
        return a.upper() == str(b).upper()
    if isinstance(b, (int, float)):
        try:
            return float(a) == float(b)
        except ValueError:
            return False
    return str(b) == a


bad = [(i + 5, sh[j], a, b) for i, (fr, sr) in enumerate(zip(red[1:], srows)) for j, (a, b) in enumerate(zip(fr, sr[:nh])) if not same(a, b)]
assert not bad, bad[:8]
print("source 1: %d rows x %d columns equal the sheet's columns 1-%d cell by cell" % (len(srows), nh, nh))

# ---- source 2: the VEP file
vb = VEP.read_bytes()
assert md5(vb).startswith("3bfa2255") and b"\r" not in vb and b'"' not in vb and vb.endswith(b"\n")
vl = vb.decode("utf-8").split("\n")[:-1]
assert vl[0].startswith("# ") and not any(l.startswith("#") for l in vl[1:])
vh = vl[1].split("\t")
vr = [dict(zip(vh, l.split("\t"))) for l in vl[2:]]
assert all(len(l.split("\t")) == len(vh) for l in vl[2:])
key = {}
for v in vr:
    kk = (v["pair"], v["signal"])
    assert kk not in key, kk
    key[kk] = v
ci = {c: sh.index(c) for c in ("pair", "status", "A_rsid", "B_rsid", "cls", "A_VEP_post_hoc", "B_VEP_post_hoc")}
used, n_set, cls_bad = set(), 0, []
for i, r in enumerate(srows):
    if r[ci["status"]] == "analysis set":
        n_set += 1
        for s in ("A", "B"):
            v = key[(r[ci["pair"]], s)]
            assert v["rsid"] == r[ci[s + "_rsid"]], (i + 5, s, v["rsid"], r[ci[s + "_rsid"]])
            assert r[ci[s + "_VEP_post_hoc"]] == v["canonical"], (i + 5, s)
            if v["cls"] != r[ci["cls"]]:
                cls_bad.append((r[ci["pair"]], s, v["cls"], r[ci["cls"]]))
            used.add((r[ci["pair"]], s))
    else:
        assert r[ci["A_VEP_post_hoc"]] is None and r[ci["B_VEP_post_hoc"]] is None, i + 5
assert used == set(key), sorted(set(key) - used)[:5]
assert not cls_bad, cls_bad[:5]
print("source 2: %d VEP rows = the two signals of the %d analysis-set rows; columns %d-%d equal its 'canonical' field; cls agrees"
      % (len(vr), n_set, nh + 1, nh + 2))

# ---- builder and declarations
spec = importlib.util.spec_from_file_location("p31r_builder", REL / "P31R_build_release.py")
B = importlib.util.module_from_spec(spec)
sys.argv = ["x"]
spec.loader.exec_module(B)
ctx = B.Ctx(V3, REL)
ids_before = list(B.provider_tables(ctx)[1])
assert "Ensembl" in ids_before
ri_old = rt(old["RELEASE_INPUTS.tsv"])
before = B.expected_licences(ctx, ri_old, B.Checks())
VREL = VEP.relative_to(V3).as_posix()
assert B.decl_for_path(B.provider_tables(ctx)[2], VREL)["decl_id"] == "D67"
decl = ("D_S18V\t%s\tEnsembl\t\tExcel Data Set Table S18 source for columns A_VEP_post_hoc and B_VEP_post_hoc (R3; figure step F12b, USER 2026-11-30: post hoc, "
        "descriptive): Ensembl REST VEP consequence annotation (GRCh38, canonical transcripts) of the signal variants of the analysis-set pairs; pair and cls "
        "repeat Table S18 (no data values of any other provider)" % VREL)
L = old["PROVIDER_DECLARATIONS.tsv"].decode("utf-8").split("\n")
i52 = [i for i, l in enumerate(L) if l.startswith("D52\t")]
assert len(i52) == 1 and L[i52[0] - 1].startswith("D_S9\t") and not any(l.startswith("D_S18V\t") for l in L)
L2 = L[:i52[0]] + [decl] + L[i52[0]:]

# ---- RELEASE_INPUTS: RI130 repointed, RI131 added
R = old["RELEASE_INPUTS.tsv"].decode("utf-8").split("\n")
h = R[0].split("\t")
i130 = [i for i, l in enumerate(R) if l.startswith("RI130\t")]
assert len(i130) == 1 and not any(l.startswith("RI131\t") for l in R)
f = R[i130[0]].split("\t")
assert f[h.index("source_path")] == SRC.relative_to(V3).as_posix() and f[h.index("release_path")] == "finemapping/ITEM10_RESULTS.tsv"
f[h.index("source_path")] = DST.relative_to(V3).as_posix()
f[h.index("source_md5")] = md5(nb)
f[h.index("source_bytes")] = str(len(nb))
f[h.index("cite_keys")] = "ITEM10_RESULTS.tsv"
f[h.index("note")] = ("Excel Data Set Table S18 source (R3), columns as the sheet carries them: the item 10 second-signal results without the 'sentence' column "
                      "(the frozen template, which ledger L570 records as misreading some inconclusive pairs); the sheet's two VEP columns come from RI131.")
g = dict.fromkeys(h, "")
g.update(input_id="RI131", origin="curated", role="copy", deliverable="finemapping", release_path="finemapping/VEP_SECOND_SIGNAL_33.tsv", source_path=VREL,
         source_md5=md5(vb), source_bytes=str(len(vb)), ship_status="ship", cite_keys="VEP_SECOND_SIGNAL_33.tsv",
         note="Excel Data Set Table S18 source for the post hoc columns A_VEP_post_hoc and B_VEP_post_hoc (R3): the Ensembl VEP canonical-transcript "
              "annotation of the analysis-set pairs' signal variants (the sheet carries the 'canonical' field); descriptive, not part of the test.")
r130 = dict(zip(h, f))

BK.mkdir(parents=True)
for x in FILES:
    shutil.copy2(INP / x, BK / x)
    assert (BK / x).read_bytes() == old[x]
(INP / "PROVIDER_DECLARATIONS.tsv").write_bytes("\n".join(L2).encode("utf-8"))
ok = False
try:
    decls = B.provider_tables(ctx)[2]
    assert list(B.provider_tables(ctx)[1]) == ids_before
    assert B.decl_for_path(decls, VREL)["decl_id"] == "D_S18V"
    assert B.decl_for_path(decls, r130["source_path"])["decl_id"] == "D_I10"
    after_old = B.expected_licences(ctx, ri_old, B.Checks())
    assert after_old == before, sorted(x for x in before if after_old.get(x) != before[x])
    lic = B.expected_licences(ctx, [r130, g], B.Checks())
    assert lic["RI130"] == r130["licence_class"], (lic["RI130"], r130["licence_class"])
    g["licence_class"] = lic["RI131"]
    assert not B.COUNT_RX.search(r130["note"]) and not B.COUNT_RX.search(g["note"])
    R[i130[0]] = "\t".join(f)
    R2 = R[:i130[0] + 1] + ["\t".join(g[x] for x in h)] + R[i130[0] + 1:]
    assert all('"' not in x and "\n" not in x for x in g.values())
    DST.write_bytes(nb)
    (INP / "RELEASE_INPUTS.tsv").write_bytes("\n".join(R2).encode("utf-8"))
    ok = True
finally:
    if not ok:
        (INP / "PROVIDER_DECLARATIONS.tsv").write_bytes(old["PROVIDER_DECLARATIONS.tsv"])
        print("REVERTED PROVIDER_DECLARATIONS.tsv")
# every other line unchanged
for x, newb, extra in (("PROVIDER_DECLARATIONS.tsv", (INP / "PROVIDER_DECLARATIONS.tsv").read_bytes(), {decl}),
                       ("RELEASE_INPUTS.tsv", (INP / "RELEASE_INPUTS.tsv").read_bytes(), {R2[i130[0]], R2[i130[0] + 1]})):
    a, b = old[x].decode("utf-8").split("\n"), newb.decode("utf-8").split("\n")
    assert [l for l in b if l not in extra] == [l for l in a if not l.startswith("RI130\t")], x
print("wrote %s (%s, %d bytes); D_S18V before D52; RI130 -> %s; RI131 %s %s" % (DST.name, md5(nb)[:8], len(nb), r130["licence_class"], g["release_path"], g["licence_class"]))
print("backup:", BK)
