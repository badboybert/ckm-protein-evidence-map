"""p13 step 2a: ledger for the step-2a values (separate from P13_LEDGER.tsv, which the co-writer is drafting from)."""
import csv, hashlib, io, os
D = os.path.dirname(os.path.abspath(__file__)); V3 = os.path.dirname(os.path.dirname(D))
OUT = os.path.join(V3, "R2_rewrite/review_R2/reposition_2026-11-22/cowriter/out")
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
rel = lambda p: os.path.relpath(p, V3).replace("\\", "/")
rows = []
def tsv(p): return list(csv.DictReader(io.open(p, encoding="utf-8"), delimiter="\t"))
p = os.path.join(D, "s2_pam_allsignals.tsv")
for r in tsv(p): rows.append(("P13S2.1.PAM.sig%s" % r["rank"], rel(p), "rank=" + r["rank"], md5(p), "%s r %s r2 %s %s" % (r["rsid_protein_file"], r["r_with_rs6867062"], r["r2"], r["class"])))
p = os.path.join(OUT, "PATHA_P13_Figure_4c_DRAFT_data_2026-12-22.tsv")
for r in tsv(p): rows.append(("P13S2.2." + r["pair"], rel(p), "pair=" + r["pair"], md5(p), "disc_d %s ext_d %s" % (r["disc_d"], r["ext_d"])))
p = os.path.join(D, "s2_third_table9.tsv")
for r in tsv(p): rows.append(("P13S2.3." + r["pair"], rel(p), "pair=" + r["pair"], md5(p), r["tier"]))
p = os.path.join(V3, "R1_stage1/S1R1_R2_17_item10/DEBUG_SEEN_RESULTS.tsv")
for r in tsv(p):
    if r["cls"] != "NA": rows.append(("P13S2.4.S18." + r["pair"], rel(p), "pair=" + r["pair"], md5(p), "%s kA %s kB %s q %s" % (r["cls"], r["kA"], r["kB"], r["q"])))
assert len({r[0] for r in rows}) == len(rows)
with io.open(os.path.join(D, "P13S2_LEDGER.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("tag\tsource\tkey\tsource_md5\tnote\n")
    for r in rows: fo.write("\t".join(r) + "\n")
print(len(rows), "tags")
