"""p13 step 1: ledger of tags -> source file, row key, md5 of the source at build time."""
import csv, hashlib, io, os
D = os.path.dirname(os.path.abspath(__file__)); V3 = os.path.dirname(os.path.dirname(D))
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
rows = []
def add(tag, path, key, note=""):
    rows.append((tag, os.path.relpath(path, V3).replace("\\", "/"), key, md5(path), note))
def tsv(name): return list(csv.DictReader(io.open(os.path.join(D, name), encoding="utf-8"), delimiter="\t"))
for r in tsv("N1_RESULTS.tsv"): add("P13.N1." + r["pair"], os.path.join(D, "N1_RESULTS.tsv"), "pair=" + r["pair"], r["cls"])
for r in tsv("sim_selection.tsv"): add("P13.N1.SIM.%s.%s" % (r["theta_setting"], r["threshold_abs_z"]), os.path.join(D, "sim_selection.tsv"), "row", "mean %s P %s" % (r["mean_differ"], r["P_count_ge_observed"]))
for r in tsv("n2_pam_ld.tsv"): add("P13.N2.%s.%s" % (r["panel"], r["rsid"]), os.path.join(D, "n2_pam_ld.tsv"), "panel,rsid", r["r2"] or r["freq_coded"])
for r in tsv("n2b_pam_eas504.tsv"): add("P13.N2.%s.%s" % (r["panel"], r["rsid"]), os.path.join(D, "n2b_pam_eas504.tsv"), "panel,rsid", r["freq_coded"] or r["position"])
for r in tsv("n4_kidney.tsv"): add("P13.N4." + r["gene"], os.path.join(D, "n4_kidney.tsv"), "gene=" + r["gene"], "ratio " + r["ratio"])
seen = {}
for r in tsv("s5_numbers.tsv"):
    seen[r["tag"]] = seen.get(r["tag"], 0) + 1
    add(r["tag"] + ("" if seen[r["tag"]] == 1 else "." + str(seen[r["tag"]])), os.path.join(D, "s5_numbers.tsv"), "item=" + r["item"], r["value"][:80])
add("P13S5.5.12", os.path.join(V3, "R1_stage1/S1R1_R2_04a_arg1grid/results.tsv"), "S4.grid.{FinnGen,DIAMANTE}.{cond,marg}.diff/diff_se", "pooled by inverse variance; Holm over 4 family entries")
add("P13.S1.2.TGFB1", os.path.join(V3, "R1_stage1/S1R1_R2_17_item10/DEBUG_SEEN_RESULTS.tsv"), "pair=TGFB1-CAD", "differ, q 8.9e-12")
add("P13.S1.3", os.path.join(V3, "R1_stage1/S1R1_R2_07_ancestry/results.tsv"), "line 164", "stratified exact MH p 0.25")
with io.open(os.path.join(D, "P13_LEDGER.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("tag\tsource\tkey\tsource_md5\tnote\n")
    for r in rows: fo.write("\t".join(r) + "\n")
print(len(rows), "tags")
