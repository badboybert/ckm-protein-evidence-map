"""Sheet sources of Excel Data Set Tables S18 to S21 as the p13b workbook prints them (release v2.1.2).
One TSV per sheet: the header row and every data row of the sheet, cell values unchanged (numbers at full stored precision; an empty cell is empty).
Every column ships, Table S18's two Ensembl VEP annotation columns included (an earlier draft left them out).
Usage: python -I -X utf8 p13b_sheet_sources.py <Excel_Data_Set.xlsx>   (writes sheets_p13b/TableS<n>.tsv beside this script; refuses if any exists)"""
import csv, hashlib, io, os, sys
import openpyxl
X = sys.argv[1]
OD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sheets_p13b")
os.makedirs(OD, exist_ok=True)
DROP = {}
wb = openpyxl.load_workbook(X, read_only=True, data_only=True)
print("workbook md5", hashlib.md5(open(X, "rb").read()).hexdigest())
def cell(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, float):
        return repr(v)
    return str(v)
for s in ("S18", "S19", "S20", "S21"):
    R = list(wb[s].iter_rows(values_only=True))
    hi = next(i for i, r in enumerate(R) if r and r[0] in ("pair", "gene"))   # the header row (row 4 in every sheet)
    hdr = [h for h in R[hi]]
    while hdr and hdr[-1] is None:
        hdr.pop()
    assert all(h is not None for h in hdr) and len(set(hdr)) == len(hdr), s
    keep = [j for j, h in enumerate(hdr) if h not in DROP.get(s, set())]
    rows = [r for r in R[hi + 1:] if r and any(c is not None for c in r[:len(hdr)])]
    out = os.path.join(OD, "Table%s.tsv" % s)
    assert not os.path.exists(out), "exists: " + out
    with io.open(out, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([hdr[j] for j in keep])
        for r in rows:
            w.writerow([cell(r[j]) if j < len(r) else "" for j in keep])
    print("Table%s.tsv rows %d cols %d md5 %s" % (s, len(rows), len(keep), hashlib.md5(open(out, "rb").read()).hexdigest()))
