# -*- coding: utf-8 -*-
"""F11c (USER decision 7, 30 Nov: 'VEP query for signals A and B of all 33 pairs: go'). Post hoc, descriptive: made after the second-signal
results were read. Method as the 27 Nov PAM-T2D lookup (rp0/gap5_fetch_2026-11-27.py): Ensembl REST GET /vep/human/id/<rsID>?canonical=1
&protein=1&hgvs=1 (GRCh38), certifi-verified TLS, generic User-Agent with no contact details.
Input: the 33 'analysis set' rows of Excel Table S18 (excel_2026-11-30f10, columns pair, cls, A_rsid, B_rsid).
Downloads (data) go ONLY to reposition_2026-11-22/vep_secondsignal_2026-11-30/net/ens_vep_<rsID>.json; resumable (an existing, parseable
file is not fetched again); one flushed progress line per variant. Summary: vep_secondsignal_2026-11-30/VEP_SECOND_SIGNAL_33.tsv, one row
per pair and signal. A canonical consequence is 'protein-altering' when its terms include one of PROT; splice donor/acceptor are listed
apart. VEP reports every alternate allele of the rsID: alleles are listed, and the analysed allele is NOT checked here.
Usage: python -I -B -X utf8 <this>"""
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
import os as _p31r_os, sys as _p31r_sys, shutil as _p31r_shutil
_P31R_ARCHIVE = _p31r_os.path.normpath(_p31r_os.environ.get("P31R_ARCHIVE") or _p31r_os.path.join(_p31r_os.path.dirname(_p31r_os.path.abspath(__file__)), "..", "..", "..", "..", "..", "..")).replace(chr(92), "/")
_P31R_V3 = _P31R_ARCHIVE + "/code"
_P31R_EXT = (_p31r_os.environ.get("P31R_EXTERNAL") or _P31R_ARCHIVE + "/external_inputs").replace(chr(92), "/")
_P31R_CKM = _P31R_EXT + "/CKM papers"
_P31R_RSCRIPT = _p31r_shutil.which("Rscript") or "Rscript"
_P31R_FONTDIR = _p31r_os.environ.get("P31R_FONTDIR") or _p31r_os.path.join(_p31r_os.environ.get("SystemRoot") or "/usr/share", "Fonts")
import collections, hashlib, io, json, os, ssl, sys, time, urllib.request
import certifi
from openpyxl import load_workbook
RP = (_P31R_V3 + r"\R2_rewrite\review_R2\reposition_2026-11-22")
XL = RP + r"\pathA_supp_2026-11-29\excel_2026-11-30f10\PS_Excel_Data_Set.xlsx"
OUT = RP + r"\vep_secondsignal_2026-11-30"
NET = OUT + r"\net"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(XL)[:8] == "bb3b8b64"
os.makedirs(NET, exist_ok=True)
ctx = ssl.create_default_context(cafile=certifi.where())
assert ctx.verify_mode == ssl.CERT_REQUIRED and ctx.check_hostname
HDR = {"User-Agent": "python-urllib (research script)", "Accept": "application/json"}
PROT = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant", "inframe_insertion", "inframe_deletion",
        "protein_altering_variant"}
SPLICE = {"splice_donor_variant", "splice_acceptor_variant"}
ws = load_workbook(XL, read_only=True)["S18"]
rows = list(ws.iter_rows(values_only=True))
hi = [i for i, r in enumerate(rows) if r and "A_rsid" in r][0]
H = list(rows[hi])
PAIRS = [dict(zip(H, r)) for r in rows[hi + 1:] if r and r[H.index("status")] == "analysis set"]
assert len(PAIRS) == 33 and len({p["pair"] for p in PAIRS}) == 33
RS = list(dict.fromkeys(rs for p in PAIRS for rs in (p["A_rsid"], p["B_rsid"])))
assert all(isinstance(rs, str) and rs.startswith("rs") for rs in RS), RS
print("pairs 33; distinct variants %d" % len(RS), flush=True)
def fetch(rs):
    path = os.path.join(NET, "ens_vep_%s.json" % rs)
    if os.path.exists(path):
        try:
            return json.load(io.open(path, encoding="utf-8")), "cached"
        except ValueError:
            os.remove(path)
    url = "https://rest.ensembl.org/vep/human/id/%s?canonical=1&protein=1&hgvs=1" % rs
    for k in range(4):
        try:
            b = urllib.request.urlopen(urllib.request.Request(url, headers=HDR), context=ctx, timeout=120).read()
            d = json.loads(b.decode("utf-8"))
            assert isinstance(d, list) and d, "empty VEP answer"
            tmp = path + ".part"
            open(tmp, "wb").write(b); os.replace(tmp, path)
            time.sleep(0.15)
            return d, "fetched"
        except Exception as e:  # network or rate limit: back off, then retry
            err = e; time.sleep(2 * (k + 1))
    raise RuntimeError("%s: %s" % (rs, err))
V, fails = {}, []
for n, rs in enumerate(RS, 1):
    try:
        V[rs], how = fetch(rs)
        print("[%d/%d] %s %s; most severe %s" % (n, len(RS), rs, how, V[rs][0].get("most_severe_consequence")), flush=True)
    except RuntimeError as e:
        fails.append(str(e)); print("[%d/%d] FAILED %s" % (n, len(RS), e), flush=True)
if fails:
    sys.exit("fetch failures (re-run to resume): %s" % fails)
def summarise(rs, protein):
    d = V[rs][0]
    alleles = sorted({c.get("variant_allele") for c in d.get("transcript_consequences", [])} - {None})
    canon = [c for c in d.get("transcript_consequences", []) if c.get("canonical") == 1]
    desc = ["%s %s %s%s" % (c.get("variant_allele"), c.get("gene_symbol"), "&".join(c["consequence_terms"]),
                            (" " + c["hgvsp"].split(":")[-1]) if c.get("hgvsp") else "") for c in canon]
    prot = ["%s %s %s %s" % (c.get("variant_allele"), c.get("gene_symbol"), "&".join(set(c["consequence_terms"]) & PROT),
                             c.get("hgvsp", "").split(":")[-1]) for c in canon if set(c["consequence_terms"]) & PROT]
    spl = ["%s %s %s" % (c.get("variant_allele"), c.get("gene_symbol"), "&".join(set(c["consequence_terms"]) & SPLICE))
           for c in canon if set(c["consequence_terms"]) & SPLICE]
    own = sorted({"&".join(c["consequence_terms"]) for c in canon if c.get("gene_symbol") == protein})
    return {"rsid": rs, "most_severe_all_transcripts_alleles": d.get("most_severe_consequence"), "alleles": ",".join(alleles),
            "canonical": "; ".join(sorted(set(desc))) or "none (intergenic or no canonical transcript)",
            "in_own_gene_canonical": "; ".join(own) or "no", "protein_altering_canonical": "; ".join(sorted(set(prot))) or "no",
            "splice_site_canonical": "; ".join(sorted(set(spl))) or "no"}
COLS = ["pair", "cls", "signal", "rsid", "most_severe_all_transcripts_alleles", "alleles", "in_own_gene_canonical",
        "protein_altering_canonical", "splice_site_canonical", "canonical"]
OUTF = os.path.join(OUT, "VEP_SECOND_SIGNAL_33.tsv")
res = []
for p in PAIRS:
    prot_name = p["pair"].split("-")[0]
    for sig in ("A", "B"):
        r = summarise(p["%s_rsid" % sig], prot_name); r.update(pair=p["pair"], cls=p["cls"], signal=sig); res.append(r)
assert len(res) == 66
with io.open(OUTF, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("# F11c 2026-11-30, post hoc descriptive. Ensembl REST VEP, GRCh38, canonical=1; every alternate allele of the rsID is listed; "
             "the analysed allele is not checked. Source rows: Excel Table S18 (bb3b8b64), status 'analysis set'.\n")
    fh.write("\t".join(COLS) + "\n")
    for r in res:
        fh.write("\t".join(str(r[c]).replace("\t", " ") for c in COLS) + "\n")
print("wrote %s %s" % (os.path.basename(OUTF), md5(OUTF)[:8]))
pa = [(r["pair"], r["signal"], r["cls"], r["protein_altering_canonical"]) for r in res if r["protein_altering_canonical"] != "no"]
sp = [(r["pair"], r["signal"], r["splice_site_canonical"]) for r in res if r["splice_site_canonical"] != "no"]
print("protein-altering in a canonical transcript: %d of 66 signal rows" % len(pa))
for x in pa: print("   ", x)
print("splice donor/acceptor: %s" % (sp or "none"))
print("most severe (any transcript/allele):", dict(collections.Counter(r["most_severe_all_transcripts_alleles"] for r in res)))
