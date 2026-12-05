"""rel_ledger.py -- the PUBLIC EXTRACT of the claims ledger (release candidate RC1, S2-D33(3)/(4); brief 'Agent C').

Writes out/ledger/claims_ledger_public.tsv: the ledger the shipped figure generators read their printed numbers from
(P31R_fig_common.R, shipped copy), so that a figure can be regenerated from released results + this file + the code
(reproducibility level 2). It is a DECLARED TRANSFORM of the private ledger; nothing is typed here.

Columns: id, section, claim, value, display, source, evidence_status.
  * dropped: key, tag, load_bearing, note, independent_check (internal notes and verification history);
  * source: made archive-relative (the project prefix and drive roots removed; a path of a file that ships is replaced by its
    path inside the archive); an external dataset keeps its name;
  * evidence_status (EVIDENCE_STATUS below; the README defines it): derived from independent_check and load_bearing;
  * masking: the value and display of a row are replaced by a REASONED mask when the row
      - is TPMI-derived (TPMI is one declared switch, TIER_RULES.tsv row SW1; S2-D34(1): 'ship'). With SW1 'ship' a row is masked only if it holds a RAW
        per-variant TPMI value (beta, SE or allele frequency at the variant), found by content; derived per-pair values and study-level counts ship.
        With SW1 'withheld' every TPMI-named or TPMI-valued row is masked, as before;
      - is ChEMBL-derived (the source names ChEMBL); or
      - cites a source file that is withheld as a whole (RELEASE_INPUTS ship_status withheld*, or a file under withheld/ with no
        counterpart under out/, or a 'withheld' row of build/tiers_by_file.tsv), EXCEPT a row that is Open Targets-native (S2-D33(4)).
    A masked value is the JSON object {"masked": true, "reason": "<code>"} (never 0, never blank), so a generator that needs it
    stops with the reason instead of drawing a wrong number; the display reads "[masked: <reason text>]".
  * partial masking (RC2, S2-D35(1)): a row whose value is a JSON list of word statements keeps its row, and only the ChEMBL-vocabulary development-stage clauses are replaced, element by element,
    by the token "[masked: CHEMBL]". A clause is a ChEMBL development-stage statement when it carries ChEMBL stage vocabulary (APPROVAL, PHASE n, a maximum-phase phrase, or a leading
    'approved:' / 'in clinical development:'); in an element that holds one, the clauses before the first such clause (Open Targets-native, e.g. tractability) stay and that clause and the
    clauses after it (they qualify the named agents) are masked. The rule is general (STAGE_RX); no row id is listed. Provenance (RC2): the md5 a source cell cites is the md5 of the SHIPPED file; the
    pre-transform md5 sits in the column source_md5_before_release_transform.
  * asserted: the extract has the private ledger's ids in the private ledger's order; every unmasked value and display is equal
    to the private one; every masked value differs from it and carries a reason.

Module interface (as rel_screen / rel_tables): INPUTS, build(v3, out, withheld, ledger) -> records.
"""
import csv
import difflib
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

LEDGER_REL = "R1_stage1/S1R1_06_claims_ledger/S1R1_CLAIMS_LEDGER.csv"
INPUTS = [LEDGER_REL]
OUT_REL = "ledger/claims_ledger_public.tsv"
PUBLIC_COLS = ["id", "section", "claim", "value", "display", "source", "evidence_status", "source_md5_before_release_transform"]
INPUTS_DIR = "R2_rewrite/release/inputs"

TIER_RULES_REL = INPUTS_DIR + "/TIER_RULES.tsv"


def tpmi_switch(v3):
    """The one declared TPMI switch: TIER_RULES.tsv row SW1 / target TPMI_DERIVED, handling 'withheld' or 'ship' (S2-D34(1): 'ship'). Read, never typed here."""
    rows = [r for r in _read_tsv(Path(v3) / TIER_RULES_REL) if r.get("kind") == "switch" and r.get("target") == "TPMI_DERIVED"]
    _req(len(rows) == 1 and rows[0]["handling"].strip() in ("withheld", "ship"), "TIER_RULES.tsv has no single TPMI_DERIVED switch with handling withheld|ship")
    return rows[0]["handling"].strip()


EVIDENCE_STATUS = {
    "re-derived independently": "a second, separately written computation (or a blinded verifier) reproduced the value from the raw sources",
    "source-reconciled": "the value was read from, or asserted equal to, a named source at build time; one reader, not independently re-derived",
    "not separately checked": "computed by the analysis pipeline and carried as computed; no separate check is recorded",
}

TPMI_RX = re.compile(r"(?<![A-Za-z0-9])TPMI(?![A-Za-z])")
CHEMBL_RX = re.compile(r"chembl", re.I)
OT_RX = re.compile(r"open ?targets|opentargets", re.I)
REASON = {
    "TPMI": "TPMI-derived: the TPMI PheWeb carries no licence, so derived values stay withheld (switch SW1 in TIER_RULES.tsv)",
    "TPMI_RAW": "holds a raw per-variant TPMI value (beta, SE or allele frequency at the variant); only derived per-pair values and study-level counts ship (S2-D34(1))",
    "CHEMBL": "ChEMBL-derived drug or development-stage field: withheld from the data file (reason CHEMBL; see the README, Tables and Licence tiers)",
    "SOURCE_WITHHELD": "the cited source file is withheld from this release",
}

STAGE_RX = re.compile(r"\bAPPROVAL\b|\bPHASE\s*[1-4]\b|\b(?:max(?:imum)?|clinical)[ _]phase\b|^\s*(?:approved|in clinical development)\s*:", re.I)
MASK_TOKEN = "[masked: CHEMBL]"


def split_clauses(s):
    """Split a statement at ';' outside parentheses."""
    out, depth, cur = [], 0, []
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if ch == ";" and depth == 0:
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur).strip())
    return out


class _Num(str):
    """A JSON number kept as its source text, so that a rebuilt list prints the unmasked elements exactly as the private ledger does."""


def leaf_rules(v3):
    """S2-D42: TIER_RULES.tsv rows of kind 'ledgerleaf' (target = a ledger row id; handling 'leaf:<withheld file>:<column>:<CODE>'; selector = the display pattern whose group 1 is replaced)."""
    return [r for r in _read_tsv(Path(v3) / TIER_RULES_REL) if r.get("kind") == "ledgerleaf"]


def leaf_keys(withheld, spec):
    """(set of 10-digit keys of the numeric cells of the withheld column, CODE). Fails closed: a missing file or column means the rule is stale."""
    parts = spec.split(":")
    _req(len(parts) == 4 and parts[0] == "leaf", "ledgerleaf handling %r is not leaf:<withheld file>:<column>:<CODE>" % spec)
    _, f, col, code = parts
    p = Path(withheld) / f
    _req(p.is_file(), "ledgerleaf: %s is not in withheld/ (the leaf rule is stale)" % f)
    rows = list(csv.DictReader(open(p, encoding="utf-8", newline="")))
    _req(rows and col in rows[0], "ledgerleaf: %s has no column %s" % (f, col))
    keys = set()
    for r in rows:
        try:
            keys.add("%.10g" % float(r[col]))
        except ValueError:
            pass
    _req(keys, "ledgerleaf: the withheld column %s of %s holds no number" % (col, f))
    return keys, code


def leaf_mask(r, rules, withheld):
    """None, or (masked value text, masked display text) for a private ledger row named by a ledgerleaf rule: every numeric element of its JSON list that equals a withheld value becomes
    the token [masked: CODE]; the number the rule's display pattern captures becomes the token too. Asserts at least one element and exactly one display match."""
    for rule in rules:
        if rule["target"] != r["id"]:
            continue
        keys, code = leaf_keys(withheld, rule["handling"])
        v = r["value"].strip()
        _req(v.startswith("["), "%s: a ledgerleaf row must have a JSON list value" % r["id"])
        els = json.loads(v, parse_float=_Num, parse_int=_Num)
        tok = "[masked: %s]" % code
        new, n = [], 0
        for e in els:
            if isinstance(e, _Num) and ("%.10g" % float(e)) in keys:
                new.append(tok)
                n += 1
            else:
                new.append(e)
        _req(n >= 1, "%s: no list element equals a withheld value of %s (the leaf rule is stale)" % (r["id"], rule["handling"]))
        rx = re.compile(rule["selector"])
        ms = list(rx.finditer(r["display"]))
        _req(len(ms) == 1, "%s: the display pattern %r matches %d time(s), want 1" % (r["id"], rule["selector"], len(ms)))
        m = ms[0]
        dis = r["display"][:m.start(1)] + tok + r["display"][m.end(1):]
        val = "[" + ", ".join(e if isinstance(e, _Num) else json.dumps(e, ensure_ascii=False) for e in new) + "]"
        return val, dis
    return None


def _withheld_cell_keys(withheld, out, f, col):
    """R5b (USER 2026-12-05, decision 1): the 10-digit keys of the numeric cells of column col of withheld/<f> whose cell in the shipped copy out/<f>
    differs (masked by a file rule). Fails closed: both copies must exist, with the same header and the same number of rows."""
    d = "\t" if f.endswith(".tsv") else ","
    pw, po = Path(withheld) / f, Path(out) / f
    _req(pw.is_file() and po.is_file(), "ledgerleaf: %s is not in both withheld/ and out/ (the leaf rule is stale)" % f)
    W = list(csv.reader(open(pw, encoding="utf-8", newline=""), delimiter=d))
    O = list(csv.reader(open(po, encoding="utf-8", newline=""), delimiter=d))
    _req(W and O and W[0] == O[0] and col in W[0] and len(W) == len(O), "ledgerleaf: %s: the withheld and shipped copies differ in header or row count, or lack column %s" % (f, col))
    j = W[0].index(col)
    keys = set()
    for w, o in zip(W[1:], O[1:]):
        if w[j] != o[j]:
            try:
                keys.add("%.10g" % float(w[j]))
            except ValueError:
                pass
    return keys


def leaf_scalar(r, rules, withheld, out):
    """R5b (USER 2026-12-05, decision 1): None, or (code, detail) for a private ledger row whose value is ONE number and that a ledgerleaf rule names.
    The row is masked whole, as the other reasoned masks, when its value equals a cell of the rule's column that the shipped copy withholds
    (_withheld_cell_keys); the rule's selector must match the whole display. Fails closed: a value that is no withheld cell means the rule is stale."""
    for rule in rules:
        if rule["target"] != r["id"] or r["value"].strip().startswith("["):
            continue
        parts = rule["handling"].split(":")
        _req(len(parts) == 4 and parts[0] == "leaf", "ledgerleaf handling %r is not leaf:<withheld file>:<column>:<CODE>" % rule["handling"])
        _, f, col, code = parts
        try:
            k = "%.10g" % float(r["value"])
        except ValueError:
            k = None
        _req(k is not None, "%s: a ledgerleaf row must hold a JSON list or one number" % r["id"])
        _req(k in _withheld_cell_keys(withheld, out, f, col), "%s: its value is not a cell of %s column %s withheld in the shipped copy (the leaf rule is stale)" % (r["id"], f, col))
        _req(re.fullmatch(rule["selector"], r["display"]) is not None, "%s: the display pattern %r does not match the whole display" % (r["id"], rule["selector"]))
        return code, "the value is withheld in %s (TIER_RULES %s)" % (f, rule["rule_id"])
    return None


def mask_stage_element(el):
    """(masked element, changed). Clauses before the first ChEMBL stage clause stay; that clause and the ones after it become one MASK_TOKEN."""
    cl = split_clauses(el)
    k = next((i for i, c in enumerate(cl) if STAGE_RX.search(c)), None)
    if k is None:
        return el, False
    return "; ".join(cl[:k] + [MASK_TOKEN]), True


def partial_mask(value, display):
    """None, or (masked value text, masked display text) for a row whose value is a JSON list of word statements that carries ChEMBL stage clauses. Asserts display == '; '.join(elements)."""
    v = value.strip()
    if not v.startswith("["):
        return None
    try:
        els = json.loads(v)
    except ValueError:
        return None
    if not isinstance(els, list) or not all(isinstance(e, str) for e in els):
        return None
    res = [mask_stage_element(e) for e in els]
    if not any(c for _, c in res):
        return None
    _req(display == "; ".join(els), "partial mask: the display is not the '; '-join of the value elements")
    new = [m for m, _ in res]
    return json.dumps(new, ensure_ascii=False), "; ".join(new)


# R1 (2026-12-03, USER 'Apply all five'): the same ChEMBL rule for STRUCTURED values. A row whose JSON value (an object, or a list that is not a list of word statements) holds a
# development stage as a string of its own ("approved", "in clinical development", "PHASE 2", ...) keeps its row: in each list that holds one, that stage string and the elements
# after it (they name the agents, as in [pair, stage, agent]) become MASK_TOKEN; the elements before it (the pair) stay, and every number keeps its source text. The display is
# kept and must name none of the masked agents. No row id is listed (first case: L647, the item 4 shortlist).
STAGE_WORD_RX = re.compile(r"^\s*(?:approved(?:\s*\([^)]*\))?|in clinical development|withdrawn|phase\s*[1-4]|(?:max(?:imum)?|clinical)[ _]phase\b.*)\s*$", re.I)


def _dumps_num(x):
    """JSON text with json.dumps' default separators and every number token kept as its source text (_Num)."""
    if isinstance(x, _Num):
        return str(x)
    if isinstance(x, dict):
        return "{" + ", ".join(json.dumps(k, ensure_ascii=False) + ": " + _dumps_num(v) for k, v in x.items()) + "}"
    if isinstance(x, list):
        return "[" + ", ".join(_dumps_num(v) for v in x) + "]"
    return json.dumps(x, ensure_ascii=False)


def _stage_leaves(x):
    """Every string leaf of a JSON value that is a development stage on its own."""
    if isinstance(x, dict):
        return [s for v in x.values() for s in _stage_leaves(v)]
    if isinstance(x, list):
        return [s for v in x for s in _stage_leaves(v)]
    return [x] if isinstance(x, str) and STAGE_WORD_RX.match(x) else []


def _mask_struct(x, masked):
    if isinstance(x, dict):
        return {k: _mask_struct(v, masked) for k, v in x.items()}
    if isinstance(x, list):
        k = next((i for i, e in enumerate(x) if isinstance(e, str) and STAGE_WORD_RX.match(e)), None)
        if k is None:
            return [_mask_struct(v, masked) for v in x]
        masked.extend(x[k:])
        return [_mask_struct(v, masked) for v in x[:k]] + [MASK_TOKEN] * (len(x) - k)
    return x


def _names_any(text, words):
    return any(re.search(r"(?<![A-Za-z0-9])%s(?![A-Za-z0-9])" % re.escape(w), text, re.I) for w in words)


def struct_mask(value, display):
    """None, or (masked value text, display) for a row whose JSON value holds a development stage as a string of its own (STAGE_WORD_RX). Refuses when the value does not
    re-serialize to its own text (the unmasked parts could not be kept verbatim), when a masked element is not a string, or when the display names a masked agent or carries a
    ChEMBL stage clause."""
    v = value.strip()
    if not v.startswith(("{", "[")):
        return None
    try:
        j = json.loads(v, parse_float=_Num, parse_int=_Num)
    except ValueError:
        return None
    masked = []
    new = _mask_struct(j, masked)
    if not masked:
        return None
    _req(_dumps_num(j) == v, "structured mask: the value does not re-serialize to its own text, so its unmasked parts cannot be kept verbatim")
    _req(all(isinstance(e, str) for e in masked), "structured mask: a masked element is not a string")
    agents = [e for e in masked if not STAGE_WORD_RX.match(e)]
    _req(not _names_any(display, agents) and not STAGE_RX.search(display), "structured mask: the display names a masked agent or carries a ChEMBL stage clause")
    return _dumps_num(new), display


def _struct_diff(rid, a, b, out):
    """Walk the public (a) and private (b) values in step; refuse any change of shape and any change other than a stage string and the elements after it becoming MASK_TOKEN."""
    if isinstance(b, dict):
        _req(isinstance(a, dict) and list(a) == list(b), "%s: structured mask: the object keys changed" % rid)
        for k in b:
            _struct_diff(rid, a[k], b[k], out)
    elif isinstance(b, list):
        _req(isinstance(a, list) and len(a) == len(b), "%s: structured mask: a list changed length" % rid)
        k = next((i for i, e in enumerate(b) if isinstance(e, str) and STAGE_WORD_RX.match(e)), None)
        if k is None:
            for x, y in zip(a, b):
                _struct_diff(rid, x, y, out)
        else:
            _req(all(a[i] == b[i] for i in range(k)) and all(a[i] == MASK_TOKEN and isinstance(b[i], str) for i in range(k, len(b))),
                 "%s: structured mask: a changed list is not its stage string and the elements after it replaced by the mask token" % rid)
            out.extend(b[k:])
    else:
        _req(a == b, "%s: structured mask: a value outside a stage list changed" % rid)


# The home path is written as concatenated fragments on purpose: this module is itself shipped, and the release gate's absolute-path scans (R12, R13) read every shipped file,
# including this one, so the tool's own constant must not match the pattern it enforces.
_CKM = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")).replace("\\", "/")   # the project root above V3, from this file's place
_DRIVE_RX = re.compile(r"(?<![A-Za-z0-9_])[CDE]:/")
_V3_RX = re.compile(r"(?<![A-Za-z0-9_.-])V3/")


class LedgerError(AssertionError):
    pass


def _req(cond, msg):
    if not cond:
        raise LedgerError(msg)


def _read_tsv(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def evidence_status(independent_check, load_bearing):
    """re-derived independently / source-reconciled / not separately checked. Deterministic; the order of the tests is the rule."""
    ic = (independent_check or "").strip()
    if not ic:
        return "not separately checked"
    if ic.startswith(("PIPE", "KEY-STALE")):                  # KEY-STALE: the verifier certified a superseded value
        return "not separately checked"
    if ic.startswith("KEY-VISIBLE") or "derivable from visible" in ic:
        return "source-reconciled"                            # the answer was visible to the verifiers: not a blind re-derivation
    if re.search(r"\bnot independently re-derived\b", ic):
        return "source-reconciled"
    if (ic.startswith(("MATCH", "KEY ")) or re.search(r"independent re-derivation|re-derived|reproduced|: MATCH", ic)) and not ic.startswith("MISMATCH"):
        return "re-derived independently"
    if ic.startswith(("SRC-QUOTE", "DERIVED", "MISMATCH", "raised by")):
        return "source-reconciled"
    return "source-reconciled"


def _norm(p):
    return str(p).replace("\\", "/")


def _shipped_maps(v3):
    """source path (project-relative) -> path inside the archive, from RELEASE_INPUTS (copies that ship) and CODE_INCLUDE (ship=1)."""
    m = {}
    d = Path(v3) / INPUTS_DIR
    for r in _read_tsv(d / "RELEASE_INPUTS.tsv"):
        if r["ship_status"] == "ship" and r["release_path"] and r["source_path"]:
            m[_norm(r["source_path"])] = _norm(r["release_path"])
    for r in _read_tsv(d / "CODE_INCLUDE.tsv"):
        if r["ship"] == "1":
            m[_norm(r["path"])] = _norm(r["ship_path"])
    m[LEDGER_REL] = OUT_REL
    return m


def _withheld_sources(v3, out, withheld):
    """Project-relative source paths of files withheld AS A WHOLE (no counterpart under out/). Derived, not listed."""
    d = Path(v3) / INPUTS_DIR
    ri = _read_tsv(d / "RELEASE_INPUTS.tsv")
    by_release = {_norm(r["release_path"]): _norm(r["source_path"]) for r in ri if r["release_path"] and r["source_path"]}
    res = {}
    for r in ri:
        if r["ship_status"].startswith("withheld") and r["source_path"]:
            res[_norm(r["source_path"])] = "RELEASE_INPUTS ship_status %s; %s" % (r["ship_status"], r["note"])
    wh, o = Path(withheld), Path(out)
    if wh.is_dir():
        for p in wh.rglob("*"):
            if p.is_file():
                rel = p.relative_to(wh).as_posix()
                if not (o / rel).exists() and rel in by_release:
                    res[by_release[rel]] = "withheld/ has the file and out/ has no counterpart"
    tf = Path(out).parent / "build" / "tiers_by_file.tsv"
    if tf.is_file():
        for r in _read_tsv(tf):
            rel = _norm(r.get("file", ""))
            if r.get("decision", "").startswith("withheld") and rel in by_release and not (o / rel).exists():
                res[by_release[rel]] = "tiers_by_file.tsv: " + r.get("reason", "")[:80]
    return res


def _sources_in(text, known):
    """Which of the known project-relative paths does a ledger source cell name (longest match, bounded)?"""
    found = []
    for p in sorted(known, key=len, reverse=True):
        if re.search(r"(?<![A-Za-z0-9_./-])" + re.escape(p) + r"(?![A-Za-z0-9_/-]|\.[A-Za-z0-9])", text):
            found.append(p)
    return found


def public_source(src, shipped):
    s = src.replace(_CKM + "/V3/", "").replace(_CKM + "/", "")
    s = _V3_RX.sub("", s)
    # a path of a file that ships becomes its path inside the archive (longest first, bounded)
    for p in sorted(shipped, key=len, reverse=True):
        s = re.sub(r"(?<![A-Za-z0-9_./-])" + re.escape(p) + r"(?![A-Za-z0-9_/-]|\.[A-Za-z0-9])", lambda m, q=shipped[p]: q, s)
    s = _DRIVE_RX.sub("<external>/", s)
    return re.sub(r"[\t\r\n]+", " ", s).strip()


def _cell(v):
    return re.sub(r"[\t\r\n]+", " ", "" if v is None else str(v))


NUM_TOK_RX = re.compile(r"(?<![\w.])\d[\d.]*(?:[eE][+-]?\d+)?(?![\w.]*\d)")


def _key(tok):
    """A number as 12 significant digits: the ledger may print a value shortened to fewer digits than the source file holds (the same value)."""
    try:
        v = float(tok.lstrip("-+"))
    except ValueError:
        return None
    return format(v, ".12g") if v != 0 else None


RAW_COL_RX = re.compile(r"(?i)^(b|beta)_out$|^se_out$|^eaf(_|$)")                    # columns of a check table that hold the resource's own per-variant effect, SE or frequency
RAW_QID_RX = re.compile(r"(?i)\.(beta|se|eaf)_(exp|out)$")                            # rows of a results table that hold them (quantity_id)
RAW_MIN_LEN = 6                                                                      # a raw token is a distinctive string, not a rounded number


def tpmi_raw_values(withheld, out):
    """12-significant-digit keys of the RAW per-variant TPMI values (effect, SE, allele frequency at the variant), read by content from every table that has a
    `resource` column: the columns named b_out / se_out / eaf* of a TPMI row, and the value / se cells of a TPMI row whose quantity_id is a .beta_out / .se_out / .eaf_out
    quantity. Read from the build's own withheld/ copies and the shipped tables, so nothing is typed. The derived values (Wald ratio, SE, p, class, counts) are not in the set."""
    vals = set()
    for root in (Path(withheld), Path(out)):
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("*")):
            if not p.is_file() or p.suffix not in (".tsv", ".csv"):
                continue
            try:
                rows = _read_tsv(p) if p.suffix == ".tsv" else list(csv.DictReader(open(p, encoding="utf-8", newline="")))
            except (UnicodeDecodeError, csv.Error):
                continue
            for r in rows:
                if "TPMI" not in (r.get("resource") or ""):
                    continue
                cells = [v for c, v in r.items() if RAW_COL_RX.match(c or "")]
                if RAW_QID_RX.search(r.get("quantity_id") or ""):
                    cells += [r.get("value"), r.get("se")]
                for v in cells:
                    for t in NUM_TOK_RX.findall(v or ""):
                        if len(t) >= RAW_MIN_LEN and _key(t):
                            vals.add(_key(t))
    return vals


def tpmi_values(withheld, out):
    """Distinctive numeric strings (>= 8 characters, sign dropped) of every TPMI row of a withheld full copy or a shipped table that has a `resource` column. A ledger row
    that prints one of them is TPMI-derived even when its text does not name TPMI (L223 prints the six external checks as one list). Read from the build's own
    withheld/ copies (byte-identical to the declared sources), so nothing is typed."""
    vals = set()
    for root in (Path(withheld), Path(out)):
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("*")):
            if not p.is_file() or p.suffix not in (".tsv", ".csv"):
                continue
            try:
                rows = _read_tsv(p) if p.suffix == ".tsv" else list(csv.DictReader(open(p, encoding="utf-8", newline="")))
            except (UnicodeDecodeError, csv.Error):
                continue
            for r in rows:
                if "TPMI" in (r.get("resource") or ""):
                    for v in r.values():
                        for t in NUM_TOK_RX.findall(v or ""):
                            if len(t) >= 8 and _key(t):
                                vals.add(_key(t))
    return vals


_AGENT_PAREN_RX = re.compile(r" \([A-Za-z][A-Za-z0-9 ,'/-]*\)$")


def _claim_public(claim, mk):
    """G5 (2026-11-01, step 5f list): the claim text of a CHEMBL-masked row may end in a parenthetical naming the agent ('development-stage note (<agent>)',
    L110-L113); the mask covers that parenthetical too, so the public claim column names no ChEMBL-derived agent."""
    if mk and mk[0] == "CHEMBL" and _AGENT_PAREN_RX.search(claim):
        return _AGENT_PAREN_RX.sub(" (agent name masked: CHEMBL)", claim)
    return claim


def mask_reason(r, withheld_src, tpmi_toks=frozenset(), tpmi_mode="withheld", raw_toks=frozenset()):
    """None, or (code, detail) for a private ledger row. tpmi_mode is the SW1 switch ('withheld' | 'ship'); raw_toks are the raw per-variant TPMI keys (ship mode)."""
    txt = " ".join(r[c] for c in ("claim", "source", "display", "value"))
    row_toks = {_key(t) for t in NUM_TOK_RX.findall(r["value"] + " " + r["display"]) if len(t) >= 6}
    if tpmi_mode == "ship" and raw_toks and raw_toks & row_toks:
        return "TPMI_RAW", REASON["TPMI_RAW"]
    if tpmi_mode == "withheld" and tpmi_toks and tpmi_toks & {_key(t) for t in NUM_TOK_RX.findall(r["value"] + " " + r["display"]) if len(t) >= 8}:
        return "TPMI", REASON["TPMI"]
    ot_native = bool(OT_RX.search(txt)) and not CHEMBL_RX.search(r["source"]) and not (tpmi_mode == "withheld" and TPMI_RX.search(txt))
    if tpmi_mode == "withheld" and TPMI_RX.search(txt):
        return "TPMI", REASON["TPMI"]
    if CHEMBL_RX.search(r["source"]) or CHEMBL_RX.search(r["value"]) or CHEMBL_RX.search(r["display"]):
        return "CHEMBL", REASON["CHEMBL"]
    if not ot_native:
        named = _sources_in(_V3_RX.sub("", r["source"].replace(_CKM + "/V3/", "").replace(_CKM + "/", "")), withheld_src)
        # a file withheld ONLY because it prints a TPMI line does not mask its other rows: the TPMI rule masks the TPMI-derived ones
        if named and not TPMI_RX.search(withheld_src[named[0]]):
            return "SOURCE_WITHHELD", REASON["SOURCE_WITHHELD"] + ": " + named[0]
    return None


MD5_RX = re.compile(r"(?P<path>[^\s;+]+)(?P<mid>(?:; (?:lines?|columns?|sheet|rows?|key)\b[^;]*)*); md5 (?P<md5>[0-9a-f]{32})")


def _file_md5(path):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


MD5P_RX = re.compile(r"(?P<path>[^\s;+()]+) \(md5 (?P<md5>[0-9a-f]{32}|[0-9a-f]{8})\)")      # R5c (USER 2026-12-05): the '<path> (md5 X)' form


# R5d (USER 2026-12-05 'fix all four a to d'): the md5 token of the residual pass is any 'md5 X' (X a full md5 or an 8-hex prefix), the one form every md5 of the
# ledger's source column takes, enumerated from the data (r5d_probe_forms.log); R5c's pattern ('(md5 X)' or a bare 32-hex) missed 'i10_04_summarise.py md5 f5979f84'
# in 34 rows. HEXTOK_RX is an md5 by its shape alone (8 or 32 hex with a letter); the build refuses a shaped token that no 'md5 X' carries, so a new form fails closed.
MD5TOK_RX = re.compile(r"\bmd5 (?P<x>[0-9a-f]{32}|[0-9a-f]{8})(?![0-9A-Za-z])")
HEXTOK_RX = re.compile(r"(?<![0-9A-Za-z])(?=[0-9]*[a-f])(?:[0-9a-f]{32}|[0-9a-f]{8})(?![0-9A-Za-z])")
RESID_FILE_RX = re.compile(r"[\w.\-]+(?:/[\w.\-]+)*\.(?:tsv|csv|txt|json|md|R|r|py|rds|gz|xlsx|log|yml|yaml|sh|cff)\b")   # R5c: a file name, folder optional


def _out_bases(out):
    """basename -> [archive paths] over the files of out/ (R5c: a bare file name resolves only when its basename is unique in out/)."""
    b = {}
    for p in Path(out).rglob("*"):
        if p.is_file():
            b.setdefault(p.name, []).append(p.relative_to(out).as_posix())
    return b


def shipped_md5_source(src_public, out, originals=None, bases=None):
    """(source with every cited md5 replaced by the md5 of the SHIPPED file when the cited path is a file of out/, the list of the md5s as cited). A path that is not a file of out/ keeps its md5.
    R5c (USER 2026-12-05, after the R5b checker found L635 / L988 naming the original's md5): the '<path> (md5 X)' form too, X a full md5 or an 8-hex
    prefix. When the path is a file of out/ and X is not the shipped file's md5, X becomes the shipped md5 at the same length, and the FULL md5 of the
    file before the release transform is listed: the original (originals: archive path -> original file) must exist and its md5 must start with X, or
    the build fails (a citation of some other version is never rewritten to the shipped md5). A citation that already names the shipped md5, or whose
    path is not a file of out/, is left as it is. A last, residual pass (R5c, after the truth check) handles the forms neither pattern parses: see resid() below.
    R5d (USER 2026-12-05 'fix all four a to d'): the list (the column source_md5_before_release_transform) has ONE rule, the README's: for every md5 the cell
    cites, in the order cited and once each, the md5 of that file before the release rewrote it. A token a pass rewrote gives the md5 it replaced (the
    original's, in full); any other token whose nearest preceding file name is a file of out/ with a single original gives that original's full md5 when the
    token is the original's or the shipped file's (an untransformed file has one md5); otherwise the token as cited (a file not in the release, or a
    citation of another version)."""
    ent = {}      # R5d: position of a rewritten md5 token -> the md5 it replaced

    def sub(m):
        ent[m.start("md5")] = m.group("md5")
        f = Path(out) / m.group("path")
        new = _file_md5(f) if f.is_file() else m.group("md5")
        return m.group("path") + m.group("mid") + "; md5 " + new

    def subp(m):
        p, x = m.group("path"), m.group("md5")
        f = Path(out) / p
        if not f.is_file():
            return m.group(0)
        sh = _file_md5(f)
        if sh.startswith(x):
            return m.group(0)
        o = (originals or {}).get(p)
        full = _file_md5(o) if o is not None and Path(o).is_file() else ""
        _req(full.startswith(x), "%s (md5 %s): the cited md5 is neither the shipped file's nor its original's (a citation of another version is not rewritten)" % (p, x))
        ent[m.start("md5")] = full
        return "%s (md5 %s)" % (p, sh[:len(x)])

    def resid(s):
        # R5c, after the truth check's token scan: the forms the two patterns above do not parse ('<file>; line N; quantity id Q; md5 X',
        # '<file>; lines N-M (md5 X)', a bare file name before '; md5 X' or '(md5 X)'). Each md5 token is attributed to the NEAREST preceding file
        # name; that name is a file of out/ either as written or as a basename unique in out/. The token is rewritten only when it is that file's
        # ORIGINAL md5 (originals), never otherwise: an unresolved name, an ambiguous basename or another version is left as cited.
        # R5d: the token is MD5TOK_RX ('md5 X' in any form, the bare 'md5 X' included)
        res, pos = [], 0
        for m in MD5TOK_RX.finditer(s):
            x = m.group("x")
            p = _nearest_file(s, m.start(), out, bases)
            if p is None:
                continue
            sh = _file_md5(Path(out) / p)
            if sh.startswith(x):
                continue
            o = (originals or {}).get(p)
            full = _file_md5(o) if o is not None and Path(o).is_file() else ""
            if not full.startswith(x):
                continue
            res.append(s[pos:m.start("x")])
            res.append(sh[:len(x)])
            pos = m.end("x")
            ent[m.start("x")] = full
        res.append(s[pos:])
        return "".join(res)
    if bases is None:
        bases = _out_bases(out)
    new = resid(MD5P_RX.sub(subp, MD5_RX.sub(sub, src_public)))
    # R5d: every rewrite keeps the token's length and place, so the tokens of the input and the output pair up by position
    toks = list(MD5TOK_RX.finditer(new))
    _req(len(new) == len(src_public) and [m.span("x") for m in MD5TOK_RX.finditer(src_public)] == [m.span("x") for m in toks],
         "md5 rewrite moved or dropped a token: %r" % src_public[:120])
    stray = [new[a:b] for a, b in (m.span() for m in HEXTOK_RX.finditer(new)) if (a, b) not in {m.span("x") for m in toks}]
    _req(not stray, "an md5-shaped token that no 'md5 X' form cites (a new citation form): %s in %r" % (stray[:3], new[:120]))
    before = []
    for m in toks:
        e = ent.get(m.start("x")) or _before_of(new, m, out, originals, bases)
        if e not in before:
            before.append(e)
    return new, before


def _resolve(name, out, bases):
    """R5c/R5d: the archive path a file name in a source cell names: the name itself when it is a path of a file of out/, or the one file of out/ with that
    basename; None otherwise (an unresolved name, or an ambiguous basename)."""
    if "/" in name:
        return name if (Path(out) / name).is_file() else None
    hits = bases.get(name, [])
    return hits[0] if len(hits) == 1 else None


def _nearest_file(s, i, out, bases):
    """The archive path of the file name nearest before position i (R5c's attribution of an md5 token), or None."""
    names = RESID_FILE_RX.findall(s[:i])
    return _resolve(names[-1], out, bases) if names else None


def _before_of(s, m, out, originals, bases):
    """R5d: the column entry of an md5 token that no pass rewrote: the full md5 of the cited file before the release when the token is that file's
    original md5 or its shipped md5 (attribution: the nearest preceding file name, a file of out/ with a single original); else the token as cited."""
    x = m.group("x")
    p = _nearest_file(s, m.start(), out, bases)
    o = (originals or {}).get(p) if p else None
    if o is not None and Path(o).is_file():
        om = _file_md5(o)
        if om.startswith(x) or _file_md5(Path(out) / p).startswith(x):
            return om
    return x


# R5e (USER 2026-12-05 'Yes, apply all', (f)): identity by CONTENT for copies. A cell may cite a file by a project path that is not the path the release
# took its copy from (L505 cites the deposit copy 'renal_triad/01_renal_triad_mr.R'; the release ships the byte-identical scripts_sent copy). Such a name
# names the shipped copy when the cited file's bytes are the copy's original. Only COPIES qualify (an archive path with a single original, i.e.
# RELEASE_INPUTS or CODE_INCLUDE): the code/lift_inputs/ extracts are not copies (USER 2026-12-05, (e): document, do not rewrite).
ALIAS_SKIP_DIRS = ("_pre_", ".git")


def _content_aliases(v3, out, originals, bases, texts):
    """{cited name: archive path} for every file name in texts that is no file of out/ but whose basename is that of exactly one file of out/ with a
    single original, and whose cited file has the original's bytes. The cited file is V3/<name> when that exists, else every file of V3 whose path ends
    with '/<name>' (folders starting with _pre_ or .git, and the release's own out/, withheld/ and build/, are not searched); every one found must have
    the original's md5. A name with no such file, or with a file of other bytes (another version), is left as cited. Also returns the evidence."""
    v3 = Path(v3)
    want = {}
    for t in texts:
        for n in RESID_FILE_RX.findall(t):
            if n in want or "/" not in n or _resolve(n, out, bases) is not None:
                continue
            hits = bases.get(n.split("/")[-1], [])
            if len(hits) == 1 and hits[0] in (originals or {}):
                want[n] = hits[0]
    if not want:
        return {}, []
    names = {n.split("/")[-1] for n in want}
    skip = {(v3 / "R2_rewrite" / "release" / d).resolve() for d in ("out", "withheld", "build")} | {Path(out).resolve()}
    found = {}
    for d, dn, fs in os.walk(v3):
        dn[:] = sorted(x for x in dn if not x.startswith(ALIAS_SKIP_DIRS) and Path(d, x).resolve() not in skip)
        for f in fs:
            if f in names:
                found.setdefault(f, []).append(Path(d, f))
    res, ev = {}, []
    for n, p in sorted(want.items()):
        direct = v3 / n
        cands = [direct] if direct.is_file() else [c for c in found.get(n.split("/")[-1], []) if c.as_posix().endswith("/" + n)]
        if not cands:
            continue
        om = _file_md5(originals[p])
        ms = sorted({_file_md5(c) for c in cands})
        if ms == [om]:
            res[n] = p
            ev.append((n, p, om, [c.relative_to(v3).as_posix() for c in cands]))
    return res, ev


def _apply_aliases(s, aliases):
    """s with every cited name of aliases replaced by the archive path it names (bounded as public_source bounds a path; longest name first)."""
    for n in sorted(aliases, key=len, reverse=True):
        s = re.sub(r"(?<![A-Za-z0-9_./-])" + re.escape(n) + r"(?![A-Za-z0-9_/-]|\.[A-Za-z0-9])", lambda m, q=aliases[n]: q, s)
    return s


# ---------------------------------------------------------------------------------------------------------------- R5d: line numbers of the shipped file
# USER 2026-12-05 'fix all four a to d' (b): the README promises that `source` gives the line numbers of the shipped file. Where the release inserted or
# removed lines (the portability prologue of a script; a dropped row), a line a cell cites is translated through a line map of the original against the
# shipped copy. The citation forms are the ones the data holds (r5d_probe_forms.log, r5d_probe_shifted.log): '<file>; line N', 'line N (and M)',
# 'lines N-M', 'lines N and M', 'l.N, l.M', and a script named by its numeric prefix ('15 l.466' for 15_susie_coloc.R, a file the same row names).
# Fails closed: a cited line with no counterpart, a line citation of a moved file that the chain does not read, or an ambiguous numeric prefix.
LINE_KW_RX = re.compile(r"[;,]? ?(?:lines?|ll?\.) ?(?=\d)")
LINE_KWA_RX = re.compile(r"(?<![\w.])(?:lines?|ll?\.) ?(?=\d)")      # R5e: a line keyword anywhere in a segment (bounded: not the tail of a word)
LINE_SEP_RX = re.compile(r" ?[-–] ?|, (?:l\. ?)?| and (?:l\. ?)?| \(and ")
LINE_MORE_RX = re.compile(r"\b(?:lines?|ll?\.) ?\d")
ABBR_RX = re.compile(r"(?<![\w.])(?P<n>\d+)(?= (?:l\.|lines? )\d)")
FILE_ABBR_NEXT_RX = re.compile(r"\d+ (?:l\.|lines? )\d")


def _line_map(p, out, originals, cache):
    """Original line -> shipped line for archive path p, from the 'equal' blocks and the equal-length 'replace' blocks of a line diff of the original
    against the shipped copy; None when p has no single original, the copies are byte-identical, either is not UTF-8 text, or no line moved."""
    if p in cache:
        return cache[p]
    o = (originals or {}).get(p)
    res = None
    if o is not None and Path(o).is_file() and (Path(out) / p).is_file():
        a, b = Path(o).read_bytes(), (Path(out) / p).read_bytes()
        if a != b:
            try:
                al, bl = a.decode("utf-8").splitlines(), b.decode("utf-8").splitlines()
            except UnicodeDecodeError:
                al = bl = None
            if al is not None:
                m = {}
                for t, i1, i2, j1, j2 in difflib.SequenceMatcher(None, al, bl, autojunk=False).get_opcodes():
                    if t == "equal" or (t == "replace" and i2 - i1 == j2 - j1):
                        for k in range(i2 - i1):
                            m[i1 + k + 1] = j1 + k + 1
                if any(m.get(i) != i for i in range(1, len(al) + 1)):
                    res = m
    cache[p] = res
    return res


def _row_files(texts, out, bases):
    """The archive paths a row names by path or unique basename (the context in which a numeric prefix such as '15' names a file)."""
    return {q for t in texts for q in (_resolve(n, out, bases) for n in RESID_FILE_RX.findall(t)) if q}


def _mentions(s, out, bases, ctx):
    """(start, end, archive path or None) of every file name in s, and of every numeric prefix that names a file of ctx ('15 l.466'), in order."""
    res = [(m.start(), m.end(), _resolve(m.group(0), out, bases)) for m in RESID_FILE_RX.finditer(s)]
    for m in ABBR_RX.finditer(s):
        if any(a <= m.start() < b for a, b, _ in res):
            continue
        c = sorted(q for q in ctx if Path(q).name.startswith(m.group("n") + "_"))
        if not c:
            continue
        _req(len(c) == 1, "the numeric prefix %r before a line citation names %d files of the row: %s" % (m.group("n"), len(c), c))
        res.append((m.start(), m.end(), c[0]))
    return sorted(res)


def translate_lines(s, out, originals, bases, ctx, cache):
    """(s with every cited line of a moved shipped file translated to the shipped line, [(path, original line, shipped line)]). A citation whose md5 is
    neither the shipped file's nor its original's cites another version: its lines are kept."""
    ms = _mentions(s, out, bases, ctx)
    edits, done = [], []
    for k, (a, b, p) in enumerate(ms):
        end = ms[k + 1][0] if k + 1 < len(ms) else len(s)
        seg = s[b:end]
        lm = _line_map(p, out, originals, cache) if p else None
        if lm is None:
            continue
        nums = []

        def chain(pos):
            while True:
                d = re.match(r"\d+", seg[pos:])
                if not d:
                    return pos
                nums.append((b + pos, b + pos + d.end(), int(d.group(0))))
                pos += d.end()
                sp = LINE_SEP_RX.match(seg, pos)
                if not sp or not seg[sp.end():sp.end() + 1].isdigit() or FILE_ABBR_NEXT_RX.match(seg, sp.end()):
                    return pos
                pos = sp.end()
        pos, spans = 0, []
        kw = LINE_KW_RX.match(seg)
        if kw:
            pos = chain(kw.end())
            spans.append((0, pos))
        # R5e (f): a LABELLED chain later in the segment ('<file> (cystatin level: l.99 cys_p >= 0.05, SWEEP_P l.44)', L505) is read too. R5d refused
        # every segment with a line keyword after its first chain, so the segments R5d read are read the same. Fails closed: a keyword after a number
        # (that number names another file, '99 l.4') or a bare number that continues a line list once the chains are read ('lines 2 (x), 4').
        extra = False
        for k in LINE_KWA_RX.finditer(seg, pos):
            if k.start() < pos:
                continue
            _req(not re.search(r"\d+ $", seg[:k.start()]), "%s: a line citation of %s that the chain does not read (a number names another file): %r" % (s[:40], p, seg[:120]))
            pos = chain(k.end())
            spans.append((k.start(), pos))
            extra = True
        left = seg
        for a_, e_ in spans:
            left = left[:a_] + " " * (e_ - a_) + left[e_:]
        _req(not LINE_MORE_RX.search(left), "%s: a line citation of %s that the chain does not read: %r" % (s[:40], p, seg[:120]))
        _req(not (extra and re.search(r"(?:,| and| \(and) \d", left)), "%s: a line citation of %s that the chain does not read (a bare number continues it): %r" % (s[:40], p, seg[:120]))
        t = MD5TOK_RX.search(seg)
        if t and not (_file_md5(Path(out) / p).startswith(t.group("x")) or _file_md5(originals[p]).startswith(t.group("x"))):
            continue
        for i, j, v in nums:
            _req(v in lm, "%s line %d has no counterpart in the shipped file" % (p, v))
            edits.append((i, j, str(lm[v])))
            done.append((p, v, lm[v]))
    for i, j, t in sorted(edits, reverse=True):
        s = s[:i] + t + s[j:]
    return s, done


def make_public(v3, out, withheld, ledger_rows):
    shipped = _shipped_maps(v3)
    _rels = list(shipped.values())
    # R5c: archive path -> the original it was shipped from (the '(md5 X)' form); an archive path two originals ship to has no single original and is
    # left out, so a citation of it that needs rewriting fails closed in shipped_md5_source
    originals = {rel: Path(v3) / src for src, rel in shipped.items() if _rels.count(rel) == 1}
    bases = _out_bases(out)      # R5c: computed once; the residual pass resolves a bare file name against it
    wsrc = _withheld_sources(v3, out, withheld)
    mode = tpmi_switch(v3)
    ttoks = tpmi_values(withheld, out) if mode == "withheld" else frozenset()
    rtoks = tpmi_raw_values(withheld, out) if mode == "ship" else frozenset()
    pub, stats = [], {"TPMI": 0, "TPMI_RAW": 0, "CHEMBL": 0, "SOURCE_WITHHELD": 0, "CHEMBL_CLAUSES": 0, "CHEMBL_FIELDS": 0, "LEAF": 0, "LEAF_ROW": 0}
    leafr = leaf_rules(v3)
    lcache, moved = {}, []      # R5d: line maps by archive path; (row, column, path, original line, shipped line) of every translated citation
    # R5e (f): a cited project path whose bytes are a shipped copy's original names that copy (identity by content, copies only)
    aliases, alias_ev = _content_aliases(v3, out, originals, bases,
                                         [public_source(r["source"], shipped) for r in ledger_rows] + [_DRIVE_RX.sub("<external>/", r["claim"]) for r in ledger_rows])
    alias_rows = []
    for r in ledger_rows:
        mk = mask_reason(r, wsrc, ttoks, mode, rtoks)
        lrow = None if mk else leaf_scalar(r, leafr, withheld, out)      # R5b: a one-number row named by a ledgerleaf rule is masked whole
        val, dis = r["value"], r["display"]
        part = None if (mk or lrow) else partial_mask(val, dis)
        if part:
            val, dis = part
            stats["CHEMBL_CLAUSES"] += 1
        struct = None if (mk or part or lrow) else struct_mask(val, dis)
        if struct:
            val, dis = struct
            stats["CHEMBL_FIELDS"] += 1
        leaf = None if (mk or part or struct or lrow) else leaf_mask(r, leafr, withheld)
        if leaf:
            val, dis = leaf
            stats["LEAF"] += 1
        if mk or lrow:
            code, why = mk or lrow
            val = json.dumps({"masked": True, "reason": code}, separators=(",", ":"))
            dis = "[masked: %s]" % why
            stats["LEAF_ROW" if lrow else code] += 1
        ps_ = public_source(r["source"], shipped)
        pc_ = _DRIVE_RX.sub("<external>/", _claim_public(r["claim"], mk))
        src, before = shipped_md5_source(_apply_aliases(ps_, aliases), out, originals, bases)
        # R5d (b): the lines a cell cites are the shipped file's, in source and in a claim that cites a line (the row's file names are the context of '15 l.466')
        clm = _apply_aliases(pc_, aliases)
        if _apply_aliases(ps_, aliases) != ps_ or clm != pc_:
            alias_rows.append(r["id"])
        ctx = _row_files((src, clm), out, bases)
        src, d1 = translate_lines(src, out, originals, bases, ctx, lcache)
        clm, d2 = translate_lines(clm, out, originals, bases, ctx, lcache)
        moved.extend((r["id"], c_) + x for c_, d_ in (("source", d1), ("claim", d2)) for x in d_)
        pub.append(dict(id=r["id"], section=_cell(_DRIVE_RX.sub("<external>/", r["section"])), claim=_cell(clm),
                        value=_cell(val), display=_cell(dis),
                        source=src, evidence_status=evidence_status(r["independent_check"], r["load_bearing"]),
                        source_md5_before_release_transform=";".join(before),
                        _masked=bool(mk or lrow), _partial=bool(part), _struct=bool(struct), _leaf=bool(leaf)))
    stats["MOVED"] = moved
    stats["ALIASES"] = alias_ev
    stats["ALIAS_ROWS"] = alias_rows
    return pub, stats


def write_public(pub, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None, escapechar=None)
        w.writerow(PUBLIC_COLS)
        for r in pub:
            w.writerow([r[c] for c in PUBLIC_COLS])


def check_public(path, ledger_rows, pub):
    """Row identity with the private ledger: same ids in the same order; unmasked values and displays equal; masked ones differ and carry a reason."""
    got = _read_tsv(path)
    _req([g["id"] for g in got] == [r["id"] for r in ledger_rows], "public ledger ids differ from the private ledger's")
    _req(list(got[0].keys()) == PUBLIC_COLS, "public ledger columns are %s" % list(got[0].keys()))
    nm = 0
    for g, r, p in zip(got, ledger_rows, pub):
        if p["_masked"]:
            nm += 1
            j = json.loads(g["value"])
            _req(isinstance(j, dict) and j.get("masked") is True and j.get("reason"), "%s: masked value without a reason: %s" % (g["id"], g["value"]))
            _req(g["value"] != r["value"] and g["display"].startswith("[masked: ") and len(g["display"]) > 12, "%s: mask does not replace the value or has no reason" % g["id"])
        elif p.get("_partial"):
            nm_ = 0
            gv, rv = json.loads(g["value"]), json.loads(r["value"])
            _req(len(gv) == len(rv) and g["display"] == "; ".join(gv), "%s: partially masked row: elements or display differ in shape" % g["id"])
            for ge, re_ in zip(gv, rv):
                if ge != re_:
                    nm_ += 1
                    _req(ge.endswith(MASK_TOKEN) and re_.startswith(ge[:-len(MASK_TOKEN)]) and any(STAGE_RX.search(c) for c in split_clauses(re_)),
                         "%s: a changed element is not a ChEMBL stage clause replaced by the mask token" % g["id"])
                    _req(not any(STAGE_RX.search(c) for c in split_clauses(ge)), "%s: a masked element still carries ChEMBL stage vocabulary" % g["id"])
            _req(nm_ > 0, "%s: partially masked row with no masked element" % g["id"])
        elif p.get("_struct"):
            out_ = []
            gj = json.loads(g["value"])
            _struct_diff(g["id"], gj, json.loads(r["value"]), out_)
            _req(out_, "%s: structured-mask row with no masked element" % g["id"])
            _req(not _stage_leaves(gj), "%s: a structured-mask row still holds a development stage as a string of its own" % g["id"])
            _req(g["display"] == _cell(r["display"]) and not STAGE_RX.search(g["display"]) and not _names_any(g["display"], [e for e in out_ if not STAGE_WORD_RX.match(e)]),
                 "%s: structured-mask row whose display changed, names a masked agent or carries a ChEMBL stage clause" % g["id"])
        elif p.get("_leaf"):
            gv, rv = json.loads(g["value"]), json.loads(r["value"])
            _req(len(gv) == len(rv), "%s: leaf-masked row: the list changed length" % g["id"])
            ch = [(a_, b_) for a_, b_ in zip(gv, rv) if a_ != b_]
            _req(ch and all(isinstance(a_, str) and a_.startswith("[masked: ") and isinstance(b_, (int, float)) and not isinstance(b_, bool) for a_, b_ in ch),
                 "%s: a changed element is not a number replaced by a [masked: ...] token" % g["id"])
            _req(g["display"] != r["display"] and "[masked: " in g["display"], "%s: leaf-masked row whose display is not masked" % g["id"])
        else:
            _req(g["value"] == _cell(r["value"]) and g["display"] == _cell(r["display"]), "%s: unmasked value/display differs from the private ledger" % g["id"])
            # the general rule (RC2): no unmasked list element of the extract carries ChEMBL development-stage vocabulary
            if g["value"].startswith("["):
                try:
                    els = json.loads(g["value"])
                except ValueError:
                    els = []
                _req(not any(isinstance(e, str) and any(STAGE_RX.search(c) for c in split_clauses(e)) for e in els),
                     "%s: an unmasked list element carries ChEMBL development-stage vocabulary" % g["id"])
            # R1: the structured form, over any JSON value
            if g["value"].startswith(("[", "{")):
                try:
                    jv = json.loads(g["value"])
                except ValueError:
                    jv = None
                _req(not _stage_leaves(jv), "%s: an unmasked value holds a ChEMBL development stage as a string of its own" % g["id"])
        _req(g["evidence_status"] in EVIDENCE_STATUS, "%s: evidence_status %r" % (g["id"], g["evidence_status"]))
        _req(not re.search(r"(?<![A-Za-z0-9_])[CDE]:/|" + re.escape(os.path.expanduser("~").replace("\\", "/")) + r"|\b" + re.escape(os.path.basename(os.path.expanduser("~"))) + r"\b"," ".join(g.values())), "%s: an absolute local path survives in the public row" % g["id"])
        _req(g["value"] not in ("", "0"), "%s: blank or zero value" % g["id"]) if p["_masked"] else None
    return len(got), nm


def _licence_class(v3):
    for r in _read_tsv(Path(v3) / INPUTS_DIR / "RELEASE_INPUTS.tsv"):
        if _norm(r["source_path"]) == LEDGER_REL and r["licence_class"].startswith("third_party_derived:"):
            toks = r["licence_class"].split(":", 1)[1].split("+")
            if tpmi_switch(v3) == "withheld":
                toks = [t for t in toks if t != "TPMI"]
            return "third_party_derived:" + "+".join(toks) if toks else "own_derived"
    return "own_derived"


def _rows_of(ledger):
    cols = ["id", "section", "claim", "value", "display", "source", "key", "tag", "load_bearing", "note", "independent_check"]
    if hasattr(ledger, "to_dict"):
        rows = ledger.to_dict("records")
    else:
        rows = [dict(r) for r in ledger]
    for c in cols:
        _req(all(c in r for r in rows), "ledger has no column %s" % c)
    rows = [{k: ("" if v is None else str(v)) for k, v in r.items()} for r in rows]
    _req(len({r["id"] for r in rows}) == len(rows) and len(rows) >= 100, "ledger ids not unique / implausible row count %d" % len(rows))
    return rows


def build(v3, out, withheld, ledger):
    """Spec interface: write out/ledger/claims_ledger_public.tsv; return one record."""
    rows = _rows_of(ledger)
    pub, stats = make_public(v3, out, withheld, rows)
    dst = Path(out) / OUT_REL
    write_public(pub, dst)
    n, nm = check_public(dst, rows, pub)
    ev = {k: sum(1 for p in pub if p["evidence_status"] == k) for k in EVIDENCE_STATUS}
    mv = stats["MOVED"]
    note = ("public extract of the claims ledger (%d rows, %d masked: TPMI %d, raw TPMI %d, ChEMBL %d, withheld source %d, withheld cell %d; %d more rows with ChEMBL stage clauses masked element by element; %d row(s) with ChEMBL stage and agent fields masked element by element; %d row(s) with a withheld-value leaf masked element by element; TPMI switch '%s'; %d cited line(s) of %d moved shipped file(s) translated to the shipped line in %d row(s); %d cited project path(s) whose bytes are a shipped copy's original named as that copy in %d row(s)); evidence_status: %s"
            % (n, nm, stats["TPMI"], stats["TPMI_RAW"], stats["CHEMBL"], stats["SOURCE_WITHHELD"], stats["LEAF_ROW"], stats["CHEMBL_CLAUSES"], stats["CHEMBL_FIELDS"], stats["LEAF"], tpmi_switch(v3),
               len(mv), len({x[2] for x in mv}), len({x[0] for x in mv}), len(stats["ALIASES"]), len(stats["ALIAS_ROWS"]), ", ".join("%s %d" % (k, v) for k, v in ev.items())))
    return [dict(release_path=OUT_REL, ship_status="ship", source_paths=[LEDGER_REL], producer="rel_ledger.py", licence_class=_licence_class(v3),
                 rows=n, columns=len(PUBLIC_COLS), note=note)]


# ---------------------------------------------------------------------------------------------------------------- self-test
def selftest(v3):
    """Each mutation must trip the check it names."""
    import pandas as pd
    v3 = Path(v3)
    led = pd.read_csv(v3 / LEDGER_REL, dtype=str, keep_default_na=False)
    rows = _rows_of(led)
    tmp = Path(tempfile.mkdtemp(prefix="rel_ledger_selftest_"))
    bad = []

    def rep(name, ok, detail=""):
        print("  %-66s %s %s" % (name, "ok" if ok else "MISS", detail))
        if not ok:
            bad.append(name)

    here = Path(__file__).resolve().parent
    out, wh = tmp / "out", here / "withheld"          # the real withheld/ copies carry the raw TPMI row the content test reads; a scratch copy of out/ is what they are compared with
    if (here / "out").is_dir():
        shutil.copytree(here / "out", out)
    rec = build(v3, out, wh, led)
    rep("build writes the extract", (out / OUT_REL).is_file(), rec[0]["note"][:90])
    pub, stats_ = make_public(v3, out, wh, rows)
    mode = tpmi_switch(v3)
    byid = {p["id"]: p for p in pub}
    rtoks = tpmi_raw_values(wh, out)
    rep("raw TPMI tokens are found by content (beta, SE, frequency of the TPMI row)", len(rtoks) >= 3, "%d keys" % len(rtoks))
    if mode == "ship":
        derived = ["L045", "L217", "L223", "L261", "L375", "L905", "L960"]
        rep("S2-D34(1): the derived per-pair and count rows ship unmasked", all(not byid[i]["_masked"] for i in derived), "rows %s" % derived)
        base = next(r for r in rows if r["id"] == "L045")
        raw_tok = sorted(rtoks, key=len)[-1]
        planted = dict(base, display=base["display"] + " (beta " + raw_tok + ")")
        rep("M5 a row that prints a raw TPMI value is masked (TPMI_RAW)", (mask_reason(planted, {}, frozenset(), "ship", rtoks) or ("", ""))[0] == "TPMI_RAW")
        rep("M6 the same row with the switch 'withheld' is masked as TPMI", (mask_reason(base, {}, frozenset(), "withheld") or ("", ""))[0] == "TPMI")
        rep("no ledger row holds a raw per-variant TPMI value", not any(p["value"].startswith('{"masked":true,"reason":"TPMI_RAW"') for p in pub))
    else:
        tp = [p for p in pub if p["_masked"] and "TPMI" in p["value"]]
        rep("a TPMI-derived row is masked with a reason", len(tp) > 0 and all("TPMI" in p["display"] for p in tp), "%d rows" % len(tp))
    rep("no masked value is blank or zero", all(p["value"] not in ("", "0") for p in pub if p["_masked"]))

    def trips(name, fn, token):
        try:
            fn()
            rep(name, False, "no check fired")
        except LedgerError as e:
            rep(name, token in str(e), str(e)[:70])

    p2 = [dict(p) for p in pub]
    i = next(k for k, p in enumerate(p2) if not p["_masked"])
    p2[i]["value"] = "999"
    write_public(p2, tmp / "m1.tsv")
    trips("M1 an altered unmasked value", lambda: check_public(tmp / "m1.tsv", rows, p2), "differs from the private ledger")
    p3 = [dict(p) for p in pub]
    j = next(k for k, p in enumerate(p3) if p["_masked"])
    p3[j]["value"] = rows[j]["value"]
    write_public(p3, tmp / "m2.tsv")
    trips("M2 an unmasked value in a row that must be masked", lambda: check_public(tmp / "m2.tsv", rows, p3), "")
    p4 = [dict(p) for p in pub][::-1]
    write_public(p4, tmp / "m3.tsv")
    trips("M3 reordered ids", lambda: check_public(tmp / "m3.tsv", rows, p4), "ids differ")
    p5 = [dict(p) for p in pub]
    p5[i]["source"] = "C" + ":/Us" + "ers/example/x.tsv"
    write_public(p5, tmp / "m4.tsv")
    trips("M4 an absolute local path in a row", lambda: check_public(tmp / "m4.tsv", rows, p5), "absolute local path")
    # RC2 (S2-D35(1)): the ChEMBL stage-clause rule is general and asserted
    for lid in ("L370", "L371", "L374", "L375"):
        rep("P1 %s: ChEMBL stage clauses masked element by element, row kept" % lid, byid[lid]["_partial"] and not byid[lid]["_masked"] and MASK_TOKEN in byid[lid]["value"]
            and not STAGE_RX.search(byid[lid]["value"]), byid[lid]["display"][:60])
    rep("P1 L374 keeps the Open Targets-native 'tractable' part", "tractable, no ARG1 mechanism; " + MASK_TOKEN in byid["L374"]["value"] and "pegzilarginase" not in byid["L374"]["display"])
    gen = partial_mask('["a", "approved: SOMEDRUG inhibits X; agrees", "tractable, no clinical candidate", "x (PHASE 2) y"]', "a; approved: SOMEDRUG inhibits X; agrees; tractable, no clinical candidate; x (PHASE 2) y")
    rep("P2 the rule is general (a new drug clause is masked, a tractability element is not)", gen is not None and "SOMEDRUG" not in gen[0] and "tractable, no clinical candidate" in gen[0] and "PHASE" not in gen[0])
    p6 = [dict(p) for p in pub]
    k6 = next(k for k, p in enumerate(p6) if p["id"] == "L374")
    p6[k6]["value"] = rows[k6]["value"]
    p6[k6]["display"] = rows[k6]["display"]
    p6[k6]["_partial"] = False
    write_public(p6, tmp / "m6.tsv")
    trips("P3 a stage clause left unmasked in a list row", lambda: check_public(tmp / "m6.tsv", rows, p6), "ChEMBL development-stage vocabulary")
    p7 = [dict(p) for p in pub]
    k7 = next(k for k, p in enumerate(p7) if p["id"] == "L375")
    p7[k7]["value"] = p7[k7]["value"].replace(MASK_TOKEN, "in clinical development: FGF401", 1)
    p7[k7]["display"] = "; ".join(json.loads(p7[k7]["value"]))
    write_public(p7, tmp / "m7.tsv")
    trips("P4 a partially masked row whose masked clause is put back as plain stage text", lambda: check_public(tmp / "m7.tsv", rows, p7), "not a ChEMBL stage clause replaced")
    # R1 (2026-12-03): the structured form of the rule
    v647 = byid["L647"]["value"]
    rep("P5 L647: stage and agent strings masked element by element; the counts and pair names kept", byid["L647"]["_struct"] and not byid["L647"]["_masked"]
        and v647.count(MASK_TOKEN) == 6 and '"shortlisted": 13' in v647 and '"DPEP1-AF"' in v647 and '"context": ["IL6R-CAD"' in v647
        and not re.search(r"CILASTATIN|ENIBARCIMAB|VARLILUMAB|in clinical development|\"approved\"", v647), v647[:70])
    sm = struct_mask('{"n": 2, "rows": [["A-B", "PHASE 2", "SOMEDRUG"], ["C-D", "tractable"]], "x": 0.10}', "2 rows")
    rep("P6 the structured rule is general (a new stage list is masked; a tractability list and the number text are not)",
        sm is not None and "SOMEDRUG" not in sm[0] and '["C-D", "tractable"]' in sm[0] and '"x": 0.10' in sm[0], (sm or ("",))[0][:70])
    k8 = next(k for k, p in enumerate(pub) if p["id"] == "L647")
    p8 = [dict(p) for p in pub]
    p8[k8]["value"], p8[k8]["_struct"] = rows[k8]["value"], False
    write_public(p8, tmp / "m8.tsv")
    trips("P7 the L647 stage and agent strings put back unmasked", lambda: check_public(tmp / "m8.tsv", rows, p8), "string of its own")
    p9 = [dict(p) for p in pub]
    v9 = p9[k8]["value"]
    assert v9.count(MASK_TOKEN) == 6, "selftest: the P8 mutation target is not the masked L647"
    i2 = v9.index(MASK_TOKEN, v9.index(MASK_TOKEN) + 1)
    p9[k8]["value"] = v9[:i2] + "CILASTATIN" + v9[i2 + len(MASK_TOKEN):]
    write_public(p9, tmp / "m9.tsv")
    trips("P8 an agent left readable after its masked stage", lambda: check_public(tmp / "m9.tsv", rows, p9), "the elements after it replaced by the mask token")
    d = tmp / "md5out"
    (d / "w").mkdir(parents=True)
    (d / "w" / "r.tsv").write_bytes(b"shipped\n")
    s_, b_ = shipped_md5_source("w/r.tsv; line 3; column value; md5 " + "0" * 32 + " + other/x.tsv; line 1; md5 " + "1" * 32, d)
    rep("Q1 the cited md5 becomes the shipped file's; a non-shipped path keeps its md5; the cited ones are kept", _file_md5(d / "w" / "r.tsv") in s_ and "1" * 32 in s_ and "0" * 32 not in s_ and b_ == ["0" * 32, "1" * 32])
    rows_pub = _read_tsv(out / OUT_REL)
    chk_ = [r for r in rows_pub if r["source_md5_before_release_transform"]]
    rep("Q2 the new column holds the pre-transform md5 of every row that cites one", len(chk_) > 100 and all(re.fullmatch(r"(?:[0-9a-f]{32}|[0-9a-f]{8})(?:;(?:[0-9a-f]{32}|[0-9a-f]{8}))*", r["source_md5_before_release_transform"]) for r in chk_), "%d rows" % len(chk_))
    # R5d (c): one rule -- every row that cites an md5 has the column, and the column has one entry per distinct md5 the row cites
    nb_ = [(r["id"], len(MD5TOK_RX.findall(r["source"])), r["source_md5_before_release_transform"]) for r in rows_pub]
    bad_ = [x[0] for x in nb_ if (x[1] > 0) != bool(x[2]) or len([e for e in x[2].split(";") if e]) > x[1]]
    rep("Q2b R5d: a row has the column exactly when it cites an md5, with no more entries than it cites md5s", not bad_ and sum(1 for x in nb_ if x[1]) > 300, "%d rows cite an md5; off %s" % (sum(1 for x in nb_ if x[1]), bad_[:4]))
    # R5c (USER 2026-12-05): the '<path> (md5 X)' form names the shipped md5 too; the original's FULL md5 is recorded; a third version is refused
    dp = tmp / "md5paren"
    (dp / "w").mkdir(parents=True)
    (dp / "w" / "r.tsv").write_bytes(b"shipped\n")
    org_ = tmp / "md5orig.tsv"
    org_.write_bytes(b"original\n")
    om_, sm_ = _file_md5(org_), _file_md5(dp / "w" / "r.tsv")
    s3, b3 = shipped_md5_source("w/r.tsv (md5 %s) + other/x.tsv (md5 %s)" % (om_, "2" * 32), dp, {"w/r.tsv": org_})
    rep("Q3 a 32-hex '(md5 X)' citation of the original names the shipped md5; the original is recorded; a non-out path is untouched (R5d: and listed as cited)",
        s3 == "w/r.tsv (md5 %s) + other/x.tsv (md5 %s)" % (sm_, "2" * 32) and b3 == [om_, "2" * 32], s3[:80])
    s4, b4 = shipped_md5_source("w/r.tsv (md5 %s)" % om_[:8], dp, {"w/r.tsv": org_})
    rep("Q4 an 8-hex citation keeps its length and records the FULL original md5", s4 == "w/r.tsv (md5 %s)" % sm_[:8] and b4 == [om_], s4)
    s5, b5 = shipped_md5_source("w/r.tsv (md5 %s)" % sm_, dp, {"w/r.tsv": org_})
    rep("Q5 a citation that already names the shipped md5 is untouched; R5d: the column gives the file's md5 before the release", s5 == "w/r.tsv (md5 %s)" % sm_ and b5 == [om_], s5)
    trips("Q6 a cited md5 that is neither the shipped file's nor its original's", lambda: shipped_md5_source("w/r.tsv (md5 %s)" % ("3" * 32), dp, {"w/r.tsv": org_}), "neither the shipped file's nor its original's")
    trips("Q6b a stale citation of a shipped file with no single original", lambda: shipped_md5_source("w/r.tsv (md5 %s)" % om_, dp), "neither the shipped file's nor its original's")
    par_ = [(r["id"], m.group("path"), m.group("md5")) for r in rows_pub for m in MD5P_RX.finditer(r["source"]) if (out / m.group("path")).is_file()]
    stale_ = [x for x in par_ if not _file_md5(out / x[1]).startswith(x[2])]
    rep("Q7 every '(md5 X)' citation of a shipped file in the real ledger names the shipped md5", len(par_) >= 20 and not stale_, "%d citations, %d stale %s" % (len(par_), len(stale_), stale_[:2]))
    # R5c residual pass: forms the two patterns do not parse; attribution to the nearest file name, rewritten only when the token is the original's md5
    s8, b8 = shipped_md5_source("w/r.tsv; line 3; quantity id S.x; md5 %s" % om_, dp, {"w/r.tsv": org_})
    rep("Q8 '<file>; line N; quantity id Q; md5 X' of the original names the shipped md5; the original is listed once", s8 == "w/r.tsv; line 3; quantity id S.x; md5 %s" % sm_ and b8 == [om_], s8[-40:])
    s9, b9 = shipped_md5_source("a.tsv (md5 %s), written by r.tsv (md5 %s)" % ("4" * 32, om_[:8]), dp, {"w/r.tsv": org_})
    rep("Q9 a bare file name unique in out/ resolves; its 8-hex original becomes the shipped prefix; the full original is listed (R5d: after the unresolved a.tsv's md5, as cited)",
        s9 == "a.tsv (md5 %s), written by r.tsv (md5 %s)" % ("4" * 32, sm_[:8]) and b9 == ["4" * 32, om_], s9[-30:])
    s10, b10 = shipped_md5_source("w/r.tsv; lines 1-2 (md5 %s) and w/r.tsv lines 3-4 (md5 %s)" % (om_, "3" * 32), dp, {"w/r.tsv": org_})
    rep("Q10 '<file>; lines N-M (md5 X)': the original is rewritten; a token of another version is left as cited (R5d: and listed as cited)",
        s10 == "w/r.tsv; lines 1-2 (md5 %s) and w/r.tsv lines 3-4 (md5 %s)" % (sm_, "3" * 32) and b10 == [om_, "3" * 32], s10[-50:])
    dq = tmp / "md5amb"
    for sub_ in ("w", "v"):
        (dq / sub_).mkdir(parents=True)
        (dq / sub_ / "r.tsv").write_bytes(b"shipped\n")
    s11, b11 = shipped_md5_source("written by r.tsv (md5 %s)" % om_[:8], dq, {"w/r.tsv": org_})
    rep("Q11 a bare file name with two files of that basename in out/ is left as cited (R5d: and listed as cited)", s11 == "written by r.tsv (md5 %s)" % om_[:8] and b11 == [om_[:8]], s11)
    # R5d (a): the bare 'md5 X' form, inside an open parenthesis; (c): one rule, citation order, once each; a new md5 form fails closed
    s13, b13 = shipped_md5_source("a.tsv (md5 %s; r.tsv md5 %s) and more" % ("4" * 32, om_[:8]), dp, {"w/r.tsv": org_})
    rep("Q13 R5d (a): the bare '<file> md5 X' of the original names the shipped prefix; the full original is listed",
        s13 == "a.tsv (md5 %s; r.tsv md5 %s) and more" % ("4" * 32, sm_[:8]) and b13 == ["4" * 32, om_], s13)
    s14, b14 = shipped_md5_source("other/x.tsv; md5 %s + w/r.tsv (md5 %s) + w/r.tsv; md5 %s + z.tsv (md5 abcdef12)" % ("1" * 32, sm_[:8], om_), dp, {"w/r.tsv": org_})
    rep("Q14 R5d (c): every cited md5 in citation order, once each: as cited / the file's md5 before the release / an unresolved prefix as cited",
        b14 == ["1" * 32, om_, "abcdef12"] and s14.count(sm_[:8]) == 2, str(b14))
    trips("Q15 R5d: an md5-shaped token that no 'md5 X' form carries is refused", lambda: shipped_md5_source("w/r.tsv; checksum %s" % om_, dp, {"w/r.tsv": org_}), "md5-shaped token")
    # R5d (b): cited lines of a moved shipped file become the shipped line; the forms of the data; fails closed
    dl = tmp / "lines"
    (dl / "w").mkdir(parents=True)
    (dl / "v").mkdir(parents=True)
    ol_ = tmp / "orig_15_s.R"
    ol_.write_text("L1\nL2\nL3\nL4\nL5\nL6\n", encoding="utf-8")
    (dl / "w" / "15_s.R").write_text("L1\nP1\nP2\nP3\nL2\nL3\nL4\nL5\nL6\n", encoding="utf-8")
    (dl / "v" / "26_t.R").write_text("x\n", encoding="utf-8")
    ol2_ = {"w/15_s.R": ol_}
    bl_ = _out_bases(dl)
    xl_ = _file_md5(dl / "w" / "15_s.R")
    src16 = "w/15_s.R; lines 2-4 (md5 %s); w/15_s.R; line 2 (and 3); md5 %s; the calls are 15 l.5, l.6 and w/15_s.R lines 3 and 4; then 15 l.2 and 15 l.3" % (xl_[:8], xl_)
    s16, d16 = translate_lines(src16, dl, ol2_, bl_, _row_files((src16,), dl, bl_), {})
    rep("Q16 R5d (b): 'lines N-M', 'line N (and M)', '15 l.N, l.M', 'lines N and M' become the shipped lines; a number that names a file ends a chain",
        s16 == "w/15_s.R; lines 5-7 (md5 %s); w/15_s.R; line 5 (and 6); md5 %s; the calls are 15 l.8, l.9 and w/15_s.R lines 6 and 7; then 15 l.5 and 15 l.6" % (xl_[:8], xl_)
        and len(d16) == 10, s16[-60:])
    trips("Q18b R5d: a number that would name an unknown file ('and 99 l.4') ends the chain and is refused", lambda: translate_lines("w/15_s.R; line 2 and 99 l.4", dl, ol2_, bl_, {"w/15_s.R"}, {}), "the chain does not read")
    trips("Q17 R5d: a cited line with no counterpart in the shipped file", lambda: translate_lines("w/15_s.R; line 99", dl, ol2_, bl_, {"w/15_s.R"}, {}), "has no counterpart")
    trips("Q18 R5d: a line citation of a moved file that the chain does not read", lambda: translate_lines("w/15_s.R (the block), lines 2 (x), 4", dl, ol2_, bl_, {"w/15_s.R"}, {}), "the chain does not read")
    s19, d19 = translate_lines("w/15_s.R; lines 2-4 (md5 %s)" % ("5" * 32), dl, ol2_, bl_, {"w/15_s.R"}, {})
    rep("Q19 R5d: a citation whose md5 is another version keeps its lines", s19 == "w/15_s.R; lines 2-4 (md5 %s)" % ("5" * 32) and d19 == [], s19)
    trips("Q20 R5d: a numeric prefix that names two files of the row", lambda: translate_lines("w/15_s.R and 15 l.2", dl, ol2_, bl_, {"w/15_s.R", "v/15_u.R"}, {}), "names 2 files")
    s21, d21 = translate_lines("v/26_t.R; line 1; w/15_s.R; md5 %s" % xl_, dl, ol2_, bl_, {"w/15_s.R", "v/26_t.R"}, {})
    rep("Q21 R5d: a file with no original (or no moved line) keeps its lines", s21 == "v/26_t.R; line 1; w/15_s.R; md5 %s" % xl_ and d21 == [], s21)
    # R5e (f): identity by content for copies; a labelled chain later in the segment
    va_ = tmp / "v3a"
    for rel_, b_ in (("orig/01_s.R", b"a\nb\n"), ("dep/renal/01_s.R", b"a\nb\n"), ("dep2/renal/01_s.R", b"a\nb\n"), ("old/renal_x/01_s.R", b"zzz\n"),
                     ("_pre_bk/renal_y/01_s.R", b"a\nb\n")):
        (va_ / rel_).parent.mkdir(parents=True, exist_ok=True)
        (va_ / rel_).write_bytes(b_)
    oa_ = tmp / "outa"
    (oa_ / "code" / "orig").mkdir(parents=True)
    (oa_ / "code" / "orig" / "01_s.R").write_bytes(b"P\na\nb\n")
    al_, ev_ = _content_aliases(va_, oa_, {"code/orig/01_s.R": va_ / "orig" / "01_s.R"}, _out_bases(oa_),
                                ["renal/01_s.R l.2", "renal_x/01_s.R", "renal_y/01_s.R", "nowhere/01_s.R"])
    rep("Q23 R5e (f): a cited path whose bytes are the copy's original names the copy; another version, a file only in a _pre_ backup and a missing file are left as cited",
        al_ == {"renal/01_s.R": "code/orig/01_s.R"} and len(ev_) == 1 and len(ev_[0][3]) == 2, str(al_))
    s24 = _apply_aliases("x renal/01_s.R (lv: l.2 y >= 0.05, K l.1); deep/renal/01_s.R", al_)
    rep("Q24 R5e (f): the cited name becomes the archive path, bounded (a longer path that ends with it is not touched)",
        s24 == "x code/orig/01_s.R (lv: l.2 y >= 0.05, K l.1); deep/renal/01_s.R", s24)
    s25, d25 = translate_lines("w/15_s.R (level: l.2 x >= 0.05, K l.3); end", dl, ol2_, bl_, {"w/15_s.R"}, {})
    rep("Q25 R5e (f): labelled chains later in the segment are read ('(level: l.N ..., K l.M)')", s25 == "w/15_s.R (level: l.5 x >= 0.05, K l.6); end" and len(d25) == 2, s25)
    mv_ = stats_["MOVED"]
    txt_ = {}

    def _lines(p):
        if p not in txt_:
            txt_[p] = ((Path(v3) / next(s for s, q in _shipped_maps(v3).items() if q == p)).read_text(encoding="utf-8").splitlines(), (out / p).read_text(encoding="utf-8").splitlines())
        return txt_[p]
    same_ = [(i_, p_, v_, w_) for i_, c_, p_, v_, w_ in mv_ if _lines(p_)[0][v_ - 1] == _lines(p_)[1][w_ - 1]]
    nch_ = sum(1 for *_, v_, w_ in mv_ if w_ != v_)      # a line above the inserted block (line 1) keeps its number
    rep("Q22 R5d: the real ledger: every translated line holds, in the shipped file, the text of the cited original line", len(mv_) >= 12 and len(same_) == len(mv_) and nch_ >= 12,
        "%d translated (%d renumbered), %d same text, rows %s" % (len(mv_), nch_, len(same_), sorted({x[0] for x in mv_})))
    al2_ = stats_["ALIASES"]
    sm3_ = _shipped_maps(v3)
    okal_ = all(_file_md5(Path(v3) / c_) == om_a for n_, p_, om_a, cs_ in al2_ for c_ in cs_) and all(
        _file_md5(Path(v3) / next(s_ for s_, q_ in sm3_.items() if q_ == p_)) == om_a for n_, p_, om_a, cs_ in al2_)
    still_ = [r["id"] for r in pub for n_, *_x in al2_ if re.search(r"(?<![A-Za-z0-9_./-])" + re.escape(n_) + r"(?![A-Za-z0-9_/-])", r["source"] + " " + r["claim"])]
    rep("Q26 R5e (f): the real ledger: every aliased name's files have the shipped copy's original bytes, and no public cell still cites an aliased name",
        len(al2_) >= 1 and okal_ and not still_, "%d alias(es) %s; rows %s; still %s" % (len(al2_), [(n_, p_) for n_, p_, *_x in al2_], stats_["ALIAS_ROWS"], still_))
    sm2_ = _shipped_maps(v3)
    rl2_ = list(sm2_.values())
    tr_ = {}      # original md5 -> archive path, for files shipped from ONE original whose shipped bytes differ from it
    for s_, p_ in sm2_.items():
        o_ = Path(v3) / s_
        if rl2_.count(p_) == 1 and (out / p_).is_file() and o_.is_file():
            om2_ = _file_md5(o_)
            if om2_ != _file_md5(out / p_):
                tr_[om2_] = p_
    left_ = []
    for r in rows_pub:      # md5-first, not the residual pass's attribution: the token's own segment (since the previous token) must not name the file
        s_, prev_ = r["source"], 0
        for m in MD5TOK_RX.finditer(s_):      # R5d: every 'md5 X' form (R5c's token pattern missed the bare 'md5 X')
            x_ = m.group("x")
            seg_ = s_[prev_:m.start()]
            prev_ = m.end()
            for om2_, p_ in tr_.items():
                if om2_.startswith(x_) and (p_ in seg_ or re.search(r"(?<![\w./\-])%s\b" % re.escape(Path(p_).name), seg_)):
                    left_.append((r["id"], p_, x_[:8]))
    rep("Q12 no real ledger token is the original md5 of a rewritten shipped file whose release path or bare name precedes it", len(tr_) > 50 and not left_,
        "%d rewritten shipped files; left %s" % (len(tr_), left_[:3]))
    # R5b (USER 2026-12-05, decision 1): a one-number row named by a ledgerleaf rule is masked whole, and only by a cell the shipped copy withholds
    byrow = {x["id"]: x for x in rows}
    lr = [x for x in leaf_rules(v3) if x["target"] in byrow and not byrow[x["target"]]["value"].strip().startswith("[")]
    rep("L1 every one-number ledgerleaf row is masked whole with its rule's code", len(lr) >= 2 and all(
        byid[x["target"]]["_masked"] and json.loads(byid[x["target"]]["value"]) == {"masked": True, "reason": x["handling"].split(":")[3]} for x in lr), str([x["target"] for x in lr]))
    if lr:
        base_ = byrow[lr[0]["target"]]
        f_, col_ = lr[0]["handling"].split(":")[1:3]
        d_ = "\t" if f_.endswith(".tsv") else ","
        W_ = list(csv.reader(open(wh / f_, encoding="utf-8", newline=""), delimiter=d_))
        O_ = list(csv.reader(open(out / f_, encoding="utf-8", newline=""), delimiter=d_))
        j_ = W_[0].index(col_)
        kept_ = next(w_[j_] for w_, o_ in zip(W_[1:], O_[1:]) if w_[j_] == o_[j_] and re.fullmatch(r"-?\d+(\.\d+)?([eE][-+]?\d+)?", w_[j_]))
        trips("L2 a one-number ledgerleaf row whose value is no withheld cell", lambda: leaf_scalar(dict(base_, value="0.123456789"), lr, wh, out), "the leaf rule is stale")
        trips("L3 a value the shipped copy keeps (%s) is not a withheld cell" % kept_, lambda: leaf_scalar(dict(base_, value=kept_), lr, wh, out), "the leaf rule is stale")
        trips("L4 a display the rule's pattern does not match whole", lambda: leaf_scalar(dict(base_, display=""), lr, wh, out), "does not match the whole display")
    print("rel_ledger selftest: %s" % ("PASS" if not bad else "FAIL: %s" % bad))
    return not bad


if __name__ == "__main__":
    import sys
    v3_ = sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[2])
    sys.exit(0 if selftest(v3_) else 1)
