#!/usr/bin/env python3
"""Homozygous deletions decided by the reads, one rule for every gene and tumor.

A genome graph can be wrong in both directions: it puts one copy at CN 0 where the normalized coverage is too low, and it
keeps CN 1 over an empty stretch when two loose ends cost more than the misfit. And an events file can be older than the
graph shown next to it. So a deletion is shown in a cell only when the raw reads say so:

  copies <  EMPTY (0.25)               deleted
  copies >= PRESENT (0.5)              not deleted, whatever the graph says
A deletion the graph has is checked on the emptiest full 50-kb piece of the gene, or on the gene itself when it is shorter
(min_copies), so a deletion of part of a gene stays; the piece may run past the end of the gene when at least 10 readable kb of the gene
lie in it and are empty too (edge_copies). A deletion that the graph does not have is added on the whole gene (copies), or on a 50-kb
piece of it that lies in an empty stretch of at least 100 kb (stretch_copies).
The optional column "call" holds a decision made for the cell with more than the depth of the gene (ends of the empty interval, reads that join them, the same ends in other cells):
"yes" is written whatever the depth of the gene says, "no" is never written (no call). The optional column "part" names what is lost when it is not the whole gene, e.g.
"partial, exons 1-29 of 58"; it is shown in the Variant text of the row, with the number of cells. The optional column "support" says what
supports the deletion besides the depth of the cell, and is shown there too: "ends joined by reads", "same ends in n cells, no reads join them", "reads link the ends, not as a simple deletion", or "one cell" when there
is nothing else (shown as "one cell, unconfirmed", counted in unconfirmed_cells). A cell that is not in the table is shown as "not measured". The optional column "headline" is 1 when the support is enough for a headline or a driver
sentence: headline_cells in the row; headline_row() gives the row that such a sentence may use.
A copy-number row without a class at graph copy number 0 is a deletion call of the graph like any other: its deleted cells join the HOMDEL row of the gene; cells with one copy
(PRESENT to ONE copies) stay as a LOSS row (class_by "read depth"), the others leave it.
  in between, or < MIN_KB readable     no call: never shown as deleted, never counted as "not deleted"
  cell or gene not in the table        not measured: the graph call is left as it is and counted (depth_not_measured_cells)

Every deletion of a cell is decided by that cell's own reads, wherever it is written: a report's patient file and the files of its
cells can come from different graph versions, so a deletion named only in the cell's own file is tested in the same way, and if the
reads confirm it, it is written to both. A report without a patient file gets the same rule on the files of its cells.

Deletions the graph does not have are added when at least RECURRENT (5) tumor cells have the long empty stretch, or, on the whole gene
alone, when at least RECURRENT cells and RECURRENT_SHARE (10%) of the tumor cells of the patient are empty: up to 1.5% of one-copy genes are empty by amplification dropout, and with the 5-cell limit alone that adds
false deletions in large tumors. 10% is also the limit gOS uses for a strong deletion. The table comes from sc_gene_depth() (R/single-cell-homdel-depth.R).

Input:  --depth   tsv: pair, gene, copies, min_copies, usable_kb[, stretch_copies, edge_copies, call, part, support, headline]  (pair = the cell id used in the report)
        --data    gOS data dir; --patients report ids (any report, not only the plain patient names)
        --tumor   optional: one cell id per line, the tumor cells to count. Versions of one patient differ in which extra cells they
                  carry; with this list they all give the same count. A report with none of its cells in the list counts its
                  non-normal cells and keeps the total its rows already have.
Output: <out>/<report>/filtered.events.json                 HOMDEL rows corrected (cell_ids, n_cells, cells, cell_fraction)
        <out>/<report>/filtered.events.homdel_removed.json  rows that lost every carrier, with the reason
        <out>/_cohort/tsg_loss.json                         code 4 set / cleared by the same rule
        <out>/homdel_by_depth.tsv                           per report and gene: before, refuted, no call, not measured, added, own_file, after
Never writes into --data: --out must be another folder (staging); promotion is a separate, backed-up copy.

usage: gos_sc_homdel_depth.py --data DIR --depth depth.tsv --out STAGING [--patients R ...]
"""
import argparse
import csv
import json
import os
import re

EMPTY, PRESENT, MIN_KB, RECURRENT, RECURRENT_SHARE = 0.25, 0.5, 20, 5, 0.10
ONE = 1.5  # copies up to which a cell that is not deleted has one copy
HOMDEL, UNKNOWN, LOH = 4, -1, 2  # tsg_loss.json codes


def verdict(copies, usable_kb):
    """True = deleted, False = not deleted, None = no call (no data, or in between)."""
    if copies is None or copies != copies or usable_kb < MIN_KB:
        return None
    return True if copies < EMPTY else False if copies >= PRESENT else None


def is_empty(copies):
    return copies is not None and copies == copies and copies < EMPTY


def called(d):
    """"yes" / "no" of the column call, or None"""
    return d[5] if d is not None and len(d) > 5 else None


PART_FIELDS = ("deleted_part", "partial_cells", "unconfirmed_cells", "headline_cells", "headline_cell_ids", "headline_part", "headline_partial_cells")


def group_text(part, support, n, only):
    """One group of n cells with the same lost part and support; only: the row has no other group"""
    alone = support == "one cell"
    words = [("one cell, unconfirmed" if n == 1 else f"{n} cells, each unconfirmed") if alone and only else ("unconfirmed" if n == 1 else "each unconfirmed") if alone else support or None, part or (None if only else "whole gene")]  # support first: the table of gOS cuts long texts
    return ("" if only else f"{n} cell{'s' if n > 1 else ''}: ") + ", ".join(w for w in words if w)


def lost_part(parts):
    """(text, number of cells with a partial deletion) for the lost parts of some cells (None = whole gene)"""
    n = {}
    for t in parts:
        n[t] = n.get(t, 0) + 1
    k = sum(v for t, v in n.items() if t)
    if not k:
        return None, 0
    return next(iter(n)) if len(n) == 1 else "; ".join(f"{c} cell{'s' if c > 1 else ''}: {t or 'whole gene'}" for t, c in sorted(n.items(), key=lambda x: (-x[1], x[0] or ""))), k


def with_part(e, d, ids):
    """The event row e with, in its Variant text, the lost part of the gene when it is not the whole gene in every one of the cells ids, and what supports the
    deletion. d: depth of the gene, cell -> tuple; a table without the column support adds no support fields"""
    e = {k: v for k, v in e.items() if k not in PART_FIELDS}
    col = lambda c, i: (d.get(c) or ())[i:i + 1]
    part = {c: (col(c, 6) or (None,))[0] or None for c in ids}
    known = any(len(v) > 7 and v[7] is not None for v in d.values())
    support = {c: "not measured" if known and c not in d else (col(c, 7) or (None,))[0] or None for c in ids}
    groups = {}
    for c in ids:
        groups[(part[c], support[c])] = groups.get((part[c], support[c]), 0) + 1
    if any(p or s for p, s in groups):
        order = sorted(groups.items(), key=lambda x: (-x[1], x[0][0] or "", x[0][1] or ""))
        e["Variant"] = "HOMDEL (" + "; ".join(group_text(p, s, n, len(groups) == 1) for (p, s), n in order) + ")"
    text, k = lost_part(part.values())
    if k:
        e.update(deleted_part=text, partial_cells=k)
    alone = sum(s == "one cell" or str(s).endswith("one cell, unconfirmed") for s in support.values())
    if alone:
        e["unconfirmed_cells"] = alone
    if known:
        good = [c for c in ids if (col(c, 8) or (False,))[0]]
        e["headline_cells"] = len(good)
        if 0 < len(good) < len(ids):
            text, k = lost_part(part[c] for c in good)
            e.update(headline_cell_ids=",".join(good), headline_part=text, headline_partial_cells=k)
    return e


def headline_row(e):
    """The row as a headline or a driver sentence may use it: only the cells with enough support; None when there is none. Other rows are returned as they are"""
    if not is_homdel(e) or "headline_cells" not in e:
        return e
    if not e["headline_cells"]:
        return None
    if not e.get("headline_cell_ids"):
        return e
    n, total = e["headline_cells"], str(e.get("cells") or "").rpartition("/")[2]
    r = {k: v for k, v in e.items() if k not in PART_FIELDS}
    r.update(cell_ids=e["headline_cell_ids"], n_cells=n, n_normal_cells=0, Variant="HOMDEL")
    if total.isdigit() and int(total):
        r.update(cells=f"{n}/{total}", cell_fraction=round(n / int(total), 3))
    if e.get("headline_partial_cells"):
        r.update(deleted_part=e["headline_part"], partial_cells=e["headline_partial_cells"])
    return r


def headline_rows(events):
    return [r for r in map(headline_row, events or []) if r]


def graph_verdict(d):
    """verdict() on a deletion the graph has. d: (copies, min_copies, usable_kb[, stretch_copies, edge_copies, call, part]) of one cell and gene"""
    if called(d):
        return True if called(d) == "yes" else None
    return True if len(d) > 4 and is_empty(d[4]) else verdict(d[1], d[2])


def jload(*path):
    with open(os.path.join(*path)) as fh:
        return json.load(fh)


def jdump(x, *path, **kw):
    with open(os.path.join(*path), "w") as fh:
        json.dump(x, fh, **kw)


def read_depth(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            c, m, s, e = (None if r.get(k) in (None, "", "NA") else float(r[k]) for k in ("copies", "min_copies", "stretch_copies", "edge_copies"))
            out.setdefault(r["gene"], {})[r["pair"]] = (c, c if m is None else m, float(r["usable_kb"] or 0), s, e, r.get("call") or None, r.get("part") or None, r.get("support"), r.get("headline") in ("1", "1.0"))
    return out


def deleted_cells(gene_depth, carriers, tumor):
    """Carriers of a homozygous deletion of one gene. gene_depth: cell -> (copies, min_copies, usable_kb[, stretch_copies, edge_copies]); carriers: cells of the graph
    call; tumor: tumor cells of the report. Returns dict(kept, refuted, no_call, added, not_measured), sorted lists; kept includes not_measured."""
    done = {c for c in carriers if c in gene_depth}  # a cell or gene that is not in the table was not measured: left as it is
    v = {c: graph_verdict(gene_depth[c]) for c in done}
    measured = [c for c in tumor if c in gene_depth]
    empty = {c for c in measured if verdict(gene_depth[c][0], gene_depth[c][2]) and called(gene_depth[c]) != "no"}
    added = empty - set(carriers) if len(empty) >= max(RECURRENT, RECURRENT_SHARE * len(measured)) else set()
    long = {c for c in measured if len(gene_depth[c]) > 3 and is_empty(gene_depth[c][3])}  # part of the gene, in a long empty stretch
    if len(long) >= RECURRENT:
        added |= long - set(carriers)
    added |= {c for c in measured if called(gene_depth[c]) == "yes"} - set(carriers)
    unmeasured = set(carriers) - done
    return {"kept": sorted(unmeasured | {c for c in done if v[c]}), "refuted": sorted(c for c in done if v[c] is False),
            "no_call": sorted(c for c in done if v[c] is None), "added": sorted(added), "not_measured": sorted(unmeasured)}


def is_unclassed(e):
    """copy-number row without a class whose graph copy number is 0: gOS shows it as a homozygous deletion"""
    return str(e.get("type")).upper() == "SCNA" and not e.get("vartype") and bool(e.get("gene")) and str(e.get("segment_cn")) in ("0", "0.0")


def as_homdel(e):
    return dict(e, vartype="HOMDEL", Variant="HOMDEL") if is_unclassed(e) else e


def one_copy(e, d, cells):
    """LOSS row of the cells of an unclassed row that are not deleted but have one copy, or None. d: depth of the gene, cell -> tuple"""
    ids = [c for c in cells if c in d and graph_verdict(d[c]) is False and d[c][0] is not None and PRESENT <= d[c][0] < ONE]
    e = {k: v for k, v in e.items() if not k.startswith("cn0_") and k != "broad_cn0"}
    return (dict(e, vartype="LOSS", Variant="one-copy loss", segment_cn=1, estimated_altered_copies=1, effect=None, effect_description=None, therapeutics=None,
                 variant_summary=f"{e['gene']}: one copy left by read depth, not a homozygous deletion.", class_by="read depth"), ids) if ids else None


def is_homdel(e):
    return str(e.get("vartype")).upper() == "HOMDEL" and bool(e.get("gene"))


def own_deletions(gene_depth, cells, carriers=()):
    """Cells whose own file has the deletion while the patient file does not name them, and whose reads confirm it."""
    return sorted(c for c in set(cells) - set(carriers) if c in gene_depth and graph_verdict(gene_depth[c]))


def fix_events(events, depth, tumor, templates=None, keep_total=False, uncounted=(), own=None):
    """HOMDEL rows of one report by the rule above. Returns (events, removed rows, summary rows). keep_total: the total of a row stays as it is;
    uncounted: cells that are neither counted as tumor nor normal; own: gene -> cells whose own file has the deletion."""
    tumor, templates, own = set(tumor), templates or {}, own or {}
    out, removed, summary, seen, loss = [], [], [], set(), []
    named = {}
    for e in events:
        if is_unclassed(e):
            named.setdefault(e["gene"], []).append(e)
    rows = {e["gene"] for e in events if is_homdel(e)}
    split = lambda e: [c for c in str(e.get("cell_ids") or "").split(",") if c]
    merged = []
    for e in events:
        if not is_unclassed(e):
            merged.append(e)
        elif e is named[e["gene"]][0]:
            ids = sorted({c for x in named[e["gene"]] for c in split(x)})
            one = one_copy(e, depth.get(e["gene"], {}), ids)
            if one:
                loss.append(one)
            if e["gene"] not in rows:  # no HOMDEL row of this gene: this one becomes it
                merged.append(dict(e, vartype="HOMDEL", Variant="HOMDEL", cell_ids=",".join(ids)))
    events = [dict(e, cell_ids=",".join(split(e) + sorted({c for x in named[e["gene"]] for c in split(x)} - set(split(e))))) if is_homdel(e) and e["gene"] in named and e["gene"] in rows else e for e in merged]

    def decide(g, carriers):
        d = depth.get(g, {})
        mine = own_deletions(d, own.get(g, ()), carriers)
        r = deleted_cells(d, list(carriers) + mine, tumor)
        return dict(r, own_file=mine)

    def finish(e, r, before):
        ids = sorted(r["kept"] + r["added"])
        nt = [c for c in ids if c in tumor]
        summary.append({"gene": e["gene"], "before": before, **{k: sum(c in tumor for c in r[k]) for k in ("refuted", "no_call", "not_measured", "added", "own_file")}, "after": len(nt),
                        "normal_removed": sum(c not in tumor for c in r["refuted"] + r["no_call"])})
        old = re.search(r"/(\d+)$", str(e.get("cells") or ""))
        total = int(old[1]) if keep_total and before and old and int(old[1]) >= len(nt) else len(tumor)
        e = with_part(e, depth.get(e["gene"], {}), nt or ids)
        settled = sum(called(depth.get(e["gene"], {}).get(c)) == "yes" for c in ids)
        if r["added"] and not r["kept"] or 2 * settled > len(ids):  # not the size of this deletion: measured in cells that left the row, or the ends are known from the reads
            e = {k: v for k, v in e.items() if not k.startswith("cn0_") and k != "broad_cn0"}
        return dict(e, cell_ids=",".join(ids), n_cells=len(nt), n_normal_cells=len(set(ids) - tumor - set(uncounted)), cells=f"{len(nt)}/{total}",
                    cell_fraction=round(len(nt) / total, 3) if total else None, homdel_by="read depth",
                    depth_refuted_cells=len(r["refuted"]), depth_no_call_cells=len(r["no_call"]), depth_added_cells=len(r["added"]) + len(r["own_file"]),
                    depth_not_measured_cells=len(r["not_measured"]))

    for e in events:
        if not is_homdel(e):
            out.append(e)
            continue
        seen.add(e["gene"])
        car = [c for c in str(e.get("cell_ids") or "").split(",") if c]
        new = finish(e, decide(e["gene"], car), len([c for c in car if c in tumor]))
        (out if new["cell_ids"] else removed).append(new)
    for g, t in templates.items():  # deletions with no row at all in this file: recurrent, or in the file of a cell
        if g not in seen:
            r = decide(g, [])
            if r["added"] or r["kept"]:
                out.append(finish(dict(t, sample=(r["added"] or r["kept"])[0]), r, 0))
    for e, ids in loss:
        gone = {c for x in out if is_homdel(x) and x["gene"] == e["gene"] for c in split(x)}
        ids = [c for c in ids if c not in gone]
        nt = [c for c in ids if c in tumor]
        if ids:
            old = re.search(r"/(\d+)$", str(e.get("cells") or ""))
            total = int(old[1]) if keep_total and old and int(old[1]) >= len(nt) else len(tumor)
            out.append(dict(e, cell_ids=",".join(ids), n_cells=len(nt), n_normal_cells=len(set(ids) - tumor - set(uncounted)), cells=f"{len(nt)}/{total}", cell_fraction=round(len(nt) / total, 3) if total else None))
    return out, removed, summary


def fix_cell(events, cell, patient_events, depth, templates=None):
    """Rows of one cell's own filtered.events.json. Its HOMDEL rows are decided by its own reads (verdict on min_copies); a row that was not
    measured stays. Deletions of the corrected patient file that name the cell and have no row here are added."""
    def stays(e):
        d = depth.get(e["gene"], {}).get(cell)
        return d is None or bool(graph_verdict(d))

    loss = [one_copy(e, depth.get(e["gene"], {}), [cell]) for e in events if is_unclassed(e)]
    events = [as_homdel(e) for e in events]
    first = {}
    for i, e in enumerate(events):
        if is_homdel(e):
            first.setdefault(e["gene"], i)
    events = [e for i, e in enumerate(events) if not is_homdel(e) or first[e["gene"]] == i]
    named = [e["gene"] for e in patient_events if is_homdel(e) and cell in str(e.get("cell_ids") or "").split(",")]
    out = [e for e in events if not is_homdel(e) or e["gene"] in named or stays(e)]
    have = {e["gene"] for e in out if is_homdel(e)}
    out += [dict((templates or {})[g], id=cell, sample=cell) for g in named if g not in have and g in (templates or {})]
    deleted = {e["gene"] for e in out if is_homdel(e)}
    out = [with_part(e, depth.get(e["gene"], {}), [cell]) if is_homdel(e) else e for e in out]
    return out + [x[0] for x in loss if x and x[0]["gene"] not in deleted]


def fix_tsg(patient, depth):
    """Codes of one patient of tsg_loss.json. A refuted deletion of a cell with less than 1.5 copies is a one-copy loss (code 2);
    without a call it is unknown (-1)."""
    normal = patient.get("normal") or [0] * len(patient["cells"])
    tumor = [c for c, n in zip(patient["cells"], normal) if not n]
    genes = {}
    for g, codes in patient["genes"].items():
        d = depth.get(g, {})
        r = deleted_cells(d, [c for c, k in zip(patient["cells"], codes) if k == HOMDEL], tumor)
        on, ref = set(r["kept"]) | set(r["added"]), set(r["refuted"])
        genes[g] = [HOMDEL if c in on else (LOH if d[c][0] < 1.5 else UNKNOWN) if c in ref else UNKNOWN if k == HOMDEL else k
                    for c, k in zip(patient["cells"], codes)]
    return dict(patient, genes=genes)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--depth", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--patients", nargs="*")
    ap.add_argument("--tumor", help="file with the tumor cells to count, one id per line")
    a = ap.parse_args(argv)
    if os.path.realpath(a.out).startswith(os.path.realpath(a.data)):
        ap.error("--out must not be inside --data")
    depth = read_depth(a.depth)
    known = {c for d in depth.values() for c in d}
    recs = jload(a.data, "..", "datafiles.json")
    tumor, cell_rows = {}, {}
    owner = {r["pair"]: r["patient_id"] for r in recs if r.get("entry_type") == "cell"}
    for r in recs:
        if r.get("entry_type") == "cell" and not re.search("normal", str(r.get("clone_id") or ""), re.I):
            tumor.setdefault(r["patient_id"], []).append(r["pair"])
    counted = set()
    if a.tumor:
        with open(a.tumor) as fh:
            counted = set(fh.read().split())
    listed = {}
    for c, p in owner.items():
        if c in counted:
            listed.setdefault(p, []).append(c)
    every = {p: set(v) for p, v in tumor.items()}
    tumor.update(listed)
    has_file = lambda x: os.path.isfile(os.path.join(a.data, x, "filtered.events.json"))
    of_report = {}
    for c, p in owner.items():
        if has_file(c):
            of_report.setdefault(p, []).append(c)
    reports = a.patients or [p for p in tumor if known & set(tumor[p]) and (has_file(p) or p in of_report)]
    events = {p: jload(a.data, p, "filtered.events.json") if has_file(p) else None for p in reports}
    blank = {"id": None, "alt": 0, "ref": 0, "VAF": None}
    templates = {}
    for ev in events.values():
        for e in ev or []:
            e = as_homdel(e)
            if is_homdel(e):
                templates.setdefault(e["gene"], dict({k: v for k, v in e.items() if not k.startswith("cn0_") and k != "broad_cn0"}, **blank))
    cell_events = {}  # one row per gene as it is written in cell files, from the first file that has it
    for p in reports:
        cell_events[p] = {c: jload(a.data, c, "filtered.events.json") for c in sorted(of_report.get(p, []))}
        for old in cell_events[p].values():
            for e in old:
                if is_homdel(as_homdel(e)):
                    cell_rows.setdefault(e["gene"], as_homdel(e))
    for g, e in cell_rows.items():
        templates.setdefault(g, dict(e, **blank))
    os.makedirs(os.path.join(a.out, "_cohort"), exist_ok=True)
    with open(os.path.join(a.out, "homdel_by_depth.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["report", "gene", "before", "refuted", "no_call", "not_measured", "added", "own_file", "after", "normal_removed"], delimiter="\t")
        w.writeheader()
        for p in reports:
            if not known & set(tumor.get(p, [])):
                print(p, "no depth: left as it is")
                continue
            own = {}
            for c, old in cell_events[p].items():
                for e in old:
                    if is_homdel(e) or is_unclassed(e):
                        own.setdefault(e["gene"], []).append(c)
            ev, gone, summ = fix_events(events[p] or [], depth, tumor[p], {g: dict(t, id=p) for g, t in templates.items()},
                                       keep_total=bool(counted) and p not in listed, uncounted=every.get(p, set()) - set(tumor.get(p, [])), own=own)
            if events[p] is not None:
                os.makedirs(os.path.join(a.out, p), exist_ok=True)
                jdump(ev, a.out, p, "filtered.events.json")
                jdump(gone, a.out, p, "filtered.events.homdel_removed.json")
            w.writerows(dict(s, report=p) for s in summ)
            for c, old in cell_events.pop(p).items():
                new = fix_cell(old, c, ev, depth, cell_rows)
                if new != old:
                    os.makedirs(os.path.join(a.out, c), exist_ok=True)
                    jdump(new, a.out, c, "filtered.events.json")
            print(p, "HOMDEL rows", len(summ), "removed", len(gone), "" if events[p] is not None else "(no patient file: cell files only)")
    f = os.path.join(a.data, "_cohort", "tsg_loss.json")
    if os.path.isfile(f):
        t = jload(f)
        t["patients"] = {p: fix_tsg(v, depth) if known & set(v["cells"]) else v for p, v in t["patients"].items()}
        t["source"] = str(t.get("source", "")) + "; homozygous deletion (4) by read depth (gos_sc_homdel_depth.py)"
        jdump(t, a.out, "_cohort", "tsg_loss.json", separators=(",", ":"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
