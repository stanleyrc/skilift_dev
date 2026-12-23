#!/usr/bin/env python3
"""Homozygous deletions decided by the reads, one rule for every gene and tumor.

A genome graph can be wrong in both directions: it puts one copy at CN 0 where the normalized coverage is too low, and it
keeps CN 1 over an empty stretch when two loose ends cost more than the misfit. And an events file can be older than the
graph shown next to it. So a deletion is shown in a cell only when the raw reads say so:

  copies <  EMPTY (0.25)               deleted
  copies >= PRESENT (0.5)              not deleted, whatever the graph says
A deletion the graph has is checked on the emptiest 50-kb piece of the gene (min_copies), so a deletion of part of a gene
stays; one that the graph does not have is added on the whole gene (copies).
  in between, or < MIN_KB readable     no call: never shown as deleted, never counted as "not deleted"
  cell or gene not in the table        not measured: the graph call is left as it is and counted (depth_not_measured_cells)

Deletions the graph does not have are added only when at least RECURRENT (5) cells and RECURRENT_SHARE (10%) of the tumor
cells of the patient are empty: up to 1.5% of one-copy genes are empty by amplification dropout, and with the 5-cell limit alone that adds
false deletions in large tumors. 10% is also the limit gOS uses for a strong deletion. The table comes from sc_gene_depth() (R/single-cell-homdel-depth.R).

Input:  --depth   tsv: pair, gene, copies, min_copies, usable_kb  (pair = the cell id used in the report)
        --data    gOS data dir; --patients report ids (any report, not only the plain patient names)
        --tumor   optional: one cell id per line, the tumor cells to count. Versions of one patient differ in which extra cells they
                  carry; with this list they all give the same count. A report with none of its cells in the list counts its
                  non-normal cells and keeps the total its rows already have.
Output: <out>/<report>/filtered.events.json                 HOMDEL rows corrected (cell_ids, n_cells, cells, cell_fraction)
        <out>/<report>/filtered.events.homdel_removed.json  rows that lost every carrier, with the reason
        <out>/_cohort/tsg_loss.json                         code 4 set / cleared by the same rule
        <out>/homdel_by_depth.tsv                           per report and gene: before, refuted, no call, not measured, added, after
Never writes into --data: --out must be another folder (staging); promotion is a separate, backed-up copy.

usage: gos_sc_homdel_depth.py --data DIR --depth depth.tsv --out STAGING [--patients R ...]
"""
import argparse
import csv
import json
import os
import re

EMPTY, PRESENT, MIN_KB, RECURRENT, RECURRENT_SHARE = 0.25, 0.5, 20, 5, 0.10
HOMDEL, UNKNOWN, LOH = 4, -1, 2  # tsg_loss.json codes


def verdict(copies, usable_kb):
    """True = deleted, False = not deleted, None = no call (no data, or in between)."""
    if copies is None or copies != copies or usable_kb < MIN_KB:
        return None
    return True if copies < EMPTY else False if copies >= PRESENT else None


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
            c, m = (None if r[k] in ("", "NA") else float(r[k]) for k in ("copies", "min_copies"))
            out.setdefault(r["gene"], {})[r["pair"]] = (c, c if m is None else m, float(r["usable_kb"] or 0))
    return out


def deleted_cells(gene_depth, carriers, tumor):
    """Carriers of a homozygous deletion of one gene. gene_depth: cell -> (copies, min_copies, usable_kb); carriers: cells of the graph
    call; tumor: tumor cells of the report. Returns dict(kept, refuted, no_call, added, not_measured), sorted lists; kept includes not_measured."""
    done = {c for c in carriers if c in gene_depth}  # a cell or gene that is not in the table was not measured: left as it is
    v = {c: verdict(*gene_depth[c][1:]) for c in done}
    measured = [c for c in tumor if c in gene_depth]
    empty = {c for c in measured if verdict(gene_depth[c][0], gene_depth[c][2])}
    added = empty - set(carriers) if len(empty) >= max(RECURRENT, RECURRENT_SHARE * len(measured)) else set()
    unmeasured = set(carriers) - done
    return {"kept": sorted(unmeasured | {c for c in done if v[c]}), "refuted": sorted(c for c in done if v[c] is False),
            "no_call": sorted(c for c in done if v[c] is None), "added": sorted(added), "not_measured": sorted(unmeasured)}


def fix_events(events, depth, tumor, templates=None, keep_total=False, uncounted=()):
    """HOMDEL rows of one report by the rule above. Returns (events, removed rows, summary rows). keep_total: the total of a row stays as it is;
    uncounted: cells that are neither counted as tumor nor normal."""
    tumor, templates = set(tumor), templates or {}
    out, removed, summary, seen = [], [], [], set()

    def finish(e, r, before):
        ids = sorted(r["kept"] + r["added"])
        nt = [c for c in ids if c in tumor]
        summary.append({"gene": e["gene"], "before": before, **{k: sum(c in tumor for c in r[k]) for k in ("refuted", "no_call", "not_measured", "added")}, "after": len(nt),
                        "normal_removed": sum(c not in tumor for c in r["refuted"] + r["no_call"])})
        old = re.search(r"/(\d+)$", str(e.get("cells") or ""))
        total = int(old[1]) if keep_total and before and old and int(old[1]) >= len(nt) else len(tumor)
        return dict(e, cell_ids=",".join(ids), n_cells=len(nt), n_normal_cells=len(set(ids) - tumor - set(uncounted)), cells=f"{len(nt)}/{total}",
                    cell_fraction=round(len(nt) / total, 3) if total else None, homdel_by="read depth",
                    depth_refuted_cells=len(r["refuted"]), depth_no_call_cells=len(r["no_call"]), depth_added_cells=len(r["added"]),
                    depth_not_measured_cells=len(r["not_measured"]))

    for e in events:
        if str(e.get("vartype")).upper() != "HOMDEL" or not e.get("gene"):
            out.append(e)
            continue
        seen.add(e["gene"])
        car = [c for c in str(e.get("cell_ids") or "").split(",") if c]
        new = finish(e, deleted_cells(depth.get(e["gene"], {}), car, tumor), len([c for c in car if c in tumor]))
        (out if new["cell_ids"] else removed).append(new)
    for g, t in templates.items():  # recurrent deletions with no row at all in this report
        if g not in seen:
            r = deleted_cells(depth.get(g, {}), [], tumor)
            if r["added"]:
                out.append(finish(dict(t, sample=r["added"][0]), r, 0))
    return out, removed, summary


def fix_cell(events, cell, patient_events, templates=None):
    """Rows of one cell's own filtered.events.json: its HOMDEL rows are those of the corrected patient file that name the cell."""
    is_del = lambda e: str(e.get("vartype")).upper() == "HOMDEL" and e.get("gene")
    on = [e["gene"] for e in patient_events if is_del(e) and cell in str(e.get("cell_ids") or "").split(",")]
    out = [e for e in events if not is_del(e) or e["gene"] in on]
    have = {e["gene"] for e in out if is_del(e)}
    return out + [dict((templates or {})[g], id=cell, sample=cell) for g in on if g not in have and g in (templates or {})]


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
    tumor, cells, cell_rows = {}, {}, {}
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
    reports = a.patients or [p for p in tumor if known & set(tumor[p]) and os.path.isfile(os.path.join(a.data, p, "filtered.events.json"))]
    events = {p: jload(a.data, p, "filtered.events.json") for p in reports}
    blank = {"id": None, "alt": 0, "ref": 0, "VAF": None}
    templates = {}
    for p, ev in events.items():
        for e in ev:
            if str(e.get("vartype")).upper() == "HOMDEL" and e.get("gene"):
                templates.setdefault(e["gene"], dict({k: v for k, v in e.items() if not k.startswith("cn0_") and k != "broad_cn0"}, **blank))
    os.makedirs(os.path.join(a.out, "_cohort"), exist_ok=True)
    with open(os.path.join(a.out, "homdel_by_depth.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["report", "gene", "before", "refuted", "no_call", "not_measured", "added", "after", "normal_removed"], delimiter="\t")
        w.writeheader()
        for p in reports:
            if not known & set(tumor.get(p, [])):
                print(p, "no depth: left as it is")
                continue
            ev, gone, summ = fix_events(events[p], depth, tumor[p], {g: dict(t, id=p) for g, t in templates.items()},
                                       keep_total=bool(counted) and p not in listed, uncounted=every.get(p, set()) - set(tumor.get(p, [])))
            os.makedirs(os.path.join(a.out, p), exist_ok=True)
            jdump(ev, a.out, p, "filtered.events.json")
            jdump(gone, a.out, p, "filtered.events.homdel_removed.json")
            w.writerows(dict(s, report=p) for s in summ)
            for c in sorted(known & {c for c, q in owner.items() if q == p}):
                if os.path.isfile(os.path.join(a.data, c, "filtered.events.json")):
                    old = jload(a.data, c, "filtered.events.json")
                    for e in old:
                        if str(e.get("vartype")).upper() == "HOMDEL" and e.get("gene"):
                            cell_rows.setdefault(e["gene"], e)
                    cells[c] = (old, ev)
            for c, (old, ev) in cells.items():
                new = fix_cell(old, c, ev, cell_rows)
                if new != old:
                    os.makedirs(os.path.join(a.out, c), exist_ok=True)
                    jdump(new, a.out, c, "filtered.events.json")
            cells.clear()
            print(p, "HOMDEL rows", len(summ), "removed", len(gone))
    f = os.path.join(a.data, "_cohort", "tsg_loss.json")
    if os.path.isfile(f):
        t = jload(f)
        t["patients"] = {p: fix_tsg(v, depth) if known & set(v["cells"]) else v for p, v in t["patients"].items()}
        t["source"] = str(t.get("source", "")) + "; homozygous deletion (4) by read depth (gos_sc_homdel_depth.py)"
        jdump(t, a.out, "_cohort", "tsg_loss.json", separators=(",", ":"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
