"""Cohort index of ecDNA / amplicon walks for the gOS single-cell cohort "ecDNA walks" view.

One row per distinct walk across the cohort, with every name the walk goes by (gOS label, gene label, peel name,
curated name, figure name(s), amplicon id) and per-cell copy statistics, so the cohort view can filter by carriers,
copies, genes, status and walk set and jump to the tumor's ecDNA tab (tab 14, ?walk=<id>).

Sources
  * per report: walks.json (walk set "current") and any walks_regen_<tag>.json (walk set "regen_<tag>");
    reports = the canonical report of each patient in datafiles.json, plus any other report of that patient
    that holds a curated walk missing from the canonical report (e.g. primary-tumor walks of a merged report);
  * curated walks (hand-curated): <share>/curated_walks_2026-10/walks_summary.tsv (tumor, walk = gOS label);
  * figure walks (not checked): <share>/<T>/<T>_walks.tsv (+ <T>_walk_cell_copies.tsv).

Figure walks are matched onto gOS walks by gos_walk_id, by a species/component/circuit id
("sp1 comp3 circuit1" -> sp1_c3_k1) or by the curated walk(s) they equal. A figure walk that matches nothing and
has its own per-cell copies can be added to the canonical walks.json (--add-figure-walks; add-only, new ids,
backup <file>.bak_<date>); one without per-cell copies is kept as a share-only row ("no per-cell copies").

usage: gos_sc_walks_index.py --data GOS_SC_DIR --share SHARE_DIR [--out FILE] [--add-figure-walks] [--date YYMMDD]
  GOS_SC_DIR holds datafiles.json and data/<report>/walks.json; output default data/_cohort/walks_index.json
"""
import argparse
import ast
import csv
import glob
import sys
import json
import os
import re
import shutil

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from walk_recurrence import recurrent_filter  # noqa: E402
import statistics
import sys
from datetime import date

FORMAT = "gos-sc-walks-index/1"
FIGURE_ID_PREFIX = "fig"


# ---------------------------------------------------------------- parsing helpers

def parse_value(v):
    """walks.json values may arrive as R/Python reprs ("True", "['EGFR']", "{'c1': 3}"): return the real value."""
    if not isinstance(v, str):
        return v
    s = v.strip()
    if s in ("True", "TRUE", "true"):
        return True
    if s in ("False", "FALSE", "false"):
        return False
    if s in ("None", "NA", "null", ""):
        return None
    if s[:1] in "[{(":
        try:
            return ast.literal_eval(s)
        except (ValueError, SyntaxError):
            try:
                return json.loads(s)
            except ValueError:
                return v
    try:
        f = float(s)
        return int(f) if f.is_integer() and re.fullmatch(r"-?\d+", s) else f
    except ValueError:
        return v


def as_list(v):
    v = parse_value(v)
    if v is None:
        return []
    if isinstance(v, (list, tuple)):
        return [str(x) for x in v if x is not None and str(x) != ""]
    s = str(v)
    return [x.strip() for x in s.split(",") if x.strip()]


def as_bool(v):
    v = parse_value(v)
    return bool(v) if v is not None else False


def as_num(v):
    v = parse_value(v)
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def id_key(x):
    """Cell id key without separators / case (MGH302_MR2_pl3_10b == mgh302mr2pl310b)."""
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def patient_of(report):
    return str(report).split("_")[0]


def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def clean(s):
    s = (s or "").strip()
    return "" if s in ("NA", "None", "nan") else s


# ---------------------------------------------------------------- per-cell statistics

def copy_stats(cells, normals=frozenset()):
    """Carriers (copies > 0), tumor carriers, total copies, median / max copies per carrier."""
    vals = {}
    for k, v in (cells or {}).items():
        n = as_num(v)
        if n is not None and n > 0:
            vals[k] = n
    carriers = list(vals.values())
    tumor = [k for k in vals if id_key(k) not in normals]
    return {
        "n_cells": len(carriers),
        "n_tumor_cells": len(tumor),
        "total_copies": round(sum(carriers), 3) if carriers else 0,
        "median_copies": round(statistics.median(carriers), 3) if carriers else None,
        "max_copies": round(max(carriers), 3) if carriers else None,
    }


def carrier_hist(cells, bins=(1, 2, 5, 10, 20, 50, 100)):
    """Counts of carriers per copy bin [1,2) [2,5) ... [100,inf): a tiny distribution for a sparkline."""
    out = [0] * len(bins)
    for v in (cells or {}).values():
        n = as_num(v)
        if n is None or n <= 0:
            continue
        k = 0
        for i, b in enumerate(bins):
            if n >= b:
                k = i
        out[k] += 1
    return out


# ---------------------------------------------------------------- loading gOS walks

def load_walk_file(path):
    with open(path) as fh:
        d = json.load(fh)
    walks = d.get("walks", []) if isinstance(d, dict) else d
    return d, [{k: parse_value(v) for k, v in w.items()} for w in walks]


def footprint_bp(nodes):
    """Genomic footprint of a walk: total length of the union of its segment intervals (each base once, however often visited)."""
    iv = {}
    for n in nodes or []:
        a, b = as_num(n.get("start")), as_num(n.get("end"))
        if a is None or b is None:
            continue
        iv.setdefault(str(n.get("chromosome") or n.get("seqnames") or ""), []).append((min(a, b), max(a, b)))
    tot = 0
    for ivs in iv.values():
        ivs.sort()
        cs, ce = ivs[0]
        for a, b in ivs[1:]:
            if a > ce + 1:
                tot += ce - cs + 1
                cs, ce = a, b
            else:
                ce = max(ce, b)
        tot += ce - cs + 1
    return tot or None


def normalize_walk(w):
    nodes = parse_value(w.get("nodes")) or []
    span = as_num(w.get("span"))
    if span is None and nodes:
        span = sum(abs(as_num(n.get("end")) - as_num(n.get("start"))) + 1 for n in nodes)
    cells = parse_value(w.get("cells")) or {}
    return {
        "id": str(w.get("id")),
        "walk_id": parse_value(w.get("walk_id")),
        "name": clean(str(w.get("name") or "")),
        "label": clean(str(w.get("label") or "")),
        "gene_label": clean(str(w.get("gene_label") or "")),
        "amp_id": clean(str(w.get("amp_id") or "")),
        "circular": as_bool(w.get("circular")),
        "span": span,
        # walk footprint: the exporter's span_kb (union over all raw segments) when present, else the union of listed segments
        "footprint": (as_num(w.get("span_kb")) * 1e3) if as_num(w.get("span_kb")) is not None else footprint_bp(nodes),
        "n_segments": len(nodes),
        "nodes_list": nodes,
        # walk-level copies over ALL fitted cells (the exporter's own fields); the per-row copy stats below use only the cells
        # mapped onto the report, which can be fewer (e.g. MGH303: 23 fitted cells are not in its canonical report)
        "walk_total_copies": as_num(w.get("total_cn")),
        "walk_max_copies": as_num(w.get("max_cn")),
        "walk_ncells": as_num(w.get("ncells")),
        "n_nodes": as_num(w.get("n_nodes")),
        "coordinates": clean(str(w.get("coordinates") or "")),
        "genes": as_list(w.get("genes")),
        "driver_genes": as_list(w.get("driver_genes")),
        "species": clean(str(w.get("species") or "")),
        "source": clean(str(w.get("source") or "")),
        "verdict": clean(str(w.get("verdict") or "")),
        "cells": cells if isinstance(cells, dict) else {},
    }


def walk_sets_of(report_dir):
    """(walk_set, path) for walks.json and walks_regen_<tag>.json of one report."""
    out = []
    p = os.path.join(report_dir, "walks.json")
    if os.path.exists(p):
        out.append(("current", p))
    for q in sorted(glob.glob(os.path.join(report_dir, "walks_regen_*.json"))):
        tag = re.sub(r"^walks_|\.json$", "", os.path.basename(q))
        out.append((tag, q))
    return out


def patient_reports(datafiles):
    """{patient: {"canonical": report, "all": [reports]}} from datafiles.json patient records."""
    out = {}
    for r in datafiles:
        if r.get("entry_type") != "patient":
            continue
        rep = r["pair"]
        p = patient_of(rep)
        e = out.setdefault(p, {"canonical": None, "all": []})
        e["all"].append(rep)
        if r.get("canonical") is True or str(r.get("canonical")) == "True":
            e["canonical"] = rep
    return out


def normal_cells(datafiles, report):
    """id_key()s of the report's normal cells (clone_id Normal in datafiles.json)."""
    return frozenset(id_key(r["pair"]) for r in datafiles if r.get("entry_type") == "cell" and r.get("patient_id") == report and str(r.get("clone_id")) == "Normal")


# ---------------------------------------------------------------- share (curated + figure walks)

def load_curated(share):
    rows = read_tsv(os.path.join(share, "curated_walks_2026-10", "walks_summary.tsv"))
    return [{"tumor": r["tumor"], "walk": r["walk"], "amplicon_id": clean(r.get("amplicon_id")), "n_cells": as_num(r.get("n_cells"))} for r in rows]


def load_figure_walks(share):
    out = {}
    for path in sorted(glob.glob(os.path.join(share, "*", "*_walks.tsv"))):
        tumor = os.path.basename(os.path.dirname(path))
        if tumor.startswith("curated"):
            continue
        copies = read_tsv(path.replace("_walks.tsv", "_walk_cell_copies.tsv"))
        out[tumor] = {"walks": read_tsv(path), "copies": copies}
    return out


def own_copies(copies, walk_name):
    """Per-cell copies keyed by this figure walk's own name (rows in the 'walk' column, not per-piece species rows)."""
    out = {}
    for r in copies:
        if clean(r.get("walk")) == walk_name and "species" not in r:
            n = as_num(r.get("copies"))
            if n is not None:
                out[r["cell"]] = out.get(r["cell"], 0) + n
    return out


SPECIES_RE = re.compile(r"\bsp(\d+)\s+comp(\d+)\s+circuit(\d+)\b")


def equals_targets(text):
    """'MYCN 1 + MYCN 2 + MYCN 4' -> [...]; 'EGFR 1 (same ...)' -> ['EGFR 1']; 'none ...' -> []; joined -> marked."""
    t = clean(text)
    if not t or t.lower().startswith("none"):
        return [], False
    joined = "joined" in t.lower()
    t = re.split(r"\s+\(|\s+joined", t)[0]
    return [x.strip() for x in t.split(" + ") if x.strip()], joined


def match_figure_walk(fw, walks):
    """gOS walk ids (of one report's walks) a figure walk names: by gos_walk_id, species circuit, or curated label(s).
    Returns (ids, kind): kind 'same' (one walk), 'parts' (several pieces folded into one figure species) or None."""
    by_id = {w["id"]: w for w in walks}
    gid = clean(fw.get("gos_walk_id"))
    if gid and gid in by_id:
        return [gid], "same"
    m = SPECIES_RE.search(fw.get("walk", ""))
    if m:
        sid = f"sp{m.group(1)}_c{m.group(2)}_k{m.group(3)}"
        if sid in by_id:
            return [sid], "same"
    targets, joined = equals_targets(fw.get("equals_curated_walk"))
    if joined:
        return [], None  # a joined molecule is its own walk
    by_label = {}
    for w in walks:
        by_label.setdefault(w["label"], w["id"])
    ids = [by_label[t] for t in targets if t in by_label]
    if not ids:
        return [], None
    return ids, ("same" if len(ids) == 1 else "parts")


# ---------------------------------------------------------------- figure walks -> walks.json entries

NODE_RE = re.compile(r"(?:chr)?([0-9XYM]+):(\d+)-(\d+)\(([+-])\)(\s*\[via\])?")


def parse_nodes(text):
    """'chr7:1-10(+);chr7:20-30(-) [via];...' -> [{chromosome,start,end,strand,via}]"""
    out = []
    for part in (text or "").split(";"):
        m = NODE_RE.search(part.strip())
        if m:
            out.append({"chromosome": m.group(1), "start": int(m.group(2)), "end": int(m.group(3)), "strand": m.group(4), "via": bool(m.group(5))})
    return out


def genes_on(nodes, gene_spans):
    hit = []
    for g in gene_spans:
        if not g.get("coding"):
            continue
        for n in nodes:
            if str(g["chrom"]) == n["chromosome"] and g["start"] <= n["end"] and g["end"] >= n["start"]:
                if g["gene"] not in hit:
                    hit.append(g["gene"])
                break
    return hit


def figure_walk_entry(fw, cells, report, report_cells, next_walk_id, gene_spans, driver_universe, tag):
    """A walks.json walk for a figure walk with per-cell copies (cell ids renamed onto the report's cells)."""
    tumor = patient_of(report)
    key_to_cell = {}
    for c in report_cells:
        rest = re.sub("^" + re.escape(report) + "_+", "", c)
        rest = rest.split("__")[-1]
        key_to_cell[id_key(tumor + rest)] = c
        key_to_cell[id_key(rest)] = c
        key_to_cell[id_key(c)] = c
    mapped, missing = {}, []
    for c, v in cells.items():
        k = key_to_cell.get(id_key(c))
        if k is None:
            missing.append(c)
        else:
            mapped[k] = round(v, 3)
    parsed = parse_nodes(fw.get("nodes"))
    nodes = [n for n in parsed if not n["via"]]
    junctions = []
    via = []
    order = []
    for n in parsed:
        if n["via"]:
            via.append(f'{n["chromosome"]}:{n["start"]:,}-{n["end"]:,}{n["strand"]}')
        else:
            if order:
                j = {"from": len(order) - 1, "to": len(order), "type": "ALT"}
                if via:
                    j["via"] = ";".join(via)
                junctions.append(j)
            via = []
            order.append(n)
    circular = as_bool(fw.get("circular"))
    if circular and order:
        j = {"from": len(order) - 1, "to": 0, "type": "ALT"}
        if via:
            j["via"] = ";".join(via)
        junctions.append(j)
    st = copy_stats(mapped)
    genes = genes_on(nodes, gene_spans)
    slug = re.sub(r"[^a-z0-9]+", "_", fw["walk"].lower()).strip("_")
    entry = {
        "id": f"{FIGURE_ID_PREFIX}{tag}_{slug}",
        "walk_id": next_walk_id,
        "name": fw["walk"],
        "label": fw["walk"],
        "circular": circular,
        "span": sum(n["end"] - n["start"] + 1 for n in nodes),
        "n_nodes": len(nodes),
        "n_nodes_raw": len(parsed),
        "coordinates": ";".join(f'{n["chromosome"]}:{n["start"]}-{n["end"]}' for n in parsed),
        "genes": genes,
        "driver_genes": [g for g in genes if g in driver_universe],
        "ncells": st["n_cells"],
        "total_cn": st["total_copies"],
        "median_cn": st["median_copies"],
        "max_cn": st["max_copies"],
        "curated": False,
        "gene_label": fw["walk"],
        "amp_id": None,
        "nodes": [{"chromosome": n["chromosome"], "start": n["start"], "end": n["end"], "strand": n["strand"], "cn": st["median_copies"]} for n in nodes],
        "junctions": junctions,
        "cells": mapped,
        "source": f"figure walk (share {tag}), not checked by hand: {clean(fw.get('how_made'))[:200]}",
        "figure_panel": clean(fw.get("figure_panel")),
    }
    return entry, missing


def add_figure_walks(walks_path, new_entries, tag):
    """Append walks (add-only, ids must be new) to walks.json (and walks.json.gz if present), backing both up."""
    with open(walks_path) as fh:
        d = json.load(fh)
    have = {str(w.get("id")) for w in d["walks"]}
    added = [e for e in new_entries if e["id"] not in have]
    if not added:
        return 0
    for p in (walks_path, walks_path + ".gz"):
        if os.path.exists(p):
            bak = f"{p}.bak_{tag}"
            if not os.path.exists(bak):
                shutil.copy2(p, bak)
    d["walks"].extend(added)
    d["n_walks"] = len(d["walks"])
    tmp = walks_path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(d, fh)
    os.replace(tmp, walks_path)
    gz = walks_path + ".gz"
    if os.path.exists(gz):
        import gzip
        with gzip.open(gz + ".tmp", "wt") as fh:
            json.dump(d, fh)
        os.replace(gz + ".tmp", gz)
    return len(added)


# ---------------------------------------------------------------- the index

def base_row(tumor, report, canonical, walk_set, w, normals):
    st = copy_stats(w["cells"], normals)
    if not w["cells"]:  # no per-cell copies in the file: fall back to the exported summary
        st = {"n_cells": None, "n_tumor_cells": None, "total_copies": None, "median_copies": None, "max_copies": None}
    return {
        "key": f"{tumor}|{report}|{walk_set}|{w['id']}",
        "tumor": tumor,
        "report": report,
        "canonical_report": canonical,
        "walk_set": walk_set,
        "gos_id": w["id"],
        "walk_id": w["walk_id"],
        "gos_label": w["label"],
        "gene_label": w["gene_label"],
        "peel_name": w["name"] if re.match(r"^n\d+_sum\d+$", w["name"] or "") else "",
        "amp_id": w["amp_id"],
        "curated_name": "",
        "figure_names": [],
        "figure_panel": "",
        "circular": w["circular"],
        "n_nodes": w["n_nodes"],
        "span_mb": round(w["span"] / 1e6, 3) if w["span"] else None,
        "footprint_kb": round(w["footprint"] / 1e3, 1) if w.get("footprint") else None,
        "n_segments": w.get("n_segments"),
        "coordinates": w["coordinates"][:400],
        "genes": w["genes"],
        "driver_genes": w["driver_genes"],
        **st,
        "carrier_hist": carrier_hist(w["cells"]),
        "source_note": w["source"] or w["verdict"],
        "in_walks_json": walk_set == "current",
        "linkable": walk_set == "current",
        "link_note": "" if walk_set == "current" else f"walk set {walk_set} is not loaded by the ecDNA tab yet",
    }


def finalize(row):
    names = [row["figure_names"][0]] if row["figure_names"] else []
    names += [row["curated_name"], row["gos_label"], row["gene_label"]]
    display = next((n for n in names if n), row["gos_id"] or "")
    aliases = []
    for n in row["figure_names"] + [row["curated_name"], row["gos_label"], row["gene_label"], row["peel_name"], row["amp_id"]]:
        if n and n != display and n not in aliases:
            aliases.append(n)
    row["display_name"] = display
    row["aliases"] = aliases
    row["curated"] = bool(row["curated_name"])
    row["in_figure"] = bool(row["figure_names"])
    row["status"] = "curated" if row["curated"] else ("figure" if row["in_figure"] else "unchecked")
    return row


def build_index(gos_dir, share, add=False, tag=None, log=print):
    tag = tag or date.today().strftime("%y%m%d")
    datafiles = json.load(open(os.path.join(gos_dir, "datafiles.json")))
    data = os.path.join(gos_dir, "data")
    reps = patient_reports(datafiles)
    curated = load_curated(share) if share else []
    figures = load_figure_walks(share) if share else {}
    gene_spans_path = os.path.join(data, "_cohort", "gene_spans.json")
    gene_spans = json.load(open(gene_spans_path))["genes"] if os.path.exists(gene_spans_path) else []

    rows, notes, added = [], [], []
    loaded = {}  # report -> [normalized walks]  (walks.json)
    driver_universe = set()

    def walks_of(report):
        if report not in loaded:
            p = os.path.join(data, report, "walks.json")
            loaded[report] = [normalize_walk(w) for w in load_walk_file(p)[1]] if os.path.exists(p) else None
            for w in loaded[report] or []:
                driver_universe.update(w["driver_genes"])
        return loaded[report]

    tumors = sorted(reps)
    source_reports = {}
    for t in tumors:
        canon = reps[t]["canonical"]
        if not canon:
            continue
        srcs = [canon]
        cw = walks_of(canon) or []
        missing = [c for c in curated if c["tumor"] == t and c["walk"] not in {w["label"] for w in cw}]
        if missing:
            others = sorted((r for r in reps[t]["all"] if r != canon and os.path.exists(os.path.join(data, r, "walks.json"))),
                            key=lambda r: os.path.getmtime(os.path.join(data, r, "walks.json")), reverse=True)
            for r in others:
                labels = {w["label"] for w in walks_of(r) or []}
                if all(c["walk"] in labels for c in missing):
                    srcs.append(r)
                    notes.append(f"{t}: {len(missing)} curated walks are not in the canonical report {canon}; rows link to {r}")
                    break
            else:
                notes.append(f"{t}: curated walks not found in any report: {', '.join(c['walk'] for c in missing)}")
        source_reports[t] = srcs

    # figure walks that need a new walks.json entry (canonical report), before rows are built
    if add:
        for t, fig in figures.items():
            canon = reps.get(t, {}).get("canonical")
            if not canon:
                continue
            news = []
            for fw in fig["walks"]:
                ids, kind = [], None
                for r in source_reports.get(t, [canon]):
                    ids, kind = match_figure_walk(fw, walks_of(r) or [])
                    if ids:
                        break
                if ids:
                    continue
                cells = own_copies(fig["copies"], fw["walk"])
                if not cells:
                    continue
                wpath = os.path.join(data, canon, "walks.json")
                d, _ = load_walk_file(wpath)
                nxt = max([int(as_num(w.get("walk_id")) or 0) for w in d["walks"]] + [0]) + 1 + len(news)
                entry, miss = figure_walk_entry(fw, cells, canon, d.get("cells") or [], nxt, gene_spans, driver_universe, tag)
                if miss:
                    notes.append(f"{t} {fw['walk']}: {len(miss)} cells of the figure copies are not cells of {canon}")
                news.append(entry)
            if news:
                n = add_figure_walks(os.path.join(data, canon, "walks.json"), news, tag)
                if n:
                    added.extend(f"{t}:{e['id']}" for e in news)
                    loaded.pop(canon, None)

    for t in tumors:
        srcs = source_reports.get(t)
        if not srcs:
            notes.append(f"{t}: no canonical report")
            continue
        any_walks = False
        trows = []
        for r in srcs:
            normals = normal_cells(datafiles, r)
            for ws, path in walk_sets_of(os.path.join(data, r)):
                ws_walks = walks_of(r) if ws == "current" else [normalize_walk(w) for w in load_walk_file(path)[1]]
                rec = recurrent_filter([{"id": w["id"], "circular": w["circular"], "nodes": w.get("nodes_list") or [],
                                         "ncells": w.get("walk_ncells") if w.get("walk_ncells") is not None else len(w["cells"] or {})}
                                        for w in ws_walks]) if ws.startswith("regen_") and ws_walks else {}
                for w in ws_walks or []:
                    any_walks = True
                    row = base_row(t, r, r == srcs[0], ws, w, normals)
                    row["walk_total_copies"], row["walk_max_copies"] = w.get("walk_total_copies"), w.get("walk_max_copies")
                    if w["id"] in rec:
                        st, why, _, _, _ = rec[w["id"]]
                        row["filter_recurrent"], row["filter_recurrent_reason"] = st, why
                    row["repeated_loop"] = (w.get("n_segments") or 0) > 100
                    if not w["cells"]:
                        row["n_cells"] = as_num(w.get("ncells"))
                    trows.append(row)
        if not any_walks:
            notes.append(f"{t}: no walks.json in any report (no ecDNA walks exported)")
        cur_rows = [x for x in trows if x["walk_set"] == "current"]
        for c in [c for c in curated if c["tumor"] == t]:
            hit = next((x for x in cur_rows if x["gos_label"] == c["walk"]), None)
            if hit:
                hit["curated_name"] = c["walk"]
            else:
                notes.append(f"{t}: curated walk {c['walk']} has no gOS walk")
        fig = figures.get(t)
        for fw in (fig or {}).get("walks", []):
            matched = []
            for r in srcs:
                ids, kind = match_figure_walk(fw, walks_of(r) or [])
                if ids:
                    matched = [x for x in cur_rows if x["report"] == r and x["gos_id"] in ids]
                    break
            if not matched:  # added figure walks are matched by name
                matched = [x for x in cur_rows if x["gos_label"] == fw["walk"] and x["report"] == srcs[0]]
            panel = clean(fw.get("figure_panel"))
            if matched:
                for x in matched:
                    x["figure_names"].append(fw["walk"])
                    x["figure_panel"] = "; ".join(p for p in [x["figure_panel"], panel] if p)[:300]
                    if clean(fw.get("peel_name")) and not x["peel_name"]:
                        x["peel_name"] = clean(fw["peel_name"])
                continue
            nodes = parse_nodes(fw.get("nodes"))
            cells = own_copies(fig["copies"], fw["walk"])
            st = copy_stats(cells)
            trows.append({
                "key": f"{t}|share|figure|{fw['walk']}",
                "tumor": t, "report": None, "canonical_report": False, "walk_set": "figure",
                "gos_id": None, "walk_id": None, "gos_label": "", "gene_label": "", "peel_name": clean(fw.get("peel_name")),
                "amp_id": "", "curated_name": "", "figure_names": [fw["walk"]], "figure_panel": panel[:300],
                "circular": as_bool(fw.get("circular")), "n_nodes": len([n for n in nodes if not n["via"]]) or None,
                "span_mb": round(sum(n["end"] - n["start"] + 1 for n in nodes if not n["via"]) / 1e6, 3) if nodes else None,
                "coordinates": clean(fw.get("nodes"))[:400], "genes": genes_on(nodes, gene_spans), "driver_genes": [],
                **(st if cells else {"n_cells": as_num(fw.get("n_carriers")), "n_tumor_cells": None, "total_copies": None, "median_copies": None, "max_copies": None}),
                "carrier_hist": carrier_hist(cells),
                "source_note": clean(fw.get("how_made"))[:200],
                "in_walks_json": False, "linkable": False,
                "link_note": "share only: per-cell copies exist, not yet added (run with --add-figure-walks)" if cells else "share only: no per-cell copies (not a gOS walk)",
            })
            trows[-1]["driver_genes"] = [g for g in trows[-1]["genes"] if g in driver_universe]
        rows.extend(finalize(x) for x in trows)

    summary = {
        "tumors": tumors,
        "tumors_without_walks": [t for t in tumors if not any(x["tumor"] == t for x in rows)],
        "n_rows": len(rows),
        "n_curated": sum(x["curated"] for x in rows),
        "n_curated_listed": len(curated),
        "n_figure_not_checked": sum(1 for x in rows if x["in_figure"] and not x["curated"]),
        "n_figure_share_only": sum(1 for x in rows if x["walk_set"] == "figure"),
        "n_linkable": sum(x["linkable"] for x in rows),
        "walk_sets": sorted({x["walk_set"] for x in rows}),
        "figure_walks_added": added,
    }
    return {"format": FORMAT, "generated": date.today().isoformat(), "source_reports": source_reports, "summary": summary, "notes": notes, "rows": rows}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True, help="gOS_GBM_sc directory (datafiles.json, data/)")
    ap.add_argument("--share", default="", help="folder with curated_walks_2026-10/ and <T>/<T>_walks.tsv")
    ap.add_argument("--out", default="")
    ap.add_argument("--add-figure-walks", action="store_true", help="append unmatched figure walks with per-cell copies to the canonical walks.json (add-only, backup)")
    ap.add_argument("--date", default=None, help="tag for ids and backups (YYMMDD)")
    a = ap.parse_args(argv)
    out = a.out or os.path.join(a.data, "data", "_cohort", "walks_index.json")
    idx = build_index(a.data, a.share, add=a.add_figure_walks, tag=a.date)
    if os.path.exists(out) and a.date:
        bak = f"{out}.bak_{a.date}"
        if not os.path.exists(bak):
            shutil.copy2(out, bak)
    with open(out + ".tmp", "w") as fh:
        json.dump(idx, fh, separators=(",", ":"))
    os.replace(out + ".tmp", out)
    print(json.dumps(idx["summary"], indent=1))
    for n in idx["notes"]:
        print("note:", n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
