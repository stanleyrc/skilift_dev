#!/usr/bin/env python3
"""gos_sc_cov_tiles: multi-resolution copy-number tiles (format gos-cov-tiles/1) for the gOS track browser.

One file per resolution holds every unit of a report (cells in tree leaf order, then server-side group rows), so a
locus query reads only the bins of the resolution where bins ~ pixels, for a contiguous run of units, with HTTP ranges.

Layout of cov_<res>.u16 (little-endian uint16, value = round(CN * scale), NA = 65535, capped at 65534):
  chunks of CHUNK bins along the genome, per chromosome in genome order (a chromosome's last chunk is padded with NA);
  chunk g starts at byte g * U * CHUNK * 2; inside a chunk, unit u's CHUNK bins start at u * CHUNK * 2 (unit-major).
  So units [u0, u1] of chunk g are one contiguous byte range, and all units of chunks [g0, g1] are one range.
index.json: { format, value, scale, na, dtype, chunk_bins, genome, units: [{id, kind, label, n_cells?, native_res}],
  resolutions: [{res, file, bytes, nchunks, chroms: [{name, length, nbins, chunk0, nchunks}]}] }.

Values: each unit's coverage.arrow y (the exporter's CN, `foregroundabs`), binned at its native bin width; coarser
resolutions are the mean of the non-NA finer bins. Group rows ("kind": "group") are the per-bin mean CN of their member
cells (server-side aggregation; labelled "mean of N cells"), never a pooled-read coverage unless --pooled is given.

Usage:
  python gos_sc_cov_tiles.py --data <gOS data dir> --patient <P> --settings <gOS settings.json> --out <dir>
      [--genome hg38] [--groups clades|clone|none] [--cells <file of cell ids, one per line>] [--min-group-cells 5]
      [--datafiles <datafiles.json>]
With --datafiles, the report's units are its datafiles rows (patient_id == P, not the patient entry): id = pair, files
in source_unit || pair, ordered by the report's tree.nwk leaves when they match, else in datafiles order; --groups
clone makes one server-side row per clone_id (e.g. HG008 clone / graph types, AML patients).
Writes <out>/<P>/cov_tiles/{index.json, cov_<res>.u16}. Needs numpy + pyarrow (e.g. the alphagenome env); the core
functions below are numpy-only and tested with synthetic data (tests/test_cov_tiles.py).
"""
import argparse
import json
import os
import re
import sys

import numpy as np

FORMAT = "gos-cov-tiles/1"
CHUNK = 256
SCALE = 100
NA = 65535


# ---------------------------------------------------------------- core (numpy only)
def genome_layout(coords):
    """coords: [{chromosome, startPoint, endPoint}] in genome order -> list of (name, length, startPlace)."""
    out, place = [], 1
    for c in coords:
        length = int(c["endPoint"]) - int(c["startPoint"]) + 1
        out.append((str(c["chromosome"]).replace("chr", ""), length, place))
        place += length
    return out


def native_res(x):
    """Bin width of a coverage x column (global positions, float32 noise): median positive step rounded to 1 kb."""
    d = np.diff(np.asarray(x, dtype=np.float64))
    d = d[d > 0]
    if not d.size:
        return None
    step = float(np.median(d))
    return int(max(1000, round(step / 1000.0) * 1000))


def resolutions_for(base, genome_len, max_genome_bins=4000):
    """base, base*10, ... until the whole genome fits in max_genome_bins."""
    out = [int(base)]
    while genome_len / out[-1] > max_genome_bins:
        out.append(out[-1] * 10)
    return out


def bin_unit(x, y, layout, res, native):
    """Place one unit's coverage on the base grid: dict chrom -> float32 array (NaN = no data) of nbins at `res`.
    A unit coarser than res is repeated over the finer bins it covers (piecewise constant, as drawn)."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    starts = np.array([s for _, _, s in layout], dtype=np.float64)
    out = {}
    ci = np.searchsorted(starts, x, side="right") - 1
    rep = max(1, int(round(native / res)))
    for k, (name, length, place) in enumerate(layout):
        nb = int(np.ceil(length / res))
        arr = np.full(nb, np.nan, dtype=np.float32)
        m = (ci == k) & np.isfinite(y)
        if m.any():
            pos = x[m] - place + 1  # 1-based position of the bin start
            b = np.rint((pos - 1) / native).astype(np.int64) * rep
            for r in range(rep):
                bb = b + r
                ok = (bb >= 0) & (bb < nb)
                arr[bb[ok]] = y[m][ok]
        out[name] = arr
    return out


def coarsen(arr, factor):
    """Mean of non-NaN values over consecutive groups of `factor` bins (last group partial)."""
    n = arr.size
    m = int(np.ceil(n / factor))
    pad = np.full(m * factor, np.nan, dtype=np.float64)
    pad[:n] = arr
    g = pad.reshape(m, factor)
    cnt = np.isfinite(g).sum(axis=1)
    s = np.nansum(g, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
    return v.astype(np.float32)


def encode(v):
    """float CN -> uint16 (NA for NaN, capped)."""
    v = np.asarray(v, dtype=np.float64)
    q = np.where(np.isfinite(v), np.clip(np.rint(v * SCALE), 0, NA - 1), NA)
    return q.astype("<u2")


def group_mean(rows):
    """Per-bin mean of member rows (list of float32 arrays, NaN ignored)."""
    st = np.vstack(rows).astype(np.float64)
    cnt = np.isfinite(st).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnt > 0, np.nansum(st, axis=0) / np.maximum(cnt, 1), np.nan).astype(np.float32)


def write_tiles(out_dir, layout, units, matrices, res_list, genome="hg38"):
    """units: [{id, kind, label, ...}] in row order. matrices: dict chrom -> float32 [U, nbins at res_list[0]].
    Writes cov_<res>.u16 + index.json; returns the index."""
    os.makedirs(out_dir, exist_ok=True)
    U = len(units)
    base = res_list[0]
    resolutions = []
    for res in res_list:
        factor = res // base
        fname = f"cov_{res}.u16"
        chroms, chunk0 = [], 0
        with open(os.path.join(out_dir, fname), "wb") as fh:
            for name, length, _ in layout:
                full = matrices[name]
                nb = int(np.ceil(length / res))
                mat = full if factor == 1 else np.vstack([coarsen(full[u], factor) for u in range(U)]) if U else np.zeros((0, nb), np.float32)
                mat = mat[:, :nb]
                nch = int(np.ceil(nb / CHUNK))
                padded = np.full((U, nch * CHUNK), np.nan, dtype=np.float32)
                padded[:, : mat.shape[1]] = mat
                enc = encode(padded).reshape(U, nch, CHUNK).transpose(1, 0, 2)  # chunk, unit, bin
                fh.write(np.ascontiguousarray(enc).tobytes())
                chroms.append({"name": name, "length": length, "nbins": nb, "chunk0": chunk0, "nchunks": nch})
                chunk0 += nch
        resolutions.append({"res": res, "file": fname, "nchunks": chunk0, "bytes": chunk0 * U * CHUNK * 2, "chroms": chroms})
    index = {"format": FORMAT, "value": "cn", "scale": SCALE, "na": NA, "dtype": "u16le", "chunk_bins": CHUNK,
             "genome": genome, "units": units, "resolutions": resolutions}
    with open(os.path.join(out_dir, "index.json"), "w") as fh:
        json.dump(index, fh, separators=(",", ":"))
    return index


def tree_leaves(newick):
    """Leaf names of a newick string in order (labels right after '(' or ',')."""
    return [m.group(1).strip("'\"") for m in re.finditer(r"[(,]\s*([^():,;\s]+)\s*(?=[:,)])", newick)]


# ---------------------------------------------------------------- IO
def read_coverage(path):
    import pyarrow.ipc as ipc  # only the IO layer needs pyarrow

    with open(path, "rb") as fh:
        t = ipc.open_file(fh).read_all()
    return t.column("x").to_numpy(), t.column("y").to_numpy()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--patient", required=True)
    ap.add_argument("--settings", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--genome", default="hg38")
    ap.add_argument("--groups", default="clades", choices=["clades", "clone", "none"])
    ap.add_argument("--datafiles", default=None)
    ap.add_argument("--cells", default=None)
    ap.add_argument("--min-group-cells", type=int, default=5)
    a = ap.parse_args(argv)

    settings = json.load(open(a.settings))
    layout = genome_layout(settings["coordinates"]["sets"][a.genome])
    pdir = os.path.join(a.data, a.patient)
    folder, clone = {}, {}
    tree = tree_leaves(open(os.path.join(pdir, "tree.nwk")).read()) if os.path.exists(os.path.join(pdir, "tree.nwk")) else []
    if a.datafiles:
        recs = [r for r in json.load(open(a.datafiles)) if str(r.get("patient_id")) == a.patient and r.get("entry_type") != "patient" and r.get("pair") is not None]
        ids = [str(r["pair"]) for r in recs]
        for r in recs:
            folder[str(r["pair"])] = str(r.get("source_unit") or r["pair"])
            if r.get("clone_id") is not None:
                clone[str(r["pair"])] = str(r["clone_id"])
        rank = {c: i for i, c in enumerate(tree)}
        cells = sorted(ids, key=lambda c: (rank.get(c, len(rank)), ids.index(c))) if rank else ids
    elif a.cells:
        cells = [l.strip() for l in open(a.cells) if l.strip()]
    else:
        cells = tree
    fold = lambda c: folder.get(c, c)
    have = [c for c in cells if os.path.exists(os.path.join(a.data, fold(c), "coverage.arrow"))]
    print(f"{a.patient}: {len(cells)} cells listed, {len(have)} with coverage.arrow", file=sys.stderr)
    if not have:
        sys.exit("no cell has coverage.arrow")

    raw, natives = {}, {}
    for c in have:
        x, y = read_coverage(os.path.join(a.data, fold(c), "coverage.arrow"))
        raw[c] = (x, y)
        natives[c] = native_res(x)
    base = min(v for v in natives.values() if v)
    genome_len = sum(l for _, l, _ in layout)
    res_list = resolutions_for(base, genome_len)

    nb = {name: int(np.ceil(length / base)) for name, length, _ in layout}
    units = []
    rows = {name: [] for name in nb}
    for c in have:
        binned = bin_unit(raw[c][0], raw[c][1], layout, base, natives[c] or base)
        for name in nb:
            rows[name].append(binned[name])
        units.append({"id": c, "kind": "cell", "label": c, "native_res": natives[c]})
    raw.clear()

    if a.groups == "clades" and os.path.exists(os.path.join(pdir, "clades.json")):
        cj = json.load(open(os.path.join(pdir, "clades.json")))
        idx = {c: i for i, c in enumerate(have)}
        groups = [(g["id"], g.get("label") or g["id"], g.get("cells") or []) for g in cj.get("clades", [])]
        groups += [(f"named:{g['name']}", g["name"], g.get("cells") or []) for g in cj.get("named_groups", [])]
        for gid, label, members in groups:
            mi = [idx[m] for m in members if m in idx]
            if len(mi) < a.min_group_cells:
                continue
            for name in nb:
                rows[name].append(group_mean([rows[name][i] for i in mi]))
            units.append({"id": gid, "kind": "group", "label": label, "n_cells": len(mi), "native_res": base,
                          "source": f"mean CN of {len(mi)} cells (server-side)"})

    if a.groups == "clone" and clone:
        idx = {c: i for i, c in enumerate(have)}
        order = []
        for c in have:
            g = clone.get(c)
            if g is not None and g not in order:
                order.append(g)
        for g in order:
            mi = [idx[c] for c in have if clone.get(c) == g]
            if len(mi) < a.min_group_cells:
                continue
            for name in nb:
                rows[name].append(group_mean([rows[name][i] for i in mi]))
            units.append({"id": f"clone:{g}", "kind": "group", "label": g, "n_cells": len(mi), "native_res": base,
                          "source": f"mean CN of {len(mi)} units (server-side)"})

    matrices = {name: np.vstack(rows[name]) for name in nb}
    out_dir = os.path.join(a.out, a.patient, "cov_tiles")
    index = write_tiles(out_dir, layout, units, matrices, res_list, a.genome)
    print(json.dumps({"patient": a.patient, "units": len(units), "cells": len(have),
                      "groups": len(units) - len(have), "resolutions": [(r["res"], r["bytes"]) for r in index["resolutions"]]}))


if __name__ == "__main__":
    main()
