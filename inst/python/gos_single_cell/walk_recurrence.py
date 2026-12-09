"""Walk-level filters shared by the gOS cohort walks index and the walks bundle tables.

pass_filter (user rule, 12-09): PASS = max copies in any cell >= 10 AND total copies over cells >= 20 AND footprint >= 100 kb.
recurrent_filter (user rule, 12-09): FAIL when a walk has <= 1 carrier cell ("single cell"), or when it is a cell-specific
variant of a larger walk of the same set: another walk with MORE carriers whose junction Jaccard AND bp Jaccard with it are
both >= 0.8 ("variant of <walk_id>"). Jaccards follow the reference comparison (20_compare.R): reference-adjacent same-strand
pieces merged within 1 kb, pieces < 1 kb dropped, merged again; junctions = consecutive pieces (plus the closing one of a
circle), matched within 1 kb in either orientation; bp Jaccard over the union of pieces.
Walks are dicts with "id", "circular", "nodes" [{chromosome, start, end, strand}], and carriers / copies fields.
"""
from collections import defaultdict

TOL = 1000
MIN_PIECE = 1000
PASS_RULE = {"min_max": 10, "min_total": 20, "min_span_kb": 100}
RECURRENT_RULE = {"min_carriers": 2, "jaccard": 0.8}


def _num(x, default=0.0):
    try:
        v = float(x)
        return v if v == v else default
    except (TypeError, ValueError):
        return default


def _truthy(x):
    return x is True or str(x).lower() in ("true", "1", "yes")


def pass_filter(max_copies, total_copies, span_kb, rule=PASS_RULE):
    why = [m for m, bad in (("max < 10", _num(max_copies) < rule["min_max"]), ("total < 20", _num(total_copies) < rule["min_total"]),
                            ("span < 100 kb", _num(span_kb) < rule["min_span_kb"])) if bad]
    return ("FAIL" if why else "PASS"), "; ".join(why)


def _pieces(nodes):
    out = []
    for n in nodes or []:
        s, e = int(_num(n.get("start"))), int(_num(n.get("end")))
        out.append([str(n.get("chromosome")), min(s, e), max(s, e), n.get("strand") or "+"])
    return out


def _merge_adj(n, circular):
    if len(n) < 2:
        return n
    out = [list(n[0])]
    for c, s, e, st in n[1:]:
        a = out[-1]
        if a[0] == c and a[3] == st and ((st == "+" and abs(s - a[2] - 1) <= TOL) or (st == "-" and abs(a[1] - e - 1) <= TOL)):
            a[1], a[2] = min(a[1], s), max(a[2], e)
        else:
            out.append([c, s, e, st])
    if circular and len(out) > 1:
        a, b = out[-1], out[0]
        if a[0] == b[0] and a[3] == b[3] and ((a[3] == "+" and abs(b[1] - a[2] - 1) <= TOL) or (a[3] == "-" and abs(a[1] - b[2] - 1) <= TOL)):
            b[1], b[2] = min(a[1], b[1]), max(a[2], b[2])
            out.pop()
    return out


def simplify(nodes, circular):
    n = _merge_adj(_pieces(nodes), circular)
    n = [p for p in n if p[2] - p[1] + 1 >= MIN_PIECE]
    return _merge_adj(n, circular)


def junctions(n, circular):
    k = len(n)
    if k == 0:
        return []
    idx = [(i, (i + 1) % k) for i in range(k)] if circular else [(i, i + 1) for i in range(k - 1)]
    out = []
    for i, j in idx:
        a, b = n[i], n[j]
        out.append((a[0], a[2] if a[3] == "+" else a[1], "R" if a[3] == "+" else "L",
                    b[0], b[1] if b[3] == "+" else b[2], "L" if b[3] == "+" else "R"))
    return out


def _jhit(x, y):
    return (x[0] == y[0] and abs(x[1] - y[1]) <= TOL and x[2] == y[2] and x[3] == y[3] and abs(x[4] - y[4]) <= TOL and x[5] == y[5]) or \
           (x[0] == y[3] and abs(x[1] - y[4]) <= TOL and x[2] == y[5] and x[3] == y[0] and abs(x[4] - y[1]) <= TOL and x[5] == y[2])


def junction_jaccard(ja, jb):
    if not ja and not jb:
        return None
    m1 = sum(1 for x in ja if any(_jhit(x, y) for y in jb))
    m2 = sum(1 for x in jb if any(_jhit(x, y) for y in ja))
    m = (m1 + m2) / 2
    return m / (len(ja) + len(jb) - m)


def reduce_iv(n):
    by = defaultdict(list)
    for c, s, e, _ in n:
        by[c].append((s, e))
    out = {}
    for c, iv in by.items():
        iv.sort()
        r = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= r[-1][1] + 1:
                r[-1][1] = max(r[-1][1], e)
            else:
                r.append([s, e])
        out[c] = r
    return out


def _len(r):
    return sum(e - s + 1 for iv in r.values() for s, e in iv)


def bp_jaccard(ra, rb):
    inter = 0
    for c, ia in ra.items():
        ib = rb.get(c)
        if not ib:
            continue
        i = j = 0
        while i < len(ia) and j < len(ib):
            lo, hi = max(ia[i][0], ib[j][0]), min(ia[i][1], ib[j][1])
            if lo <= hi:
                inter += hi - lo + 1
            if ia[i][1] < ib[j][1]:
                i += 1
            else:
                j += 1
    u = _len(ra) + _len(rb) - inter
    return inter / u if u else 0.0


def recurrent_filter(walks, carriers_key="ncells", rule=RECURRENT_RULE):
    """{walk id: (PASS/FAIL, reason, best variant-of id or '', junction jaccard, bp jaccard)} for one tumor's walk set."""
    info = []
    for w in walks:
        circ = _truthy(w.get("circular"))
        n = simplify(w.get("nodes"), circ)
        info.append({"id": str(w["id"]), "n": int(_num(w.get(carriers_key))), "j": junctions(n, circ), "r": reduce_iv(n)})
    out = {}
    for a in info:
        why, best = [], None
        if a["n"] < rule["min_carriers"]:
            why.append("single cell" if a["n"] == 1 else "no carrier cells")
        for b in info:
            if b is a or b["n"] <= a["n"] or not (set(a["r"]) & set(b["r"])):
                continue
            bj = bp_jaccard(a["r"], b["r"])
            if bj < rule["jaccard"]:
                continue
            jj = junction_jaccard(a["j"], b["j"])
            if jj is not None and jj >= rule["jaccard"] and (best is None or b["n"] > best[0]["n"]):
                best = (b, jj, bj)
        if best:
            why.append(f"variant of {best[0]['id']}")
        out[a["id"]] = ("FAIL" if why else "PASS", "; ".join(why), best[0]["id"] if best else "",
                        round(best[1], 3) if best else None, round(best[2], 3) if best else None)
    return out
