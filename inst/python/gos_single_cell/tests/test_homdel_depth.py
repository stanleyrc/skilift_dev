"""Unit tests for gos_sc_homdel_depth.py (synthetic cells only)."""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import gos_sc_homdel_depth as H  # noqa: E402

T = [f"t{i}" for i in range(10)]
row = lambda gene, ids, **k: dict({"gene": gene, "vartype": "HOMDEL", "type": "SCNA", "cell_ids": ",".join(ids), "n_cells": len(ids)}, **k)
flat = lambda copies, kb=50, cells=T: {c: (copies, copies, kb) for c in cells}



def read(f):
    with open(f) as fh:
        return fh.read()


def write(f, x):
    with open(f, "w") as fh:
        fh.write(x)


class Rule(unittest.TestCase):
    def test_verdict(self):
        self.assertEqual([H.verdict(*x) for x in ((0.02, 50), (1.0, 50), (0.4, 50), (0.0, 5), (None, 0), (float("nan"), 50))], [True, False, None, None, None, None])

    def test_one_copy_called_zero_is_removed(self):
        ev, gone, s = H.fix_events([row("A", T[:6])], {"A": flat(1.0)}, T)
        self.assertEqual((ev, len(gone), s[0]["refuted"], s[0]["after"]), ([], 1, 6, 0))

    def test_deletion_the_graph_misses_is_added(self):
        ev, _, s = H.fix_events([row("A", T[:2])], {"A": flat(0.03)}, T)
        self.assertEqual((ev[0]["n_cells"], ev[0]["cells"], ev[0]["cell_fraction"], s[0]["added"]), (10, "10/10", 1.0, 8))

    def test_no_data_is_neither(self):
        ev, gone, s = H.fix_events([row("A", T[:6])], {"A": flat(0.0, kb=3)}, T)
        self.assertEqual((ev, len(gone), s[0]["no_call"], s[0]["refuted"]), ([], 1, 6, 0))
        _, _, s = H.fix_events([row("B", T[:2])], {}, T)  # gene absent from the depth table
        self.assertEqual((s[0]["no_call"], s[0]["not_measured"], s[0]["added"]), (0, 2, 0))

    def test_dropout_in_few_cells_adds_nothing(self):
        d = {"A": dict(flat(1.0), **flat(0.0, cells=T[:4]))}
        self.assertEqual(H.fix_events([], d, T, {"A": row("A", [])})[0], [])
        many = [f"m{i}" for i in range(100)]
        d = {"A": dict(flat(1.0, cells=many), **flat(0.0, cells=many[:9]))}
        self.assertEqual(H.fix_events([], d, many, {"A": row("A", [])})[0], [])

    def test_deletion_of_part_of_a_gene_stays_but_is_not_added(self):
        d = {"A": {c: (0.7, 0.02, 300) for c in T}}
        _, _, s = H.fix_events([row("A", T[:6])], d, T)
        self.assertEqual((s[0]["after"], s[0]["refuted"], s[0]["added"]), (6, 0, 0))

    def test_part_of_a_gene_in_a_long_empty_stretch_is_added_from_five_cells(self):
        many = [f"m{i}" for i in range(200)]
        for n, want in ((4, 0), (5, 5)):  # far below 10% of the tumor
            d = {"A": {c: (0.9, 0.0, 280, 0.0 if i < n else None, None) for i, c in enumerate(many)}, }
            ev, _, s = H.fix_events([], d, many, {"A": row("A", [])})
            self.assertEqual(sum(e["n_cells"] for e in ev), want)
        ev, _, s = H.fix_events([row("A", ["m0", "m9"])], d, many)  # with a row: m0 counts to the five, m9 stays on min_copies
        self.assertEqual((ev[0]["n_cells"], s[0]["added"]), (6, 4))
        self.assertEqual(H.fix_events([], {"A": {c: (0.9, 0.0, 280, 0.3, 0.0) for c in many}}, many, {"A": row("A", [])})[0], [])  # not empty; an edge piece never adds

    def test_columns_of_the_depth_table(self):
        with tempfile.TemporaryDirectory() as r:
            f = os.path.join(r, "d.tsv")
            write(f, "pair\tgene\tcopies\tmin_copies\tusable_kb\tstretch_copies\tedge_copies\na\tA\t1\t0.9\t90\t\t0.1\nb\tA\t1\t0.9\t90\t0.05\t\nc\tA\t1\t0.9\t90\t\t\n")
            self.assertEqual(H.read_depth(f)["A"], {"a": (1, .9, 90, None, .1, None, None, None, False), "b": (1, .9, 90, .05, None, None, None, None, False), "c": (1, .9, 90, None, None, None, None, None, False)})

    def test_call_and_part(self):
        P, Q = "partial, exon 1 of 9", ""
        d = {"A": {c: (0.8, 0.6, 90, None, None, {"t0": "yes", "t1": "yes", "t2": "yes", "t3": "no"}.get(c), {"t0": P, "t1": P, "t2": Q}.get(c)) for c in T}}
        d["A"]["t3"] = (0.0, 0.0, 90, None, None, "no", None)
        ev, _, s = H.fix_events([row("A", ["t3"])], d, T)
        self.assertEqual((ev[0]["cell_ids"], ev[0]["Variant"], ev[0]["partial_cells"], s[0]["added"], s[0]["no_call"]), ("t0,t1,t2", "HOMDEL (2 cells: partial, exon 1 of 9; 1 cell: whole gene)", 2, 3, 1))
        a = {"gene": "A", "vartype": "HOMDEL", "Variant": "HOMDEL"}
        self.assertEqual(H.fix_cell([], "t0", ev, d, {"A": a})[0]["Variant"], "HOMDEL (partial, exon 1 of 9)")
        self.assertEqual(H.fix_cell([], "t2", ev, d, {"A": a})[0]["Variant"], "HOMDEL")
        self.assertEqual((H.fix_cell([a], "t5", ev, d, {"A": a}), H.fix_cell([a], "t3", ev, d, {"A": a})), ([], []))
        self.assertEqual(H.fix_tsg({"cells": T, "genes": {"A": [2] * 3 + [4] + [2] * 6}}, d)["genes"]["A"], [4] * 3 + [-1] + [2] * 6)
        many = {"A": {c: (0.0, 0.0, 90, None, None, "no" if c == "t9" else None, None) for c in T}}  # recurrent on the whole gene, but not in a cell with the call "no"
        self.assertEqual(H.fix_events([], many, T, {"A": row("A", [])})[0][0]["n_cells"], 9)

    def test_support_and_headline(self):
        P, R, S, U = "partial, exon 1 of 9", "ends joined by reads", "same ends in 2 cells, no reads join them", "one cell"
        cell = lambda support, headline=False, part=None: (0.0, 0.0, 90, None, None, None if support == U else "yes", part, support, headline)
        a = {"gene": "A", "vartype": "HOMDEL", "Variant": "HOMDEL"}
        d = {"t0": cell(U), "t1": cell(U), "t2": cell(R, True), "t3": cell(U, part=P), "t4": cell(S), "t5": cell(S, part=P), "t6": cell(R, True, P), "n1": cell(U)}
        got = lambda *ids: H.fix_events([row("A", list(ids), cells="1/50")], {"A": {c: d[c] for c in ids}}, T)[0][0]
        for ids, want in ((["t0"], "one cell, unconfirmed"), (["n1"], "one cell, unconfirmed"), (["t0", "t1"], "2 cells, each unconfirmed"), (["t2"], R), (["t6"], R + ", " + P),
                          (["t3"], "one cell, unconfirmed, " + P), (["t0", "t2"], "1 cell: " + R + ", whole gene; 1 cell: unconfirmed, whole gene"),
                          (["t0", "t1", "t5"], "2 cells: each unconfirmed, whole gene; 1 cell: " + S + ", " + P)):
            self.assertEqual(got(*ids)["Variant"], f"HOMDEL ({want})")
        self.assertEqual([got(*i)["headline_cells"] for i in (["t0"], ["t2"], ["t4", "t2"])], [0, 1, 1])
        self.assertEqual((got("t0", "t1", "t2")["unconfirmed_cells"], got("t3", "t2")["partial_cells"]), (2, 1))
        self.assertIsNone(H.headline_row(got("t0", "t4")))
        linked = "reads link the ends, not as a simple deletion, one cell, unconfirmed"
        e = H.fix_events([row("A", ["t0"])], {"A": {"t0": cell(linked)}}, T)[0][0]
        self.assertEqual((e["Variant"], e["unconfirmed_cells"], e["headline_cells"]), (f"HOMDEL ({linked})", 1, 0))
        self.assertEqual(H.headline_row(got("t2")), got("t2"))
        h = H.headline_row(got("t0", "t2", "t5", "t6"))
        self.assertEqual((h["cell_ids"], h["n_cells"], h["cells"], h["deleted_part"], h["partial_cells"], "unconfirmed_cells" in h), ("t2,t6", 2, "2/10", "1 cell: whole gene; 1 cell: partial, exon 1 of 9", 1, False))
        amp, old = {"gene": "B", "vartype": "AMP"}, row("C", ["t1"])  # other rows, and a table without the column, are left alone
        self.assertEqual(H.headline_rows([amp, old, got("t0")]), [amp, old])
        self.assertNotIn("headline_cells", H.fix_events([row("A", ["t0"])], {"A": {"t0": (0.0, 0.0, 90)}}, T)[0][0])
        self.assertEqual(H.fix_events([row("A", ["t2", "t9"])], {"A": {"t2": d["t2"]}}, T)[0][0]["headline_cells"], 1)  # a cell that was not measured has no support
        self.assertEqual(H.fix_events([row("A", ["t2", "t9"])], {"A": {"t2": d["t2"]}}, T)[0][0]["Variant"], f"HOMDEL (1 cell: {R}, whole gene; 1 cell: not measured, whole gene)")
        self.assertEqual(H.fix_cell([a], "t9", [], {"A": {"t2": d["t2"]}})[0]["Variant"], "HOMDEL (not measured)")
        self.assertEqual([H.fix_cell([a], c, [row("A", ["t0", "t2"])], {"A": d})[0]["Variant"] for c in ("t0", "t2")], ["HOMDEL (one cell, unconfirmed)", f"HOMDEL ({R})"])

    def test_row_without_a_class(self):
        u = lambda ids, **k: dict({"gene": "A", "type": "SCNA", "vartype": "", "Variant": "", "segment_cn": 0, "cell_ids": ",".join(ids)}, **k)
        d = {"A": {"t0": (0.0, 0.0, 90), "t1": (1.0, 0.9, 90), "t2": (2.1, 1.9, 90), "t3": (0.0, 0.0, 90)}}
        ev, _, _ = H.fix_events([u(["t0", "t1", "t2"])], d, T)
        self.assertEqual([(e["vartype"], e["cell_ids"], e["n_cells"], str(e["segment_cn"])) for e in ev], [("HOMDEL", "t0", 1, "0"), ("LOSS", "t1", 1, "1")])
        ev, _, _ = H.fix_events([row("A", ["t3"]), u(["t0"]), u(["t2"])], d, T)  # joins the row of the gene
        self.assertEqual([(e["vartype"], e["cell_ids"]) for e in ev], [("HOMDEL", "t0,t3")])
        self.assertEqual([H.fix_cell([u([])], c, ev, d)[0:1] and H.fix_cell([u([])], c, ev, d)[0]["vartype"] for c in ("t0", "t1", "t2")], ["HOMDEL", "LOSS", []])
        other = {"gene": "A", "type": "SCNA", "vartype": "", "segment_cn": 7}
        self.assertEqual(H.fix_cell([other], "t1", ev, d), [other])

    def test_segment_size_of_refuted_cells_is_dropped(self):
        size = dict(broad_cn0=True, cn0_segment_mb_median=83.2, cn0_cells_measured=1)
        d = {"A": {c: (0.8, 0.6, 90, None, None, "yes" if c == "t0" else None) for c in T}}
        ev = H.fix_events([row("A", ["t5"], **size)], d, T)[0][0]
        self.assertEqual((ev["cell_ids"], "broad_cn0" in ev, "cn0_segment_mb_median" in ev), ("t0", False, False))
        d["A"]["t5"] = (0.1, 0.1, 90, None, None, None)
        self.assertTrue(H.fix_events([row("A", ["t5"], **size)], d, T)[0][0]["broad_cn0"])
        d["A"]["t5"] = (0.1, 0.1, 90, None, None, "yes", "partial, exon 1 of 9")
        self.assertNotIn("broad_cn0", H.fix_events([row("A", ["t5"], **size)], d, T)[0][0])

    def test_empty_piece_past_the_end_of_the_gene_keeps_a_call(self):
        d = {"A": {"t0": (1.0, 0.8, 90, None, 0.1), "t1": (1.0, 0.8, 90, None, 0.4), "t2": (0.0, 0.0, 14, None, 0.0), "t3": (0.0, 0.0, 14, None, None)}}
        ev, _, s = H.fix_events([row("A", T[:4])], d, T)
        self.assertEqual((ev[0]["cell_ids"], s[0]["refuted"], s[0]["no_call"]), ("t0,t2", 1, 1))
        self.assertEqual(H.fix_cell([{"gene": "A", "vartype": "HOMDEL"}], "t0", [], d), [{"gene": "A", "vartype": "HOMDEL"}])

    def test_new_row_and_other_rows(self):
        amp = {"gene": "B", "vartype": "AMP", "cell_ids": "t1"}
        ev, _, _ = H.fix_events([amp], {"A": flat(0.0)}, T, {"A": row("A", [], role="x")})
        self.assertEqual((ev[0], ev[1]["gene"], ev[1]["n_cells"], ev[1]["role"]), (amp, "A", 10, "x"))

    def test_normal_carriers_are_not_counted(self):
        ev, _, _ = H.fix_events([row("A", T[:6] + ["n1"])], {"A": flat(0.0, cells=T + ["n1"])}, T)
        self.assertEqual((ev[0]["n_cells"], ev[0]["n_normal_cells"]), (10, 1))

    def test_tsg_codes(self):
        p = {"cells": T + ["n1"], "normal": [0] * 10 + [1], "genes": {"A": [4, 4, 4] + [2] * 7 + [0], "B": [2] * 10 + [0]}}
        d = {"A": dict(flat(1.0), t1=(2.0, 2.0, 50), t2=(0.0, 0.0, 3)), "B": flat(0.0)}
        g = H.fix_tsg(p, d)["genes"]
        self.assertEqual(g["A"], [2, -1, -1] + [2] * 7 + [0])
        self.assertEqual(g["B"], [4] * 10 + [0])

    def test_aligned_trees_use_the_same_rule(self):
        import gos_sc_cohort_evolution as E
        row_ = {c: i for i, c in enumerate(T)}
        car = {"CDKN2A del": {0, 1}, "TP53 del": {0, 1, 2}, "EGFR amp": {3}}
        E.homdel_by_depth(car, row_, {"CDKN2A": flat(0.0), "TP53": flat(1.0)})
        genes = {g for g, v in E.FOCAL_GENES.items() if v[3] == "del"}
        self.assertEqual(car["CDKN2A del"], set(range(10)))
        self.assertEqual(car["TP53 del"], set() if "TP53" in genes else {0, 1, 2})
        self.assertEqual(car["EGFR amp"], {3})

    def test_portrait_counts_only_deleted_cells_as_deleted(self):
        import types
        import gos_sc_portrait as Q
        codes = {f"c{i}": 4 if i < 90 else 2 for i in range(98)}  # 90 deleted, 8 with a one-copy loss, 2 cells without a code
        inp = types.SimpleNamespace(tsg_codes=lambda p, g: codes, aligned={"patients": {"P": {"n_tumour": 100}}}, events={}, sub={"hits": []})
        text = Q.gene_alteration(inp, "P", "PTEN", [])[1]
        self.assertIn("homozygous deletion in 90% of tumour cells (90/100 cells; truncal); loss of one copy in 8 more", text)

    def test_cell_that_was_not_measured_keeps_its_call(self):
        d = {"A": flat(1.0, cells=T[:5])}
        ev, _, s = H.fix_events([row("A", T[:7])], d, T)
        self.assertEqual(ev[0]["cell_ids"], ",".join(T[5:7]))
        self.assertEqual((s[0]["not_measured"], s[0]["refuted"], s[0]["no_call"]), (2, 5, 0))
        self.assertEqual(H.fix_events([row("Z", T[:2])], d, T)[0][0]["cell_ids"], ",".join(T[:2]))

    def test_cell_file_is_decided_by_the_reads_of_the_cell(self):
        amp = {"gene": "EGFR", "vartype": "AMP"}
        a, b = {"gene": "A", "vartype": "HOMDEL"}, {"gene": "B", "vartype": "HOMDEL"}
        pat = [row("B", ["c1"]), row("A", ["c2"])]
        d = {"A": {"c1": (1.0, 1.0, 50), "c2": (0.0, 0.0, 50), "c3": (0.0, 0.0, 50), "c4": (0.4, 0.4, 50)}, "B": {"c1": (0.0, 0.0, 50)}}
        self.assertEqual(H.fix_cell([amp, a], "c1", pat, d, {"B": b}), [amp, dict(b, id="c1", sample="c1")])  # not empty; added
        self.assertEqual(H.fix_cell([amp, a], "c2", pat, d, {"B": b}), [amp, a])
        self.assertEqual(H.fix_cell([amp, a], "c3", pat, d, {"B": b}), [amp, a])  # empty, although the patient file does not name it
        self.assertEqual(H.fix_cell([amp, a], "c4", pat, d, {"B": b}), [amp])  # no call
        self.assertEqual(H.fix_cell([amp, a], "c5", pat, d, {"B": b}), [amp, a])  # not measured

    def test_deletion_only_in_the_cell_file_reaches_the_patient_file(self):
        d = {"A": dict(flat(1.0), t0=(0.0, 0.0, 50), t1=(0.0, 0.0, 50))}
        ev, _, s = H.fix_events([row("A", T[:1])], d, T, own={"A": ["t0", "t1", "t2", "zz"]})
        self.assertEqual((ev[0]["cell_ids"], s[0]["before"], s[0]["own_file"], s[0]["after"]), ("t0,t1", 1, 1, 2))
        ev, _, s = H.fix_events([], d, T, {"A": row("A", [])}, own={"A": ["t1", "t2"]})
        self.assertEqual((ev[0]["cell_ids"], ev[0]["cells"]), ("t1", "1/10"))

    def test_report_without_a_patient_file(self):
        with tempfile.TemporaryDirectory() as r:
            data, out = os.path.join(r, "web", "data"), os.path.join(r, "stage")
            for c in T:
                os.makedirs(os.path.join(data, c))
                write(os.path.join(data, c, "filtered.events.json"), json.dumps([{"gene": "A", "vartype": "HOMDEL"}]))
            write(os.path.join(r, "web", "datafiles.json"), json.dumps([{"entry_type": "cell", "patient_id": "P", "pair": c, "clone_id": "Clone 1"} for c in T]))
            dep = os.path.join(r, "d.tsv")
            write(dep, "pair\tgene\tcopies\tmin_copies\tusable_kb\n" + "".join(f"{c}\tA\t{x}\t{x}\t50\n" for c, x in zip(T, [0.0] + [1.0] * 9)))
            with contextlib.redirect_stdout(io.StringIO()):
                H.main(["--data", data, "--depth", dep, "--out", out])
            self.assertFalse(os.path.exists(os.path.join(out, "P")))
            self.assertFalse(os.path.exists(os.path.join(out, "t0")))  # stays as it is
            self.assertEqual([json.loads(read(os.path.join(out, c, "filtered.events.json"))) for c in T[1:]], [[]] * 9)

    def test_main_writes_only_to_staging(self):
        with tempfile.TemporaryDirectory() as r:
            data, out = os.path.join(r, "web", "data"), os.path.join(r, "stage")
            os.makedirs(os.path.join(data, "P1_v2")), os.makedirs(os.path.join(data, "_cohort"))
            write(os.path.join(r, "web", "datafiles.json"), json.dumps([{"entry_type": "cell", "patient_id": "P1_v2", "pair": c, "clone_id": "Clone 1"} for c in T]))
            f = os.path.join(data, "P1_v2", "filtered.events.json")
            write(f, json.dumps([row("A", T[:6])]))
            before = read(f)
            dep = os.path.join(r, "d.tsv")
            write(dep, "pair\tgene\tcopies\tmin_copies\tusable_kb\n" + "".join(f"{c}\tA\t1.0\t0.9\t50\n" for c in T))
            H.main(["--data", data, "--depth", dep, "--out", out])
            self.assertEqual(read(f), before)
            self.assertEqual(json.loads(read(os.path.join(out, "P1_v2", "filtered.events.json"))), [])
            with self.assertRaises(SystemExit):
                with contextlib.redirect_stderr(io.StringIO()):
                    H.main(["--data", data, "--depth", dep, "--out", os.path.join(data, "x")])


class TumorList(unittest.TestCase):
    def test_every_version_of_a_report_gives_the_same_count(self):
        from pathlib import Path
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        tmp_path = Path(tmp.name)
        d = tmp_path / "gos" / "data"
        recs, depth = [], ["pair\tgene\tcopies\tmin_copies\tusable_kb"]
        for rep, n in (("P1", 10), ("P1_v2", 13), ("Q", 10)):
            cells = [f"{rep}_c{i}" for i in range(n)]
            (d / rep).mkdir(parents=True)
            recs += [{"pair": c, "patient_id": rep, "entry_type": "cell", "clone_id": "Unassigned"} for c in cells]
            depth += [f"{c}\tGENE1\t0\t0\t100" for c in cells]
            row = {"gene": "GENE1", "type": "SCNA", "vartype": "HOMDEL", "cell_ids": ",".join(cells[:6]), "n_cells": 6, "cells": "6/30"}
            (d / rep / "filtered.events.json").write_text(json.dumps([row]))
        (d / ".." / "datafiles.json").write_text(json.dumps(recs))
        (tmp_path / "depth.tsv").write_text("\n".join(depth) + "\n")
        (tmp_path / "tumor").write_text("\n".join(f"{r}_c{i}" for r in ("P1", "P1_v2") for i in range(10)))
        with contextlib.redirect_stdout(io.StringIO()):
            H.main(["--data", str(d), "--depth", str(tmp_path / "depth.tsv"), "--out", str(tmp_path / "out"), "--tumor", str(tmp_path / "tumor")])
        rows = {r: json.loads((tmp_path / "out" / r / "filtered.events.json").read_text())[0] for r in ("P1", "P1_v2", "Q")}
        self.assertEqual({r: e["cells"] for r, e in rows.items()}, {"P1": "10/10", "P1_v2": "10/10", "Q": "10/30"})
        self.assertEqual({e["n_normal_cells"] for e in rows.values()}, {0})


if __name__ == "__main__":
    unittest.main()
