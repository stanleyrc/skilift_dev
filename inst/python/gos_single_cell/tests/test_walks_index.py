"""Unit tests for gos_sc_walks_index.py (synthetic fixtures only)."""
import json
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import gos_sc_walks_index as W  # noqa: E402


def walk(i, label, cells, curated=False, name="n1_sum1", **kw):
    w = {"id": i, "walk_id": 1, "name": name, "label": label, "circular": True, "span": 1_000_000, "n_nodes": 1,
         "genes": ["GENEA"], "driver_genes": "GENEA", "ncells": len(cells), "total_cn": sum(cells.values()), "curated": curated,
         "gene_label": label, "amp_id": None, "nodes": [{"chromosome": "7", "start": 1, "end": 1_000_000, "strand": "+", "cn": 5}],
         "junctions": [{"from": 0, "to": 0, "type": "ALT"}], "cells": cells}
    w.update(kw)
    return w


def write(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh) if not isinstance(obj, str) else fh.write(obj)


class Parse(unittest.TestCase):
    def test_parse_value_reprs(self):
        self.assertIs(W.parse_value("True"), True)
        self.assertEqual(W.parse_value("['A', 'B']"), ["A", "B"])
        self.assertEqual(W.parse_value("{'c1': 3}"), {"c1": 3})
        self.assertIsNone(W.parse_value("None"))
        self.assertEqual(W.as_list("A,B"), ["A", "B"])

    def test_copy_stats_and_hist(self):
        st = W.copy_stats({"t1": 2, "t2": 10, "n1": 4, "z": 0}, normals=frozenset({W.id_key("n1")}))
        self.assertEqual((st["n_cells"], st["n_tumor_cells"], st["total_copies"], st["median_copies"], st["max_copies"]), (3, 2, 16, 4, 10))
        self.assertEqual(sum(W.carrier_hist({"a": 1, "b": 150, "c": 0})), 2)

    def test_equals_targets(self):
        self.assertEqual(W.equals_targets("A 1 + A 2"), (["A 1", "A 2"], False))
        self.assertEqual(W.equals_targets("A 1 (same segments)"), (["A 1"], False))
        self.assertEqual(W.equals_targets("none (variant of A 1)"), ([], False))
        self.assertTrue(W.equals_targets("O 2 + O 3 joined (one molecule)")[1])

    def test_parse_nodes_via(self):
        n = W.parse_nodes("chr7:10-20(-);chr7:30-31(+) [via];chr7:40-50(+)")
        self.assertEqual([x["via"] for x in n], [False, True, False])
        self.assertEqual(n[0]["strand"], "-")

    def test_match_figure_walk(self):
        ws = [W.normalize_walk(walk("5", "A 1", {})), W.normalize_walk(walk("6", "A 2", {})), W.normalize_walk(walk("sp1_c3_k1", "sp1 X", {}))]
        self.assertEqual(W.match_figure_walk({"walk": "f", "gos_walk_id": "6"}, ws), (["6"], "same"))
        self.assertEqual(W.match_figure_walk({"walk": "T sp1 comp3 circuit1"}, ws), (["sp1_c3_k1"], "same"))
        self.assertEqual(W.match_figure_walk({"walk": "f", "equals_curated_walk": "A 1 + A 2"}, ws), (["5", "6"], "parts"))
        self.assertEqual(W.match_figure_walk({"walk": "f", "equals_curated_walk": "none"}, ws), ([], None))


class Build(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        g, s = os.path.join(self.d, "gos"), os.path.join(self.d, "share")
        self.g, self.s = g, s
        df = [
            {"pair": "PT1_v2", "entry_type": "patient", "canonical": True},
            {"pair": "PT1_v2_c1", "entry_type": "cell", "patient_id": "PT1_v2", "clone_id": "Clone1"},
            {"pair": "PT1_v2_c2", "entry_type": "cell", "patient_id": "PT1_v2", "clone_id": "Normal"},
            {"pair": "PT1_v2_c3", "entry_type": "cell", "patient_id": "PT1_v2", "clone_id": "Clone1"},
            {"pair": "PT2_a", "entry_type": "patient", "canonical": True},
            {"pair": "PT2_old", "entry_type": "patient"},
            {"pair": "PT3", "entry_type": "patient", "canonical": True},
        ]
        write(os.path.join(g, "datafiles.json"), df)
        write(os.path.join(g, "data", "PT1_v2", "walks.json"), {"format": "gos-sc-walks/1", "n_walks": 2, "cells": ["PT1_v2_c1", "PT1_v2_c2", "PT1_v2_c3"], "walks": [
            walk("10", "X 1", {"PT1_v2_c1": 4, "PT1_v2_c2": 2}, curated=True), walk("11", "X 2", {"PT1_v2_c3": 1}, name="n2_sum2")]})
        write(os.path.join(g, "data", "PT1_v2", "walks_regen_261208.json"), {"walks": [walk("r1", "X 1", {"PT1_v2_c1": 3})]})
        write(os.path.join(g, "data", "PT2_a", "walks.json"), {"walks": [walk("1", "sp1 Y", {"c": 2})]})
        write(os.path.join(g, "data", "PT2_old", "walks.json"), {"walks": [walk("7", "Z 1", {"c": 2}, curated=True)]})
        write(os.path.join(g, "data", "_cohort", "gene_spans.json"), {"genes": [{"gene": "GENEB", "chrom": "7", "start": 100, "end": 200, "coding": True}]})
        write(os.path.join(s, "curated_walks_2026-10", "walks_summary.tsv"), "tumor\twalk\tamplicon_id\tn_cells\nPT1\tX 1\ta\t2\nPT2\tZ 1\tb\t1\n")
        write(os.path.join(s, "PT1", "PT1_walks.tsv"),
              "walk\ttumor\tcircular\tnodes\tequals_curated_walk\tfigure_panel\tn_carriers\n"
              "ecX\tPT1\tTrue\tchr7:1-1000000(+)\tX 1\tFig 9a\t2\n"
              "ecNew\tPT1\tTrue\tchr7:50-300(+)\tnone\tFig 9b\t1\n"
              "Scar\tPT1\tFALSE\tchr7:1-10(+)\t\tFig 9c\t\n")
        write(os.path.join(s, "PT1", "PT1_walk_cell_copies.tsv"), "walk\tcell\tcopies\necNew\tPT1_c3\t7\n")

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_index_without_adding(self):
        idx = W.build_index(self.g, self.s, add=False, tag="000101", log=lambda *a: None)
        rows = {r["key"]: r for r in idx["rows"]}
        x1 = rows["PT1|PT1_v2|current|10"]
        self.assertEqual((x1["display_name"], x1["status"], x1["n_cells"], x1["n_tumor_cells"]), ("ecX", "curated", 2, 1))
        self.assertIn("X 1", x1["aliases"])
        self.assertEqual(rows["PT1|PT1_v2|current|11"]["status"], "unchecked")
        self.assertEqual(rows["PT1|PT1_v2|current|11"]["peel_name"], "n2_sum2")
        self.assertEqual(rows["PT1|PT1_v2|regen_261208|r1"]["walk_set"], "regen_261208")
        self.assertFalse(rows["PT1|PT1_v2|regen_261208|r1"]["linkable"])
        new = rows["PT1|share|figure|ecNew"]
        self.assertFalse(new["linkable"])
        self.assertIn("not yet added", new["link_note"])
        self.assertIn("no per-cell copies", rows["PT1|share|figure|Scar"]["link_note"])
        # curated walk missing from the canonical report is taken from the other report
        self.assertEqual(idx["source_reports"]["PT2"], ["PT2_a", "PT2_old"])
        self.assertEqual(rows["PT2|PT2_old|current|7"]["status"], "curated")
        self.assertIn("PT3", idx["summary"]["tumors_without_walks"])

    def test_add_figure_walks_add_only(self):
        p = os.path.join(self.g, "data", "PT1_v2", "walks.json")
        before = json.load(open(p))
        idx = W.build_index(self.g, self.s, add=True, tag="000101", log=lambda *a: None)
        after = json.load(open(p))
        self.assertTrue(os.path.exists(p + ".bak_000101"))
        self.assertEqual([w["id"] for w in after["walks"][:2]], [w["id"] for w in before["walks"]])
        new = after["walks"][-1]
        self.assertEqual((new["id"], new["cells"], new["genes"]), ("fig000101_ecnew", {"PT1_v2_c3": 7}, ["GENEB"]))
        row = next(r for r in idx["rows"] if r["gos_id"] == "fig000101_ecnew")
        self.assertEqual((row["status"], row["linkable"]), ("figure", True))
        # rerun is idempotent
        W.build_index(self.g, self.s, add=True, tag="000101", log=lambda *a: None)
        self.assertEqual(len(json.load(open(p))["walks"]), len(after["walks"]))


if __name__ == "__main__":
    unittest.main()
