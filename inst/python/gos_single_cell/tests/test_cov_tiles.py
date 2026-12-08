"""gos_sc_cov_tiles core functions on synthetic data (numpy only)."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import gos_sc_cov_tiles as ct  # noqa: E402

COORDS = [{"chromosome": "1", "startPoint": 1, "endPoint": 10000}, {"chromosome": "2", "startPoint": 1, "endPoint": 6000}]


class CovTilesTest(unittest.TestCase):
    def test_layout_and_native(self):
        lay = ct.genome_layout(COORDS)
        self.assertEqual(lay, [("1", 10000, 1), ("2", 6000, 10001)])
        x = np.array([1, 1001, 2001, 3001], dtype=np.float32)
        self.assertEqual(ct.native_res(x), 1000)

    def test_bin_unit_places_bins(self):
        lay = ct.genome_layout(COORDS)
        x = np.array([1, 2001, 10001, 15001], dtype=np.float64)  # chr1 bins 0, 2; chr2 bins 0, 5
        y = np.array([2.0, 3.0, 4.0, 5.0])
        b = ct.bin_unit(x, y, lay, 1000, 1000)
        self.assertEqual(b["1"].size, 10)
        self.assertEqual(b["1"][0], 2.0)
        self.assertEqual(b["1"][2], 3.0)
        self.assertTrue(np.isnan(b["1"][1]))
        self.assertEqual(b["2"][0], 4.0)
        self.assertEqual(b["2"][5], 5.0)

    def test_coarse_unit_repeats(self):
        lay = ct.genome_layout(COORDS)
        b = ct.bin_unit(np.array([1.0]), np.array([7.0]), lay, 1000, 2000)
        self.assertEqual(list(b["1"][:2]), [7.0, 7.0])
        self.assertTrue(np.isnan(b["1"][2]))

    def test_coarsen_and_group_mean(self):
        v = ct.coarsen(np.array([1, 3, np.nan, np.nan, 5], dtype=np.float32), 2)
        self.assertEqual(v[0], 2.0)
        self.assertTrue(np.isnan(v[1]))
        self.assertEqual(v[2], 5.0)
        g = ct.group_mean([np.array([1, np.nan], np.float32), np.array([3, np.nan], np.float32)])
        self.assertEqual(g[0], 2.0)
        self.assertTrue(np.isnan(g[1]))

    def test_encode(self):
        e = ct.encode([1.234, np.nan, 1e6, -1])
        self.assertEqual(list(e), [123, ct.NA, ct.NA - 1, 0])

    def test_tree_leaves(self):
        self.assertEqual(ct.tree_leaves("((a:1,b:2)n1:1,c:3);"), ["a", "b", "c"])

    def test_write_layout(self):
        lay = ct.genome_layout(COORDS)
        U = 3
        mats = {"1": np.arange(U * 10, dtype=np.float32).reshape(U, 10), "2": np.full((U, 6), 2.0, np.float32)}
        units = [{"id": f"u{i}", "kind": "cell"} for i in range(U)]
        with tempfile.TemporaryDirectory() as d:
            idx = ct.write_tiles(d, lay, units, mats, [1000, 10000])
            self.assertEqual(idx["format"], ct.FORMAT)
            r0 = idx["resolutions"][0]
            self.assertEqual([c["nchunks"] for c in r0["chroms"]], [1, 1])
            raw = np.fromfile(os.path.join(d, r0["file"]), dtype="<u2")
            self.assertEqual(raw.size, 2 * U * ct.CHUNK)
            # chunk 0 (chr1), unit 2, bin 4 = 2*10 + 4 = 24 -> 2400
            self.assertEqual(raw[0 * U * ct.CHUNK + 2 * ct.CHUNK + 4], 2400)
            self.assertEqual(raw[2 * ct.CHUNK + 10], ct.NA)  # padding past nbins
            # chunk 1 (chr2), unit 1, bin 3 -> 200
            self.assertEqual(raw[1 * U * ct.CHUNK + 1 * ct.CHUNK + 3], 200)
            r1 = idx["resolutions"][1]
            coarse = np.fromfile(os.path.join(d, r1["file"]), dtype="<u2")
            self.assertEqual(coarse[1 * ct.CHUNK + 0], round(np.mean(np.arange(10, 20)) * 100))
            self.assertEqual(json.load(open(os.path.join(d, "index.json")))["chunk_bins"], ct.CHUNK)


if __name__ == "__main__":
    unittest.main()
