"""Unit tests for the one-cell check of gos_sc_portrait.py (synthetic tables only)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import gos_sc_portrait as P  # noqa: E402


class OneCell(unittest.TestCase):
    def test_depends_on_one_cell(self):
        self.assertTrue(P.depends_on_one_cell([[5, 3], [10, 40]]))  # p 0.022; 0.066 with one carrier less
        self.assertFalse(P.depends_on_one_cell([[30, 5], [10, 40]]))  # far from the limit
        self.assertFalse(P.depends_on_one_cell([[2, 3], [10, 40]]))  # not significant in the first place

    def test_same_answer_for_both_directions(self):
        self.assertTrue(P.depends_on_one_cell([[3, 5], [40, 10]]))
        self.assertFalse(P.depends_on_one_cell([[0, 30], [40, 10]]))  # no negative counts


if __name__ == "__main__":
    unittest.main()
