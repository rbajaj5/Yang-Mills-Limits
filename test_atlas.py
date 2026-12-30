"""Check the atlas against the source tables without importing Matplotlib."""
import json
import unittest
from itertools import permutations
from math import exp

import plot_atlas as atlas


class AtlasTests(unittest.TestCase):
    def test_published_data_and_images(self):
        pinned = json.loads(atlas.read('plot-data.json'))
        images = pinned.pop('png_sha256')
        self.assertEqual(pinned, atlas.evidence(), 'Rebuild after reviewing changed inputs')
        self.assertEqual(set(images), {'limit-atlas.png', 'finite-rank.png'})
        for name, expected in images.items():
            self.assertEqual(atlas.digest((atlas.ROOT / name).read_bytes()), expected)

    def test_six_orders_and_unresolved_cases(self):
        orders = atlas.ORDERS
        self.assertCountEqual(orders, map(''.join, permutations('SMR')))
        rows = atlas.su_rows(atlas.read('SU.md'))
        gaps = [{code for code, known in zip(orders, row['covered']) if not known}
                for row in rows]
        self.assertEqual(gaps, [set(), set(), {'MRS', 'RSM', 'RMS'}, {'MSR', 'MRS'}])
        for code, value in zip(orders, atlas.determinant_row()):
            self.assertAlmostEqual(value, 0 if code[0] == 'S' else exp(-3/4), places=8)

    def test_reject_ambiguous_status_or_reordered_heading(self):
        text = atlas.read('SU.md')
        for altered in (text.replace('| ✓ |', '| ? |', 1),
                        text.replace('SMR | SRM', 'SRM | SMR', 1)):
            with self.assertRaises(ValueError):
                atlas.su_rows(altered)
