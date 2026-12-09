import unittest
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from isletlink.stats import exact_rank_test,rank_rho

class SyntheticRankTests(unittest.TestCase):
    def test_reverse(self):
        self.assertAlmostEqual(rank_rho([1,2,3,4],[4,3,2,1]),-1)
    def test_exact_small_sample(self):
        self.assertAlmostEqual(exact_rank_test([1,2,3,4],[1,2,3,4]),2/24)
    def test_tied_ranks(self):
        self.assertAlmostEqual(rank_rho([1,1,3],[2,2,9]),1)
    def test_size_mismatch(self):
        with self.assertRaises(ValueError): rank_rho([1,2],[1,2,3])
