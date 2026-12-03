import unittest
from unittest.mock import patch
from fractions import Fraction
from flint import arb,ctx
from .progress import localized_columns,diagonal_penalty
class TestBoundary(unittest.TestCase):
    def test_crossing(self):
        with patch("NUMERIA_P93V82.progress._gram",return_value="gram") as g:
            self.assertEqual(localized_columns([],800,Fraction(3,2),400),"gram")
            g.assert_called_once_with([],600,Fraction(3,2),400)
    def test_above(self):
        with patch("NUMERIA_P93V82.progress._gram") as g:
            self.assertIsNone(localized_columns([],800,Fraction(3,2),600))
            g.assert_not_called()
    def test_below(self):
        with patch("NUMERIA_P93V82.progress._gram",return_value="gram") as g:
            self.assertEqual(localized_columns([],600,Fraction(3,2),400),"gram")
            g.assert_called_once_with([],600,Fraction(3,2),400)
    def test_diagonal(self):
        with ctx.workprec(512):
            o={"localization_cap_exact":"71/40"}
            self.assertEqual(diagonal_penalty(599,o),arb(0))
            self.assertTrue(diagonal_penalty(600,o).contains(arb(71)/40))
            self.assertTrue(diagonal_penalty(999,o).contains(arb(71)/40))
if __name__=="__main__":unittest.main()
