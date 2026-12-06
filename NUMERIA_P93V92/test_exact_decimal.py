import json
import sys
import unittest
from fractions import Fraction

from .exact_decimal import decimal_to_int, fraction_from_text, fraction_to_text, int_to_decimal


class ExactDecimalTests(unittest.TestCase):
    def test_legacy_text_for_small_values(self):
        for value in (Fraction(0), Fraction(2, 3), Fraction(-9, 4), Fraction(7)):
            self.assertEqual(fraction_to_text(value), str(value))
            self.assertEqual(fraction_from_text(fraction_to_text(value)), value)

    def test_integer_round_trip_and_sign(self):
        values = (0, 1, -1, 10**80 + 123456789, -(10**120 + 987654321))
        for value in values:
            self.assertEqual(decimal_to_int(int_to_decimal(value)), value)

    def test_fraction_above_default_conversion_limit(self):
        # Construct exact inputs arithmetically; never convert a giant int via str().
        value = Fraction(10**6200 + 123456789, 10**5800 + 987654321)
        previous = sys.get_int_max_str_digits()
        try:
            sys.set_int_max_str_digits(640)
            text = fraction_to_text(value)
            encoded = json.dumps({"exact": text})
            self.assertIn('"exact":', encoded)
            self.assertEqual(fraction_from_text(text), value)
            self.assertEqual(sys.get_int_max_str_digits(), 640)
        finally:
            sys.set_int_max_str_digits(previous)

    def test_rejects_approximate_and_malformed_inputs(self):
        with self.assertRaises(TypeError):
            int_to_decimal(True)
        with self.assertRaises(TypeError):
            fraction_to_text(0.5)
        for text in ("", "1/2/3", "1x", "--2", "/3", "4/"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                fraction_from_text(text)


if __name__ == "__main__":
    unittest.main()
