"""Compact exact representation of the scalar Schur debit."""
from fractions import Fraction as F
from math import factorial


def encode(epsilon, cut, mu):
    epsilon, mu = F(epsilon), F(mu)
    if type(cut) is not int or not 1 <= cut <= 10000 or epsilon < 0 or mu <= 0:
        raise ValueError('invalid scalar-debit parameters')
    return {'epsilon': str(epsilon), 'pole_numerator': 9*48**2,
            'factorial_argument': 2*cut, 'factorial_power': 2,
            'tail_floor': str(mu)}


def decode(record, *, cut, mu):
    expected = encode(record['epsilon'], cut, mu)
    if record != expected:
        raise ValueError('inconsistent exact scalar descriptor')
    return F(expected['epsilon']) + F(expected['pole_numerator'], factorial(2*cut)**2)/F(mu)
