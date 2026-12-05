"""Directed int64 phase reduction and Hilbert–Schmidt caps for the 23 window."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

from flint import arb, ctx
import numpy as np

from NUMERIA_P93V81.localization import (
    CROSS_SCALE, KERNEL_SCALE, LUT_SCALE, MASS_SCALE, PHASE_SCALE, PI_LO, _endpoint,
)


ENDPOINT = 16 * 21_000_000
WIDTH_LOW = F(1567, 1000)
WIDTH_HIGH = F(1568, 1000)
MAX_INT64 = (1 << 63) - 1
TABLE_LAST = 2048
TABLE_STEP = PHASE_SCALE // LUT_SCALE
PAIR_SHIFT = 24
PAIR_UNIT = 1 << PAIR_SHIFT


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ceil(value):
    return -(-value.numerator // value.denominator)


@lru_cache(maxsize=1)
def lookup_values():
    values = []
    for index in range(TABLE_LAST + 1):
        x = F(index, LUT_SCALE)
        upper = min(F(1), x - x**3/6 + x**5/120) if x <= F(3, 2) else F(1)
        values.append(ceil(KERNEL_SCALE*upper))
    return tuple(values)


class PhaseUpper:
    """Return ceil-scaled bounds on |sin(a x)/x| for x∈[d,d+2]/16."""

    def __init__(self, width, max_cell_endpoint):
        width = F(width)
        require(WIDTH_LOW < width < WIDTH_HIGH, "23-window half-width premise")
        require(type(max_cell_endpoint) is int and 2 <= max_cell_endpoint <= ENDPOINT,
                "23-window support endpoint premise")
        self.max_distance = 2 * max_cell_endpoint
        scaled_a = width * PHASE_SCALE / 32
        self.a_lower = scaled_a.numerator // scaled_a.denominator
        self.a_error = ceil(scaled_a) - self.a_lower
        with ctx.workprec(128):
            pi = arb.pi()
            require(PI_LO < _endpoint(pi.lower()) and F(3, 2) < _endpoint((pi/2).lower()),
                    "pi lower premise and sine monotonicity")
            pi_lo = _endpoint((pi*PHASE_SCALE).lower())
            self.pi_lower = pi_lo.numerator // pi_lo.denominator
            self.pi_error = ceil(_endpoint((pi*PHASE_SCALE).upper())) - self.pi_lower

        center = 2*self.max_distance+2
        phase = center*self.a_lower
        rounded = phase+self.pi_lower//2
        multiple = rounded//self.pi_lower
        radius = center*self.a_error + multiple*self.pi_error + 2*(self.a_lower+self.a_error)
        reduced = (self.pi_lower+1)//2 + radius + TABLE_STEP-1
        self.integer_caps = {
            "distance": self.max_distance, "center": center, "phase": phase,
            "rounded_phase": rounded, "multiple": multiple, "multiple_pi": multiple*self.pi_lower,
            "radius": radius, "reduced_with_table_rounding": reduced,
            "scaled_kernel_numerator": 16*KERNEL_SCALE+self.max_distance-1,
        }
        require(0 < self.a_lower and 0 <= self.a_error <= 1 and 0 < self.pi_lower
                and 0 <= self.pi_error <= 2 and max(self.integer_caps.values()) <= MAX_INT64,
                "phase arithmetic exceeds int64 budget")
        self.lookup = np.array(lookup_values(), dtype=np.int64)

    def __call__(self, distance):
        require(isinstance(distance, np.ndarray) and distance.dtype == np.int64 and distance.size
                and int(distance.min()) > 0 and int(distance.max()) <= self.max_distance,
                "phase distances must be positive int64 values within supported range")
        center = 2*distance+2
        phase = center*self.a_lower
        multiple = (phase+self.pi_lower//2)//self.pi_lower
        radius = center*self.a_error + multiple*self.pi_error + 2*(self.a_lower+self.a_error)
        reduced = np.abs(phase-multiple*self.pi_lower)+radius
        bin_index = np.minimum(TABLE_LAST, (reduced+TABLE_STEP-1)//TABLE_STEP)
        return (16*self.lookup[bin_index]+distance-1)//distance


def cross_bounds(left, bounds, masses, width):
    """Symmetric off-diagonal bounds in units of 1/(2^28 π_lo)."""
    require(isinstance(left, np.ndarray) and left.ndim == 1 and left.dtype == np.int64 and left.size
            and int(left.min()) > 0 and int(left.max()) < ENDPOINT and np.all(np.diff(left) > 0),
            "cross cells must be ordered positive int64 left endpoints")
    require(isinstance(bounds, np.ndarray) and bounds.ndim == 1 and bounds.dtype == np.int64
            and len(bounds) >= 2 and int(bounds.min()) == bounds[0] == 0
            and int(bounds.max()) == bounds[-1] == len(left) and np.all(np.diff(bounds) > 0),
            "invalid block partition")
    require(len(left) == len(masses) and all(m > 0 for m in masses), "invalid cell masses")
    units = [ceil(F(m)*MASS_SCALE) for m in masses]
    max_mass = max(units)
    require(max_mass < 1 << 38, "mass units exceed paired-remainder arithmetic")
    mass_units = np.array(units, dtype=np.int64)
    phase = PhaseUpper(width, int(left[-1])+1)
    max_block = int(np.diff(bounds).max())
    count = len(bounds)-1
    matrix = np.zeros((count, count), dtype=np.int64)
    for i, (start, stop) in enumerate(zip(bounds[:-1], bounds[1:], strict=True)):
        if i+1 == count:
            break
        here, there = left[start:stop, None], left[None, stop:]
        # Differences range over [there-here-1,there-here+1]/16.
        # Reflected sums range over [there+here,there+here+2]/16.
        kernel = phase(there-here-1) + phase(here+there)
        biggest = int(kernel.max())
        require(biggest**2*max_mass <= MAX_INT64, "kernel-square times mass exceeds int64")
        pair_bound = ceil(F(biggest**2*max_mass**2, PAIR_UNIT))
        require(pair_bound*max_block**2 <= MAX_INT64, "block sum exceeds int64")
        first = kernel**2*mass_units[start:stop, None]
        high, low = first >> PAIR_SHIFT, first & (PAIR_UNIT-1)
        later = mass_units[None, stop:]
        paired = high*later + ((low*later+PAIR_UNIT-1) >> PAIR_SHIFT)
        totals = np.add.reduceat(paired.sum(axis=0), bounds[i+1:-1]-stop)
        upper = [isqrt(int(value)-1)+1 if value else 0 for value in totals]
        matrix[i, i+1:] = upper
        matrix[i+1:, i] = upper
    return matrix
