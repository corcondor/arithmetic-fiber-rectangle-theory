"""Opposite signs in full fibres. Verify the interpolation at extra points
using Taylor coefficients and Sylvester matrices instead of differentiating."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"orbittrace"))
from sympy import primerange
from signs import certify

# u values. First square, then nonsquare.
FIBRES = {
    23: (1, 3),
    29: (1, 5),
    41: (1, 2),
    47: (1, 5),
    53: (5, 1),
    59: (2, 1),
    71: (1, 3),
    83: (1, 2),
    89: (3, 1),
    101: (2, 1),
    107: (2, 1),
    113: (6, 1),
    131: (3, 1),
    137: (1, 3),
    149: (1, 3),
    167: (1, 2),
    173: (6, 1),
    179: (3, 1),
    191: (3, 2),
    197: (1, 5),
    227: (2, 1),
    233: (4, 1),
    239: (1, 3),
    251: (2, 1),
    257: (3, 2),
}


if __name__=="__main__":
    assert list(FIBRES)==[p for p in primerange(13,258) if p%6==5 and p>17]
    certify(FIBRES,2)
