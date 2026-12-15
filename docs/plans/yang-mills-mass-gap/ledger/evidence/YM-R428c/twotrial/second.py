"""L4c. Reuse the L3b Kimi counter on the L4a grid."""
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import counters

if __name__ == "__main__":
    counters.BETAS = [Fraction(x, 10000) for x in (
        5000, 7500, 10000, 12500, 15000, 17500, 20000, 22500, 23898,
        25000, 27500, 30000, 31000, 32000, 33000, 34000, 35000, 36000,
        37000, 37500, 38000, 38500, 39000, 39250, 39500, 39750, 40000)]
    counters.main()
