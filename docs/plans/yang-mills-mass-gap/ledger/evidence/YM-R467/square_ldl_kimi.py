#!/usr/bin/env python3
import sys
from math import isqrt

SCALE = 10**10
TOP_GRID = 128 * SCALE
B_VALUES = (2, 4, 8, 16, 32, 64)
CAP_MULTIPLIERS = (1, 2, 3, 4, 6, 24)


def ceil_div(a, b):
    return -((-a) // b)


class LDLCounter:
    """
    Inertia of B = 2*A - 2*E, where E = k*b^2/SCALE.
    Its diagonal is e_n/SCALE and its off-diagonal is -u.
    """

    def __init__(self, b, cap, u, terminal_shift=0):
        self.b2 = b * b
        self.u2 = u * u
        self.size = cap + 1
        self.base = [
            2 * SCALE * (2 * n * (n + 2) + u)
            for n in range(self.size)
        ]
        # terminal_shift is 2*C, an integer.
        if terminal_shift:
            self.base[-1] -= SCALE * terminal_shift
        self.cache = {}

    def interval_count(self, k, precision):
        kterm = 2 * k * self.b2
        scaled_denominator = SCALE << precision
        numerator = self.u2 * scaled_denominator * scaled_denominator

        lo = (self.base[0] - kterm) << precision
        hi = lo
        below = 0

        for n in range(1, self.size):
            if lo > 0:
                pass
            elif hi < 0:
                below += 1
            else:
                return None

            diagonal = (self.base[n] - kterm) << precision
            old_lo, old_hi = lo, hi

            # p_next = diagonal - numerator/p_previous, outward rounded.
            lo = diagonal - ceil_div(numerator, old_lo)
            hi = diagonal - (numerator // old_hi)

        if lo > 0:
            pass
        elif hi < 0:
            below += 1
        else:
            return None

        # Definite nonzero pivots also prove that the determinant is nonzero.
        return below, False

    def exact_count(self, k):
        """
        Exact integer-scaled leading-determinant Sturm recurrence.
        F_n = SCALE^(n+1) det(B_n), with F_-1 = 1.
        A zero final determinant reports exact grid equality.  Giving an
        interior zero the preceding Sturm sign leaves the sign-change count
        unchanged; doing so at the final zero gives the strict-below count.
        """
        kterm = 2 * k * self.b2
        coupling_squared = (self.u2 * SCALE * SCALE)  # (u*SCALE)^2
        f_prev = self.base[0] - kterm
        f_prevprev = 1

        previous_sign = 1
        below = 0
        equality = False

        for n in range(self.size):
            if n == 0:
                value = f_prev
            else:
                value = (
                    (self.base[n] - kterm) * f_prev
                    - coupling_squared * f_prevprev
                )
                f_prevprev, f_prev = f_prev, value

            if value == 0:
                if n == self.size - 1:
                    equality = True
            else:
                sign = 1 if value > 0 else -1
                if sign != previous_sign:
                    below += 1
                    previous_sign = sign

        return below, equality

    def count(self, k):
        cached = self.cache.get(k)
        if cached is not None:
            return cached

        precision = 64
        while precision <= 1024:
            result = self.interval_count(k, precision)
            if result is not None:
                self.cache[k] = result
                return result
            precision *= 2

        result = self.exact_count(k)
        self.cache[k] = result
        return result


def eigen_bracket(counter, level):
    lo, hi = 0, TOP_GRID
    count_lo, equal_lo = counter.count(lo)
    count_hi, equal_hi = counter.count(hi)

    if equal_lo and count_lo == level:
        return lo, lo
    if equal_hi and count_hi == level:
        return hi, hi

    assert count_lo <= level < count_hi

    while hi - lo > 1:
        mid = (lo + hi) // 2
        count_mid, equal_mid = counter.count(mid)

        if equal_mid and count_mid == level:
            return mid, mid

        if count_mid > level:
            hi = mid
        else:
            lo = mid

    return lo, hi


def validate_bracket(counter, level, bracket):
    lo, hi = bracket
    assert 0 <= lo <= hi <= TOP_GRID

    if lo == hi:
        count, equality = counter.count(lo)
        assert equality and count == level
        return

    assert hi == lo + 1
    count_lo, equal_lo = counter.count(lo)
    count_hi, equal_hi = counter.count(hi)
    assert count_lo <= level < count_hi
    assert not (equal_lo and count_lo == level)
    assert not (equal_hi and count_hi == level)


def validate_level_order(brackets):
    for level in range(3):
        assert brackets[level][0] <= brackets[level][1]
    for level in range(1, 3):
        assert brackets[level - 1][0] <= brackets[level][0]
        assert brackets[level - 1][1] <= brackets[level][1]


def main():
    lines = []

    for b in B_VALUES:
        u = b**4
        caps = tuple(multiplier * b for multiplier in CAP_MULTIPLIERS)

        # Tail domain and the exact terminal correction.
        remote_cap = 24 * b
        emax = 16 * b * b
        d = u + 2 * (remote_cap + 1) * (remote_cap + 3) - emax
        assert d > u
        radicand = d * d - u * u
        root = isqrt(radicand)
        assert root * root <= radicand < (root + 1) * (root + 1)
        terminal_shift = d - root       # exactly 2*C
        assert terminal_shift > 0

        counters = [LDLCounter(b, cap, u) for cap in caps]
        cap_brackets = []

        for counter in counters:
            brackets = []
            for level in range(3):
                bracket = eigen_bracket(counter, level)
                validate_bracket(counter, level, bracket)
                brackets.append(bracket)
            validate_level_order(brackets)
            cap_brackets.append(brackets)

        # Ritz eigenvalues are nonincreasing as the leading cap grows.
        for previous in range(1, len(caps)):
            for level in range(3):
                old = cap_brackets[previous - 1][level]
                new = cap_brackets[previous][level]
                assert new[0] <= old[0]
                assert new[1] <= old[1]

        remote = counters[-1]
        corrected = LDLCounter(b, remote_cap, u, terminal_shift)
        full_brackets = []

        for level in range(3):
            lower_bracket = eigen_bracket(corrected, level)
            validate_bracket(corrected, level, lower_bracket)
            upper_bracket = cap_brackets[-1][level]

            # Corrected-remote eigenvalues are below ordinary Ritz values.
            assert lower_bracket[0] <= upper_bracket[0]
            assert lower_bracket[1] <= upper_bracket[1]

            # The ordinary upper Ritz grid endpoint is strictly below Emax.
            assert upper_bracket[1] < 16 * SCALE

            full = (lower_bracket[0], upper_bracket[1])
            assert 0 <= full[0] <= full[1] < 16 * SCALE
            full_brackets.append(full)

        # Strict endpoint inertia at Emax for all three remote Ritz levels.
        assert remote.count(16 * SCALE)[0] >= 3
        validate_level_order(full_brackets)

        for index, cap in enumerate(caps):
            for level in range(3):
                lo, hi = cap_brackets[index][level]
                lines.append(
                    "LEV {} {} {} {} {}".format(b, cap, level, lo, hi)
                )

        for level in range(3):
            lo, hi = full_brackets[level]
            lines.append("LEV {} F {} {} {}".format(b, level, lo, hi))

    assert len(lines) == 126
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
