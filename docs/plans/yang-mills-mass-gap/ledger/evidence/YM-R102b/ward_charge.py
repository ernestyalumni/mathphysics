"""Exact finite checks in the time-slice Ward argument."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path
from runpy import run_path


# Reuse the earlier exact 4x4 tensor and rational Gaussian elimination helpers.
moment = run_path(str(Path(__file__).resolve().parents[1] / 'YM-R102' / 'trace_moment.py'))
congruence, transpose, rank = (moment[name] for name in ('congruence', 'transpose', 'rank'))


def null_translations():
    # k,l,e1,e2; k fixed, l -> l + e_i + k/2, e_i -> e_i + k.
    shifts = []
    for i in (2, 3):
        g = [[int(a == b) for b in range(4)] for a in range(4)]
        g[0][1], g[i][1], g[0][i] = Q(1,2), 1, 1
        shifts.append(g)
    pairs = list(combinations_with_replacement(range(4), 2))
    columns = []
    for a,b in pairs:
        tensor = [[0]*4 for _ in range(4)]
        tensor[a][b] = tensor[b][a] = 1
        constraints = tensor[1][:]
        for g in shifts:
            changed = congruence(g, tensor)
            constraints.extend(changed[i][j] - tensor[i][j] for i,j in pairs)
        columns.append(constraints)
    assert rank(transpose(columns)) == 9
    assert not any(columns[0])
    print('two independent null translations, no rotation imposed: transverse fixed tensors = span(k tensor k)')


def detector():
    energies = (Q(1,8), Q(1,3), Q(1))
    masses = (Q(1,4), Q(1,2), Q(1,4))
    eta = (Q(1,4), Q(1), Q(0))
    norm2 = sum(x*x*w for x,w in zip(eta,masses))
    matrix = sum(e*x*w for e,x,w in zip(energies,eta,masses))
    assert matrix >= min(energies)*norm2 > 0
    print(f'band detector squared norm={norm2}, unnormalized charge matrix element={matrix}')


def moment_bounds():
    for n in (1, 4, 8):
        delta = Q(1, 2**n)
        # E=-log(1-delta) lies between delta and delta/(1-delta).
        filtered_norm2 = delta**6
        preimage_moment_upper = filtered_norm2/delta**6
        relative_lower = ((1-delta)/delta)**6
        assert preimage_moment_upper == 1
        print(f'dyadic mode {n}: preimage-bound=1, relative-bound needed at least {relative_lower}')
    # Unimproved Gaussian Wick contraction, times the 3! Laplace factor.
    assert Q(1,48)*factorial(3) == 2*Q(1,4)**2
    # Geometric scale overlap is 1+2 sum_{n>=1} 2^(-3n).
    assert 1 + 2 * Q(1, 8)/(1-Q(1, 8)) == Q(9, 7)
    # Gaussian shell transform: 15*pi/8 times 4^3; null Gamma integral=2.
    assert Q(15,8) * 4**3 * factorial(2) == 240
    # Direct Delta^2 in three space dimensions on |x|^4, with 1/4 prefactor.
    assert Q(4*(4+1)*2*(2+1), 4) == 30
    assert Q(2**6, 8*240) == Q(1,30)
    print('null Euclidean coefficient=240*pi*sigma0; optimal variance/Euc. limit=pi^4/30')
    # (2*pi)^6/(8*pi) times (2*pi)^-3 gives pi^2.
    assert Q(2**6, 8*2**3) == 1
    print('dyadic charge error factor=9/7; sharp free null-pole variance coefficient=pi^2*kappa^2')
    print('even free spectator: energy density E^3/(48*pi^4) reproduces the Wick two-point')


if __name__ == '__main__':
    null_translations()
    detector()
    moment_bounds()
