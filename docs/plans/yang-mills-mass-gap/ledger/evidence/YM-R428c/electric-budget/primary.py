"""L6h. Reuse the pinned CUDA input writer and substitute electric charges."""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'budget'))
import grid

assert sys.argv[1] in ('direct', 'shifted')
screen = sys.argv[1] == 'shifted'


def c(x):
    return (x-1)**2/(2*x)


@lru_cache(None)
def profile(beta, m, k):
    z = Fraction(16+k, 16)
    b = Fraction(beta)

    def bits(cost):
        return grid.ceil_ratio(3*m*cost/2)

    unshifted = bits(b*c(z*z))+2
    winner = (unshifted, 0)
    if screen:
        for j in range(1, 4*k+1):
            w = Fraction(64+j, 64)
            residual = c((z/w)**2)
            a = b*(residual+10*c(w))
            a2 = b*(residual+8*c(w)+c(w*w))
            assert a2 > a
            if w < z:
                assert a > 10*b*c(w)
            candidate = max(bits(a)+5, bits(a2))
            winner = min(winner, (candidate, j))
    return winner


def charge(q, beta, m, k, h):
    copies = 24*q**3//m
    value, _ = profile(beta, m, k)
    return value+(copies*2*q-1).bit_length()+10+h


if __name__ == '__main__':
    grid.charge = charge
    grid.produce()
    with open('shifts.txt', 'w') as out:
        for q, b in grid.ROWS:
            for m in [1]+[i for i in range(8,129) if not q**3 % i]:
                for k in range(1,25):
                    value, j = profile(b,m,k)
                    print(q,b,m,k,value,j,file=out)
