"""L6h. Independent integer schedule with the L6g parity-power functions."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here if (here/'other.py').exists() else here.parent/'budget'))
import other

method = sys.argv[1]
assert method in ('direct','shifted')


def ceil32(x):
    p, q = x.as_integer_ratio()
    return (3*p+2*q-1)//(2*q)


@lru_cache(None)
def choose(label, m, k):
    scale = F(label)*m/2
    t = F(16+k,16)**2
    y = t+1/t-2
    upper = ceil32(scale*y)+2
    index = 0
    if method == 'shifted':
        for ix in range(1, 4*k+1):
            v = F(64+ix,64)
            d = v+1/v-2
            # cosh(2r)-1 = 2(cosh(r)-1)(cosh(r)+1).
            central = t/v**2+v**2/t-2
            whole = central+10*d
            seam = whole+d*(d+2)
            assert seam > whole and (ix == 4*k or central > 0)
            bound = max(5+ceil32(scale*whole),ceil32(scale*seam))
            if bound < upper:
                upper, index = bound, ix
    return upper,index


@lru_cache(None)
def threshold(q, beta, stride, t, halve):
    amount = 3*(2*q)**4//stride
    power = 0
    while (1 << power) < amount:
        power += 1
    return power+10+int(halve)+choose(beta,stride,t)[0]


if __name__ == '__main__':
    other.threshold = threshold
    other.main()
    with open('other-shifts.txt','w') as out:
        for q, seq in other.inputs.items():
            for b in seq:
                for stride in [1]+list(range(8,129)):
                    if q**3 % stride == 0:
                        for k in range(1,25):
                            print(q,b,stride,k,*choose(b,stride,k),file=out)
