"""Exact finite Wilson checks of reflected faces and the nonlinear source readout."""
from fractions import Fraction as F
from itertools import combinations,product


def chessboard():
    sites = list(product(range(2),repeat=3))
    planes = list(combinations(range(3),2))
    def step(x,k):
        y = list(x)
        y[k] ^= 1
        return tuple(y)
    def index(x,ij):
        return 3*sites.index(x)+planes.index(ij)
    syndromes = {0}
    for x,i in product(sites,range(3)):
        flip = 0
        for j in range(3):
            if i != j:
                ij = tuple(sorted((i,j)))
                flip ^= 1<<index(x,ij)
                flip ^= 1<<index(step(x,j),ij)
        syndromes |= {old^flip for old in syndromes}
    assert len(syndromes) == 2**14
    # q=e^beta is a square. Every negative plaquette costs two, and each
    # reflected low face of a unit block occurs twice in the dissemination.
    for root in (2,3):
        q = root**2
        for ij in planes:
            k = 3-sum(ij)
            fixed = 1<<index((0,0,0),ij)
            spread = sum(1<<index(x,ij) for x in sites if x[k]==0)
            neutral = single = marked = whole = 0
            for v in syndromes:
                n = v.bit_count()
                mass = q**(2*(24-n))
                neutral += mass
                single += mass*(root if v & fixed else 1)
                marked += mass*q**((v & spread).bit_count())
                whole += mass*q**n
            assert single**8 < marked*neutral**7 and marked < whole
        print("3D periodic Z2, q",q,"single < dissemination < full moment in all three orientations")


def source_readout():
    for beta in (F(1),F(2),F(3),F(9),F(100)):
        for j in range(-25,26):
            x = F(j,25)
            s = beta*(1-x)
            obs = -beta*x+beta**2*(1-x*x)/3
            assert obs == -beta+(2*beta/3+1)*s-s*s/3
            radicand = 1+F(9,4)/beta**2-3*obs/beta**2
            assert radicand == (x+F(3,2)/beta)**2
            reconstructed = abs(x+F(3,2)/beta)-F(3,2)/beta
            assert -1 <= reconstructed <= 1
            assert (reconstructed==x) == (x >= -F(3,2)/beta)
    print("255 rational single-face tests: centered quadratic and both inverse branches")


if __name__ == "__main__":
    chessboard()
    source_readout()
