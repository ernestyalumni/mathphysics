"""Independent exact signed-Laplacian checks at the first physical aspect."""
from fractions import Fraction
from itertools import combinations
from projective_checks import cochains
from center_response import S,total_cost,exp_i,neg,bounds

if __name__=='__main__':
    L=4
    ds=[cochains((L,L,L,L),tuple([1]*s+[0]*(4-s))) for s in (1,2,3)]
    for s in (1,2):
        linear=Fraction(ds[s-1],ds[s])
        iv=exp_i(neg(total_cost(L,s,1)))
        assert iv[0] <= linear*S <= iv[1]
        print('bare signed scalar determinant agrees L=4 ratios',s+1,'/',s,bounds(iv))
