"""Evaluate frozen primitive polynomials with their original signed raw scale."""
import csv
from fractions import Fraction as F
from itertools import product
from math import prod
from features import assignments, turn_pairs, routing

I = (1,0,0,0)
CASES = [
    ('A',1,[I,I,I]),
    ('B',5,[(1,2,2,4),(2,1,-4,2),(2,-4,2,1)]),
    ('C',5,[(-4,1,2,-2),(2,4,-1,2),(-1,-2,4,2)]),
    ('D',1,[(0,1,0,0),(0,0,1,0),(0,0,0,1)])]

def scale(s,first):
    turns = {}
    for v in range(4):
        for a,b in turn_pairs(s,v):
            turns[a] = b,1
            turns[b] = a,-1
    double = [e for e,n in enumerate(s) if n==2]
    exp,primitive = first
    raw = sum(routing(s,turns,double,perm).get(int(exp,16),0)
              for perm in product((0,1),repeat=len(double)))
    return F(raw,primitive*2**len(double))

def main():
    states = list(assignments())
    polys = [[] for s in states]
    with open('features.csv') as fp:
        for row in csv.DictReader(fp):
            polys[int(row['state'])].append((row['exponent'],int(row['coef_real'])))
    scales = [scale(s,p[0]) for s,p in zip(states,polys)]
    with open('raw-scale.csv','w',newline='') as fp:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(('state','raw_over_primitive'))
        out.writerows(enumerate(scales))
    with open('raw-probes.csv','w',newline='') as fp:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(('case','state','real','imag'))
        for case,den,chords in CASES:
            assert all(sum(v*v for v in q)==den**2 for q in chords)
            nums = sum(chords,())
            for i,(s,p) in enumerate(zip(states,polys)):
                v = sum(c*prod(a**int(n) for a,n in zip(nums,e)) for e,c in p)
                out.writerow((case,i,scales[i]*F(v,den**sum(s[3:])),0))

if __name__=='__main__':
    main()
