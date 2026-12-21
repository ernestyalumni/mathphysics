"""Exact invariant coefficient conversion of the 47 frozen corner features."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
from pathlib import Path

INPUT_SHA = {
    'features.csv':'213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684',
    'states.csv':'eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7',
}
GEN_NAMES=('a1','a2','a3','g11','g12','g13','g22','g23','g33','T')
DOTS=((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))
N_CART=12
C_ZERO=(0,)*N_CART


def cart_exp(indices):
    exp=[0]*N_CART
    for i in indices:
        exp[i]+=1
    return tuple(exp)


def generator_data():
    polynomials=[]
    degrees=[]
    for i in range(3):
        polynomials.append({cart_exp([4*i]):1})
        degrees.append(tuple(int(j==i) for j in range(3)))
    for i,j in DOTS:
        polynomials.append({cart_exp([4*i+k,4*j+k]):1 for k in (1,2,3)})
        degrees.append(tuple(int(k==i)+int(k==j) for k in range(3)))
    det={}
    for p in permutations((1,2,3)):
        inversions=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        det[cart_exp([4*i+k for i,k in enumerate(p)])]=(-1)**inversions
    polynomials.append(det)
    degrees.append((1,1,1))
    assert len(polynomials)==len(degrees)==len(GEN_NAMES)
    return polynomials,degrees


def product_poly(left,right):
    out=Counter()
    for e1,c1 in left.items():
        for e2,c2 in right.items():
            out[tuple(a+b for a,b in zip(e1,e2))]+=c1*c2
    return {e:c for e,c in out.items() if c}


def expand_monomial(exp,generators):
    poly={C_ZERO:1}
    for power,gen in zip(exp,generators):
        for _ in range(power):
            poly=product_poly(poly,gen)
    return poly


def enumerate_invariants(degree,degrees):
    """All weighted-degree monomials; restrict the T exponent to at most one."""
    def visit(index,remaining,partial):
        if index==len(degrees):
            if all(r==0 for r in remaining):
                yield tuple(partial)
            return
        d=degrees[index]
        bound=min(r//v for r,v in zip(remaining,d) if v)
        if index==len(degrees)-1:
            bound=min(bound,1)
        for power in range(bound+1):
            new=tuple(r-power*v for r,v in zip(remaining,d))
            yield from visit(index+1,new,partial+[power])
    return visit(0,degree,[])


def axpy(target,source,scale):
    """Exact sparse addition, with removal of cancelled coefficients."""
    if not scale:
        return
    for e,v in source.items():
        result=target.get(e,0)+scale*v
        if result:
            target[e]=result
        else:
            target.pop(e,None)


def build_basis(degree,generators,degrees):
    """Independent candidate span with pivot-normalized Cartesian polynomials."""
    pivots=[]
    for e in enumerate_invariants(degree,degrees):
        poly={k:Fraction(v) for k,v in expand_monomial(e,generators).items()}
        rep={e:Fraction(1)}
        for pivot,basis_poly,basis_rep in pivots:
            scale=-poly.get(pivot,0)
            axpy(poly,basis_poly,scale)
            axpy(rep,basis_rep,scale)
        if not poly:
            continue
        pivot=min(poly)
        diag=poly[pivot]
        pivots.append((pivot,{k:v/diag for k,v in poly.items()},
                       {k:v/diag for k,v in rep.items()}))
    return pivots


def solve(feature,pivots):
    residual={e:Fraction(c) for e,c in feature.items()}
    solution={}
    for pivot,basis_poly,basis_rep in pivots:
        scale=residual.get(pivot,0)
        axpy(residual,basis_poly,-scale)
        axpy(solution,basis_rep,scale)
    if residual:
        raise ValueError(f'candidate span misses Cartesian coefficient at {min(residual)}')
    return solution


def check_solution(solution,feature,generators,degrees,degree):
    rebuilt={}
    for monomial,c in solution.items():
        assert len(monomial)==len(GEN_NAMES)
        assert all(power>=0 for power in monomial) and monomial[-1]<=1
        actual=tuple(sum(power*d[k] for power,d in zip(monomial,degrees))
                     for k in range(3))
        assert actual==degree
        axpy(rebuilt,expand_monomial(monomial,generators),c)
    if rebuilt!=feature:
        raise ValueError('exact Cartesian reconstruction failed')


def load_features(directory):
    for name,digest in INPUT_SHA.items():
        assert sha256((directory/name).read_bytes()).hexdigest()==digest
    states={}
    with (directory/'states.csv').open(newline='') as fp:
        for row in csv.DictReader(fp):
            idx=int(row['state'])
            labels=row['labels']
            assert idx not in states and len(labels)==6
            assert all(c in '012' for c in labels)
            assert Fraction(row['norm2'])>0
            states[idx]=tuple(map(int,labels[3:]))
    assert set(states)==set(range(47))
    features={idx:{} for idx in states}
    with (directory/'features.csv').open(newline='') as fp:
        for row in csv.DictReader(fp):
            idx=int(row['state'])
            raw=row['exponent']
            assert len(raw)==N_CART and all(c in '012' for c in raw)
            exp=tuple(map(int,raw))
            assert tuple(sum(exp[i:i+4]) for i in (0,4,8))==states[idx]
            coeff=int(row['coef_real'])
            assert int(row['coef_imag'])==0 and coeff and exp not in features[idx]
            features[idx][exp]=coeff
    assert all(features[idx] for idx in states)
    assert features[0]=={C_ZERO:1}
    assert sum(map(len,features.values()))==1838
    return states,features


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('features_dir',type=Path)
    parser.add_argument('output_csv',type=Path)
    args=parser.parse_args()
    states,features=load_features(args.features_dir)
    generators,degrees=generator_data()
    cache={}
    solutions={}
    for idx in range(47):
        degree=states[idx]
        if degree not in cache:
            cache[degree]=build_basis(degree,generators,degrees)
        solution=solve(features[idx],cache[degree])
        check_solution(solution,features[idx],generators,degrees,degree)
        assert solution
        solutions[idx]=solution
    # All identities have passed before producing the dictionary.
    with args.output_csv.open('w',newline='') as fp:
        out=csv.writer(fp,lineterminator='\n')
        out.writerow(('state',*GEN_NAMES,'coefficient'))
        for idx,terms in sorted(solutions.items()):
            for monomial,c in sorted(terms.items()):
                out.writerow((idx,*monomial,c))
    print('states',len(solutions),'Cartesian terms',sum(map(len,features.values())),
          'invariant terms',sum(map(len,solutions.values())))
    print('all exact Cartesian reconstruction checks passed')


if __name__=='__main__':
    main()
