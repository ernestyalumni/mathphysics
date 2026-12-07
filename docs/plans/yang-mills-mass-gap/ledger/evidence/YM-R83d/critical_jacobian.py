"""Integer incidence/gauge-Jacobian check, independent of Fourier grouping."""
from itertools import product,combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'YM-R83c'))
from projective_checks import gram,det


def select(rows):
    mod=1009
    pivots={};chosen=[]
    for row in rows:
        v=dict(row)
        while v:
            key=min(v)
            if key not in pivots:
                s=pow(v[key],-1,mod)
                pivots[key]={i:a*s%mod for i,a in v.items()}
                chosen.append(row)
                break
            s=v[key]
            for i,a in pivots[key].items():
                val=(v.get(i,0)-s*a)%mod
                if val: v[i]=val
                else: v.pop(i,None)
    return chosen


def check(N):
    dim=len(N)
    pts=list(product(*(range(n) for n in N)))
    W=len(pts);idx={p:i for i,p in enumerate(pts)}
    def advance(p,k):
        q=list(p);q[k]=(q[k]+1)%N[k]
        return tuple(q)
    vel=lambda p,k:dim*idx[p]+k
    D=[{idx[p]:1,idx[advance(p,k)]:-1} for p in pts for k in range(dim)]
    B=[]
    for p in pts:
        for i,j in combinations(range(dim),2):
            B.append({vel(p,i):1,vel(advance(p,i),j):1,vel(advance(p,j),i):-1,vel(p,j):-1})
    E=len(D)
    lap=gram(D,W)
    pin=det([r[1:] for r in lap[1:]])
    nonzero=det([[a+1 for a in r] for r in lap])//W
    assert nonzero==W*pin
    gradients=[{} for _ in pts]
    for i,row in enumerate(D):
        for j,a in row.items(): gradients[j][i]=a
    const=[{vel(p,i):1 for p in pts} for i in range(dim)]
    basis=select(B)
    assert len(basis)==(dim-1)*(W-1)
    # |det [grad_pin, constants, curls]|² without assigning orientations.
    chart=det(gram(gradients[1:]+const+basis,E))
    # The Gram determinant of the independent curl columns.
    columns=[{} for _ in range(E)]
    for i,row in enumerate(basis):
        for j,a in row.items(): columns[j][i]=a
    normal=det(gram(columns,len(basis)))
    assert chart==pin*W**dim*normal
    # Harmonic shifts lift the d zero eigenvalues to W.
    hodge=det(gram(B+gradients+const,E))
    assert hodge==W**dim*nonzero**dim
    print('periodic',N,'W',W,'tree determinant',pin,'nonzero scalar determinant',nonzero,'exact chart/Hodge passed',flush=True)


if __name__=='__main__':
    for n in [(2,2),(2,2,2,2),(2,2,2,3)]: check(n)
    # Relative to the single-site critical constant, the two-slice one-site
    # model has W=2, determinant'=4. Compare squares to avoid radicals.
    assert 2**3*32**2 == 2*4**6
    print('two-slice local normal-form coefficient vs one-site: sqrt(2)/32')
