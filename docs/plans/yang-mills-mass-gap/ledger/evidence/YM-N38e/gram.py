"""Separable exact Haar moment transform of externally supplied quaternion features."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import lcm, prod
from pathlib import Path
import subprocess

BETA = (F(0),F(1,10),F(1,2))
LOCAL = [a for a in product(range(3),repeat=4) if sum(a)<=2]

def moment(q):
    if any(n%2 for n in q):
        return F(0)
    return F(prod(prod(range(1,n,2)) for n in q),prod(range(4,4+sum(q),2)))

def local_matrix(beta):
    a,b = 1+beta/2,beta/2
    vectors = []
    for x in LOCAL:
        row = []
        for y in LOCAL:
            exp = tuple(i+j for i,j in zip(x,y))
            row.append(sum(co*moment((exp[0]+k,*exp[1:]))
                           for k,co in enumerate([a*a,2*a*b,b*b])))
        vectors.append(row)
    den = lcm(*(v.denominator for row in vectors for v in row))
    return [[(j,int(c*den)) for j,c in enumerate(row) if c] for row in vectors],den

def gram(polys,beta):
    tensor,den = local_matrix(beta)
    scaled = [[0]*len(polys) for _ in polys]
    for i,p in enumerate(polys):
        a = p
        for k in range(3):
            b = defaultdict(int)
            for labels,c in a.items():
                for j,d in tensor[labels[k]]:
                    b[labels[:k]+(j,)+labels[k+1:]] += c*d
            a = b
        for j,q in enumerate(polys):
            scaled[i][j] = sum(c*a.get(key,0) for key,c in q.items())
    assert scaled==list(map(list,zip(*scaled)))
    return [[F(x,den**3) for x in row] for row in scaled]

def positive(matrix):
    # Sylvester test by fraction-free elimination of leading principal minors.
    scalar = lcm(*(x.denominator for row in matrix for x in row))
    a = [[int(v*scalar) for v in row] for row in matrix]
    last = 1
    for k in range(len(a)):
        pivot = a[k][k]
        assert pivot>0
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                v,remainder = divmod(pivot*a[i][j]-a[i][k]*a[k][j],last)
                assert not remainder
                a[i][j] = a[j][i] = v
        last = pivot

def old_gram():
    path = "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N35D/moment-gram.csv"
    blob = subprocess.check_output(["git","show","365c97ce9:"+path],text=True)
    return {(F(row['beta']),int(row['i']),int(row['j'])):F(row['S'])
            for row in csv.DictReader(blob.splitlines())}

def main():
    with open('states.csv') as fp:
        rows = list(csv.DictReader(fp))
    norms = [F(r['norm2']) for r in rows]
    labels = [tuple(map(int,r['labels'])) for r in rows]
    polys = [{} for _ in rows]
    with open('features.csv') as fp:
        for r in csv.DictReader(fp):
            assert r['coef_imag']=='0'
            exp = r['exponent']
            key = tuple(LOCAL.index(tuple(map(int,exp[k:k+4]))) for k in (0,4,8))
            polys[int(r['state'])][key] = int(r['coef_real'])
    identity = [sum(c for key,c in p.items()
                    if all(LOCAL[index][1:]==(0,0,0) for index in key)) for p in polys]
    old = old_gram()
    with open('gram.csv','w',newline='') as fp,open('traces.csv','w',newline='') as tp:
        gw,tw = [csv.writer(f,lineterminator='\n') for f in (fp,tp)]
        gw.writerow(('beta','i','j','real','imag'))
        tw.writerow(('beta','p','trace'))
        for beta in BETA:
            S = gram(polys,beta)
            diag = [[norms[i] if i==j else F(0) for j in range(47)] for i in range(47)]
            if not beta:
                assert S==diag
            else:
                for lower,upper in [(diag,S),(S,[[(1+beta)**6*c for c in r] for r in diag])]:
                    positive([[c-d for c,d in zip(u,l)] for l,u in zip(lower,upper)])
            for i in range(47):
                for j in range(i,47):
                    gw.writerow((beta,i,j,S[i][j],0))
            fstates = [(i,sum((1<<k)*v for k,v in enumerate(s[3:])),
                        F(identity[i],2 if any(s) else 1))
                       for i,s in enumerate(labels) if max(s)<=1]
            assert len(fstates)==8
            for i,mask,u in fstates:
                for j,other,v in fstates:
                    assert u*v and S[i][j]==u*v*old[beta,mask,other]
            face = [(i,s[3:],F(identity[i],1+max(s))) for i,s in enumerate(labels)
                    if sum(n!=0 for n in s[3:])<=1 and max(s)==max(s[3:])]
            assert len(face)==7
            a,b = 1+beta/2,beta/2
            coeff = (a*a+b*b/4,a*b,b*b/4)
            for i,s,u in face:
                for j,t,v in face:
                    value = prod(sum(coeff[k] for k in range(abs(n-m),min(n+m,2)+1,2))
                                 for n,m in zip(s,t))
                    assert u*v and S[i][j]==u*v*value
            z = 1+beta+5*beta**2/8
            electric = (1,(beta+beta**2)/(4*z),beta**2/(24*z))
            c = [prod(electric[n]**(1+(k>=3)) for k,n in enumerate(s))/norm
                 for s,norm in zip(labels,norms)]
            trace1 = sum(c[i]*S[i][i] for i in range(47))
            trace2 = sum(c[i]*c[j]*S[i][j]**2 for i in range(47) for j in range(47))
            tw.writerow((beta,1,trace1))
            tw.writerow((beta,2,trace2))
            assert trace1>0 and trace2>0 and (beta or trace1==trace2==1)
    print("features",sum(map(len,polys)),"states",len(norms),"gram entries",3*1128)
if __name__=='__main__':
    main()
