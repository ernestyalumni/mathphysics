#!/usr/bin/env python3
"""Synthetic exact matrix fixtures for YM-N24C moment certificates."""
from fractions import Fraction as F
import json
from moment_certificate import certificate, encode, log_bounds, root

def mul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]
def tr(a):
    return sum(a[i][i] for i in range(len(a)))
def transpose(a):
    return list(map(list,zip(*a)))
def sub(a,b):
    return [[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]
def power(a,n):
    result=[[F(i==j) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n%2: result=mul(result,a)
        a=mul(a,a); n//=2
    return result
def restrict(a,ids):
    return [[a[i][j] for j in ids] for i in ids]
def square(a):
    return mul(transpose(a),a)
def diag(*d):
    return [[F(d[i] if i==j else 0) for j in range(len(d))] for i in range(len(d))]
def moments(a,b,ids,kset):
    m=square(restrict(b,ids))
    h=square(restrict(sub(a,b),ids))
    return {name:{str(k):[str(v),str(v)] for k in kset
                  for v in [tr(power(mat,k))]} for name,mat in (("m",m),("h",h))}
def fixture(a,fs,sectors,excitation,bits=96):
    steps=[]
    orig=a
    for j,change in enumerate(fs):
        b=change(a)
        kset=set(range(1,17)) | {32}
        steps.append({"sectors":{name:moments(a,b,ids,kset) for name,ids in sectors.items()}})
        a=square(b)
    doc={"steps":steps,"bits":bits,"vacuum":["full",0],"excitation":excitation}
    result=certificate(doc)
    p=1<<len(steps)
    z=tr(power(orig,p)); z2=tr(power(orig,2*p))
    expected_purity=log_bounds(z*z/z2,2*bits)
    interval=result["thermal"]["purity"]
    if interval is not None:
        # Compare to a directed bracket of the exact reference expression.
        assert interval[0]<=expected_purity[0]<=expected_purity[1]<=interval[1]
    # In two dimensions a real symmetric traceless difference has
    # eigenvalues +/- sqrt(delta00**2 + delta01**2), exactly.
    distance=result["thermal"]["trace_distance"]
    if distance is not None:
        actual=power(orig,p); za=tr(actual); zb=tr(a)
        delta=sub([[x/za for x in row] for row in actual],
                  [[x/zb for x in row] for row in a])
        assert delta[0][0]+delta[1][1]==0 and delta[0][1]==delta[1][0]
        assert distance**2 >= 4*(delta[0][0]**2+delta[0][1]**2)
    return result

def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])

def main():
    identical=lambda a:a
    cases=[]
    for gap,fs in [(2,[identical]*3),(1,[identical]*2)]:
        a=diag(1,F(1,gap))
        result=fixture(a,fs,{"full":[0,1],"odd":[1]},["full",1])
        assert result["gap"]["resolved"]
        lo,hi=log_bounds(F(gap),192)
        assert result["gap"]["total"][0]<=lo<=hi<=result["gap"]["total"][1]
        assert result["thermal"]["trace_distance"]==0
        cases.append((f"exact{gap}",result))
    result=fixture(diag(1,F(1,65536)),[lambda a:diag(1,0)],
                   {"full":[0,1],"odd":[1]},["odd",0])
    assert not result["gap"]["resolved"]
    assert result["gap"]["steps"][0]["vacuum"]["eta"]<F(1,10000)
    assert result["gap"]["steps"][0]["excitation"]["eta"] is None
    assert result["thermal"]["trace_distance"]<F(1,10000)
    cases.append(("erased_odd",result))
    def perturb(a):
        b=[list(row) for row in a]
        b[0][1]+=F(1,128)
        b[1][0]-=F(1,256)
        return b
    result=fixture(diag(1,F(1,2)),[perturb,perturb],{"full":[0,1]},["full",1])
    assert result["gap"]["resolved"]
    lo,hi=log_bounds(F(2),192)
    assert result["gap"]["total"][0]<=lo<=hi<=result["gap"]["total"][1]
    assert result["thermal"]["purity"] is not None
    cases.append(("noncommuting_nonsymmetric",result))
    b=perturb(diag(1,F(1,2)))
    assert mul(b,b)!=square(b)
    assert square(b)==transpose(square(b))
    # Dyadic root/log endpoint tests use only rational comparisons.
    for n in (1,2,3,8,17):
        for x in (F(0),F(1),F(3,7),F(1,2**150),F(1234567,11)):
            lo,hi=root(x,n,96)
            assert lo**n<=x<=hi**n
            assert hi-lo<=F(1,2**96)
    for x in (F(1,3),F(2),F(5,2), F(1,2**100),F(3**40)):
        lo,hi=log_bounds(x,96)
        il,ih=log_bounds(1/x,96)
        assert overlap((lo,hi),(-ih,-il))
        tl,th=log_bounds(x*x,96)
        assert overlap((2*lo,2*hi),(tl,th))
    print(json.dumps({name:result for name,result in cases},default=encode,indent=2))

if __name__=="__main__":
    main()
