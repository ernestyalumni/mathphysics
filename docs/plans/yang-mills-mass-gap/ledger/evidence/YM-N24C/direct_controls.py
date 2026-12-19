#!/usr/bin/env python3
"""Exact finite matrix/MPO identities for YM-N24C2."""
from fractions import Fraction as F
from itertools import product
import json
from control import mul, tr, transpose, sub, power, square, diag
from moment_certificate import root

def add(a,b):
    return [[x+y for x,y in zip(u,v)] for u,v in zip(a,b)]
def scale(a,c):
    return [[c*x for x in row] for row in a]
def zero(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]
def eye(n):
    return diag(*[1]*n)
def kron_matrix(a,b):
    # Ordinary Kronecker product with (left index of a, left index of b).
    return [[a[i][j]*b[k][l] for j in range(len(a[0])) for l in range(len(b[0]))]
            for i in range(len(a)) for k in range(len(b))]
def trace_chain(matrices):
    result=matrices[0]
    for mat in matrices[1:]:
        result=mul(result,mat)
    return tr(result)
def mpo_matrix(sites):
    states=list(product((0,1),repeat=len(sites)))
    return [[trace_chain([site[u[i],v[i]] for i,site in enumerate(sites)])
             for v in states] for u in states]
def local_product(a,b):
    return {(u,v):add(kron_matrix(a[u,0],b[0,v]),kron_matrix(a[u,1],b[1,v]))
            for u,v in product((0,1),repeat=2)}
def local_adjoint(a):
    return {(u,v):a[v,u] for u,v in a}
def site_with_projection(site,p):
    return {k:mul(v,p) for k,v in site.items()}
def parity_accumulator(sites):
    first=sites[0][0]
    even,odd=eye(len(first)),zero(len(first))
    for plus,minus in sites:
        even,odd=add(mul(even,plus),mul(odd,minus)),add(mul(odd,plus),mul(even,minus))
    return tr(even),tr(odd)
def diagonal_parity(site):
    return site[0,0],site[1,1]
def local_swap_parity(site):
    a,b,c,d=site[0,0],site[0,1],site[1,0],site[1,1]
    diag_pair=add(kron_matrix(a,d),kron_matrix(d,a))
    off_pair=add(kron_matrix(b,c),kron_matrix(c,b))
    plus=add(add(kron_matrix(a,a),kron_matrix(d,d)),scale(add(diag_pair,off_pair),F(1,2)))
    minus=scale(sub(diag_pair,off_pair),F(1,2))
    return plus,minus

def assert_symmetric(a):
    assert a==transpose(a)

def dense_charge(m,L,charge):
    states=list(product((0,1),repeat=L))
    ids=[i for i,w in enumerate(states) if sum(w)%2==charge]
    return sum(m[i][i] for i in ids),ids

def dense_exterior_direct(m,L,ids):
    """Trace on global negative swap using rational unnormalized local swap basis."""
    local_basis=[
        (0,1,[(0,0,1)]),
        (0,1,[(1,1,1)]),
        (0,2,[(0,1,1),(1,0,1)]),
        (1,2,[(0,1,1),(1,0,-1)]),
    ]
    index={w:i for i,w in enumerate(product((0,1),repeat=L))}
    allowed=set(ids)
    total=F(0)
    resolved=0
    for basis in product(local_basis,repeat=L):
        if sum(v[0] for v in basis)%2!=1:
            continue
        divisor=1
        for v in basis:
            divisor*=v[1]
        terms=[]
        for local in product(*(v[2] for v in basis)):
            u=index[tuple(x[0] for x in local)]
            v=index[tuple(x[1] for x in local)]
            coeff=1
            for x in local: coeff*=x[2]
            # C=(Pi M Pi) tensor (Pi M Pi).
            if u in allowed and v in allowed:
                terms.append((u,v,coeff))
        val=sum(c*d*m[u][x]*m[v][y] for u,v,c in terms for x,y,d in terms)/F(divisor)
        assert val>=0
        total+=val
        resolved+=val>0
    return total,resolved

def mark_trace(a,L):
    data=[]
    U=[[F(3,5)],[F(4,5)]]
    V=[[F(-4,5)],[F(3,5)]]
    P=mul(U,transpose(U)); Q=mul(V,transpose(V))
    assert add(P,Q)==eye(2)
    Bsites=[{key:mul(mul(transpose(U),mat),U) for key,mat in site.items()} for site in a]
    A=mpo_matrix(a); B=mpo_matrix(Bsites)
    marks=[]
    for l in range(L):
        msites=[site_with_projection(site,P if i<l else Q) if i<=l else site
                for i,site in enumerate(a)]
        marks.append(mpo_matrix(msites))
    E=sub(A,B)
    reconstructed=zero(len(A))
    for m in marks: reconstructed=add(reconstructed,m)
    assert reconstructed==E
    # A nonexact omitted basis requires a remainder mark.
    Vbad=[[F(-4,5)],[F(3,5)+F(1,1024)]]
    Vproj=mul(Vbad,transpose(Vbad))
    R=sub(sub(eye(2),P),Vproj)
    assert R!=zero(2)
    msites=a[:-1]+[site_with_projection(a[-1],Vproj)]
    rsites=a[:-1]+[site_with_projection(a[-1],R)]
    for i in range(L-1):
        msites[i]=site_with_projection(msites[i],P)
        rsites[i]=site_with_projection(rsites[i],P)
    assert add(mpo_matrix(msites),mpo_matrix(rsites))==marks[-1]
    for k in (1,2,4):
        full=tr(power(square(E),k))
        values=[tr(power(square(m),k)) for m in marks]
        assert all(v>=0 for v in values)
        bound=sum(root(v,2*k,96)[1] for v in values)
        assert full<=bound**(2*k)
        data.append(dict(order=k,full=str(full),marked_upper=str(bound**(2*k))))
    return dict(width=L,entries=len(A)**2,mark_count=len(marks),moments=data)

def site(i,parity):
    return {(u,v):[[F(((-1)**(u+b))*((i+2)*(a+1)+(b+1)*(v+1)+u+1),17)
                    if not parity or (a^b)==(u^v) else F(0)
                    for b in range(2)] for a in range(2)]
            for u,v in product((0,1),repeat=2)}

def mpo_checks(L):
    Bsites=[site(i,True) for i in range(L)]
    B=mpo_matrix(Bsites)
    M=square(B)
    msites=[local_product(local_adjoint(b),b) for b in Bsites]
    assert mpo_matrix(msites)==M
    assert_symmetric(M)
    result=[]
    for k in (1,2):
        C=power(M,k)
        csites=msites if k==1 else [local_product(m,m) for m in msites]
        got=parity_accumulator([diagonal_parity(c) for c in csites])
        direct=tuple(dense_charge(C,L,q)[0] for q in (0,1))
        assert got==direct
        _,even_ids=dense_charge(C,L,0)
        _,odd_ids=dense_charge(C,L,1)
        assert all(C[i][j]==C[j][i]==0 for i in even_ids for j in odd_ids)
        twisted=sum(((-1)**sum(state))*C[i][i]
                    for i,state in enumerate(product((0,1),repeat=L)))
        assert direct==((tr(C)+twisted)/2,(tr(C)-twisted)/2)
        # Do not grow the two-copy MPO auxiliary dimensions on the tiny slot.
        if k==1:
            even,odd=parity_accumulator([local_swap_parity(c) for c in csites])
            difference=(tr(C)**2-tr(power(C,2)))/2
            assert odd==difference and even+odd==tr(C)**2
            direct_odd,n=dense_exterior_direct(C,L,list(range(len(C))))
            assert direct_odd==odd
        result.append(dict(order=k,charge=[str(v) for v in direct]))
    for k in (1,2,4,8):
        C=power(M,k)
        for q in (0,1):
            _,ids=dense_charge(C,L,q)
            Cq=[[C[i][j] for j in ids] for i in ids]
            exact=(tr(Cq)**2-tr(power(Cq,2)))/2
            got,n=dense_exterior_direct(C,L,ids)
            assert got==exact
            result.append(dict(order=k,exterior_charge=q,trace=str(got),positive_terms=n))
    return dict(width=L,records=result)

def main():
    results={}
    for L in (2,3):
        results[f"marked{L}"]=mark_trace([site(i,False) for i in range(L)],L)
        results[f"mpo{L}"]=mpo_checks(L)
    # Deliberately small odd or second-state traces: exact rational accumulation
    # must agree with subtraction even when floating-point subtraction would die.
    weak=diag(1,F(1,2**40),F(1,2**60),F(1,2**80))
    rows=[]
    for k in (1,2,4,8):
        M=power(weak,k)
        x=(tr(M)**2-tr(power(M,2)))/2
        got,n=dense_exterior_direct(M,2,list(range(4)))
        assert got==x and got>0
        for q in (0,1):
            z,ids=dense_charge(M,2,q)
            Cq=[[M[i][j] for j in ids] for i in ids]
            gotq,_=dense_exterior_direct(M,2,ids)
            assert gotq==(tr(Cq)**2-tr(power(Cq,2)))/2
        rows.append(dict(order=k,exterior=str(got),positive_terms=n))
    results["weak"]=rows
    P=diag(1,0);Q=diag(0,1)
    a1=[[F(0),F(0)],[F(1),F(1)]]
    a2=[[F(0),F(1)],[F(0),F(-1)]]
    assert trace_chain([a1,a2,Q])==0 and trace_chain([a1,P,a2,Q])==1
    a=[[F(1),F(1)],[F(1),F(1)]]
    m1=trace_chain([a,Q,a]); m2=trace_chain([a,P,a,Q])
    assert (m1+m2)**2>m1**2+m2**2
    results["mutations"]={"dropped_kept_projector":[0,1],"false_orthogonality":[str(m1),str(m2)]}
    print(json.dumps(results,indent=2))
if __name__=="__main__":
    main()
