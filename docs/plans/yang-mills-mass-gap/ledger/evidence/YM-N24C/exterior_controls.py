#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import combinations, product
import json
from control import mul, tr, transpose, sub, power, square, diag, moments
from direct_controls import add, kron_matrix, zero, eye, trace_chain, site, site_with_projection, mpo_matrix
from moment_certificate import certificate as original_certificate, log_bounds, encode
from exterior_relative import certificate, root_relative

def wedge(a):
    indices=list(combinations(range(len(a)),2))
    return [[a[i][k]*a[j][l]-a[i][l]*a[j][k] for k,l in indices] for i,j in indices]

def step_fixture(a,changes,bits=100):
    kset={1,2,3,4,5,8}
    steps=[]
    for f in changes:
        b=f(a)
        wa,wb=wedge(a),wedge(b)
        nxt=square(b)
        assert wedge(nxt)==square(wb)
        steps.append({"sectors":{"full":moments(a,b,list(range(len(a))),kset),
                "exterior":moments(wa,wb,list(range(len(wa))),kset)}})
        a=nxt
    doc={"bits":bits,"steps":steps,"vacuum":["full",0],"excitation":["full",1]}
    return certificate(doc),original_certificate(doc)

def shrink_vacuum(a):
    b=[list(row) for row in a]
    b[0][0]*=F(1023,1024)
    return b

def pert(a):
    b=[list(row) for row in a]
    b[0][1]+=F(1,128)
    b[1][0]-=F(1,256)
    b[1][2]+=F(1,512)
    return b

def check_target(result,ratio,bits):
    assert result["resolved"]
    lo,hi=log_bounds(ratio,bits)
    assert result["total"][0]<=lo<=hi<=result["total"][1]

def double_site(a):
    return {(u,v):kron_matrix(a[u//2,v//2],a[u%2,v%2]) for u,v in product(range(4),repeat=2)}

def dense(sites,d):
    states=list(product(range(d),repeat=len(sites)))
    return [[trace_chain([site[u[i],v[i]] for i,site in enumerate(sites)])
             for v in states] for u in states]

def swap_permutation(L):
    states=list(product(range(4),repeat=L))
    index={u:i for i,u in enumerate(states)}
    return [index[tuple(2*(p%2)+p//2 for p in u)] for u in states]

def exterior_restriction(E,L):
    original=list(product(range(2),repeat=L))
    pair_index={w:i for i,w in enumerate(product(range(4),repeat=L))}
    def idx(u,v):
        return pair_index[tuple(2*a+b for a,b in zip(original[u],original[v]))]
    inds=list(combinations(range(len(original)),2))
    return [[(E[idx(u,v)][idx(x,y)]-E[idx(u,v)][idx(y,x)]
              -E[idx(v,u)][idx(x,y)]+E[idx(v,u)][idx(y,x)])/2
             for x,y in inds] for u,v in inds]

def marked_exterior():
    L=2
    sites=[site(i,False) for i in range(L)]
    U=[[F(3,5)],[F(4,5)]]
    P=mul(U,transpose(U))
    PP=kron_matrix(P,P)
    QQ=sub(eye(len(PP)),PP)
    A=mpo_matrix(sites)
    bsites=[{k:mul(mul(transpose(U),v),U) for k,v in a.items()} for a in sites]
    B=mpo_matrix(bsites)
    target=sub(wedge(A),wedge(B))
    ds=[double_site(s) for s in sites]
    marks=[]
    perm=swap_permutation(L)
    for l in range(L):
        msites=[site_with_projection(s,PP if i<l else QQ) if i<=l else s for i,s in enumerate(ds)]
        m=dense(msites,4)
        assert all(m[i][j]==m[perm[i]][perm[j]] for i in range(len(m)) for j in range(len(m)))
        marks.append(exterior_restriction(m,L))
    tsum=zero(len(target))
    for m in marks:
        tsum=add(tsum,m)
    assert tsum==target
    out=[]
    for k in (1,2,4):
        truth=tr(power(square(target),k))
        upper=sum(root_relative(tr(power(square(m),k)),2*k,100)[1] for m in marks)**(2*k)
        assert truth<=upper
        out.append(dict(order=k,actual=str(truth),upper=str(upper)))
    return dict(width=L,swap_matrix_entries=4**(2*L),exterior_matrix_entries=len(target)**2,
                moment_bounds=out)

def main():
    results={}
    for power_a,steps in ((40,1),(400,2)):
        a=F(1,2**power_a)
        new,old=step_fixture(diag(1,a),[shrink_vacuum]*steps)
        check_target(new,1/a,180)
        assert not old["gap"]["resolved"]
        assert new["total"][1]-new["total"][0]<F(1,100)
        results[f"vacuum_bias_{power_a}"]={"new":new,"old_resolved":old["gap"]["resolved"]}
    new,old=step_fixture(diag(1,F(1,2**40)),[lambda a:diag(1,0)])
    assert not new["resolved"] and not old["gap"]["resolved"]
    results["erased"]=new
    new,old=step_fixture(diag(1,F(1,2),F(1,4)),[pert,pert])
    check_target(new,F(2),180)
    results["noncommuting"]=new
    results["marked"]=marked_exterior()
    for n in (1,2,7):
        for x in (F(1,2**1111),F(3,2**401),F(1),F(153,11)):
            lo,hi=root_relative(x,n,100)
            assert lo>0 and lo**n<=x<=hi**n and hi/lo<=1+F(1,2**100)
    print(json.dumps(results,default=encode,indent=2))
if __name__=="__main__":
    main()
