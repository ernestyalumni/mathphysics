"""Exact finite fixtures and synthetic writer-format corruption tests."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt

import numpy as np

import fork_input as raw
from fork_pencil import eig,metric,spectra
from matrix_reduce import directions,jack,moments,report,BLOCKS


def demand(condition):
    if not condition:
        raise AssertionError("synthetic control mismatch")


def close(x,y):
    np.testing.assert_allclose(np.asarray(x,dtype=float),np.asarray(y,dtype=float),atol=1e-12,rtol=1e-12)


def control_a():
    states=np.array(((1,0),(-1,0),(0,1),(0,-1)),dtype=object)
    eye=np.eye(2,dtype=int).astype(object)
    low,up=0*eye,0*eye
    projected_upper = Q(0)
    rotated_direction = np.array([Q(-1,5),Q(-7,5)],dtype=object)  # (1,-1) times rot
    def transition(i,j):
        return Q(1,8)+int(i==j)*Q(1,2)
    for i,j,k,a,b in product(range(4),repeat=5):
        x,f1,f2,g1,g2=states[[i,j,k,a,b]]
        weight=Q(1,4)*transition(i,j)*transition(i,k)*transition(0,a)*transition(0,b)
        low+=weight*Q(1,2)*np.outer(f1-f2,f1-f2)
        projected_upper += weight*(rotated_direction@(x-g1))*(rotated_direction@(x-g2))
        u=np.outer(x-g1,x-g2)
        up+=weight*Q(1,2)*(u+u.T)
    gamma=sum(np.outer(x,x) for x in states)*Q(1,4)
    gap=up-low
    demand(np.array_equal(gamma,Q(1,2)*eye) and np.array_equal(low,Q(3,8)*eye))
    demand(np.array_equal(up,np.diag([Q(3,4),Q(1,2)])))
    demand(np.array_equal(gap,np.diag([Q(3,8),Q(1,8)])))
    rot=np.array(((3,-4),(4,3)),dtype=object)*Q(1,5)
    diff=np.array([1,-1],dtype=object)
    demand(projected_upper==diff@(rot@up@rot.T)@diff)
    for a,answer in ((up,[[59,12],[12,66]]),(gap,[[43,24],[24,57]])):
        factor=100 if a is up else 200
        demand(np.array_equal(factor*(rot@a@rot.T),answer))
        d=np.array([1,-1],dtype=object)
        demand(d@(rot@a@rot.T)@d==(d@rot)@a@(rot.T@d))
    for a,answer in ((low,[.75,.75]),(gamma,[1,1]),(up,[1,1.5]),(gap,[.25,.75])):
        pencil=eig(2*np.asarray(a,dtype=float))[0]
        close(pencil,answer)


def control_b():
    a,b=np.eye(2,dtype=int).astype(object)
    up=Q(1,2)*(np.outer(a,b)+np.outer(b,a))
    demand(np.array_equal(up,[[0,Q(1,2)],[Q(1,2),0]]))
    v=np.array([1,-1],dtype=object)
    demand(Q(1,2)*v@up@v==Q(-1,2))
    close(eig(np.asarray(up,dtype=float))[0],[-.5,.5])


def control_c():
    obs=np.array([[1,2],[2,4],[3,6]])
    c=obs-obs.mean(axis=0)
    cov=c.T@c/2
    demand(np.array_equal(cov,[[1,2],[2,4]]))
    vals,_,basis=metric(cov)
    close(vals,[0,5])
    demand(basis.shape==(2,1))
    mats={k:cov for k in ("Gamma","L","U","D")}
    mats["G"]=np.zeros_like(cov)
    p,_,error,valid=spectra(mats,basis)
    demand(valid and error<=1e-6)
    close(p["L"],[1])
    _,_,empty=metric(0*cov)
    p,w,err,valid=spectra(mats,empty)
    demand(not valid and p["L"] is None and w is None and err is None)


def control_d():
    obs=np.array([2,1],dtype=object)
    s=np.array([[[1,3],[1,1]],[[3,0],[2,3]],[[1,2],[0,1]],[[4,-1],[1,0]]],dtype=object)
    weights=np.array([2,1],dtype=object)
    expected=np.array([[[9,-10],[-10,22]],[[-4,10],[10,-8]],[[-13,20],[20,-30]],
                       [[Q(5,2),-3],[-3,7]]],dtype=object)*Q(1,4)
    out=np.zeros((4,2,2),dtype=int).astype(object)
    for j in range(2):
        f1,f2,g1,g2=s[:,j]
        m=np.outer(obs-g1,obs-g2)
        l=np.outer(f1-f2,f1-f2)*Q(1,2)
        u=(m+m.T)*Q(1,2)
        d=(np.outer(obs-f1,obs-f1)+np.outer(obs-f2,obs-f2))*Q(1,4)
        out+=weights[j]*Q(1,2)*np.stack((l,u,u-l,d))
    demand(np.array_equal(out,expected))
    _,ds=directions(2)
    m,v=moments(obs.astype(float),s.astype(float),weights.astype(float),ds)
    close(m,expected)
    close(v[:,2],[11/8,1,-3/8,7/16])
    close(v[:,3],[51/8,-4,-83/8,31/16])
    close(v[:,2]-v[:,3],2*m[:,0,1])


def control_e():
    x=np.arange(50)
    block=x*BLOCKS//len(x)
    j=jack([x.mean()]+[x[block!=b].mean() for b in range(BLOCKS)])
    close([j["estimate"],j["se"]],[24.5,sqrt(26/3)])
    demand(jack([1.]+[0.]*24+[None])["se"] is None)


def control_parser():
    n,width,side,cubes=2,8,24,2
    z=(0,1,2,3)
    density=raw.geometry(n,width)[z]
    lines=["O 0 observed 0.5 0 0 0 0 1 2 3 4 5 6"]
    for j in range(cubes):
        for k,label in enumerate(raw.LABELS):
            lines.append(f"Z 0 {j} 0 1 2 3 {density:.17e} {1/(16*density):.17e} "
                         f"{label} {1+k*cubes+j} 0 1 0 2 0 3")
    lines.append("# END")
    def parse(rows):
        return list(raw.configurations(iter(rows).__next__,1,cubes,width,side,n))
    demand(len(parse(lines))==1)
    for i,old,new in ((1,"equilibrium_1","equilibrium_2"),(1,"Z 0 0","Z 0 1"),
                      (2," 3 0 1"," 99 0 1"),(3," 0 1 2 3 "," 1 1 2 3 "),
                      (1,f"{density:.17e}","0.123"),(0,"observed 0.5","observed nan"),
                      (-1,"# END","# INCOMPLETE")):
        altered=lines.copy()
        altered[i]=altered[i].replace(old,new)
        demand(altered!=lines)
        try:
            parse(altered)
        except ValueError:
            continue
        raise AssertionError("raw parser accepted damaged fixture")


def control_report():
    labels,dirs=directions(6)
    rows=[]
    for i in range(50):
        o=np.array([((i+1)**(k+1))%53 for k in range(6)],dtype=float)
        shifted=np.stack((o+1,o-1,o+2,o-2))[:,None,:]
        m,v=moments(o,shifted,np.ones(1),dirs)
        rows.append((o,m,v))
    result=report(*(np.stack(x) for x in zip(*rows)),dirs,labels,2)
    demand(result["rank"]["mode"]=="FULL_SPAN" and result["rank"]["defined_replicates"]==25)
    demand(len(result["directions"])==36 and result["relative_gap_max"]["estimate"] is None)
    close(result["matrices"]["G"]["estimate"],-6*np.ones((6,6)))
    demand(result["pencils"]["G"]["estimate"][0]<0)

def run():
    for name,func in (("A exact four-state law",control_a),("B signed indefinite",control_b),
                      ("C covariance rank",control_c),("D weighted polarization",control_d),
                      ("E block error",control_e),("F fork writer schema",control_parser),
                      ("G full synthetic report",control_report)):
        func()
        print("PASS",name,flush=True)
