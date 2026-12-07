"""Independent tree-frame change of variables and compact ribbon curvature checks."""
from fractions import Fraction as F
from itertools import combinations,product
from math import cos,pi
from functools import reduce
def mul(a,b):
    table=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    return (1 if a*b>0 else -1)*table[abs(a)-1][abs(b)-1]
def inv(a):return a if abs(a)==1 else -a
def tr(a):return a if abs(a)==1 else 0

def action_test():
    dims=(3,4,4,4);b=2;r=1
    pts=list(product(*(range(d) for d in dims)))
    def inc(x,j):
        y=list(x);y[j]=(y[j]+1)%dims[j];return tuple(y)
    def tree(U):
        frame={}
        for a,j,k,l in pts:
            if a>=2 or j>r+1:continue
            start=(0,0,k-k%b,l-l%b);x=start;v=1
            for axis,steps in enumerate((a,j,k%b,l%b)):
                for _ in range(steps):
                    v=mul(v,U[x,axis]);x=inc(x,axis)
            frame[(a,j,k,l)]=v
        return frame
    def change(U,direction,angle=2):
        g=tree(U);V=dict(U)
        for x in pts:
            if x[0]==0 and 1<=x[1]<=r:
                V[x,0]=mul(mul(inv(g[x]),mul((angle if direction==1 else inv(angle)),g[x])),U[x,0])
        assert tree(V)==g
        return V
    def face(U,x,i,j):
        return reduce(mul,(U[x,i],U[inc(x,i),j],inv(U[inc(x,j),i]),inv(U[x,j])))
    group=(1,-1,2,-2,3,-3,4,-4);state=717
    def val():
        nonlocal state
        state=(1103515245*state+12345)%(2**31);return group[(state>>15)&7]
    arbitrary={(x,i):val() for x in pts for i in range(4)}
    assert change(change(arbitrary,1),-1)==arbitrary
    print('noncommuting finite-gauge bijection: recovered',len(arbitrary),'links from exact inverse')
    h={x:val() for x in pts}
    flat={(x,i):mul(inv(h[x]),h[inc(x,i)]) for x in pts for i in range(4)}
    V=change(flat,1)
    counts=dict(target=0,returning=0,boundary=0);cost=0
    for x in pts:
        for i,j in combinations(range(4),2):
            assert tr(face(flat,x,i,j))==1
            t=tr(face(V,x,i,j))
            if (i,j)==(0,1) and x[0]==0 and x[1]==0:
                assert t==0;cost+=1+abs(t);counts['target']+=1
            else:
                cost+=1-t
                if (i,j)==(0,1) and x[0]==0 and x[1]==1:
                    assert t==0;counts['returning']+=1
                elif i==0 and j>=2 and x[0]==0 and x[1]==1 and x[j]%b==b-1:
                    counts['boundary']+=1
                else:assert t==1
    A=dims[2]*dims[3]
    assert counts==dict(target=A,returning=A,boundary=2*A//b)
    assert cost<=2*A+2*counts['boundary']
    print('pure gauge with different patch frames:',counts,'bridge cost',cost,'interior cost',2*A)
    # A projectively flat baseline with one negative (0,1) sheet at the
    # same target. Locally its seam is killed by a central i-link sign for
    # j>=1; those link signs never occur in the chosen tree.
    background={}
    for x in pts:
        for i in range(4):
            seam=2 if i==0 and x[0]==0 else 3 if i==1 and x[1]==0 else 1
            background[x,i]=mul(inv(h[x]),mul(seam,h[inc(x,i)]))
    marked=lambda x,i,j: (i,j)==(0,1) and x[0]==0 and x[1]==0
    assert all(tr(face(background,x,i,j))==(-1 if marked(x,i,j) else 1) for x in pts for i,j in combinations(range(4),2))
    for U,pre in ((flat,False),(background,True)):
        changed=change(U,1,angle=-1)
        assert change(changed,-1,angle=-1)==U
        newcost=sum(1-(-1 if (marked(x,i,j) and not pre) else 1)*tr(face(changed,x,i,j)) for x in pts for i,j in combinations(range(4),2))
        assert newcost==2*A
        print('physical pi insertion, initial negative sheet',int(pre),'new target cost zero, return cost',newcost)

def abelian():
    for r in (1,2,4,8):
        # Angles are represented in units of pi/2. No computed trigonometric
        # value enters the exact enumeration of the jumps.
        angles=[F(0)]+[F(r+1-j,r) for j in range(1,r+1)]+[F(0)]
        jumps=[angles[j]-angles[j+1] for j in range(r+1)]
        assert jumps==[-1]+[F(1,r)]*r
        phys=r*(1-cos(pi/r))
        assert phys<=pi*pi/(2*r)
        per=1+r*(1-cos(pi/(2*r)))
        upper=1+pi*pi/(8*r)
        assert per<=upper
        print('return width',r,'bridge cost per target',format(per,'.12g'),'bridge upper',format(upper,'.12g'),'physical return',format(phys,'.12g'))
if __name__=='__main__':action_test();abelian()
