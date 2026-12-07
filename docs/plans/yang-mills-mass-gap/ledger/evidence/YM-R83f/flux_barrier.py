"""Independent finite four-torus checks with exact integer cochains and finite quaternions."""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations,permutations,product
from math import prod,lcm

edges=tuple(combinations(range(4),2))
def permute(mask,p):
    return tuple(mask[edges.index(tuple(sorted((p[i],p[j]))))] for i,j in edges)
def classes():
    rows=Counter()
    for mask in product((0,1),repeat=6):
        a,b,c,d,e,f=mask
        if not ((a*f+b*e+c*d)%2): continue
        canon=min(permute(mask,p) for p in permutations(range(4)))
        rows[canon]+=1
    assert sorted((sum(k),v) for k,v in rows.items())==[(2,3),(3,12),(4,12),(6,1)]
    print('nondegenerate cocycles by number of planes',sorted((sum(k),v) for k,v in rows.items()))

def gram_energy(mask,gram):
    return 2*sum(gram[i][j] if flip else 1-gram[i][j] for (i,j),flip in zip(edges,mask))

def controls():
    # g_ij squared, all cos/sin chosen algebraically. For disjoint sheets two
    # links are central; the other witnesses have four unit imaginary links.
    path={ (0,2),(0,3),(1,3) }
    labels=[0,0,1,1]
    g=[[F(labels[i]==labels[j]) for j in range(4)] for i in range(4)]
    assert gram_energy(tuple(e in path for e in edges),g)==2
    paw={(0,3),(1,2),(1,3),(2,3)}
    g=[[1,F(3,4),F(3,4),0],[F(3,4),1,F(1,4),0],[F(3,4),F(1,4),1,0],[0,0,0,1]]
    assert gram_energy(tuple(e in paw for e in edges),g)==F(3,2)
    g=[[1 if i==j else F(1,9) for j in range(4)] for i in range(4)]
    assert gram_energy((1,)*6,g)==F(4,3)
    print('exact all-unit witnesses, path/paw/tetrahedron',2,F(3,2),F(4,3))

def finite_minima():
    # Integer rays include the axes, a tetrahedron, and a 60-degree pair,
    # their bisector and normal. None is normalized in floating arithmetic.
    dirs=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,1),(-1,1,1),(1,-1,1),(1,1,-1),(1,1,0),(1,0,1),(2,1,1)]
    norm=[sum(t*t for t in p) for p in dirs]
    scale=lcm(*(x*y for x in norm for y in norm if x*y))
    cost=[[0 if not x*y else scale-(scale*sum(a*b for a,b in zip(u,v))**2)//(x*y)
           for v,y in zip(dirs,norm)] for u,x in zip(dirs,norm)]
    masks=[(0,0,1,1,0,0),(0,1,1,0,1,0),(0,0,1,1,1,1),(1,)*6]
    exact=[2,2,F(3,2),F(4,3)]
    minima=[12*scale]*4
    for points in product(range(len(dirs)),repeat=4):
        face=[cost[points[i]][points[j]] for i,j in edges]
        for s,mask in enumerate(masks):
            t=2*sum(scale-a if v else a for v,a in zip(mask,face))
            minima[s]=min(minima[s],t)
    vals=[F(x,scale) for x in minima]
    assert vals==exact
    print('independent exact finite subgroup/ray minima over',len(dirs)**4,'tuples',*(str(x) for x in vals))

def toron(lengths,mask):
    points=list(product(*(range(n) for n in lengths)))
    def adv(x,k):
        a=list(x);a[k]=(a[k]+1)%lengths[k];return tuple(a)
    def link(x,k):
        ans=F(0)
        for (i,j),m in zip(edges,mask):
            if not m: continue
            if k==j: ans+=F(x[i],lengths[i]*lengths[j])
            if k==i and x[i]==lengths[i]-1: ans-=F(x[j],lengths[j])
        return ans
    for x in points:
        for (i,j),m in zip(edges,mask):
            angle=link(x,i)+link(adv(x,i),j)-link(adv(x,j),i)-link(x,j)
            sheet=m*(x[i]==lengths[i]-1 and x[j]==lengths[j]-1)
            assert ((angle+sheet-F(m,lengths[i]*lengths[j]))%2)==0
    print('exact rational toron check',lengths,sum(mask),'planes',6*len(points),'plaquettes')

def qmul(a,b):
    # Q8 in the signed encoding (+-1,+-i,+-j,+-k) -> +-1..4.
    a0,b0=abs(a)-1,abs(b)-1
    table=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    return (1 if a*b>0 else -1)*table[a0][b0]
def qi(a): return a if abs(a)==1 else -a
def tr(a): return a if abs(a)==1 else 0
def qprod(vals):
    out=1
    for x in vals:out=qmul(out,x)
    return out

def nonabelian(lengths,mask):
    points=list(product(*(range(n) for n in lengths)))
    def adv(x,k,t=1):
        a=list(x);a[k]=(a[k]+t)%lengths[k];return tuple(a)
    # A deliberately noncommuting, reproducible Q8 connection.
    state=917
    links={}
    group=(1,-1,2,-2,3,-3,4,-4)
    for x in points:
        for k in range(4):
            state=(1103515245*state+12345)%(2**31)
            links[x,k]=group[(state>>15)&7]
    def hol(x,k):
        return qprod(links[adv(x,k,t),k] for t in range(lengths[k]))
    def plaquette(x,i,j):
        return qprod((links[x,i],links[adv(x,i),j],qi(links[adv(x,j),i]),qi(links[x,j])))
    total=[0]*6
    lhs=0
    checked=0
    for x in points:
        w=[hol(x,k) for k in range(4)]
        micro=0
        for h,((i,j),m) in enumerate(zip(edges,mask)):
            pp=plaquette(x,i,j)
            sign=(-1)**(m*(x[i]==lengths[i]-1 and x[j]==lengths[j]-1))
            total[h]+=1-sign*tr(pp)
            c=qprod((w[i],w[j],qi(w[i]),qi(w[j])))
            micro+=1-(-1)**m*tr(c)
            # Rectangle axial tree: bottom path to column offset a, then
            # its vertical path to row offset b. Reverse the order of columns.
            word=1;plane_cost=0
            for a in reversed(range(lengths[i])):
                y=adv(x,i,a)
                transport=qprod(links[adv(x,i,t),i] for t in range(a))
                for b in range(lengths[j]):
                    f=plaquette(y,i,j)
                    sheet=(-1)**(m*(y[i]==lengths[i]-1 and y[j]==lengths[j]-1))
                    word=qmul(word,qprod((transport,sheet*f,qi(transport))))
                    plane_cost+=1-sheet*tr(f)
                    transport=qmul(transport,links[y,j]);y=adv(y,j)
            assert word==(-1)**m*c
            assert 1-tr(word)<=lengths[i]*lengths[j]*plane_cost
            checked+=1
        lhs+=micro
    vol=len(points)
    rhs=sum(F((lengths[i]*lengths[j])**2,vol)*v for (i,j),v in zip(edges,total))
    lhs=F(lhs,vol)
    cap={2:F(2),3:F(2),4:F(3,2),6:F(4,3)}[sum(mask)]
    assert cap<=lhs<=rhs
    print('nonabelian rectangle average',lengths,sum(mask),'one-cell cap',cap,'average',lhs,'weighted action',rhs,'exact based words',checked)

if __name__=='__main__':
    classes(); controls(); finite_minima()
    for lengths in ((1,1,1,1),(2,2,2,2),(2,3,2,4)):
        for neg in ({(0,1),(2,3)},{(0,2),(0,3),(1,3)},{(0,3),(1,2),(1,3),(2,3)},set(edges)):
            mask=tuple(int(e in neg) for e in edges)
            toron(lengths,mask);nonabelian(lengths,mask)
