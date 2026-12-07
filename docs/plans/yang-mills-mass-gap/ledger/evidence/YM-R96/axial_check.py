"""Independent Z2 direct enumeration of a periodic 2 x 1 x 1 x 2 Wilson box."""
from fractions import Fraction
from itertools import product

# Three spatial links at each of the two sites. Positive plaquettes have weight 4.
def spatial_pluses(spins):
    total=0
    for x in range(2):
        for i in range(3):
            for j in range(i+1,3):
                xi=(x+(i==0))%2
                xj=(x+(j==0))%2
                val=spins[3*x+i]*spins[3*xi+j]*spins[3*xj+i]*spins[3*x+j]
                total+=val==1
    return total

def transform(y,h):
    return tuple(h[x]*y[3*x+i]*h[(x+(i==0))%2] for x in range(2) for i in range(3))

def transfer():
    states=list(product((-1,1), repeat=6))
    p=[spatial_pluses(s) for s in states]
    bare=[[2**(p[i]+p[j])*4**sum(a==b for a,b in zip(x,y)) for j,y in enumerate(states)]
          for i,x in enumerate(states)]
    hset=list(product((-1,1),repeat=2))
    idmap={x:i for i,x in enumerate(states)}
    gauge=[[idmap[transform(y,h)] for h in hset] for y in states]
    # Each row of pbar is four times the group average of the temporal-gauge transfer.
    pbar=[[sum(bare[i][k] for k in gauge[j]) for j in range(64)] for i in range(64)]
    assert all(pbar[i][j]==pbar[j][i] for i in range(64) for j in range(64))
    trace2=sum(x*x for row in pbar for x in row)
    full2=sum(x*x for row in bare for x in row)
    return Fraction(trace2,2**16),Fraction(full2,2**12)

def direct():
    shape=(2,1,1,2)
    sites=list(product(*(range(n) for n in shape)))
    index={x:i for i,x in enumerate(sites)}
    def advance(x,axis):
        y=list(x); y[axis]=(y[axis]+1)%shape[axis]; return tuple(y)
    masks=[]
    for x in sites:
        for i in range(4):
            for j in range(i+1,4):
                links=((x,i),(advance(x,i),j),(advance(x,j),i),(x,j))
                mask=0
                for origin,axis in links: mask ^= 1<<(4*index[origin]+axis)
                masks.append(mask)
    histogram=[0]*25
    for bits in range(2**16):
        negative=sum((bits&mask).bit_count()%2 for mask in masks)
        histogram[24-negative]+=1
    return Fraction(sum(count*4**i for i,count in enumerate(histogram)),2**16)

physical,bare=transfer()
explicit=direct()
assert physical==explicit and bare>physical
print("Z2 2x1x1x2, weights 4:1, Haar-normalized")
print("Direct 65,536-field partition:", explicit)
print("Gauge-projected transfer trace:", physical)
print("Unprojected temporal-gauge trace:", bare)
