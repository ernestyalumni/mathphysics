"""Exact bidegree-(2,2) check using the 24 proper signed permutation rotations."""
from fractions import Fraction as Q
from itertools import permutations, product

axes = ((1,2,0),(1,-1,1))
atoms = [
    ((Q(3,5),(Q(4,5),0,0)), (0,(Q(3,5),Q(4,5),0))),
    ((Q(-5,13),(0,Q(12,13),0)), (Q(4,5),(Q(-3,5),0,0))),
]
beta = Q(7,5)
rotations = []
for perm in permutations(range(3)):
    inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1,3))
    for signs in product((-1,1), repeat=3):
        if signs[0]*signs[1]*signs[2] == (-1)**inversions:
            rotations.append((perm,signs))


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def multiply(a,b):
    out = {}
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            if i+k <= 2 and j+l <= 2:
                key = (i+k,j+l)
                out[key] = out.get(key,0)+v*w
    return out


def local_series(faces, rotation):
    p,sgn = rotation
    linear = second = Q(0)
    for (x,y), b in zip(faces,axes):
        assert x*x+dot(y,y)==1
        ry = tuple(sgn[k]*y[p[k]] for k in range(3))
        linear -= beta*dot(ry,b)
        second -= beta*x*dot(b,b)
    return (1,linear,(second+linear*linear)/2)


def composite(faces):
    linear = -beta*sum(x*dot(b,b) for (x,_),b in zip(faces,axes))
    paired = sum(dot(b,d)*dot(y,z) for (_,y),b in zip(faces,axes)
                 for (_,z),d in zip(faces,axes))
    return linear+beta**2*paired/3


Z = {}
for index, mass in enumerate((Q(2,5),Q(3,5))):
    for R,S in product(rotations, repeat=2):
        a = local_series(atoms[index],R)
        b = local_series(atoms[1-index],S)
        for i,j in product(range(3),repeat=2):
            Z[i,j] = Z.get((i,j),0)+mass*a[i]*b[j]/24**2
assert Z.pop((0,0))==1
assert all(Z.get((1,i))==Z.get((i,1))==0 for i in range(3))
power = {(0,0):1}
log_coefficient = Q(0)
for degree in range(1,5):
    power = multiply(power,Z)
    log_coefficient += Q((-1)**(degree+1),degree)*power.get((2,2),0)
o0,o1 = map(composite,atoms)
direct = 4*log_coefficient
covariance = -Q(6,25)*(o0-o1)**2
assert direct == covariance < 0
print(f"proper color rotations {len(rotations)}, independent rotation pairs {len(rotations)**2}")
print(f"multicolor local observations {o0}, {o1}")
print(f"fourth derivative of the full formal log integral = covariance = {direct}")
print("all mixed powers with one local derivative vanished at the registered orders")
