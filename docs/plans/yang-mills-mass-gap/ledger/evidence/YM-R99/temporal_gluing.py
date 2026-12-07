"""Independent rational controls for the multistep temporal bridge and seam scores."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


def periodic_control():
    # Wilson Z2 with a single spatial site and periodic time. The three spatial
    # link chains factor, the temporal signs integrate out. Look at one chain.
    T = 12
    half = T//2
    site = 3
    x = F(1, 2)  # tanh bare coupling
    slopes = (F(2, 3), F(3, 5))
    h = slopes[0]*slopes[1]
    offset = ((-1,F(1,4)), (0,F(1,2)), (1,F(1,4)))
    weights = {j-2: F(comb(4,j),16) for j in range(5)}

    def bridge(a, b, t):
        return (a*x**t+b*x**(half-t))/(1+a*b*x**half)

    def target(a, b):
        return h*sum(weight*bridge(a,b,site+j) for j,weight in weights.items())

    def marginal(z, center):
        return h*sum(p*z[(center+j)%T] for j,p in weights.items())

    def two_outputs(z, i, j):
        # Sum the two independent second-stage selector choices explicitly.
        # Coincident first-stage targets use Y^2=1, not (E[Y|z])^2.
        def first(center):
            return slopes[0]*sum(p*z[(center+k)%T] for k,p in offset)
        val = 0
        for (a, p), (b, q) in product(offset, repeat=2):
            left, right = (i+a)%T, (j+b)%T
            joint = 1 if left == right else first(left)*first(right)
            val += p*q*joint
        return slopes[1]**2*val

    groups = defaultdict(lambda:[F(0)]*5)
    for spins in product((-1,1), repeat=T):
        # Weights are proportional to product (1+x s_i s_(i+1)).
        flips = sum(spins[k] != spins[(k+1)%T] for k in range(T))
        w = (1+x)**(T-flips)*(1-x)**flips
        a, b = spins[0], spins[half]
        plus = marginal(spins,site)
        minus = marginal(spins,-site)
        pair = two_outputs(spins,site,-site)
        assert pair == plus*minus
        collision = two_outputs(spins,1,-1) - marginal(spins,1)*marginal(spins,-1)
        group = groups[a,b]
        for k,new in enumerate([w,w*plus,w*minus,w*pair,w*collision]):
            group[k] += new
    total = sum(g[0] for g in groups.values())
    direct = sum(g[3] for g in groups.values())/total
    seam_square = 0
    for (a,b), (mass,left,right,pair,_) in groups.items():
        p = F((1+a*b*x**half)**2, 4*(1+x**T))
        assert mass/total == p
        assert left/mass == right/mass == target(a,b)
        assert pair/mass == target(a,b)**2
        seam_square += p*target(a,b)**2
    near = sum(g[4] for g in groups.values())/total
    assert seam_square == direct > 0 and near > 0
    mark_p = sum(g[0] for (a,b),g in groups.items() if a==1)
    marked = [g for (a,b),g in groups.items() if a==1]
    residual = (sum(g[3] for g in marked)/mark_p -
                sum(g[1] for g in marked)*sum(g[2] for g in marked)/mark_p**2)
    assert residual > 0
    tv = (target(1,1)-target(-1,1))/2
    predicted_tv = h*sum(p*x**(site+j)*(1-x**(2*(half-site-j)))/(1-x**(2*half))
                         for j,p in weights.items())
    assert tv == predicted_tv
    print(f"Two-stage periodic control, {2**T} fine configurations: "
          f"reflected expectation = two-seam squared mean = {direct}.")
    print(f"Conditioning on one seam leaves covariance {residual}; "
          f"overlapping tag correction near plane {near}.")
    print(f"One boundary-sign change, exact TV on interior output {tv}.")


def compact_score():
    # At b=1, E_b[a] = E_b[u_1^2], for U=(a,u) in S^3. Check all
    # coefficients up through k=30 at general b before numerical evaluation.
    def moment(k):
        return F(0) if k%2 else F(comb(k,k//2), (k//2+1)*4**(k//2))
    for k in range(31):
        lhs = F(moment(k+1),factorial(k))
        rhs = 0 if k == 0 else F(moment(k-1)-moment(k+1),3*factorial(k-1))
        assert lhs == rhs
    print("Compact one-face rotated boundary: direct shift and one-plaquette "
          "conditional-score series agree through coefficient 30.")


def support_control():
    # Exhaust all maximal cone expansions for small schedules using an
    # independent enumeration of offsets and their extreme temporal sites.
    count = 0
    for initial in (4,6):
        for factors in product((3,5), repeat=3):
            for increments in product((0,1), repeat=3):
                lo,hi = 0,0
                a, J = F(1),initial
                radius = F(0)
                for L,bump in zip(factors,increments):
                    J += bump
                    fine_radius = (J+3)*L
                    lo,hi = L*lo-fine_radius,L*hi+fine_radius
                    radius += (J+3)*a
                    a /= L
                cap = F(3,2)*(initial+increments[0]+3)+F(3,4)
                assert -lo*a == hi*a == radius <= cap
                count += 1
    print(f"Exact multistep recurrence and uniform buffer checked on {count} schedules.")


def cover_control():
    # Enumerate covering centers, independently of the claimed diameter bound.
    # A periodic bit mask is one connected arc iff it has at most two transitions.
    n=29
    circle=(1<<n)-1
    def turn(mask, count):
        return ((mask<<count)|(mask>>(n-count)))&circle
    def distance(i,j):
        return min((i-j)%n,(j-i)%n)
    balls=[turn((1<<0)|(1<<1)|(1<<(n-1)),i) for i in range(n)]
    sites=[{0,r} for r in range(1,14)]
    sites += [{0,2,r} for r in range(4,13)] + [{0,24,26},{0,1,28}]
    masks=[sum(1<<j for j in target) for target in sites]
    covers={}
    all_covers={}
    for count in range(1,6):
        for chosen in combinations(balls,count):
            halo=0
            for ball in chosen:
                halo |= ball
            all_covers.setdefault(halo,count)
            if (halo^turn(halo,1)).bit_count()<=2:
                covers.setdefault(halo,count)
    for target,mask in zip(sites,masks):
        k=min(cost for halo,cost in covers.items() if mask&halo==mask)
        expanded={i for i in range(n) if any(distance(i,j)<=1 for j in target)}
        for e in expanded:
            assert all(distance(e,f)-2<=3*k for f in expanded)
            assert all(distance(e,o)-1<=3*k for o in target)
        if target=={0,12}:
            naive=min(cost for halo,cost in all_covers.items() if mask&halo==mask)
            assert (k,naive)==(5,2)
            assert distance(28,13)-2>3*naive and distance(28,12)-1>3*naive
    print(f"Connected-cover charges on {len(sites)} masks of a 29-site circle; "
          "both fail without connectivity at the 0,12 witness (5 vs 2 balls).")


def posterior_control():
    # On the compact central predictor orbits, the corner likelihood at
    # gamma=log 2 is 2^(v*q); its normalizer cancels from the cross ratio.
    def odds(prior):
        def weight(v,w):
            return sum(p*F(2)**(v*a+w*b) for (a,b),p in prior.items())
        return weight(1,1)*weight(-1,-1)/(weight(1,-1)*weight(-1,1))
    shared = {(1,1):F(1,2),(-1,-1):F(1,2)}
    separate = {(a,b):F(1,4) for a,b in product((-1,1),repeat=2)}
    assert odds(shared)==F(289,64) and odds(separate)==1
    print("Same compact one-output noise and marginal; two central-predictor "
          "posteriors give exact coarse corner odds 289/64 and 1.")


if __name__ == "__main__":
    periodic_control()
    compact_score()
    support_control()
    cover_control()
    posterior_control()
