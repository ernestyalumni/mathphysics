"""Exact checks of selected-trace thresholds and finite periodic noisy-word tests."""
from fractions import Fraction as F
from itertools import product
from math import comb


def cubic(q, values):
    a, b, c, d = values
    return q*a-(2*q+1)*b+(q+2)*c-d


def curvature(n):
    return F(1, n**8)-F(2, (n+1)**8)+F(1, (n+2)**8)


def ultraviolet():
    root = curvature(2)/curvature(1)
    assert root == F(311021, 85337600)
    for n in [1, 3, 31]:
        values = [F(1, (n+k)**8) for k in range(4)]
        # Integral in the limiting energy law, with p_q(exp(-E)).
        # The factor (1-x)^2 has coefficients (-1)^j binomial(2,j).
        for q in [F(1,300), F(1,200), F(1,2)]:
            integral = sum((-1)**j*comb(2,j)*(q*F(1, (n+j)**8)-F(1, (n+j+1)**8))
                           for j in range(3))
            assert integral == cubic(q, values)
        print(f"Trace transform, separation {n}r: threshold {float(curvature(n+1)/curvature(n)):.12f}")
    assert curvature(3) > 0
    assert F(1,300) < root < F(1,200) < curvature(4)/curvature(3)
    print(f"Initial exact threshold {root}; scaled q=1/200 form "
          f"{cubic(F(1,200), [F(1, k**8) for k in range(1,5)])}.")


def matrix_product(a, b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))


def periodic_from_transfer(sites, period, lam, signal):
    sites = sorted(j % period for j in sites)
    assert len(set(sites)) == len(sites)
    # Compress T^gap exactly using the two scalar transfer eigenvalues.
    eye = ((1,0),(0,1))
    sign = ((1,0),(0,-1))
    def heat(n):
        z = lam**n
        return (((1+z)/2,(1-z)/2),((1-z)/2,(1+z)/2))
    mat = eye
    pos = 0
    for j in sites:
        mat = matrix_product(matrix_product(mat, heat(j-pos)), sign)
        pos = j
    mat = matrix_product(mat, heat(period-pos))
    return signal**len(sites)*(mat[0][0]+mat[1][1])/(1+lam**period)


def periodic_from_bonds(sites, period, lam, signal):
    sites = sorted(j % period for j in sites)
    if len(sites)%2:
        return F(0)
    d = sum(b-a for a,b in zip(sites[::2], sites[1::2]))
    return signal**len(sites)*(lam**d+lam**(period-d))/(1+lam**period)


def phase_localization():
    q, s = F(1,2), F(2,3)
    fast, slow = F(1,4), F(3,4)
    weights = {fast:F(3,4), slow:F(1,4)}
    def form(x):
        return s**2*x**2*(q-x)*(1-x)**2
    wanted = form(slow)
    unfiltered = sum(w*form(x) for x,w in weights.items())
    assert unfiltered > 0 > wanted
    spectator, R = s**2*fast, 8
    future = [(1, (1,R,R+1)), (-spectator, (1,))]
    den_future = [(1, (R,R+1)), (-spectator, ())]
    def pair(voices, t, period):
        result = 0
        for (a, left), (b, right) in product(voices, repeat=2):
            sites = tuple(-j for j in left) + tuple(j+t for j in right)
            for x, prob in weights.items():
                corr = periodic_from_transfer(sites, period, x, s)
                assert corr == periodic_from_bonds(sites, period, x, s)
                result += a*b*prob*corr
        return result
    print(f"Two-phase test: plain mixed stencil {unfiltered}, selected stencil {wanted}.")
    for period in [32, 128, 256]:
        periods = [pair(future,t,period) for t in range(4)]
        den = pair(den_future,0,period)
        ratio = cubic(q,periods)/den
        assert den > 0
        print(f"Period {period:3d}: normalized marked stencil {float(ratio):.12f}; "
              f"absolute error {float(abs(ratio-wanted)):.3g}.")
    assert abs(ratio-wanted) < F(1,10**26)
    assert wanted == -F(1,256)


def slow_modes():
    q = F(3,4)
    # Disorder-free mixture of slow modes in a single product Markov process.
    modes = [(F(1,2**i), 1-F(1,2**i)) for i in range(1,9)]
    def corr(n):
        return sum(a*a*x**n for a,x in modes)
    def diff(n):
        direct = corr(n)-2*corr(n+1)+corr(n+2)
        assert direct == sum(a*a*(1-x)**2*x**n for a,x in modes)
        return direct
    ratios = [diff(n+1)/diff(n) for n in (0, 4, 16, 64, 256)]
    assert ratios == sorted(ratios) and ratios[0]<q<ratios[-1]
    assert cubic(q, [corr(256+j) for j in range(4)]) < 0
    print("First eight independent slow modes, ratios at 0,4,16,64,256: "
          + ", ".join(f"{float(x):.9f}" for x in ratios))


def nontrivial_train():
    q, b, signal, d = F(1,2), F(1,3), F(2,3), F(1,2)
    phases = [(F(1,4), F(3,4), 0),(F(3,4),F(1,4),1)]
    def exp_read(lam, time, marks):
        ans = 0
        for signs in product((-1,1),repeat=len(time)):
            mass=F(1,2)
            for i in range(len(time)-1):
                mass *= (1+signs[i]*signs[i+1]*lam**(time[i+1]-time[i]))/2
            for sign,(offset,slope) in zip(signs,marks):
                mass *= offset+slope*sign
            ans += mass
        return ans
    goal=F(-1,256)
    previous=None
    for R in (2,4,8,16,64):
        numerator=denominator=0
        for x,weight,mean in phases:
            far=(mean,d)
            central=(b,signal)
            vals=[exp_read(x,[-R,-1,1+t,R+t], [far,central,central,far])
                  for t in range(4)]
            num=cubic(q,vals)
            den=exp_read(x,[-R,R],[far,far])
            assert num == (q-x)*(1-x)**2*(mean*signal*x+b*d*x**R)**2
            assert den == mean**2+d**2*x**(2*R)
            numerator+=weight*num
            denominator+=weight*den
        assert numerator!=F(1,4)*goal and denominator!=F(1,4)
        ratio=numerator/denominator
        err=abs(ratio-goal)
        if previous is not None:
            assert err<previous
        previous=err
        print(f"Nonfactorizing infinite-line train R={R:2d}: "
              f"normalized stencil {float(ratio):.12f}, error {float(err):.3g}.")


def null_phase():
    # Lebesgue phase chi; x=3/4-chi/2, continuous central reading.
    # P_m=(1-chi)^m is available from an additional mark of mean chi.
    from math import factorial
    for m in (0,4,256):
        num=0
        for i,c in enumerate((F(1,2),-2,F(5,2),-1)):
            k=i+2
            for j in range(k+1):
                beta=F(factorial(j)*factorial(2*m),factorial(2*m+j+1))
                num+=F(4,9)*c*comb(k,j)*F(3,4)**(k-j)*F(-1,2)**j*beta
        den=F(1,2*m+1)
        value=num/den
        print(f"Zero-mass point, m={m:3d}: normalization {den}, "
              f"normalized stencil {float(value):.12f}.")
    assert abs(value-F(-1,256))<F(1,10**5)


if __name__ == "__main__":
    ultraviolet()
    phase_localization()
    slow_modes()
    nontrivial_train()
    null_phase()
