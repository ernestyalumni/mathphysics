"""Exact checks of the binary-sharp collision estimate and five seed doublings."""
from fractions import Fraction as Q
from itertools import product


def collision_control():
    count = tight = 0
    for weights in product(range(9), repeat=4):
        total = sum(weights)
        squared = sum(w*w for w in weights)
        fourth = sum(w**4 for w in weights)
        slack = (total**2-squared)**2-2*(squared**2-fourth)
        assert slack >= 0 and (slack == 0) == (sum(w>0 for w in weights) <= 2)
        count += 1
        tight += slack == 0
    print("spectra",count,"tight",tight)


def growth_control():
    budget = Q(1,45)
    multipliers = [Q(1), Q(2013,1000), Q(408,100), Q(838,100)]
    for a,b in zip(multipliers, multipliers[1:]):
        assert a*budget <= Q(1,9)
        assert 2*a+Q(29,50)*a*a*budget <= b
    assert multipliers[-1]*budget <= Q(3,16)
    assert Q(5,8)*multipliers[-1]**2 <= 44
    values = [budget]+[Q(x,100000) for x in (2173,2078,1901,1591)]+[Q(1,80)]
    print("step\tupper_before\tquadratic_upper\tupper_after_rounding")
    for step,(a,b) in enumerate(zip(values, values[1:]),1):
        next_value = 44*a*a
        assert a <= budget and next_value <= b
        print(step,a,next_value,b,sep="\t")


if __name__ == "__main__":
    collision_control()
    growth_control()
