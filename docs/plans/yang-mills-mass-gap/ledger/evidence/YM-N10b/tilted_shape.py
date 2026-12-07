"""Exact rational lower and upper bounds for a smooth finite exponential-tilt shape."""
from fractions import Fraction as F

K=220
beta=F(23467,10000)
h=F(15,100)
z0=F(925,1000)
exclusion=F(84,10000)
epsilon=F(1,10**170)
widths=[F(1,16),F(1,16),F(1,8),F(15,100),F(15,100),F(15,100),F(15,100),F(15,100)]
def exp_lower(x,n):
    term=total=F(1)
    for j in range(1,n+1):
        term=term*x/j
        total+=term
    return total

# b=2 atanh(1/K), cosh(b)=(K²+1)/(K²−1).
c_b=F(K*K+1,K*K-1)
b_upper=F(2*K,K*K-1)
assert beta*K*z0-b_upper > 450
assert exp_lower(F(3,4),2)>2 and F(4*K,2**600)<epsilon
e=exp_lower(beta*K*h/2,48)
t_lower=(e-1)/(e+1)
second_lower=4*(t_lower-t_lower**3/3)/(beta*K*h)
mean_upper=4*K/(beta*h*(K*K-1))
# Couple a uniform continuous position to its 52-bit midpoint. Including binary64
# evaluation of the affine map and decimal formatting gives |delta z| < 1e-15.
position_error=F(1,10**15)
value_error=beta*K*K*position_error
var_lower=second_lower-2*epsilon-2*(1+epsilon)*value_error-(mean_upper+epsilon+value_error)**2
shape_var_lower=(beta*h)**2*var_lower/32
assert shape_var_lower > F(1108,100000)**2
assert beta*(h*mean_upper+epsilon)<F(19,1000)
assert (F(52,1000)+F(19,1000))/(2*beta)<1
def range_bound(distance):
    return 2*(1+c_b)/exp_lower(beta*K*distance,35)+2*epsilon
near=range_bound(exclusion)
far=range_bound(h/2-position_error)
upper=(F(3,2)*beta)**2*(h*h*near**2+sum(v*v for v in widths[:-1])*far**2)/96
assert upper < F(3,1000)**2
continuous_miss=(1-2*exclusion/h)**3
registered_miss_lower=(1-2*(exclusion+position_error)/h)**3
assert registered_miss_lower > F(7002,10000)
print(f"continuous-position miss probability = {continuous_miss} = {float(continuous_miss):.9f}")
print(f"52-bit position miss probability > {registered_miss_lower.numerator*10**14//registered_miss_lower.denominator/10**14:.14f}")
print(f"lower bound on true shape SE = {float(shape_var_lower)**.5:.10f}")
print(f"upper bound on pre-floor ideal pilot shape SE on that event = {float(upper)**.5:.10f}")
print(f"registered shape floor = 0.003; maximal SE at the scalar-model gate = {(0.05119485-0.0224747583)/(2.04+.842):.10f}")
