"""Exact constants of the SU(2) column-coupling criterion, with no special-function library."""
from fractions import Fraction as F
from math import factorial

def exp_upper(x,n):
    partial=sum(x**j/factorial(j) for j in range(n+1))
    return partial+x**(n+1)/factorial(n+1)/(1-x/(n+2))

assert sum(F(6)**j/factorial(j) for j in range(22))>400
x=F(1,400)
epsilon=(1+x)/(1-x)**3-1
strength=F(1,64)
ratio=exp_upper(8*strength,18)*(1+epsilon)/(1-epsilon)
delta=(ratio-1)/(ratio+1)
row=48*strength/(1-2*delta)
boundary=2/(1-row)
assert epsilon<F(11,1000) and delta<F(73,1000)
assert row<F(88,100) and boundary<17
print("uniform rational majorants (rounded up)")
for name,value in (("kernel deviation",epsilon),("block disagreement",delta),("weighted row sum",row),("boundary prefactor",boundary)):
    ceil=(-(-value*10**8//1))
    print(name, f"{float(ceil/F(10**8)):.8f}")
print("Hamiltonian regime bB < 1/384, energy times B >= log(2)/6")
