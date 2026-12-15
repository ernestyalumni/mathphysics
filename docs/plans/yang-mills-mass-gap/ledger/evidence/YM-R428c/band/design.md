# YM-R428c K2. A uniform remainder around the R100 physical band

## Before arithmetic

Keep K1 pinned at 4b15012d. Use its conventions for the
dimensionless SU(2) Hamiltonian at fixed spatial mesh and
periodic even L>=6. Project out constants in the logarithmic
ground transform. Let P project onto all electric energy-six
plaquettes and Q onto all remaining nonconstant physical
states. The proposed expansion of the first physical gap is
  6 - (71/840) u^2 + error.
Derive an absolute error <= C(T) |u|^4 throughout |u|<=T
with C(T) independent of L. The ground-state density bound
does not by itself give this rate. Show the Feshbach inverse
on the Fourier space, the quotient by constants, the ordered
gap including *all* fluxes, and the invariant scalar line
giving an upper estimate. Keep all analytic conclusions under
source review. No continuum extrapolation.

Use one low-priority core on the desktop. Require an independent
exact implementation by another model family. Freeze all sources
before the first evaluation. Compare to the unsharpened variant
with identical K1 coefficients and no improvement to the
first-order transition norms.

## Matrix controls

In the product trace norm of K1, let B(u)= -Π Γ(g(u),.) K^-1.
Test the absolute Taylor coefficient majorant
  D(w)=1-sqrt(1-8w/3+5w²/18).
Compute first-order P←Q and Q←P bounds separately, proposed
1/24 and 9/8. Intermediate electric energies m=0,9,12,13,16.
Let W_m=P M P_m M P. For N=3L³, check diagonal, adjacent and
disjoint entries against the R100 incidence and Haar rules.
Check the double commutator with K and the vacuum subtraction
separately. The resulting second-order effective matrix at
spectral parameter z=6 must have entries -11/840, -1/168, 0
for those three cases. Reproduce all with L=6,8,12,16 and
add a formal N comparison. Check the scalar -71/840 and the
two zero-momentum orthogonal coefficients -11/840.
Check the Lipschitz constant for the second coefficient with
  H_e = sum_{m=9,13,16} |m(12-m)| ||W_m||_1 /
               [36 (m-6)(m-6-e)]
for e=0,1. The relevant column sums are 24/16,72/16,1/4.

## Higher-order estimates

For positive T use {i/1000: i=1..200} together with 1/256,
1/128,1/64,1/32,1/16,1/8,1/10000,1/100000. Use e=0 for
z in [0,6] and e=1 for z in [0,7], c=(3-e)/9. If D(T)>=c
with directed arithmetic, withhold the test. Otherwise with
(a,b)=(4/3,4/3) in the control and (1/24,9/8) in the sharper
test take
  A=4/3-a, B=4/3-b,
  F(w)=6 [D(w)+(D(w)-Aw)(D(w)-Bw)/(c-D(w))].
Use the even part only, proving the transformation taking u to
-u on the full physical space. Test the first 64 positive-order
coefficients of the complete majorant, pre-projection, by two
formal-series implementations. For w=±T round the square root
in D DOWN at 10^-70 before evaluating F. Check this supplies
an upper on both sides. Subtract the exact coefficient
  F2=6(3/4+ab/c).
For q=71/840 set
  G(T)=[(F(T)+F(-T))/2 - F2*T²]/T^4,
  C(T)=[G(T)+q H_e]/(1-H_e*T²).
Require H_e*T²<1. With e=0 accept only when C(T)T²<q.
With e=1 accept only when q T²+C(T)T^4<1. Prove the
bracketing implication of these two different criteria.
Report G and C rounded upward in units 10^-16, and
6-qT²±C(T)T^4 outward at 10^-20, even when a bracketing
test fails but the denominator is safe. Unaccepted values
are diagnostics without a theorem. All decisions use exact
rationals before reporting. Reject a missing vacuum term,
incorrect edge multiplicity, partial omission of Q, a lost
even term, misuse of a formal Taylor coefficient as the
entire remainder, and use past the resolvent guard.

## Predictions

1. All finite and formal second-order matrices agree with
   R100 and the stated multiplicities. Losing the vacuum
   term leaves a spurious long-range entry.
2. The sharper e=0 test decides the strict decrease through
   T=1/50, with C(1/50)<160, and fails at T=1/32.
3. At T=1/256 the sharper theorem has total gap width less
   than 1e-7 and strictly improves K1's lower bound.
4. The sharper e=0 interval reaches at least twice as far
   on the registered grid as the control.
5. The sharper e=1 absolute error theorem reaches T=1/8.
6. No variant reaches T=1/5. The failure is a limit of
   this remainder test, not evidence of a spectral crossing.
