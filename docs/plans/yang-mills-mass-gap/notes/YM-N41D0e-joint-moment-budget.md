# N41D0e: replace separate uniform moment maxima by a joint row budget

## Result

The projected two-corner inequality (N41 (16)) admits a
sufficient criterion involving one upper bound on common-frame
mean variance and one scalar weighted polynomial bound on the
same ancestor. This can retain correlations among the five
single-corner moments. It is useful if any one of the separate
fixed allocations in D0d fails uniformly. No data-driven
threshold change, uniform sign calculation, or physical
full-spin conclusion is asserted by this paper.

## Derivation

Use the notation of N41 (16). For each corner set

    a=e_closed, e=e_open, b=w_invariant, w=w_total, u=u_mean,
    E2=a^2+(e-a)^2/3, W2=b^2+(w-b)^2/3.

For the mixed term in (16), Cauchy--Schwarz or the scalar
arithmetic-geometric mean inequality gives

    B^2 <= (E2_A+E2_B)/2,
    J^2 <= (W2_A+W2_B)/2.

Choose fixed positive rational parameters t,z,h. For the first
two terms of the numerator of (16),

    (sqrt(a_A)+sqrt(u_B b_A))^2
       <= (1+t)a_A+(1+1/t)u_B b_A,

and likewise with A,B interchanged. Moreover

    u_B b_A+u_A b_B
       <= [z(u_A^2+u_B^2)+z^(-1)(b_A^2+b_B^2)]/2.

Finally (B+J)^2 <= (1+h) B^2+(1+1/h) J^2. Define on a
single ancestor the nonnegative scalar

    F = 2(1+t)a
      + (1+1/t)[z u^2+z^(-1)b^2]
      + (1+h) E2+(1+1/h) W2.                             (1)

The entire numerator for arbitrary corners A and B is at most
(F_A+F_B)/2, including their relative color rotation.
If 0<=u<=u_*<1 everywhere, the N41 denominator is at least
(1-u_*)^2. Therefore the two **uniform** inequalities

    u <= u_*,
    F <= e_* (1-u_*)^2                                  (2)

imply the genuine connected two-corner row variance ratio
e_joint<=e_*. In particular the sharper common-return diameter
bound of N38k, independently derived at f7ceea4d, gives the
finite actual-return comparison q=1/2 for e_*=5/24.

The ratios in (1) have common denominator M^2. Multiplying (1)
by M^4 expresses (2) as a polynomial in the six unnormalized
raw moment functions M,Z,U,V,U0,V0. This permits a single
ancestor cover, with the same physical signed interval
charges in the raw inputs and a more flexible budget across
correlated fluctuations. At cap one the separate degree of
this polynomial in each input quaternion is at most four.
On the rational charts of D0d its denominator-cleared degree
may be eight per chart coordinate, so a dense Bernstein
implementation is more costly than the five degree-four
tests. Use a sparse precheck or tiled coefficient operation
if this fallback becomes computationally necessary.

There is a cheaper degree-two-per-input variant. Suppose one
has uniform total bounds e<=E_* and w<=W_* (in addition to
u<=u_*). Positivity and orthogonality give 0<=a<=e,
0<=b<=w. Hence

    E2 <= E_* [a+(e-a)/3],
    W2 <= W_* [b+(w-b)/3],
    u_B b_A+u_A b_B <= u_* (b_A+b_B).

Consequently (1) may be replaced by the linear combination

    F_lin = 2(1+t)a+2(1+1/t)u_* b
          +(1+h) E_* [a+(e-a)/3]
          +(1+1/h) W_* [b+(w-b)/3].                    (3)

This needs the three separate upper bounds u,e,w, but replaces
both separate allocation caps on e_closed and w_invariant by
one signed degree-two polynomial. Since all terms in (3) are
linear in the normalized raw variance numerators, its
signed interval coefficient error can be allocated directly
before a range cover. Both (1) and (3) are sufficient only,
with all parameters fixed before any corresponding sign
comparison. If a cap-one test succeeds, the omitted-rim
errors and the actual full-spin data remain required for
the connected ordinary Wilson conclusion.
