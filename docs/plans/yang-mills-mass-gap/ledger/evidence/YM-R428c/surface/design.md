# L3b. A direct shifted Wilson vacuum lower bound

## Test

Use the [L3a](../facegram/design.md) orbit sums with
the same ten equal couplings and normalization as L1a.
For any real coefficients v and \(g=\sum_k v_k a_k\)
the trial is \(D^{-1/2}g\). Its quotient is
\[
             \frac{\int V g^2}{\langle g,D^{-1}g\rangle},
 \qquad V=\prod_f\exp[\beta(\chi_1(U_f)/2-1)].
\]
All electric vectors are supported on degree at most
24. The spatial matrix element includes every return,
so there is no upper truncation of the generator.
Compute the two matrix elements entry by entry with
directed integer intervals and compare independently.

Prediction at beta 4 in the common shifted units:
the best registered lower trial exceeds the L2c vacuum
lower based on the 20,4 external cut at R=32, also
exceeds \(4.5\cdot10^{-6}\), and improves on the
constant by more than fivefold. Report each of the
three decisions. Compare across all ten beta values
against the best earlier vacuum lower, even when
the new trial is weaker. Reuse the improved denominator
on the old upper bound on the second eigenvalue. Expect
the D cost still to preclude a ratio below one at 4.
This is a test on the same discrete open-cube grid.

## 1. Directed matrices

Use the order of L1a couplings, labeled 0 through 9.
Let \(t=\beta/2,\ W=10^{80}, H=10^{45}\).
Set
\[
 S_i^-=\sum_{m=0}^{80}\frac{t^{2m+i}}{m!(m+i+1)!},
 \quad S_i^+= S_i^-+2\frac{t^{162+i}}{81!(82+i)!}.
\]
Use the exponential partial sum \(E^-\) through order
160 at beta and \(E^+=E^-+2\beta^{161}/161!\).
With outward integer rounding set
\[
 c_i^{\mp}\ \text{from}\ W(i+1)S_i^{\mp}/E^{\pm},
 \quad 0\le i\le28,\qquad
 b_i^{\mp}\ \text{from}\ W S_i^{\mp}/S_0^{\pm},
 \quad 0\le i\le6,\qquad b_0^\pm=W.
\]
Here and below the minus endpoint uses floor and the
plus endpoint uses ceiling. The link multiplier times
W lies between the b values.

Use \(F(a,b)=\{|a-b|,|a-b|+2,\ldots,a+b\}\). Put
\[
   u_{abj}^\pm=\sum_{r\in F(a,b)}\sum_{i\in F(j,r)} c_i^\pm .
\]
For each orbit pair k at most l, sum over all ordered
\(s\in k,t'\in l\), including the full Cartesian
product for a diagonal orbit. For each pair and each
\(0\le j\le24\), add the outward integer roundings
of
\[
     \frac{H\prod_{f=0}^5 u_{s_f t'_f j}^\pm}{(j+1)^4 W^6}
\]
to \(L_{kl},U_{kl}\). Add one more unit to U per
ordered pair to cover \(j\ge25\). Check in advance
the tail bound
\(2H(9\cdot 2^{21}/21!)^6<1\). At the first omitted
j the smallest Wilson label is 21, and each face
coefficient contains at most nine summands.
For each L3a record \(C_{klu}=p/q\) add to \(X,Y\)
the floor of the smaller and the ceiling of the larger
of
\[
       Hp W^{12}/(q\prod_{i\in u} b_i^\pm).
\]
No sign is assumed for p. Require agreement on all
seven integer or key fields in lines
`beta_index k l L U X Y` with k at most l in key
order, including absent electric records. Require ordered
endpoints and nonnegative spatial lower entries.
Verify both Bessel and exponential tails analytically
before relying on these interval matrices.

## 2. Adaptive trial and decisions

Use the seven nested sets \(\sum k_i\le h\), h=0
through 6. At each h and beta form symmetric integer
matrices \(A=L+U,\ B=X+Y\). Start \(v=10^{20}e_0\)
in key order (constant first). Use four updates solving
\(B w=A v\) over the rationals. Require \(w_0>0\).
Set \(v_i=\lfloor10^{20} w_i/w_0+1/2\rfloor\).
Trials for steps 0 through 4 are all tested.
No convergence assumption is permitted. Use every
pair of indices including both off-diagonal positions
to compute signed numerator and denominator endpoint
forms \(p_-,p_+,q_-,q_+\), switching the endpoint
for negative products of coefficients. Require
\(0<p_-\le p_+\), \(0<q_-\le q_+\). Take the
lower trial as \(\lfloor H p_-/q_+\rfloor\).

The verification route can check the exact integer
updates by elimination or independently verify each
quotient on the nominated integer vectors. Require
two independent evaluations of every directed quotient
and of every comparison with the L2c tables.
Use one niced CPU per host. Record all candidates,
with highest lower value winning, ties by smaller h
then earlier step. For L2c use the largest
\(\max(0,L_0-E_{\rm num}-E_{\rm path})\) and
smallest \(U_1+E_{\rm num}+E_{\rm path}+E_D\)
across all 840 rows within their beta, converting
\(10^{30}\) units to H units exactly. The new upper
ratio is the quotient of the latter by the maximum
of both vacuum lower values, rounded up on the H grid
and clipped at one. A zero denominator gives one.
Compare the same formula at R=32,d=20,J=4 and report
whether a better electric cost could suffice there.
Check consistency with every L2c upper on the vacuum.
The fitted vectors are finite trials only. No result
applies directly to a periodic volume.
