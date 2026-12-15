# L1b. Registered all-spin comparison for one isotropic Wilson cube

Use L1a `8cbc585d` with the ten betas, seven degree cutoffs,
four external link caps, internal degree 24 and all three gates
from `da4ce885`. The raw finite weights and boundary squares
are fixed. No spectral reduction has been run. Every cell
uses the same rule. The two reductions start independently
from the binary columns, the K5c1 graph labels and orbit lists.

## 1. Electric intervals

Set \(Q=2^{60}\), \(H=10^{30}\), \(B=H^3\).
For link labels j=0 through 6 use
\(d_j=I_{j+1}(\beta)/I_1(\beta)\). Compute each Bessel
series as the sum of terms 0 through 64, plus between zero
and twice term 65. For each ratio put the lower and upper
endpoints on the B grid by floor and ceiling, with
\(d_0=1\) exact. For each word i multiply the twelve lower
endpoints, then set
\[
       b_i=\lfloor H\sqrt{D_i^-}\rfloor .
\]
Require \(b_i^2\le H^2D_i^-\) and
\(H^2D_i^+\le(b_i+2)^2\). Include a virtual degree-26
word with ten labels two and two labels three to bound all
higher degrees by decreasing Bessel ratios. It need not
satisfy Gauss constraints for this upper bound.

In each cell keep all words with degree at most d and
maximum label at most J. On these orbits use \(l_g=|g|\)
and let \(b_g\) equal \(b_i\) for every member of g.
Record the total rank N and \(B_2=\sum_g l_g b_g^2\).
Record \(Y=\max_{\rm omitted}(b_i+2)^2\) over all
omitted labels through 24 and the virtual word. Thus the
additive exterior spectral cost on the physical shifted
scale is at most \(Y/H^2\).

## 2. Finite matrix statistics

The integers z of L1a give the raw approximate matrix
\(M_{ij}=b_i z_{ij} b_j/C\) with \(C=Q H^2\). It is
equivariant but can be slightly asymmetric. Use the
symmetric part for variational lower bounds. With
\(h\) identifying its representative source column,
compute
\[
 W_{gh}=b_g b_h\sum_{i\in g}z_{ih},\qquad
 P=\sum_h l_h b_h^2\sum_{i\ {\rm kept}} b_i^2 z_{ih}^2 .
\]
Here \(P/C^2=\|M\|_{\rm HS}^2\). Use only retained
groups in both formulas. From the column of the vacuum
(the label-zero word) and that of the face representative
record the following six **integer numerators** of M,
in order,

    M00  Mface,0  M0,face  Mface,face  Mopposite,face  Madjacent,face

using the same four-link unit face as the representative.
The four adjacent entries must agree. Opposite faces have
disjoint links. Use a vector constant on each orbit with
\(u^0\) equal to one at the vacuum and zero elsewhere.
Iterate \(u^{r+1}_h=\sum_g W_{gh}u^r_g\).
Compute the integer lower Rayleigh estimates
\[
 R_r=\left\lfloor \frac{H\sum_h l_h u^r_h u^{r+1}_h}
                             {C\sum_h l_h (u^r_h)^2}\right\rfloor
              \qquad (0\le r\le4).
\]
These are trial vectors of the numerator matrix transpose.
No accuracy of convergence is assumed.

Finally, for all 81 powers compute
\(F_k^*=\sum_g l_g b_g^2 F_{k,g}\) and likewise \(O_k^*\)
from L1a (1). Output one line per cell, beta index 0 through
9 then d=8,10,...,20 then J=2,3,4,5, with decimal integers

    beta_index d J N B2 Y P R0 R1 R2 R3 R4 six_numerators F0* ... F80* O0* ... O80*

This is the first agreement gate. Require every one of
the 280 rows to match in independent readers before
using these quantities.

## 3. Boundary error and rounding

In the next formulas error terms and spectral endpoints are
integers in units \(H^{-1}\). The fixed-point and D rounding
allowance from L1a (1) is
\[
 E_{\rm num}=\lceil25000\sqrt{B_2}/Q\rceil+4.
\]
The external D allowance is \(E_D=\lceil Y/H\rceil\).
Keep these separate from path excursions. Put \(m_0=0\)
and for \(k=1,\ldots,80\)
\[
  m_k=\min\left(H,\left\lceil\sqrt{O_k^*/48}/Q\right\rceil
                    +\left\lceil 200k\sqrt{B_2}/Q\right\rceil+2\right).
\]
These bound H times the boundary operator norms by
L1a (2), also after the propagation and electric rounding
errors. Use \(F_k^*\) in place of \(O_k^*/48\) for a
separate ungrouped control. With U as in L1a define
\[
 T_j=\left\lceil H\left(1-U^{-1}
                      \sum_{l<j}\tau^l/l!\right)\right\rceil
                       \qquad (j\le162).
\]
Compute for both choices of m
\[
 E_{\rm path}=
  \left\lceil H^{-2}\sum_{k,l=0}^{80}m_k m_l T_{k+l+2}\right\rceil
          +\left\lceil\tau^2 T_{81}/2\right\rceil .
\]
Use the grouped one as primary. Compare to the formal
ablation with zero path charge, which is not a certificate.
A double Duhamel argument and the positive spectral
comparison for omitted D will be supplied separately.

## 4. Spectral decision

For the six numerators \(a,p,q,f,o,r\) from §2 set
\[
 \begin{aligned}
 L_0&=\max_r R_r,\qquad d_+=f+o+4r,\\
 l_A&=\left\lfloor
   \frac{H(a+d_+ -\sqrt{(a-d_+)^2+6(p+q)^2})}{2C}\right\rfloor,\\
 l_E&=\lfloor H(f+o-2r)/C\rfloor,\qquad
 l_T=\lfloor H(f-o)/C\rfloor .
 \end{aligned}
\]
Use the exact floor in \(l_A\), e.g. take the integer
ceiling of H times the square root before subtraction.
Require \(L_0>0\), \(L_0\ge l_A,l_E,l_T\) and
\(Ha/C\ge l_E,l_T\). Sort the six bounds with their
multiplicities 1, 2 and 3 after replacing negative
bounds by zero. Let \(L_1\) denote their maximum
and W the sum of their six squares. Set
\[
      U_0=\left\lceil\sqrt{H^2 P/C^2-W}\right\rceil,\qquad
      U_1=\left\lceil\sqrt{H^2 P/C^2-W-L_0^2+L_1^2}\right\rceil.
\]
Require nonnegative radicands and \(U_i\ge L_i\).
The proposed true spectral endpoints in H units are
\[
 L_i'=\max(0,L_i-E_{\rm num}-E_{\rm path}),\qquad
 U_i'=U_i+E_{\rm num}+E_{\rm path}+E_D .
\]
Record the lower ratio floor \(H L_1'/U_0'\) and upper
ratio ceiling \(H U_1'/L_0'\), clipping the latter at H
and using H for a zero denominator. Report comparisons
at 1, 1/2 and 1/4 strictly using the reported upper value.
For the second agreement gate compare every integer in

    beta_index d J N Enum ED Epath Epath_ungrouped L0 L1 U0 U1 lA lE lT ratio_lower ratio_upper upper_no_path upper_ungrouped

Use the same ratio rule for the last two columns changing
the path charge in both endpoints. The first of those
two is forbidden for conclusions. Require upper and lower
in order, primary path charges at most ungrouped charges,
and a strictly positive path allowance on every row. Report
the best upper by beta, ties broken by smaller N, d and J.
Also report missing decisions, any gate changed in the
ablation, and any stronger positive comparison from grouping.

The preregistered predictions remain as stated for L1a.
Record a discrepancy and fix its cause before any new replay.
The computations will use single low-priority CPU processes
on claimed hosts after current samples and source pins.
No spatial or temporal continuum conclusion follows.
