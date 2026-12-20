# YM-R552bz. Clipping a Wilson bridge estimate and a rare-coordinate obstruction

## Result

A one-wing deletion in the proof of R552by extends its
finite-table reduction to the R552bx thermal window under
an extra integrability test on two copies of a clipped wing.
The actual Wilson table and pin distribution stay unchanged.
This repairs the earlier reset example. A biased product
transfer shows why even optimized deletion of that wing
can fail at and above seven halves of a stride, despite
vanishing actual weak-angle defect.

## Labels

**Conjectured** pending review of the estimates and controls.
**Source-claims** as in R552by `09a7513f0`. The product
families are paper controls for the method. They provide
no violation for the Wilson action.

## Evidence

### 1. A one-wing upper bound at the finite regulator

Use R552by Sections 1–3, in particular the original pure
Wilson arc \(x,u,v,y\) of successive durations \(a,b,c\),
the actual complementary kernel \(H\), diagonal probability
reference \(\mu\) at aligned duration \(\tau\) and
\(s=S(\tau)\). The middle residual is \(R=B-QBQ\),
with \(Q\) an inner cell projection. Set \(Z=R^*R\).
Keep Schatten norms \(\|\cdot\|_j\) distinct from
kernel norms \(\|\cdot\|_{L^j}\).

Choose any measurable \(0\le C_0(v,y)\le C(v,y)\).
Define
\[
 r=(C-C_0)1,\quad \delta=\|r\|_{L^2(\mu)},\quad
 G=C_0 C_0^*,\qquad
 \Theta_0=\int G(v,v') Z(v,v')^2\,d\mu(v)d\mu(v').
\]
The table of R552by (5) constructed from **all** the
original kernels satisfies
\[
 |{\cal L}-L_{\rm tab}|
 \le \frac{16s}{S(P)}
       \left[2\delta+ S(4a)^{1/4}\Theta_0^{1/4}+d_A+d_C\right].
                                                               \tag{1}
\]
Indeed apply R552by (4) to the term with \(C_0\) in
the signed middle error. The integral of \(C_0\) is at
most one and integrating its two copies gives \(G\).
For the remaining term drop the bounded tests and use
\(|R(u,v)|\le B(u,v)+(QBQ)(u,v)\) pointwise. The integral
over the reference pins is bounded by
\[
                 \langle A^*1,(B+QBQ)r\rangle\le2\delta .
\]
This proves (1) by the unchanged table comparisons. The
same deletion fraction \(1-C_0/C\) costs at most
\(s\delta/S(P)\) in the actual ring by the preceding
argument with \(B\) alone and \(H\le s\). Reversal
gives a left-wing option. No discarded pin is declared
to satisfy the angle test.

A small reference mass
\(\ell=\int(C-C_0)\,d\mu^{\otimes2}\) suffices to pay
\(\delta\) under the eventual heat cap. In fact
\(0\le r\le C1\), \(\delta\le1\), and for \(T>0\)
\[
         \delta^2\le \sqrt{s}e^{\tau T/2}\ell+e^{-cT}.            \tag{2}
\]
In \(\langle r,C1\rangle\) the low-energy part of \(C1\)
has supremum at most \(\sqrt{s}e^{\tau T/2}\) by
Cauchy–Schwarz and the diagonal identity of R552by Section 4.
The high part has norm at most \(e^{-cT}\).
First increase \(T\), then decrease \(\ell\).

### 2. A positive integral condition for the larger window

Use an eventual cap \(S_N(\tau_N)\le C_*\) through
cutoff at fixed issued period \(P\) with
\(0<\tau_N\to\tau_*<4h_P\). The three sample
spacings tend to \(h_P\), and \(m\ge8\) as in R552bx.
Suppose for some
\[
               q>\max(1,\tau_* /(4h_P-\tau_*))                 \tag{3}
\]
that at every fixed deletion tolerance there are choices
\(C_0\) through cutoff with \(\ell\) at most the tolerance
and \(\|G\|_{L^q}\) bounded eventually. The bound may
depend arbitrarily on tolerance and period. For integer
\(q\), the \(q\)-th power is the positive integral
\[
   \int\prod_{i=1}^q C_0(v,y_i) C_0(v',y_i)\,
              d\mu(v)d\mu(v')\prod_i d\mu(y_i) .
\]
It uses two common inner readings and \(q\) outer readings.
This is an additional test of conditional spread.

Choose \(p>2q/(q-1)\) with
\((1-1/p)\tau_*<2h_P\), possible by (3). The required
bound in this range need not have an integer \(p\).
With \(\alpha=b-(1-1/p)\tau/2>0\) eventually,
\[
 \|Z\|_{L^p}
     \le F_p:=\frac{4(s e^\tau)^{1-1/p}}{(1-e^{-\alpha})^2}.
                                                               \tag{4}
\]
For the proof let \(B_j\) denote the energy band
\([j,j+1)\) of \(B\) in fixed physical units. For
\(U=I\) or \(Q\), using the diagonal identity on each
row and the count of energies below the upper edge,
\[
 \begin{split}
 \|B_j U B_k\|_{L^\infty}
 &\le s e^\tau e^{(\tau/2-b)(j+k)},\\
 \|B_j U B_k\|_{L^2}
 &\le (s e^\tau)^{1/2}
                  e^{\tau\min(j,k)/2-b(j+k)} .
 \end{split}
\]
The second estimate uses the smaller band rank and the
product of the two operator norms. Interpolate these
kernel norms with weights \(1-2/p,2/p\), then use
\(\min(j,k)\le(j+k)/2\). This yields the summable
bound \((s e^\tau)^{1-1/p}e^{-\alpha(j+k)}\).
The series converges to \(BUB\) also by operator-norm
convergence of the band truncations. Finally expand
\(Z=B^2-BQBQ-QBQB+QBQBQ\) and use contraction of
averaging in each argument. This proves (4) without
using entrywise fractional powers to preserve positivity.

Put \(1/t=(q-1)/(2q)=\theta/2+(1-\theta)/p\),
so \(0<\theta<1\). Hölder and interpolation imply
\[
          \Theta_0\le \|G\|_{L^q}
                       \|R\|_4^{4\theta} F_p^{2(1-\theta)}.      \tag{5}
\]
Here \(\|Z\|_{L^2}=\|R\|_4^2\). The thermal cell count
of R552by Section 4 still works because \(4b>\tau\)
eventually. At fixed period choose the deletion cost first,
then the inner partition to control (5), then the pin
partition to make \(d_A+d_C\) small. All counts can
be bounded through cutoff at that tolerance. The table
itself still uses \(C\).

Thus the same balanced table criterion as R552by Section 6
applies under (3) and the stated integrability input,
with cutoff first at each sufficiently late fixed \(P\).
Take the approximation tolerance down at each such \(P\).
The short-angle sign still needs one common
\(0<\rho<1/2\). Only under that sign and the remaining
native hypotheses does R552bx yield its exclusion on
the same outer return. Nothing here converts a vanishing
error only in the outer period to the required fixed-period
one.

### 3. Two controls with the same trace window

**Uniform reset.** In R552by Section 5 the one-step
sample kernel is \(C=(1-z)\Pi+zI\) relative to the uniform
reference with \(z\to0\). Take \(C_0=(1-z)\Pi\).
Then \(\delta=z\) and \(G\) has constant kernel
\((1-z)^2\). This pays (1) throughout that example's
range, including the three-stride endpoint.

**Biased product.** We now show why small deletion cannot
in general be presumed to work. Fix \(h_0>0\), \(m\ge8\),
\(P=m h_0\), and
\[
  7h_0/2\le\tau_*<4h_0,\qquad E=(\log n)/\tau_*,
  \qquad z=e^{-h_0E},\qquad p_1=1/(nz).
\]
Take \(n\) independent bits with product reference
\(\pi\) of success probability \(p_1\). At duration \(t\)
the one-bit transition probabilities are
\[
  P_t(i,j)=e^{-tE}{\bf1}_{i=j}+(1-e^{-tE})\pi_1(j),
\]
where \(\pi_1\) denotes the one-bit law. Use their product
as a symmetric density \(K_t\) relative to \(\pi\).
These strictly positive reversible powers have nonnegative
spectrum and ground eigenvalue one. Use mesh \(h_0/n\)
and round \(\tau_*\) up to that mesh. The capped trace
is \((1+e^{-\tau_N E})^n\le e\), with \(e\) here Euler's
number. Take equal legs \(a=b=c=h_0\).
All limits in this control are at fixed \(m\).

**The actual angle.** At one bit and fixed outer pins
\(x,y\), the middle array is proportional to
\(P_{h_0}(x,u)P_{h_0}(u,v)P_{h_0}(v,y)\).
Its maximal centered correlation equals
\[
 z\,d(x)d(y),\qquad
 d(i)^2=\frac{P_{h_0}(i,0)P_{h_0}(i,1)}
                   {P_{2h_0}(i,0)P_{2h_0}(i,1)} .
\]
Indeed divide the determinant by the square root of the
product of both row and both column sums. The one-step
determinant is \(z\) and reversibility turns the column
ratio into the same row ratio. We have \(d(0)=O(1)\)
and \(d(1)=O(z^{-1/2})\) since \(p_1=o(z^2)\).
Thus unless both outer bits are one the correlation is
\(O(\sqrt z)\). At fixed vector pins the conditional
law factors over coordinates. Products of the constant
and standardized centered bit functions give orthonormal
bases on either side and diagonal pairings, with the
nonconstant maximum equal to the largest single-bit value.

On the **actual ring** the probability of some common
one in the two pin vectors is at most
\[
  n\,\frac{P_{3h_0}(1,1)P_{(m-3)h_0}(1,1)}{1+z^m}
   \le n(p_1+z^3)(p_1+z^{m-3})=o(1).
\]
Use \(np_1^2\to0,\ np_1 z^3=z^2,\ nz^m\to0\).
Consequently the mean weak defect goes to zero for
every fixed positive \(\rho\).

### 4. Lower bound against arbitrary one-wing deletions

Use exactly the changing reference \(\mu=D\pi\) of
Section 1. There is an absolute \(\ell_*>0\) such that
for any fixed rank budget \(r_0\), any \(Q\) of rank at
most \(r_0\) as in Section 1, and every \(0\le C_0\le C\)
with \(\ell\le\ell_*\), eventually
\[
                         \Theta_0\ \gtrsim\ n^2 z^7 .           \tag{6}
\]
The implicit constant stays positive as cutoff is removed.
In this range the right side stays bounded away from zero
at equality and diverges above it.

**Reference and the common bit.** Let \(t(v)\) count
the ones in a vector. With \(w=e^{-\tau_N E}\le1/n\),
\[
 D(v)=\frac{(1+w(1-p_1)/p_1)^{t(v)}
                    (1+w p_1/(1-p_1))^{n-t(v)}}{(1+w)^n}.
\]
This follows by taking the one-bit diagonal density.
Everywhere \(D\ge e^{-1}\), and on
\(T=\{t(v)\le 2/z\}\) it is bounded above by an absolute
constant \(D_*\), for example \(e^4\), by \(1+x\le e^x\).
We have \(\pi(T^c)=o(1)\) by the mean \(1/z\) and
variance at most \(1/z\).

Let \(P(dv\mid y)\) be the product transition at \(h_0\)
and put \(l(v,y)=C_0(v,y)/C(v,y)\in[0,1]\).
Under the stationary pair \(\pi(dy)P(dv\mid y)\), the
loss of \(l\) is at most \(e\ell\), since
\(C(v,y)d\mu(v)d\mu(y)\) multiplies this pair by
\(\sqrt{D(v)D(y)}\). Even small deletion measured directly
on the true cyclic pair suffices here. Relative to the
stationary pair its density is
\(K_{(m-1)h_0}(v,y)/S(P)\), bounded below by
\((1-z^{m-1})^n/(1+z^m)^n\to1\).
The probability under the stationary pair of at least
one common one tends to \(1-e^{-1}\), since the independent
per-bit occurrence probability is
\(p_1[z+(1-z)p_1]\sim1/n\).

**Surviving linear modes.** In \(L^2(\mu)\) the orthonormal
degree-one functions are
\[
             \phi_i(v)=\frac{v_i-p_1}{\sqrt{p_1(1-p_1)D(v)}} .
\]
They have eigenvalue \(z\) for \(B\). Let \(F\) be the
orthogonal projection onto their span and \(L\) the
projection onto the intersection of this span with
\(\ker Q\). The lost projection \(F-L\) has rank at
most \(r_0\). On the range of \(L\) the self-adjoint
\(R\) acts by \(z\). Therefore \(Z\succeq z^2 L\), and
\[
         \Theta_0\ge z^4\int G(v,v') L(v,v')^2\,d\mu(v)d\mu(v').
                                                               \tag{7}
\]
Indeed the pointwise difference of squares factors into
the pointwise product of the positive semidefinite kernels
\(Z-z^2L\) and \(Z+z^2L\). Its pairing with the positive
semidefinite kernel \(G\) is nonnegative.

Restrict \(v\) to \(T'\subset T\) where
\((F-L)(v,v)\le1/(4D_*p_1)\). This costs \(o(1)\)
under \(\pi\), by integrating the diagonal under \(\mu\)
and using \(D\ge e^{-1}\). If \(v,v'\in T'\) have a
common one then
\[
 F(v,v')=
 \frac{\sum_i v_iv'_i-p_1(t(v)+t(v'))+np_1^2}
      {p_1(1-p_1)\sqrt{D(v)D(v')}}
      \ge\frac1{2D_*p_1}
\]
eventually since \(p_1/z\to0\). Diagonal Cauchy–Schwarz
on the lost projection gives \(L(v,v')\ge1/(4D_*p_1)\).

**Two draws from the clipped wing.** For every \(y\in T\)
assign each \(v\in T'\) sharing a one with \(y\) to its
first such index. Let \(a_i(y)\) be the mass assigned
to \(i\) under the subprobability \(l(v,y)P(dv\mid y)\).
Set all masses to zero off \(T\). The preceding estimates
give
\[
  \int\sum_i a_i(y)\,d\pi(y)\ge c_0>0,\qquad
  \int\sum_i a_i(y)^2\,d\pi(y)\ge (z/2)c_0^2 ,
\]
for example with \(\ell_*=(1-e^{-1})/(4e)\) and
\(c_0=(1-e^{-1})/2\) eventually. The second inequality
uses at most \(2/z\) possible indices per \(y\), followed
by Jensen. Equal assignments force \(v,v'\) to share a one.

Expanding \(G\) in (7) gives the measure of two such
conditionally independent subprobability draws against
\(\pi(dy)\), multiplied by \(\sqrt{D(v)D(v')}\). Indeed
the two factors of \(D(y)^{-1/2}\) cancel \(D(y)\).
The multiplier is bounded below by \(e^{-1}\). Thus
(7) is at least a fixed positive multiple of
\(z^4 z/p_1^2=n^2 z^7\), proving (6). The construction
is symmetric under reversing the two wings.

This rules out a universal proof by making the clipped
mixed integral small at bounded cell rank in that range.
It leaves open estimates using other cancellations or
a different approximation of the bridge. The actual
angular defect vanishes here, so this control cannot
exclude a Yang–Mills rate.

### Source checks

These commands displayed the adaptive estimate, finite
table, cell construction and original reset control in
the local paper-session terminal. Use the path of
`YM-R552by-physical-angle.md` relative to the repository
as `FBY`.

```sh
sed -n '101,162p;245,277p' "$FBY"
sed -n '133,188p;281,322p;327,356p' "$FBY"
```

## Not done / not checked

**GAP:** no proof of the extra clipped integral condition
for running Wilson measures, of the short trace bound,
or of the sign of the retained tables. The obstruction
concerns the specific one-wing budget. No unconditional
extension to four strides. No numerical runs.

## Resume here

Check the \(D\) factors of the two-draw law, the lost
linear projection and the actual pin probability.
The biased control suggests accounting for simultaneous
rare readings on the three inner crossings before the
first Cauchy–Schwarz step.
