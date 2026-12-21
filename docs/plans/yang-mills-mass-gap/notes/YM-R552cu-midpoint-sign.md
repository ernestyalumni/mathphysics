# YM-R552cu. A bounded midpoint test for the physical sign

## Result

On the original Wilson ring a three-slice prediction test over
a span \(2h\) compares in both directions with the CI sign over
\(4h\). Each comparison has a finite error proportional to the
conditional memory in total variation. One fixed scalar prediction
with an adjusted coefficient also suffices, with explicit bounded
witnesses in both directions. A bridge expansion separates the
physical variance from the cost of additive prediction. The Maxwell
control violates both tests. The Wilson sign remains open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for the native passage of CI, CJ and CL, and for the parallel
Maxwell calibration. The acting PI suggested the two scalar
choices in Section 4 and the stationary least-squares check.
Use the time slab CR `5cf53d946` only in its stated mesh regime.

## Evidence

### 1. Original ring and memory error

Use CI Section 1 with the issued period \(P\), spatial torus,
coupling, spatial half weights and all sectors. The positive
self-adjoint Wilson transfer has kernels \(K_s\) at aligned
durations, divided by the ground scalar, with \(S(P)={\rm Tr}\,K_P\).
Fix physical integer \(h\ge1\), \(0<q<1\), and \(2h\le D<P/2\).
A disk is any gauge-invariant complex full-slice function of
modulus at most one. Disks can change with both regulators. Write
\[
 C_f(s)=\mathbb E\overline{f(X_0)}f(X_s),\qquad
 B_q(f)=-q C_f(0)+(1+q)C_f(2h)-C_f(4h),\qquad
 \sigma_q=\sup_f B_q(f).
\]
All expectations use the original normalized periodic measure.
Let \(\Delta\) be the mean over \(X_0\) of TV between the
conditional law of \((X_{-D},X_D)\) and the product of its
conditional marginals. TV is the supremum over events.
CJ's \(J_D\) gives \(\Delta\le\sqrt{J_D/2}\).

On the single-slice marginal define \(P_s g(X_0)=
\mathbb E[g(X_s)\mid X_0]\). These operators preserve disks by
gauge symmetry and conditional expectation. They are reversible
positive semidefinite contractions. Indeed the joint density
against two Haar slices is
\(K_s(x,y)K_{P-s}(y,x)/S(P)\), a Gram kernel by tensoring
the two half-power rows, conjugating the second. At zero use
the identity. Do not impose a semigroup law on these operators.

As in CL (10), adjoining both bridge interiors preserves the
conditional TV because the interiors factor given the three
slices and use the same respective kernels under either law.
Consequently for disks \(f,g\) and \(0\le s,t\le D\),
\[
 |\langle f,(P_{s+t}-P_sP_t)g\rangle|\le2\Delta .             \tag{1}
\]
Use the readings at \(-s,t\) and reflect the first prediction.
Write \(T=P_h,\ V=P_{2h}\). Replacing \(V\) by \(T^2\) in
\(C_f(2h)\) costs at most \(2\Delta\). Replacing \(C_f(4h)\)
by \(\|T^2f\|^2\) costs at most \(6\Delta\). First pay (1)
for \(V^2\), then pair \((V-T^2)f\) against the two disks
\(Vf,T^2 f\) and take real parts. Thus with
\(b(t)=(1-t^2)(t^2-q)\) and \(b_*=8+2q\),
\[
 |B_q(f)-\langle f,b(T)f\rangle|\le b_*\Delta .              \tag{2}
\]

### 2. Bounded additive prediction

Set \(A=X_{-h},Y=X_0,C=X_h\). For disks \(f,v\) put
\[
 \begin{split}
 D_f&=\tfrac12\mathbb E|f(A)-f(C)|^2
      =\|f\|^2-\langle f,Vf\rangle,\\
 R(f,v)&=\mathbb E|f(Y)-(v(A)+v(C))/2|^2\\
 &=\|f\|^2-2\operatorname{Re}\langle f,Tv\rangle+
                   \tfrac12\langle v,(I+V)v\rangle,\\
 H(f,v)&=D_f-(1+q)R(f,v),\qquad \alpha_q=\sup_{f,v}H(f,v).
 \end{split}
\]
Define \(R^0,H^0\) by replacing \(V\) by \(T^2\).
Uniformly on disks, \(|H-H^0|\le a_*\Delta,\ a_*=3+q\).
Completing the square in unrestricted \(L^2\) gives
\(v_*=2(I+T^2)^{-1}Tf\) and
\[
 \min R^0=\langle f,(I-T^2)(I+T^2)^{-1}f\rangle,\qquad
 \max H^0=\langle f,b(T)(I+T^2)^{-1} f\rangle .
\]
This optimizer need not be used on a general disk. On \(0\le x\le1\),
\((1-x)(x-q)/(1+x)\le(1-x)(x-q)/(1+q)\).
In the other direction take any disk \(g\) and use the disks
\(f=(I+T^2)g/2,\ v=Tg\). Now \(v=v_*\) and
\(4H^0(f,v)=\langle g,(I+T^2)b(T)g\rangle\).
Subtracting \((1+q)\langle g,b(T)g\rangle\) leaves the
nonnegative polynomial \((1-t^2)(t^2-q)^2\) in \(T\).
We obtain
\[
 \begin{split}
 (1+q)\alpha_q&\le\sigma_q+[b_*+(1+q)a_*]\Delta,\\
 (1+q)\sigma_q&\le4\alpha_q+[(1+q)b_*+4a_*]\Delta .
 \end{split}                                                  \tag{3}
\]
In particular a positive finite reading of \(H\) only forces a
positive finite CI defect above the indicated error.

### 3. One fixed prediction for every q

Write \(r=\sqrt q,\ \lambda=2(1+r)/(3-r)\).
Exactly on the ring,
\[
 L(f)=\tfrac{3-r}{4}[D_f-\lambda R(f,f)]
     =-r C_f(0)+(1+r)C_f(h)-C_f(2h).
\]
This is the half-delay stencil. By (1) it differs from the
quadratic form of \(p(T)\), \(p(t)=(1-t)(t-r)\), by at most
\(2\Delta\). Write \(\ell=\sup_f L(f)\),
\(u=2r(1+r)\), \(w=2r/(1+r)^3\). For \(0\le t\le1\),
\[
 b(t)\ge u p(t),\qquad
 p(t)\left(\frac{t+r}{1+r}\right)^2\ge w b(t).
\]
Indeed \(b=(1+t)(t+r)p\), and both \((1+t)(t+r)\) and
\((t+r)/(1+t)\) are increasing across the sign change at \(r\).
The second test uses just the disk \((T+rI)g/(1+r)\).
Therefore
\[
 u\ell\le\sigma_q+(b_*+2u)\Delta,\qquad
 w\sigma_q\le\ell+(2+wb_*)\Delta.                            \tag{4}
\]
No change of clock, period, or spatial volume is used.

### 4. The two fixed choices at the original coefficient

For \(v=cf\), \(0\le c\le1\), the polynomial of \(H^0\) is
\[
 p_c(t)=1-t^2-(1+q)[1-2ct+c^2(1+t^2)/2].
\]
For \(c=2r/(1+q)\) and \(c=1\), factoring gives respective
positivity intervals
\[
 (r,r(3+q)/(1+3q)),\qquad ((1+3q)/(3+q),1).
\]
Their union is \((r,1)\) when \(\sqrt r+1/\sqrt r<1+\sqrt5\),
in particular for \(q\ge1/9\). With \(y=\sqrt r\), strict
overlap requires \(y^5-3y^4+3y-1>0\), which factors as
\((y-1)y^2[(y+1/y)^2-2(y+1/y)-4]>0\).
Equality misses the touching point.

Use \(\mathcal L=\limsup_p\limsup_N\), cutoff \(N\) first
at each issued period \(P_p\), then the same outer return.
Assume \(\mathcal L\Delta=0\) for fixed \(D\) as above.
Under strict overlap, vanishing returned suprema for these two
choices are equivalent to \(\mathcal L\sigma_q=0\).
One direction follows from (3). For the converse suppose that
CI has a uniformly positive witness along a subsequence of
periods and arbitrarily late cutoffs there. Choose late cutoffs
retaining this violation and with both scalar suprema and
\(\Delta\) tending to zero, possible by the ordered limsups.
Take a weakly convergent subsequence of the spectral measures
of \(T\) on those disk witnesses, of mass at most one on
\([0,1]\). For every fixed polynomial \(W\) we can test
\(W(T)f\) divided by the maximum of one and the sum of absolute
coefficients. This is still a disk. Hence the limiting measure
integrates \(p_c|W|^2\) nonpositively for both choices.
Uniform polynomial approximation of continuous bump functions
excludes both positivity intervals from its support. This
contradicts the positive limiting integral of \(b\) from (2).

For all \(q\), (3) and (4) directly identify vanishing of the
three returned defects \(\alpha_q,\ell,\sigma_q\) under this
memory premise. They are nonnegative by the zero test. To
invoke CL (10) for native words require the memory premise
for every sufficiently large fixed integer \(D\). For each
translated bounded future template of width \(L_0\) including
margins, choose \(D\ge L_0+d\) fitting each required lag \(d\).
The copied reading then costs at most \(4\Delta\) per lag before
the ordered returns. With CI's copied-template and Gram inputs
this gives its conditional open exclusion
\((0,-\log(q)/(2h))\). Zero multiplicity is separate.

### 5. What must be exposed in the Wilson bridge

At fixed \(A=a,C=c\) the law of \(Y\) has Haar density
\[
 \frac{K_h(a,y)K_h(y,c)}{K_{2h}(a,c)}.
\]
The endpoint weight remains \(K_{2h}(a,c)K_{P-2h}(c,a)/S(P)\).
Let \(m=\mathbb E[f(Y)\mid A,C]\),
\(U_f=\mathbb E|f(Y)-m|^2\), and \(Jv=(v(A)+v(C))/2\).
Then exactly
\[
 R(f,v)=U_f+\|m-Jv\|^2,\qquad
 J^*J=(I+V)/2,\qquad J^*m=Tf .
\]
Thus \(D_f\le(1+q)U_f+o(1)\) uniformly on disks would
suffice. Dropping the additive approximation cost may lose
information. There is a uniformly convergent bound for the
unrestricted additive cost \(d_f^2={\rm dist}(m,{\rm ran}\,J)^2\).
Set \(z_k=(I-JJ^*)^k m\). Then
\[
 \|z_k\|^2-4^{-k}\le d_f^2\le\|z_k\|^2.                     \tag{5}
\]
Indeed \(J^*J\) has spectrum in \([1/2,1]\), so the range
is closed. On it \(I-JJ^*\) has norm at most \(1/2\), and
on its orthogonal complement it is the identity. Use
\(\|m\|\le1\). The same argument works on invariant spaces.
Equation (5) gives a lower bound for every disk predictor
even when the unrestricted optimum is outside the disk.

For aligned \(0=s_0<s_1<\cdots<s_k=h\) put \(m_0=f(Y)\)
and \(m_i=\mathbb E[f(Y)\mid X_{-s_i},X_{s_i}]\) for \(i>0\).
Then
\[
 U_f=\sum_{i=1}^k\mathbb E|m_{i-1}-m_i|^2.                  \tag{6}
\]
The exterior sigma fields including the bounding slices decrease
with \(i\). Conditioning on each gives precisely \(m_i\) by
the Wilson bridge property. This proves (6) by orthogonality.
The conditioning on just the pairs by themselves need not be
nested. A sufficient estimate is a uniform bound on
\(D_f/(1+q)\) by the sum in (6) plus the lower bound in (5),
up to an error vanishing in the ordered returns and then as the
iteration depth in (5) grows. No ratio by a possibly small
variance is needed. A mesh estimate such as time slab CR
controls only its own allowed widths and conditioning.

### 6. Gapless control

Use the acting PI's parallel paper *R552 Maxwell output frame*,
Sections 3–4. Fix \(x=(1+q)/2,\ t=\sqrt x\) and
\(E=-\log(x)/(2h)\). Choose a normalized real transverse
Gaussian mode \(Z\) with momentum tending to \(E\) on growing
spatial boxes. At fixed box take the mesh limit first. The
periodic oscillator correlation at lag \(d\) then has the
form \(\cosh(E_{\rm box}(P/2-d))/\cosh(E_{\rm box}P/2)\),
with \(E_{\rm box}\to E>0\) on the outer return. Thus the
correlations tend to \(t,t^2\) at \(h,2h\).
For the disk \(f=\sin(\sqrt{s}\,Z)\) the correlation at
Gaussian correlation \(\rho\) is \(e^{-s}\sinh(s\rho)\)
by the cosine difference identity. Take \(v=2tf/(1+t^2)\).
Substitution gives limiting readings
\[
 H(f,v)=e^{-s}\left[s\frac{(1-x)(x-q)}{1+x}+O(s^3)\right],
 \qquad L(f)=e^{-s}[s(1-t)(t-r)+O(s^3)] .
\]
Both are strictly positive for fixed sufficiently small \(s>0\).
This is a bounded violation in the calibration model even
where transverse memory vanishes. The sign still tests
physical dissipation.

### Source checks

From the worktree root, with `CAL` the parallel calibration
revision recorded in the tracker submission, I used

```sh
git merge-base --is-ancestor 5cf53d946 HEAD
N=docs/plans/yang-mills-mass-gap/notes
sed -n '1,38p;42,78p;173,195p' "$N/YM-R552ci-open-return.md"
sed -n '175,217p' "$N/YM-R552cj-conditional-memory.md"
sed -n '372,416p' "$N/YM-R552cl-angular-memory.md"
head -45 "$N/YM-R552cr-temporal-slab.md"
git show "$CAL":"$N/YM-R552maxwell-output-frame.md" | tail -22
```

## Not done / not checked

**GAP:** No proof of vanishing physical Wilson memory or of
either returned sign. A finite violation needs a paid error
through both returns for any conclusion there. Disk tests on
whole slices may be stronger than the native requirement.
No numerical run or continuum gap claim.

## Resume here

Compare the variance increments in (6) with the corresponding
increments of endpoint differences at doubling separations,
retaining the residual in (5). The test must distinguish the
Maxwell calculation above at physical separations. Uniform
exposure on the first few mesh slabs cannot do that alone.
