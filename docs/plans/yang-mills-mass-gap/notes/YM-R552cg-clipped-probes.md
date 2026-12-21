# YM-R552cg. Low-energy terminal probes for the averaged Wilson comparison

## Result

At fixed offset \(a\) a finite list of functions of the
terminal slice alone suffices up to an explicit error.
Select from the list at the early cut, then average there.
The original Wilson predictors and law stay exact.
Bounded list size through cutoff is possible with a heat
cap at twice the shorter of \((a+1)h\) and the return arc,
including equality. The returned sign remains open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for the ordinary transfer and R552bo–bp native implication.
Use the positive prediction operator of N35 Section 1 and
the bounded complex objective of R552cf `8bc4fd211` (CF).
This estimates the optimal defect itself. It avoids both
pointwise control of pin pairs and a conditional trace tail.

## Evidence

### 1. A tangent argument on the original torus

Use the same four slices \(b,x,u,y\) as CF, at times
\(0,ah,(a+1)h,(a+2)h\) and period \(P\). Write
\(s=(a+1)h,\ r=P-s-h>0\). As in R552bp Section 3,
\(T_d\) is the positive Wilson transfer power on the full
spatial slice with product probability Haar measure.
Use ground normalization for now, and \(S(d)={\rm Tr}\,T_d\).
The actual law of \(b,y\) has density
\[
 \frac{F_b(y)R_b(y)}{S(P)},\qquad
 A_b(u)=T_s(b,u),\quad F_b=T_h A_b,\quad R_b(y)=T_r(y,b).
\]
In particular \(Z_b=\int F_b R_b=T_P(b,b)\), and the
conditional terminal probability is \(\nu_b=F_b R_b/Z_b\).
These functions are strictly positive at the regulator.

Fix \(0<q<1\). At fixed \(b\) let \(L_1,L_2\) be
prediction of a terminal test given respectively \(u,x\),
and \(C\) prediction of functions of \(u\) given \(x\).
Adjoints always use the actual conditional marginals.
By the Markov property given \(b\), \(L_2=C L_1\).
The BP signed variance comparison at this \(b\) is
\[
 \mathcal J_b(f)=\langle f,(M_b-qI)f\rangle_{\nu_b},
 \qquad M_b=L_1^*((1+q)I-C^* C)L_1\ge0 .                         \tag{1}
\]
Constants give zero. Write \(\epsilon\) for the supremum
of \(\mathbb E_B\mathcal J_B(f_B)\) over all invariant
complex disk-valued \(f_b(y)\). For a list \(\mathcal V\)
of disk-valued invariant tests of \(y\) containing zero,
write
\[
    e(\mathcal V)=\mathbb E_B\max_{p\in\mathcal V}\mathcal J_B(p)
\]
when finite. Use the actual mean with density \(Z_b/S(P)\).
The maximum can be selected at \(b\) by first-index
tie breaking. Thus \(0\le e(\mathcal V)\le\epsilon\).
Both predictors for a selected test still see \(b\).

For any allowed \(f\), set
\[
 g_b=((1+q)I-C^*C)L_1 f_b,\qquad c_q=2+q,\quad |g_b|\le c_q,
 \qquad N_b=T_h(A_b g_b).
\]
The bound follows by conditional averaging, including
the reverse prediction \(C^*\). The adjoint of \(L_1\)
conditions \(u\) on \(y,b\), giving \(M_b f_b=N_b/F_b\).
Only this one adjoint needs to be approximated.

For a complex numerator \(n\) and real coefficient \(d\),
let \(p(n,d)\) maximize
\(2{\rm Re}(\overline z n)-q d|z|^2\) on the unit disk.
For \(d>0\) take \(n/(qd)\) projected onto the disk.
Otherwise take \(n/|n|\) if \(n\ne0\), and 1 if \(n=0\).
These rules are measurable and invariant under common
positive rescaling of \(n,d\). They work for a signed
approximation of \(F_b\).

Suppose for each \(f\) we can select approximate fields
\(\widetilde N_b,\widetilde F_b\) producing an available
probe \(p_b=p(\widetilde N_b,\widetilde F_b)\) pointwise
in \(y\). Then
\[
 \begin{split}
 \mathbb E_B[\mathcal J_B(f_B)-\mathcal J_B(p_B)]
 &\le\frac{1}{S(P)}\int db\,dy\,R_b(y)
  \left(4|N_b-\widetilde N_b|
               +q|F_b-\widetilde F_b|\right).                   \tag{2}
 \end{split}
\]
Indeed expand (1) at \(f_b\). The term quadratic in
\(p_b-f_b\) from \(M_b\) is nonnegative. The remaining
difference multiplied by \(Z_b\) is the gain in the
displayed scalar objective with \(n=N_b,d=F_b\),
integrated against \(R_b\). The approximate gain is
nonnegative by choice. In the difference of gains use
\(|p_b-f_b|\le2\) and
\(\big||p_b|^2-|f_b|^2\big|\le1\). This proves (2).
No density lower bound and no convergence of the
pointwise quotient are required.

### 2. One finite-dimensional range

Let \(V\) be a real span of \(k\) invariant orthonormal
functions of \(y\), with projection \(Q\), acting also
on complex functions. Choose a \(\zeta\)-net of the
complex ball of radius \(c_q\) in this span and a
\(\zeta\)-net of the real ball of radius one, both in
Haar \(L^2\). Use all pointwise \(p(n,d)\) for the net
pairs, plus zero. This list \(\mathcal V\) is independent
of \(b\). By maximal separated sets and ball volumes,
\[
 |\mathcal V|\le1+(1+2c_q/\zeta)^{2k}(1+2/\zeta)^k .
\]
Take invariant measurable versions throughout. For a real
operator \(W\) of range in \(V\), use its complexification
and any \(D>0\) bounding its operator norm. Define
\[
 \Gamma(W)=
  \sup_{|v(b,u)|\le1}
   \frac{\int db\,dy\,R_b(y)
             |[(T_h-W)(A_b v_b)](y)|}{S(P)} .
\]
It suffices to include invariant complex \(v\).
With \(H=\sqrt{S(2s)S(2r)}/S(P)\) one has
\[
 \begin{split}
 0\le\epsilon-e(\mathcal V)
   &\le (4c_q+q)\Gamma(W)+(4+q)D\zeta H,\\
 \Gamma(W)&\le H\|T_h-W\|_{\rm op}.                              \tag{3}
 \end{split}
\]
For the first claim divide \(W(A_b g_b),W A_b\) by
\(D\|A_b\|_2\) before taking the two nearest net points,
then restore that scale in (2). This leaves exactly the
listed probe. Measurable choices use the fixed finite
nets. The two errors from changing the transfer cost
\((4c_q+q)\Gamma(W)\). For the remaining errors use
\(\int\|R_b\|_2\|A_b\|_2\,db\le\sqrt{S(2r)S(2s)}\)
by Cauchy–Schwarz. The same argument gives the second
bound in (3). If \(W=0\) take any \(D>0\).

The weighted error is unchanged by undoing a common scalar
normalization per elementary step in all factors, including
\(W\) scaled like \(T_h\) and the full partition function.
The product \(D H\) is likewise invariant.

### 3. Energy probes and the time window

Retain all real eigenfunctions up to energy \(E\) and
use \(W=Q T_h\), \(D=1\). The spectral theorem gives
\[
  \epsilon-e(\mathcal V)\le
 H\big[(4c_q+q)e^{-hE}+(4+q)\zeta\big].                          \tag{4}
\]
Here energies are minus log eigenvalues per physical
time above the vacuum. Positive eigenvalues have
gauge-invariant eigenfunctions because the time-link
average projects onto invariant states. For a trial span
one can instead use the true residual
\(\|(1-Q)T_h\|_{\rm op}\). None of the probes needs
a positive basis or the unknown coefficients of \(f\).

At each fixed period and offset assume
\(S(\tau_N)\le C_P\) eventually at an aligned positive
duration with positive finite limit and
\[
                 \tau_N\le 2\min(s,r)                            \tag{5}
\]
eventually. Then \(H\le C_P\) and \(k\le C_P e^{\tau_N E}\).
After choosing \(E,\zeta\) for a fixed tolerance,
the resulting list sizes are bounded through cutoff.
Equality of the durations in (5) is allowed. A limiting
equality approached from the wrong side need not give
this bound. For a fixed rank \(k\) of leading states,
the first omitted \(e^{-h E_{k+1}}\) is at most
\(\min(1,(S(\tau_N)/(k+1))^{h/\tau_N})\) by counting
the first \(k+1\) weights, with zero tail at exhaustion.

CF Section 4 used a strict limiting cap before
\(2\min(ah,r)\) for a positive approximation of the
whole four-slice table. The new window extends the
early time by one stride and includes the endpoint,
at a price. Only the **terminal test search** has
been reduced to a finite list. The exact conditional
predictors and early-cut average must still be evaluated
or bounded. There is no claim that the entire Wilson
law has a finite approximation at this endpoint.

### 4. Signed readings and both returns

For a finite list of size \(m\), put
\(j_p(b)=\max(0,\mathcal J_b(p))\). For any positive
integer \(d\),
\[
 e(\mathcal V)\le
      \left(\sum_{p\in\mathcal V}\mathbb E_B j_p(B)^d\right)^{1/d}
 \le (m\,e(\mathcal V))^{1/d}.
\]
The first inequality uses Jensen and pointwise domination
by the sum of powers. The second uses \(0\le j_p\le1\).
In particular,
\(\max_p\mathbb E_B\mathcal J_B(p)\) is only a lower bound.
Keep selection after observing the early cut.

Let \(U_a\) be the minimum of one and the sum of a
certified upper bound on \(e(\mathcal V)\) and the
applicable error in (3) or (4). As in R552bp Section 1,
take one common \(0<q<1\) and physical stride \(h\).
It suffices that for every integer \(n\ge1\) and
\(\eta>0\) some fixed integer \(A\ge1\) satisfies
\[
      \max_{0\le i<n}\limsup_p\limsup_N U_{A+i}\le\eta             \tag{6}
\]
along the issued periods \(P_p\), cutoff first. No heat
assumption is needed if the errors are otherwise paid.
For the converse at the level of BP (1), suppose the
cap durations have limits bounded by a common finite
time at late periods, with \(C_P\) allowed to grow.
Start the run sufficiently late that twice \(s\) exceeds
that bound, by requesting a longer run and removing
its initial segment. The return length eventually fits
every fixed run. At each fixed period and offset use
(4) within \(\eta/2\), with the exact list maximum.
A BP run at tolerance \(\eta/2\) gives (6). The rank
and the list bound may depend on the period and tolerance.

Under the other R552bo–bp native inputs their later
run and delay limits give the conditional exclusion
\((0,-\log(q)/(2h))\). The terminal reduction uses
neither a worst early cut nor a second fixed boundary.

Source checks used the program notes directory `N`
and the relative path `FCF` of the CF note.

```sh
sed -n '12,65p;129,177p' "$N/YM-N35-conditional-angle-tensor-certificate.md"
sed -n '20,47p;111,140p' "$N/YM-R552bp-two-slice-angle.md"
sed -n '248,295p' "$FCF"
```

## Not done / not checked

**GAP:** no signed estimate (6) at running Wilson coupling,
heat cap, or efficient evaluation of the retained maximum.
No numerical test. No unconditional gap result.

## Resume here

Estimate the first error in (3) by inserting one internal
Wilson layer with a finite character expansion. Keep
the original conditional predictors in the list test.
Pay any replacement of those predictors separately.
