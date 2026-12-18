# YM-R552u. Compare both conditional predictions on the same pair

## Result

A matched weight on the near and far predictions gives a gap test
that needs only **bounded** thermal trace ratios (3), even if changing
the period changes individual moments. The test compares two norms
in the original shared-pair law. Its common sign on every fixed
translate of a determining list is then equivalent to the returned
infrared bound. Two distant unmarked Wilson seams give a local
sufficient condition for (3). That condition and the sign remain open.
Positive transfer controls distinguish this condition from a gap and
show how the sign can miss an entire phase without the inverse estimate.

## Labels

**Conjectured** for the paper arguments and controls in this note,
pending independent review. **Source-claims** for the native returns,
density and phase interpretation when used. No measurements.

## Evidence

### 1. Keep both predictions

Follow R552t Sections 1–2 at `31ff58946`. Work at a single ordinary,
unselected Wilson cutoff and issued period \(P=2H\), with fixed
spatial section, mesh \(a\), coupling, transfer normalization and
physical \(t=2s>0\). Use mesh-aligned shifts with common rounding
and the same reflection on every reading. Write \(K_l\) for the
ground-normalized physical transfer kernel over \(l\),
\(Z_b=\operatorname{Tr}K_b\). The auxiliary periods below change
only the number of time steps. Keep the actual insertions of the
issued box even on auxiliary rectangles.

Take a complex combination \(f\) of strictly future words in a common
band \((0,w)\), with fixed positive margins, including their stencils.
For a grade-four first test use the ordinary stress trace with the
reflection-fixed lift, full terminal and threshold factors of R552r.
Use the conjugate reflected lift for the other word. Allow a fixed
delay in the band. Put \(A=A_f,\ Y=A K_{H-w}\), near slice the row,
\(h=Y/K_H\) pointwise. For an auxiliary period \(B\) put
\[
 C_B(r)=\operatorname{Tr}(A^*K_r A K_{B-2w-r})/Z_B .
\]
Let \(h_n\) be the antipodal score of the translate by \(ns\).
Its numerator is \(Y_n=K_{ns} A K_{H-w-ns}\). Require
\(w+(n+1)s<H\). Write
\[
 d\nu=K_{H-s}K_{H+s}\,dx\,dz/Z_P,\qquad
 W=\frac{Z_P}{Z_{P+t}}\frac{K_{H+s}}{K_{H-s}} .
\]
This is the **same original** shared-pair law for the two projections
of R552r (2). The near prediction conditions on \((-s,H)\), the far
prediction on \((0,H+s)\), identifying the output coordinates.
By the respective bridges,
\[
 N_0h_n=K_sY_n/K_{H+s},\qquad R_0h_n=Y_nK_s/K_{H+s}.
\]
The denominators cancel against \(W\,d\nu\). Consequently
\[
 \begin{aligned}
 L_n&=\mathbb E_\nu W|N_0h_n|^2=C_{P+t}((n+1)t),\\
 F_n&=\mathbb E_\nu W|R_0h_n|^2=C_{P+t}(nt),\qquad L_n=F_{n+1}.
 \end{aligned}                                                    \tag{1}
\]
In fact \(N_0h_n=R_0h_{n+1}\). The right identity in (1) uses
\(H-w-ns+s\) on the far side before squaring. In contrast,
\(\|h_n\|_\pi^2=C_P(nt)\) under the original antipodal density
\(K_H^2/Z_P\). No fourth moment of \(h_n\) is involved.

The sign of interest for \(0<q<1\) is
\[
                  \overline{\lim}\ (L_n-qF_n)\le0 .              \tag{2}
\]
Here and below take upper limits first at cutoff \(N\to\infty\)
for fixed fitting issued period index \(m\), then along the **same**
outer indices \(p((\mathrm{run.refine}\ p\ hp).\mathrm{indices}\ k)\)
for every entry. An inequality at each cutoff can cancel the common
positive scalar in \(W\). An additive error must be paid **after**
normalization. The ratio \(L_n/F_n\), when defined, cancels it exactly.

For the equivalence use the following two unmarked bounds in this order
of limits, with constants independent of the test,
\[
 M_+=\frac{Z_P Z_{P+2t}}{Z_{P+t}^2}=O(1),\qquad
 M_-=\frac{Z_{P-t} Z_{P+t}}{Z_P^2}=O(1).                         \tag{3}
\]
There is no requirement that either tend to one. Both are invariant
under an arbitrary additive scalar in the finite Hamiltonian.

### 2. How much marked weight can be hidden

Use energies \(E_i\) with multiplicities. Set \(b=P-2w\),
\(p_j=e^{-P E_j}/Z_P,\ u_j=e^{-t E_j}Z_P/Z_{P+t}\). Under \(p\)
we have \(\mathbb E u=1\), \(\mathbb E u^2=M_+\),
\(\mathbb E u^{-1}=M_-\). Put \(x_{ij}=e^{-t|E_i-E_j|}\).
For any Borel set \(I\subset[0,1]\) define positive measures by
\[
 b_j(I)=e^{2wE_j}\sum_{i:x_{ij}\in I}|A_{ij}|^2,\qquad
 \mu(I)=\sum p_j b_j(I),\qquad
 \lambda(I)=\sum p_j u_j b_j(I).
\]
The tilting variable is the **right** energy, including transitions
between two excited states. It does not select a vacuum column.

Here a six-word variant of the R24 diagonal estimate is useful.
Let \(D=A^* A\), choose fixed separated padding \(r>0\), and put
\(d=2w+r,\ T=K_{r/2}D K_{r/2}\). For \(P>3d\),
\[
 J_3=Z_P^{-1}\operatorname{Tr}(K_{P-3d}T^3)
            \ \ge\ \sum p_j b_j([0,1])^3 .                      \tag{4}
\]
Indeed \(T\ge0\), so \((T^3)_{jj}\ge T_{jj}^3\) by scalar Jensen
for its spectral measure at \(e_j\). The exponent after taking
the diagonal is \(-(P-3d+3r)E_j=-(P-6w)E_j\).
The three copies of \(A^*A\) correspond to six marked bands, with
the inner joins separated by the original margins and outer joins
by padding. At each fixed test these readings fit one fixed compact
configuration after expansion and translation, hence \(J_3\) stays
bounded in the prescribed return. The same holds with \(A^*\) in
place of \(A\), by reversing the band and conjugating the coefficients.
A power of a positive operator is essential here. Dropping arbitrary
off-diagonal terms of a triple sum need not give a lower bound.

For every \(I\) the finite bounds are
\[
 \boxed{\quad
 \mu(I)^5\le \lambda(I)^2 M_-^2 J_3,\qquad
 \lambda(I)^4\le M_+^2\,\mu(I) J_3 .
 \quad}                                                         \tag{5}
\]
For the first, write \(b=(ub)^{2/5}(1/u)^{2/5}(b^3)^{1/5}\)
with \(b=b_j(I)\), and use Hölder. For the second,
\((\mathbb E ub)^2\le M_+\mathbb E b^2\) and
\((\mathbb E b^2)^2\le\mathbb E b\,\mathbb E b^3\).
In particular both total masses stay bounded under (3).
These are statements about disappearing mass in energy intervals.
They do not assert that the two limiting measures coincide.

### 3. Exact scope of the gap equivalence

Let \(v\) be the returned vector of the fixed test and
\(X=e^{-tH_{\rm OS}}\) on the unselected chamber. Denote the spectral
measure of \(v\) by \(\mu_v\). Under (3),
\[
 \boxed{\quad
 \text{(2) for every fixed integer }n\ge0
 \quad\Longleftrightarrow\quad \mu_v((q,1])=0 .
 \quad}                                                         \tag{6}
\]
This includes any fixed component. Remove it as explained below
before testing a positive-energy gap.

**Folding cost.** For \(nt<b\),
\[
 0\le C_P(nt)-\int x^n d\mu
        \le \frac{2nt}{e(b-nt)}\,C_P(b).
\]
On reverse pairs the multiplier against endpoint weight is
\(e^{-(b-nt)\omega}(1-e^{-2nt\omega})\) with
\(\omega=E_j-E_i>0\). All other pairs agree, as in R552t (8).
The same estimate holds at \(P+t\) with \(\lambda,b+t\).
Both endpoint bounds are finite in the ordered limit. Indeed the
endpoint at either period is the total mass for \(A^*\), bounded
by (4) and (5). This pays the reverse error even without a native
return at \(P+t\). Thus all fixed moments of \(\mu\) tend to those
of \(\mu_v\) by the actual separated returns, giving weak convergence
by polynomial approximation. When only eventual bounds are used,
the same argument with continuous majorants or minorants gives the
usual closed and open set inequalities in the ordered sense. No inner
limit of \(\lambda\) or of \(F_n\) is assumed.

**Necessity.** If \(\mu_v((q,1])=0\), every closed interval
\([q+\epsilon,1]\) has vanishing \(\mu\)-mass and hence vanishing
\(\lambda\)-mass by (5). Bound the positive contribution to
\(\int x^n(x-q)d\lambda\) on the remainder by
\(\epsilon\lambda([0,1])\). Send \(\epsilon\downarrow0\) and use
the two folding costs. This direction uses only \(M_+\).

**Sufficiency.** If \(\mu_v((q,1])>0\), choose \(q<z<1\) with
\(\mu_v((z,1])>0\). The first bound in (5) gives a strictly
positive eventual lower bound \(h\) on \(\lambda((z,1])\).
Let \(B\) be an eventual upper bound on its total mass. Then
\[
            \int x^n(x-q)d\lambda
                \ge (z-q)h z^n - B q^{n+1}.
\]
One sufficiently large **fixed** \(n\) makes this positive, contradicting
(2). This proof also works with (2) on any unbounded sequence of
fixed integers, and needs only persistence of positive upper-band mass,
bounded total mass and vanishing folding errors on that sequence.
It does not require a uniform cutoff for growing depths.

For a determining family of future words take the finite filter
\(f=(1-\tau_t)f_{\rm base}\) with optional delay \(d_0/2\).
It kills the whole fixed space and represents
\(e^{-d_0 H_{\rm OS}/2}(1-X)v_{\rm base}\). Its multiplier is
nonzero at every finite positive energy. Thus the **same** \(q\)
in (6) on the list is equivalent to exclusion of \(0<E<-\log q/t\)
on its positive-energy cyclic span. For the full determining family
use R105 and R106 for density and the physical character interpretation.
This linear filter avoids any regulator-dependent approximation.
At fixed finite cutoff the ratio behavior by itself cannot falsify
a physical rate without a paid return error.

**Filter and reached depth.** Fix a finite combination on one R552s
reached prefix at a fixed depth. Expand all projections with their
returned coefficients. Since the same square-root filter occurs on
every seed and commutes with translation, the result is
\(p(X)v\) for \(p(x)=\sqrt{1-x}\) and a fixed finite sum \(v\)
of delayed unfiltered words, including any common initial delay.
Use this **base** for (4)–(5). For real polynomial approximants
\(p_l(x)=\sum_i a_i x^i\to p(x)\) uniformly on \([0,1]\) with
\(p_l(1)=0\), form the corresponding linear combination of translates
by \(it\). At either period its reading at \(nt\) is exactly
\(\sum_{i,j}\bar a_i a_j C_B((n+i+j)t)\) of the base. This follows
by the opposite shifts on conjugate reflection. For each fixed \(l,n\)
the folding error on this finite sum vanishes, leaving the multiplier
\(x^n|p_l(x)|^2\) against the base measures. Only then let \(l\)
grow. Uniform convergence and the base total mass bounds pay the
difference to \(x^n|p(x)|^2\). In (5) one can multiply the joint
weights by \(|p(x)|^2\le1\) before taking the right marginal, retaining
the very same \(J_3\). Thus (6) holds for this vector with an additional
outer \(\limsup_l\) in (2), **without** a six-word estimate uniform
on expanding supports.

Use this for each fixed reached combination before passing to a closed
span or late depth. If these tests hold on all reached combinations
and their fixed translates with a common \(q\), the returned reached
compression is at most \(q\). R552s (1) then gives the same cyclic
bound under its no-positive-atom hypothesis. The reverse follows by
taking vectors in that reducing cyclic space. Using the filtered
determining list directly does not need the no-atom hypothesis.

### 4. A local Wilson input for the unmarked bounds

Here is an exact realization of (3) that does not involve native
marks, absolute free energies or a postulated gap. It is an independent
**target** for a Wilson proof. It is not established by the ordinary
separated returns.

Let \(m_t=t/a\) be an integer. For \(B=P-t\) or \(P\), write
\(F(B)=\log Z_B\). The two logarithms in (3) are
\[
 F(B+2t)-2F(B+t)+F(B)
 =\sum_{i,j=0}^{m_t-1}
       [F(b+2a)-2F(b+a)+F(b)],\qquad b=B+(i+j)a.                 \tag{7}
\]
This is double telescoping. The normalization of each transfer step
adds a linear term to the log partition function, which cancels.

At period \(b\) pick two temporal layers at distance
\(\lfloor b/(2a)\rfloor\) steps. At each layer retain the old
time links and add a fresh spatial slice and two sets of time links
going through it. Use independent product probability Haar on all
new variables. At seam \(k\) write \(O_k\) for the sum of prices
of the old temporal plaquettes on that layer. Write \(A_k\) for
the prices of both detour temporal layers and all spatial plaquettes
on the new slice. Each price is \(1-\operatorname{ReTr}U_p/2\).
Replace \(O_k\) by \((1-u_k)O_k+u_k A_k\), and set
\(D_k=A_k-O_k\). Different seams have disjoint new links and no
action term touches both for the boxes considered. All original
spatial prices stay in the action once. The intermediate graphs
include short parallel paths. They are positive local gauge laws.

At \(u_k=0\) the unused detour integrates to one. At \(u_k=1\)
the unused old time links integrate to one, leaving exactly an extra
ordinary slice. Thus the four corners of the log partition function
give the single bracket in (7). Differentiating twice, with all
links on the same graph, gives it exactly as
\[
 \int_0^1\!\int_0^1
       \beta^2\operatorname{Cov}_{u_1,u_2}(D_1,D_2)\,du_1du_2 .    \tag{8}
\]
Both derivatives bring a minus sign. The integrated result is
nonnegative by log convexity of the heat sum. There is no need for
pointwise positivity of individual plaquette covariances.

For example an average of (8) over \(i,j\) of at most \(C a^2\)
for each \(B\) gives \(M_\pm\le e^{Ct^2}\). A stronger sufficient
**local** input, for individual affected faces at opposite seams, is
\[
 \beta^2\left|\operatorname{Cov}_{u_1,u_2}
     (1-\operatorname{ReTr}U_p/2,1-\operatorname{ReTr}U_{p'}/2)\right|
                     \le C a^8/P^6 .                           \tag{9}
\]
It suffices also in integrated absolute value. There are three old
temporal, six new temporal and three new spatial faces per spatial
site per seam. Hence at most \(144(P/a)^6\) ordered face pairs
and \(144Ca^2\) per bracket, giving \(M_\pm\le e^{144Ct^2}\).
Here \(P\) is the spatial side of the issued hypercube throughout.
Constants may depend on the physical step and units. Cancellations
inside the signed differences are allowed if using (8) directly.
Neither unmodified periodic clustering nor an estimate only at the
four corners justifies (9) on the interpolated graphs.

There is a second exact check with no new variables. Integrate out the
fresh layer at an activated seam after integrating the time links.
In the ordinary period-\(b\) slice law insert
\(D'_k=K_{2a}(X_i,X_{i+1})/K_a(X_i,X_{i+1})\) on its edge.
The mean is \(Z_{b+a}/Z_b\) and the two-seam product mean is
\(Z_{b+2a}/Z_b\). Spatial half weights match under composition.
The log of the product mean divided by the product of means
is the same bracket. This check uses **global** slices. The local
version (8) avoids inverting any full slice kernel.

### 5. Controls on the strength of the hypotheses

These are analytic transfer controls. Their conclusions concern the
logic of (1)–(6), not the existence of particular Wilson phases.

**A visible continuous spectrum down to zero.** Here is a variant of
R552t Section 5 used in both controls. Take even integer \(P\to\infty\)
and mesh \(a=1/N\) first. Let \(k=\lfloor P^{1/4}\rfloor\) and
\[
 (Bv)_i=v_i-d_i v_{i+1},\quad 0\le i<k,\qquad
 d_i=2\ (i<\lfloor k/2\rfloor),\qquad d_i=1\ \text{otherwise}.
\]
Set \(r_k=\prod_i d_i^{-1}\) and
\(H_k=B^*B+e^{-k^2}|e_k-r_k e_0\rangle\langle e_k-r_k e_0|\).
The ground vector has consecutive ratios \(1/d_i\), and is tight
at the left end since \(k r_k^2\to0\). The nonzero energies are
at least \(1/(k+1)^2\). Indeed solve \(Bv=f\) starting at \(v_0=0\).
Then \(|v_i|\le\sum|f_j|\) gives a right inverse of norm at most
\(k+1\). The perturbation is positive and kills the ground vector.
The energies are uniformly bounded above and the heat kernel is
entrywise strictly positive by the nonnegative exponential series
after a scalar shift.

Use the R552t two-step endpoint mark, zero except on the two ordered
endpoint transitions, with value \(\min(a^{-4},1/K_{2a}(0,k))\).
At fixed box the direct end coupling is positive in the generator
of heat flow, so the marked kernel is exactly the endpoint swap
on this two-dimensional subspace, zero elsewhere, eventually in
the mesh. For any compact separated list the complementary arc has
excited trace at most \(k e^{-(P-O(1))/(k+1)^2}\). Thus only the
ground expectation remains in the outer limit. Bounded-time heat
operators on the endpoint vectors converge by uniform polynomial
approximation and finite propagation of fixed powers, as in R552t.
The left limit is its geometric half-line. The right limit has
off-diagonals \(-1\), interior diagonal 2 and boundary diagonal 1.
It is a nonnegative half-line difference Laplacian bounded by 4.
On \([0,4]\) the recurrence gives oscillatory or affine times sign
solutions, no nonzero square-summable eigenvectors. Arbitrarily long
constant trial intervals have energy tending to zero. The boundary
vector is cyclic by the nonzero off-diagonals, so its spectral
support reaches zero. A single delayed endpoint swap sees this
vector with a nonzero coefficient. The filter \(1-X\) preserves
every positive open band it sees. The limiting chamber has no
positive-energy atoms, by this recurrence and the left calculation
in R552t. In the fast variant take all \(d_i=2\), giving only
energies \(\ge1\) above zero in the limit.

**Bounded curvature can coexist with this gapless return.** Tensor
the slow chain with \(P^2\) independent binary spectators having
uniform ground vector and excited energy \(1/P\). All words ignore
them. Every normalized ordinary word reading is unchanged, using
the endpoint mark on the chain variables alone. At time length
\(B\) the spectator log trace is
\(P^2\log(1+e^{-B/P})\). Its second derivative tends uniformly
near \(P\) on bounded windows to \(e/(1+e)^2\). Thus each log
ratio in (3) tends to \(t^2 e/(1+e)^2\), including the vanishing
contribution of the slow chain. Yet \(Z_{P+t}/Z_P\to0\), by the
first derivative \(-P/(1+e^{B/P})\). Omitting the common scalar
from the **additive** test makes all its fixed limits zero, even
though (2) must fail for every \(q<1\) on the filtered slow word.
This example tests bounded integrated brackets, without asserting
the face estimate (9) for any four-dimensional theory.

**An invisible slow component if the inverse control is dropped.**
At each \(P\) take one fast block and \(d=\lceil e^{P^2}\rceil\)
slow copies, each slow Hamiltonian shifted by \(P I\). Use the
same endpoint-swap mark within each block. To enforce strict
positivity across blocks, add \(e^{-P^4}(I-|u\rangle\langle u|)\)
to the block Hamiltonian, where \(u\) is the unit uniform vector.
All off-diagonals are now strictly negative. The ground scalar
can be subtracted without affecting ratios or normalized readings.
Implement the mark with the actual within-block transition kernel
in the two-step denominator as above and zero on all other pairs.
At fixed \(P\) the cutoff again gives the direct sum of swaps.
The perturbation has negligible effect on every fixed trace used
here. Before subtracting a ground scalar, Duhamel and telescoping
give an absolute error bounded by dimension times total heat
duration times \(e^{-P^4}\), tending to zero even for dimension
\((k+1)(1+d)\). Mark norms after cutoff are one.

At period \(P\) the slow multiplicity times its scalar heat weight
tends to one, while at \(P+t\) it tends to zero. Thus all original
separated returns are the equal mixture of the fast and slow limits,
and the longer ring sees only the fast limit. The same computation
gives \(M_+\to2,\ M_-\to\infty\). The normalized sign (2) holds
for the full time-word list after the linear filter at
\(q=e^{-t}\), but the original filtered singleton has positive
weight arbitrarily close to energy zero. In this example both
unfiltered limiting representations have atomless positive energy.
The missing hypothesis cannot be replaced by this property or
by control of the forward tilt alone.

### 6. What an operator comparison does and does not give

On Hilbert–Schmidt kernels let \(\mathcal A Y=K_tY\),
\(\mathcal B Y=YK_t\) and let \(\mathcal M\) be the absolute
difference multiplier of R552t (8). All three commute and
\[
 0\preceq\mathcal A-\mathcal B\mathcal M
               \preceq I-\mathcal M^2 .                          \tag{10}
\]
Indeed, for \(a_i=e^{-tE_i}, b_j=e^{-tE_j}\), the difference
is zero when \(a_i\le b_j\) and is
\(a_i(1-(b_j/a_i)^2)\) otherwise. This is operator order on
Hilbert–Schmidt space. In particular for
\(V_n=\mathcal B^{1/2}Y_n/\sqrt{Z_{P+t}}\),
\[
 \|V_n\|^2=F_n,\qquad
 0\le L_n-\langle V_n,\mathcal M V_n\rangle
 \le \frac{2t}{e(P-2w-nt)} C_{P+t}(P+t-2w).
\]
For the last bound the reverse multiplier at the opposite endpoint
is \(e^{-(P-2w-nt)\omega}(1-e^{-2t\omega})\) by (1).
Thus \(M_+\) pays that error by (4)–(5) for the opposite band.
On the commutant, including degenerate heat blocks, \(\mathcal M=I\)
and \(\mathcal A=\mathcal B\). There is no strict bound on the
full space. The equality of left and right weights on these blocks
does not remove them. For polynomial filters vanishing at one,
the actual translates multiply each exact zero-difference entry by
that zero. Near-zero differences remain the essential question.
No classical projection estimate is imported through (10).

### 7. A check in the original pair law

For a finite threshold \(D>0\), write
\(A_n=|N_0h_n|^2-q|R_0h_n|^2\). The elementary upper test
\[
 L_n-qF_n\le
 \mathbb E_\nu[(W\wedge D)A_n]
        +\mathbb E_\nu[(W-D)_+(A_n)_+]
\]
shows which large weights need control if a capped calculation is
used. Bounding the positive part of the **difference** suffices.
For instance the second term is bounded by
\[
 Z_{P+t}^{-1}\int_{\{W>D\}} |(K_sY_n)(x,z)|^2\,dx\,dz .
\]
This is a marked exceptional mass. Assumption (3) controls change
of energy weights in (5), not this configuration event. The long
path of R552t Section 5 has \(M_\pm\to1\), but for every fixed cap
the capped near term is at most \(D\|N_0h\|^2\to0\) while \(L_0\)
has a positive limit for a nonzero single-mark test. Thus even this
upper allowance for the exceptional mass need not vanish. A bound
on the **signed** full prediction contrast is exactly where (6)
places the infrared problem.

In fact the capped **sign** itself can fail. Use the linear filtered
singleton with its earliest mark later than \(s\) on the long path.
Then \(R_0h=N_0 h_{\tau_{-s}f}\) by the same bridge, so both capped
terms vanish by R552t (7), also after each fixed forward shift.
The true limiting ratio at \(n=0\) is at least \(e^{-9t}\)
because the limiting right energies are in \([1,9]\).
For any smaller \(q>0\) every capped additive test passes while
(2) fails, despite bounded trace curvatures. The positive exceptional
part must then pay at least the strict excess at \(n=0\).

### 8. Sources and checks

Local source readings, with `N=docs/plans/yang-mills-mass-gap/notes`,
`S` the November repository `OpenAI-YM-20261104`, and
`V=c1bb5a5566b2bad9d593980d470439f815895317`, included

```sh
git show 31ff58946:$N/YM-R552t-far-slice.md | sed -n '1,64p'
git show 31ff58946:$N/YM-R552t-far-slice.md | sed -n '243,333p'
git show 31ff58946:$N/YM-R552t-far-slice.md | sed -n '375,420p'
git show 31ff58946:$N/YM-R552r-two-cut.md | sed -n '84,109p'
git show 31ff58946:$N/YM-R552s-continuous-edge.md | sed -n '93,115p'
git show 31ff58946:$N/YM-R24-same-period-vacuum.md | head -19
git show 31ff58946:$N/YM-R105-bounded-local-gap-tests.md | head -54
git show 8b263c21:$N/YM-R106-undecorated-phase-spectrum.md | head -70
git -C "$S" show "$V:lean/YangMills/WilsonLattice.lean" | cat -n | sed -n '13,73p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/WilsonBridge.lean" | cat -n | sed -n '20,43p'
git -C "$S" show "$V:lean/YangMills/FiniteVolume.lean" | cat -n | sed -n '37,42p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean" | cat -n | sed -n '22,29p'
```

The first two November excerpts fix the plaquette price and physical
normalization, specifically lines 20–33, 54–57 and 24–36. The last
two specify the order used in (2). The auxiliary seam construction,
inequalities and controls are paper calculations above.

## Not done / not checked

**GAP:** The unmarked response in (8) is not bounded here along
the physical running, and the weighted sign (2) remains the full
infrared test under (3). A Gaussian estimate or a constrained
two-dimensional control supplies neither Wilson input. The examples
are abstract transfer laws only. No measurement, formal check,
independent audit or physical mass-gap proof.

## Resume here

First audit (4)–(6), including the use of the opposite band in the
auxiliary-period folding error. Then verify all four Wilson corners
in (8). For a continuation target the **signed sum** in (8), allowing
cancellations between removed and added faces. The scale needed is
an average \(O(a^2)\) per pair of layers. A new infrared argument
must bound the relative prediction sign in the *same* measure or
pay both the cap and the positive exceptional difference in Section 7.
The invisible slow phase and the long path test different mistakes.
