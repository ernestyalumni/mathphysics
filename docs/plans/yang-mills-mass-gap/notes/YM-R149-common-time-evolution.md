# YM-R149 | A common time evolution on returning Wilson boxes

## Result

A frequent six-percent Wilson seed gives a conditional construction of a positive-time semigroup along any ultrafilter selecting those boxes. Its nonnegative generator has a one-dimensional kernel and no spectrum strictly between zero and \(\log(100/99)/L\), in the chosen time units. The construction gives the energy measures of the selected lattice correlations directly. It also isolates a possible contribution at coincident time. The resulting continuous space may consist only of the vacuum.

## Labels

**conjectured** for the paper construction and the interpretations below. **kernel-checked** only for the separately recorded finite ratio and seed comparison in YM-R134L and YM-R134S. **source-claims** for prior context. There is no new proof of the seed, physical limit or continuum mass gap.

## Evidence

### 1. The input and the normalization

Fix the same compact matrix gauge group with its unitary representation and normalized trace price throughout. Use integer lengths \(M\to\infty,\ m=LM,\ n/m\to\infty\), \(L\) a fixed positive integer. Assume that frequently on a proper regulator filter the coupling is nonnegative and
\[
 50 Z(m,2m)^2\le53 Z(2m,2m).
\]
Here \(Z(t,s)\) is the untwisted positive Wilson integral on sides \(t,s,s,s\), with the same coupling on the two boxes and on the target cube of side \(2n\). Fix an ultrafilter \(\mathcal U\) containing the filter and this seed set. Such a choice is possible by the finite intersection property. Restrict to the member on which \(512\le m\le n\) and the seed holds. All limits below use this one choice, including for different observables and times.

Set \(q=99/100\) and \(c=425/6796<1\). YM-R134S/RawWilson, rational_strip, gives \(2\log Z(m,2m)-\log Z(2m,2m)<99/1699<1/17\). YM-R134L/Realization, wilson_ratio_wide, with that allowance gives
\[
 \frac{Z(n,2n)^2}{Z(2n,2n)}-1\le c q^{n/m}=:\delta.                  \tag{1}
\]
These two results are the finite inputs. The other arguments below use (1) directly. The variables \(n,m,\beta,\delta\), the spatial field space and all finite operators can depend on the regulator. One unit of time means \(M\) lattice steps. No relation to a physical lattice spacing is asserted.

Let \(T\) be the Wilson kernel on complex \(L^2\) of spatial product Haar at side \(2n\), with the spatial half weights at both ends and integration of the time links. It has continuous, strictly positive real entries and is a positive semidefinite self-adjoint compact operator. For the latter property, before averaging the time links the kernel is a product of exponential real Gram kernels and the two half weights. Averaging the second argument under site gauge rotations is right composition with the gauge projection, which commutes by simultaneous gauge invariance. Positivity follows. The kernel is Hilbert–Schmidt. For \(h\ge2\), split the cycle into two nonempty parts and use the Hilbert–Schmidt trace pairing to get \(\operatorname{Tr}T^h=Z(h,2n)\). This is also the trace rule with bounded multiplication operators at the recorded sites. Here is the normalization check for this paper trace identity. With \(V\) the sum of the spatial plaquette prices over sites and \(i<j\), the two end factors are \(e^{-\beta V/2}\) each. For each spatial edge \(e\) from \(x\) to \(y\) the mixed price is
\(1-\operatorname{Re}\operatorname{tr}\rho(X_e u_y Y_e^{-1}u_x^{-1})/\dim\rho\).
Both the vertex integral over \(u\) and the slice integral use product probability Haar. Multiplying along a cycle counts each spatial price exactly once and each mixed plaquette once. The Hilbert–Schmidt trace pairing is thus the closed integral in GraphTrace, transfer_weight and rectangular_cycle. The theorem wilson_time in Realization identifies its real part with the Wilson box with time first, with no constant prefactor. The spatial tuple transverse n in WilsonRows is spatial (2*n) (2*n) (2*n). This identification of the integral with the trace of an infinite-dimensional operator remains a paper step.

Every continuous mark here is bounded at a fixed regulator by compactness. Repeated insertions on the same slice are multiplied before the trace is taken.

Write \(W=T/\|T\|\) and \(Z'_h=\operatorname{Tr}W^h\). The top eigenvalue is one. For a unit top eigenvector one can take its absolute value, since the quadratic form cannot decrease and one is the largest eigenvalue. The eigenvalue equation gives a continuous strictly positive representative \(\Omega\). With \(\lambda_i\in[0,1]\) the eigenvalues including multiplicities, order the basis with this vector first. Normalizing cancels in (1), and \(Z'_{2n}\le Z'_n\). Hence
\[
 1\le Z'_n\le (Z'_n)^2/Z'_{2n}\le1+\delta,\qquad
 \sum_{i\ne0}\lambda_i^n\le\delta,\qquad
 \lambda_i^M\le \delta^{M/n}\le q^{1/L}\quad(i\ne0).                \tag{2}
\]
In particular the leading vector is unique up to phase. The tail in the normalized trace at \(2n\) is at most \(\delta^2\). The ratio alone thus controls the actual integral operator. No matching of a preferred eigenvector between different quadratures is required.

### 2. One Hilbert space and the zero-time issue

Use uniformly norm-bounded families \(\xi=(\xi_r)\) in the finite-regulator Hilbert spaces. Equip them with \(\langle\xi,\eta\rangle=\lim_{\mathcal U}\langle\xi_r,\eta_r\rangle\), conjugate linear in the first argument. Quotient the zero seminorm vectors and complete. Uniformly bounded operator families act on this space by the norm inequality. Products, adjoints, order and continuous functional calculus for uniformly bounded self-adjoint families pass through this operation. For the last statement approximate a continuous function uniformly on the common compact spectral interval by polynomials.

Write \(\boldsymbol\Omega=[\Omega_r]\) and \(B=[W_r^{M_r}]\). The rank-one projections pass to exactly the projection \(P\) onto \(\boldsymbol\Omega\) because each bounded scalar coefficient has a scalar ultralimit. By (2),
\[
 P\le B\le P+q^{1/L}(I-P),\qquad BP=P.                              \tag{3}
\]
For any nonnegative integer delays \(k_r\) with \(k_r/M_r\to t>0\) along \(\mathcal U\), one has \([W_r^{k_r}]=B^t\). Indeed \(x^s\) is jointly continuous on \([0,1]\times[t/2,2t]\), giving uniform convergence in \(x\) as \(s\to t\). This works simultaneously for arbitrary positive real times. No domain of an unbounded ultraproduct is used.

Let \(\Pi=1_{(0,1]}(B)\). On \(\mathcal H_c=\Pi\mathcal H\), the spectral calculus gives the densely defined nonnegative self-adjoint \(H=-\log(B|_{\mathcal H_c})\) and the strongly continuous contractions \(e^{-tH}\). For density use spectral cutoffs \(1_{[1/j,1]}(B)\uparrow\Pi\). Equation (3) gives
\[
 \ker H=\mathbb C\boldsymbol\Omega,\qquad
 \operatorname{spec}H\subset\{0\}\cup[\log(100/99)/L,\infty).
\]
For \(t>0\) write \(B^t=e^{-tH}\Pi\), extending the right side by zero on \(\ker B\). On the full space \(B^t\to\Pi\) strongly as \(t\downarrow0\), by bounded convergence. In general \(\Pi\ne I\). A spectral projection at a discontinuity is **not** passed through the quotient. The kernel of \(B\) can include vectors whose component eigenvalues merely approach zero.

### 3. Recovering the periodic correlations

At each regulator use the long Wilson probability law with spatial slices \(X_k\). For a complex spatial mark \(f\) put \(D_f\) for multiplication and \(v_f=D_f\Omega\). Write \(o\) for the leading index in the transfer eigenbasis. Define
\[
 N_f=\mathbf E_{2n}|f(X_0)|^2,\qquad
 a_f=\frac1{Z'_{2n}}\sum_{l\ne o}\lambda_l^{2n}\|D_f e_l\|^2 .
\]
Choose any family of marks for which \(N_f\) stays bounded and \(a_f\to0\) along the selected filter. A bound on a member of the ultrafilter suffices, by changing representatives off that member. We have
\[
 N_f=\|v_f\|^2/Z'_{2n}+a_f.
\]
Thus \(\eta_f=[v_f]\) is defined. For every integer \(0\le k\le n\) put
\(C_{fg}(k)=\mathbf E_{2n}\overline{f(X_0)}g(X_k)\).
Then
\[
 \left|C_{fg}(k)-\frac{\langle v_f,W^k v_g\rangle}{Z'_{2n}}\right|
 \le (a_f N_f\, a_g N_g)^{1/4}.                                    \tag{4}
\]
To see this, expand the trace in the eigenbasis. The exterior column \(l=o\) gives the displayed inner product. The remaining terms have weights \(\lambda_i^k\lambda_l^{2n-k}/Z'_{2n}\) and coefficients \(\overline{(D_f)_{il}}(D_g)_{il}\). Use Cauchy–Schwarz first in the two marks. In each resulting squared-mark sum use Cauchy–Schwarz between the weights \(\lambda_l^{2n}\) and \(\lambda_i^{2k}\lambda_l^{2n-2k}\), keeping the same squared coefficients. The first normalized sum is \(a_f\). Dropping the restriction on \(l\) in the second gives \(C_{ff}(2k)\le N_f\) by the two identical marginals, including \(2k=2n\). This also gives absolute convergence. The same reasoning applies to \(g\). At \(k=0\) use \(0^0=1\).

The constant mark one is eligible. Thus the mean converges to \(\langle\boldsymbol\Omega,\eta_f\rangle\). For \(k_r/M_r\to t>0\), eventually \(k_r\le n_r\), and (4) gives
\[
 \lim_{\mathcal U} C_{fg}(k_r)
 =\langle\Pi\eta_f,e^{-tH}\Pi\eta_g\rangle.                          \tag{5}
\]
At identically zero delay the limit is \(\langle\eta_f,\eta_g\rangle\). In particular define the finite positive measure
\(\nu_f(J)=\|1_J(H)\Pi\eta_f\|^2\)
on Borel subsets of nonnegative energies. For positive \(t\) the autocorrelation in (5) is its Laplace transform. Its mass at energy zero is the squared modulus of the limiting mean. Centering removes precisely that term. The additional equal-time variance \(\|(I-\Pi)\eta_f\|^2\) is a possible contact term, distinct from a vacuum atom. First differences at times \(2Lj\) therefore have the integral formula of YM-R139 for \(j\ge1\). At \(j=0\) they have this extra contact term.

There is also a bound for vanishing scaled delays, which need not be identically zero. If \(k_r/M_r\to0\) along \(\mathcal U\), then
\[
 \Pi\le [W_r^{k_r}]\le I .
\]
Indeed the power dominates \(B^s\) in the quotient for every fixed \(s>0\) by eventual scalar comparison. Take \(s\downarrow0\). Thus the autocorrelation limit at these delays lies between \(\|\Pi\eta_f\|^2\) and \(\|\eta_f\|^2\). Neither endpoint is selected by the condition on the delays alone. In particular, the equal-time excess is defined relative to the iterated positive-time limit. It is not a one-step measurement. With \(Q_r\) the site gauge projection, \(B(I-[Q_r])=0\) by the finite kernel formula. Noninvariant components are automatically in the contact space. There can also be invariant contact vectors.

For clarity, if two finite measures give the same first differences for **every** \(j\ge1\), they agree on strictly positive energies. Push each measure forward by \(x=e^{-2LE}\) and weight by \(x(1-x)\). All polynomial moments of these finite measures on \([0,1]\) agree, hence so do the measures by uniform polynomial approximation. Undo the weight on compact subintervals of \((0,1)\) and exhaust. The atom at energy zero needs the mean or another independent normalization. A sparse comparison alone is not this uniqueness statement.

Here are three sufficient ways to meet the moment assumptions.

1. Uniformly bounded marks have \(a_f\le\|f\|_\infty^2\delta^2\).
2. If the time-\(n\) normalized second moment is at most \(D\) on the same spatial side, the full time-\(2n\) moment is at most \(D Z'_n/Z'_{2n}\) and \(a_f\le\delta D Z'_n/Z'_{2n}\). This follows by comparison of the nonnegative spectral sums. This is the short bound of YM-R147.
3. For the same-period clipped loss of YM-R148 one has
\[
 a_f\le A^2\delta^2+\mathbf E_{2n} (|f(X_0)|^2-A^2)_+ .
\]
Indeed decompose the multiplication by \(|f|^2\) into its capped part and the excess. The latter has nonnegative diagonal elements, so its excited sum is bounded by the whole normalized trace. Small tails imply a bound on \(N_f\) by taking one fixed accuracy. Then choose \(A\) for each accuracy before the regulator limit. No rate in \(A\) is needed.

A bounded \(N_f\) by itself does not control the excited part in abstract positive transfer systems. See YM-R148b. Equation (4) needs no uniform operator norm of the unbounded family.

### 4. Bounded functions, products and continuity

Suppose \(f_1,\ldots,f_s\) have regulator-independent supremum bounds. For times ordered along an arc of total length at most \(n\), write the normalized cyclic trace with multiplication operators and intervening powers of \(W\). The remaining exterior exponent is at least \(n\). Its power differs from the leading projection in trace norm by at most \(\delta\), by (2). Therefore replacing that power by the projection and removing \(Z'_{2n}\) costs at most
\((\delta+\delta^2)\prod_i\|f_i\|_\infty\).
This proves simultaneous ordered correlation limits with \(D_i=[D_{f_i}]\) and powers \(B^{t_{i+1}-t_i}\) between strictly separated times. At exact coincidence multiply the functions before taking the limit. This formula does not cover positive separations vanishing in the selected units. No such assertion for arbitrary products of unbounded families is made.

For a bounded family the following is a necessary and sufficient test for \(\eta_f\in\mathcal H_c\):
\[
 \lim_{t\downarrow0}\lim_{\mathcal U}
 \mathbf E_{2n}|f(X_{\lfloor tM\rfloor})-f(X_0)|^2=0.              \tag{6}
\]
In fact the left side equals \(2\|(I-\Pi)\eta_f\|^2\), by the identical marginals and (5). For the same reason this identity holds for the second-moment families of section 3. For bounded families satisfying (6), products satisfy (6) by telescoping a two-factor difference and using the fixed supremum bounds. Sums and conjugates also satisfy it.

There is a concrete reducing space carrying these bounded products. Let \(\mathcal K\) be the closed span of the \(\eta_f\) for continuous spatial families with uniform bounds satisfying (6). It contains \(\boldsymbol\Omega\) and lies in \(\mathcal H_c\). By multiplication and conjugation, \(\mathcal K\) reduces each corresponding \(D_f\). For \(t>0\) and \(k=\lfloor tM\rfloor\), the finite-regulator function
\[
 g=\frac{W^k(f\Omega)}{\Omega}
\]
is continuous and satisfies \(|g|\le\|f\|_\infty\) by positivity of the kernel and \(W\Omega=\Omega>0\). At \(k=0\) take \(g=f\). Hence \(\eta_g=B^t\eta_f\in\mathcal H_c\), and the identity in (6) shows \(g\) satisfies the test. Consequently \(\mathcal K\) reduces \(B\) and the positive-time semigroup. On this space multiplication is uncompressed and the bounded families retain their pointwise product. The semigroup is strongly continuous at zero here. This argument also works starting only with gauge-invariant continuous families since the full transfer maps into the invariant subspace and its leading vector is invariant.

### 5. A necessary nontriviality check

For an eligible mark the limiting centered autocorrelation at any one positive time is positive exactly when \(\Pi\eta_f\) has a nonzero component orthogonal to the vacuum. This is because \(e^{-tH}\) has trivial kernel at finite \(t\). The seed supplies no lower bound of this kind. For instance take \(\beta=0\) on every box. This is admissible for the abstract assumptions of section 1. The unmarked integral is one and \(T\) projects onto constants. In fundamental \(SU(2)\) the real half trace of a single spatial plaquette on these large boxes has mean zero and second moment \(1/4\), by Haar invariance and the four equivalent coordinates on the unit three-sphere. Its correlations at different slices vanish. All of its equal-time variance is contact variance, and the continuous space here has only the vacuum. This is not a cold trajectory. More generally, under the extra hypothesis of a uniform upper bound below one on all nonleading eigenvalues of \(W_r\), the powers in \(B\) go to zero off the leading line. No such uniform bound is inferred merely from fixed coupling here. Contact variance alone neither establishes nor rules out a nontrivial continuum sector.

### 6. Provenance

The finite inputs are in ledger/evidence/YM-R134S/RawWilson.lean, lines 20–43, and YM-R134L/Realization.lean, lines 120–135. For the graph transfer and the original normalization see the staged October GraphTrace.lean, lines 18–87, and Realization.lean, lines 58–67. The finite pulse calculation is consistent with YM-R147/ReturnData.lean and IntegralLaw.lean. The direct kernel proof above keeps the full complex correlations.

For historical context on transfer positivity see M. Lüscher, *Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories*, Communications in Mathematical Physics 54 (1977), DOI 10.1007/BF01614090. On the difficulties for unbounded operators see H. Ando, I. Ojima and H. Saigo, *Notes on the Krupa-Zawisza Ultrapower of Self-Adjoint Operators*, arXiv:1305.1827, introduction. The proof here takes a quotient of bounded operators and then a spectral logarithm. Neither reference is used for the specific transfer estimate or the physical identification. No novelty claim.

### 7. Independent source review

Opus 5.5 reviewed 1b2f61a3, response SHA-256 f3ac8a497327bd2a01ca5574ae2fef0180cf66c49c20a70d118f6886906ae17a. Kimi K3.1 independently reviewed it, cfa17952047ffaaa75fecf6c6c1cedb371eb943e9507916efde9dd3795a8e3b1. Both accepted (2)–(6) as conditional paper arguments. This revision specifies the gauge projection, normalization, scope of products, intermediate delays and logarithm domain. The YMR147.Test definition in SliceMark requires continuity only. The finite axiom reports for YMR134.wilson_ratio_wide, YMR134S.rational_strip and YMR134S.seed_of_raw can be found in the shared portion of the YM-R148 transcript at lines 151 and 206–207, with only propext, Classical.choice and Quot.sound. Neither reader independently ran Lean.

Two proposed inferences were declined. First differences alone cannot recover a vacuum atom. A fixed-coupling mass estimate without a count or summability estimate does not by itself give the required partition ratio on growing boxes. The stronger statements about fixed-support fields in general scaling limits were not used.

## Not done / not checked

GAP: the seed is assumed. The construction selects an ultrafilter and can depend on the choice. It supplies a time evolution for selected lattice data, without identifying a continuum gauge theory, a specified character family, the November construction or an Osterwalder–Schrader reconstruction. It gives no physical calibration, nonzero positive-time variance, spacetime covariance, locality, regularity or uniqueness across choices. The one-dimensional kernel in this auxiliary representation is not a proof of vacuum uniqueness for a physical four-dimensional theory.

## Resume here

Seek a nonvanishing positive-time witness with the contact test and short bound under the same regulator selection. Separately check whether a known continuum construction supplies an isometry onto a reducing subspace preserving these time translates.
