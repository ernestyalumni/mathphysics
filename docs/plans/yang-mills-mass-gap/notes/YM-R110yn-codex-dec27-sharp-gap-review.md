# YM-R110yn. Independent review of the spectral and long-box argument

**Verdict.** Changes requested for the flux projection and the spectral-limit symmetry argument. The fixes below close those steps given the finite-volume inputs (V1)–(V5) and the local transfer representation stated in the paper. The trace-ratio elimination of extra states, the one-copy reduction, and the long-box transfer to a nonvanishing observable then follow. The exact weak-coupling Gaussian and normalization inputs for the \(1\times1\) and \(2\times1\) shapes remain separate paper claims. In particular the archived theorem pair_sharp_circ directly uses shapes \((3q,y)\) and \((6q,y)\).

Source reviewed at 76a75868fcbb69dd489de96d4c086662801faf65, §§4–6 of YM-R110yn-sharp-gap-of-the-limit.md. This is a paper review. No lattice calculation, numerical quadrature, or Lean replay was performed.

## Flux projection and trace convergence

Let \(C_2\) implement the center transformation around the spatial circle in direction 2 and \(P_+=(I+C_2)/2\). Let \(B\) be a product of transfer operators and bounded slab insertion operators that commute with \(C_2\). Then
\[
\operatorname{Tr}_{+}B
=\frac12\{\operatorname{Tr}B+\operatorname{Tr}(C_2B)\}.
\]
The positive cylinder path integrals for the two terms have total masses \(Z_a\) and \(Z_b\) when every insertion is \(1\). For a product of inserted functions \(g_i\) with \(\left|\prod_i g_i\right|\le M\), weak or complex values included,
\[
\left|\operatorname{Tr}(C_2B)\right|\le M Z_b,\qquad
\left|\mathbb E_+\left[\prod_i g_i\right]
              -\mathbb E_a\left[\prod_i g_i\right]\right|
\le\frac{2M Z_b}{Z_a+Z_b}.
\]
For \(K\) independent boxes, applying this estimate in each copy, with the other paths fixed, gives at most \(2KM Z_b/(Z_a+Z_b)\). A small partition-function ratio alone would not compare expectation values without the second, inserted-path inequality.

The trace formula for the blocked fields in §4 must state its flux invariance. The unblocked time-slice loop traces used in \(Q_j\) have zero winding in direction 2, and \(\Phi_c\) uses loops along direction 3. Therefore they are even under \(C_2\). In the box sector the local covariance argument of (V3) extends to \(C_2\): on a nonwinding coarse kernel window its sign twist is a gauge transformation on one side of a cut and the sign commutes with the small-torus holonomies. Thus the lifted insertions commute with the projector. At a minimum this extension of (V3) and the cancellation of the inserted twisted trace should accompany the sentence after (9).

Lemma 7 is stated for every symmetric \(e_k\), whereas its two-slab trace uses products of even-sector insertion operators. It suffices to replace \(e_k\) at the start of the lemma by its average over the independent spatial \(C_2\) signs of the \(K\) copies. The box and vacuum expectations and the slab reflection symmetry are unchanged by this average. Its support stays in the slab, and it takes values in \([0,1]\). Equivalently the lemma may require this invariance and verify it for the error used in Proposition 8.

For the normalized positive one-unit transfer, write \(t_j^{(k)}=\operatorname{Tr}T_1^{\,j}\), and \(q=Z_F(2)^{1/2}/Z_F(1)>0\). Eq. (9) and \(t_2^{(k)}\le t_1^{(k)}\) give
\[
q/2\le \frac{\sqrt{t_2^{(k)}}}{t_1^{(k)}}\le(t_1^{(k)})^{-1/2}
\]
for large \(k\). In particular \(\lambda_i^{(k)}\le C/i\), where the \(\lambda_i^{(k)}\) are the ordered eigenvalues. Choose a further subsequence along which each eigenvalue and \(t_1^{(k)}\) converge. For fixed \(s>0\),
\[
\sup_{i>I}(\lambda_i^{(k)})^s\le(C/(I+1))^s,\qquad
\sum_{i>I}(\lambda_i^{(k)})^2\le C^2\sum_{i>I}i^{-2}.
\]
This proves the two operator-norm limits in Proposition 4(a) and the limit of \(t_2^{(k)}\). Fatou gives \(\tau_1\le t=\lim t_1^{(k)}\). If the separated insertion times require rounding on the lattices, \(s_k\to s>0\) is sufficient because
\[
\sup_{0\le\lambda\le1}|\lambda^{s_k}-\lambda^s|
\le\frac{|s_k-s|}{e\min(s_k,s)}.
\]
Use fixed positive separation and then let the slab width tend to zero. The same inequality permits the positive segments to include the rounding error in the available time.

The bound (10) uses weak lower semicontinuity of the Hilbert–Schmidt norm after compressing to the limit energy spaces. For a finite list of products or a finite linear combination, each trace of two products has the separated-time thermal representation after reversing the adjoint factors. The inserted complex conjugate is also time-reflected, which leaves these coarse one-slice tests and their symmetric slab lifts unchanged at the reflected center. The total time is one. Including the flux calculation above gives the claimed \(t^K/Z_F(1)^K\) factor for the squared norm.

## Relations, multiplicities, and symmetry of the limit

For the continuation in §4 Step 3, complexify the free-time variables with their sum fixed at \(1/2\). The Schatten exponents \(1/\operatorname{Re}s_i\) have reciprocal sum \(1/2\). Hölder therefore bounds the free operator products in the Hilbert–Schmidt norm by the square root of the \(K\)-copy free trace at time 1. The real simplex is open in a totally real subspace of the complex affine time hyperplane. The one-variable identity theorem applied successively in its coordinates proves the operator identity in the interior for every matrix element. At imaginary inner times keep the first and last real damping times positive. Strong convergence of the individual semigroups gives matrix-element convergence, and the uniform Hilbert–Schmidt bound permits passage through the bounded linear map by Hilbert–Schmidt weak convergence. The outside damping is injective with dense range. This yields (11).

The finite-mode Stone–von Neumann step applies to strongly continuous Weyl pairs. For example the relation and (10), with a positive damping factor approaching unit time \(1/2\), give norm convergence of \((U_j(\lambda)-I)e^{-H_\infty^{(K)}/2}\) in the Hilbert–Schmidt norm. The range of the damping factor is dense. Uniform boundedness of \(U_j(\lambda)\) therefore gives strong continuity. The same procedure passes from finitely supported mode linear combinations to the smeared \(\Phi_c\). On the finite-mode factor the exact time evolution of the creation and annihilation operators identifies the additive residual Hamiltonian on the commutant. In an energy eigenspace of energy \(E\), modes with \(\omega_j>E\) remain in their oscillator vacua. Only finitely many \(\omega_j\le E\) occur. The finite-mode decomposition of each such eigenspace therefore builds the Fock representation tensored with the common oscillator-vacuum space \(\mathcal K\).

For the residual multiplicities \(S_j=\operatorname{Tr}e^{-jH'}\), the lower bound \(\tau_1\le t\) and the exact ratio (9) imply
\[
\sqrt{S_2}\ge S_1,\qquad
 S_1^2=S_2+2\sum_{i<j}\alpha_i\alpha_j .
\]
The reverse \(\sqrt{S_2}\le S_1\) holds by nonnegativity. The \(\alpha_i\) are strictly positive on the spectral eigenspaces of the residual heat operator. Its compactness and injectivity leave exactly one such degree of freedom, with \(\alpha_1=1\). Hence \(H'=0\) on a one-dimensional space and \(\tau_1=t=Z_F(1)\). This checks both removal of extra low-energy states and absence of a trace defect at time 1. The stated spectral conclusion for the one-unit transfer gives no uniform trace convergence for \(s<1\) from this calculation alone.

In §5 Lemma 5 a short approximation step is needed to identify spatial translations on the thermal limits. One can choose the \(Q_j\)'s as exact lattice Fourier projections of their time-slice winding loop combinations. This keeps the desired linear mode, maintains the time-slice support, and ensures the stated discrete transformation of the finite real \(\pm k\) mode pair. Under a chosen lattice approximation of a rational spatial translation the finite vector of coefficients changes to \(v_k\to v\), so covariance for fixed \(v\) alone does not identify the limit of the varying insertions. Let \(D_k=[\widehat{F_{v_k}-F_v}]\). At strictly positive external times \(a_k,a'_k\) with \(2(a_k+a'_k+2w_k)=1\), the expression
\[
\|T_{a_k}D_k T_{a'_k}\|_2^2
\]
is a positive normalization times a two-slab thermal correlation of the two differences. The uniform bounded-observable comparison (V2) applies to these differences. Tightness of each finite mode vector on the coarse slices from (V4), together with \(|e^{iv_k\cdot Q}-e^{iv\cdot Q}|\le2\), makes the absolute expectation of each difference tend to zero. This proves the needed norm convergence with the damping. Testing on finite energy spectral clusters removes the external damping factors there, whose inverses are uniformly bounded on a fixed cluster. Hence the weak limit of \(D_k\) is zero on the limit core.

Now take limits of the spatial translations on each finite positive eigenvalue cluster of \(T_1\). Their limiting matrices are unitary, commute with the limiting transfer, fix the vacuum, and have the identified conjugation action on finite modes and their real-time translates. The free Weyl operators are irreducible after the residual space is removed. Two unitaries implementing the same action thus differ by a scalar, fixed to one by the vacuum. This proves that the limiting translation equals the free translation under \(W\), and also establishes the translation group law independently of rounding of lattice translations. Apply the same fixed-cluster argument to the center actions. For the total momentum use the product of the same single-copy translation before taking the limit. Its factor limits are unitary by the same compact finite-cluster argument, so products of single-copy simultaneous energy, charge and momentum eigenvectors do span the finite total-energy eigenspaces. A product decomposition of \(W\) is unnecessary.

## Projection to one copy

The massive one-particle vector for \(\varphi_c(h)\) has total energy \((\pi^2+k^2)^{1/2}\), odd charge in copy \(c\), and neutral charge in all other copies. Embedding a single copy with all other copies in their vacua transfers the free bounds on single-copy sector energies. Thus an excitation in a different copy \(c'\) would cost \(E_{c'}\ge(4\pi^2+k_{c'}^2)^{1/2}\), and the odd excitation in \(c\) costs at least \((\pi^2+k_c^2)^{1/2}\). The triangle inequality for the energy-momentum vectors gives total energy at least \((9\pi^2+k^2)^{1/2}\), which is strictly larger. Thus the first derivative of \(U_\lambda\Omega\) lies in the range of \(P'\); the elementary bound on the exponential remainder gives Lemma 5's \(O(\lambda^2)\) estimate.

The vacuum slab law is normalized because \(\langle\Omega_k,T_{2w_k}\Omega_k\rangle=1\). In the short-slab step,
\[
\|j_+J_k\chi-j_-J_k\chi\|^2
=2\|\chi\|^2-2\langle J_k\chi,T_{2w_k}J_k\chi\rangle\longrightarrow0.
\]
The last equality follows by comparison with every fixed \(T_s\), \(s>0\), and then \(s\downarrow0\) on the limiting Hilbert space. Consequently a weakly convergent, norm-bounded slab insertion with unitary limit has the strong-action property (12). Conditional averaging of the insertion over the other copies yields strong action by \(Y_\lambda\) on vectors with those copies in their vacua. Independence of the \(K\) vacuum slab laws extends that action by tensoring on a dense set. Both finite-lattice actions are multiplication, so their strong-action limits commute. For \(h=\lambda/n\), the telescoping estimate
\[
\|U_h^n\Omega-Y_h^n\Omega\|
\le \sum_{j=0}^{n-1}\|U_h^{n-1-j}Y_h^j(U_h-Y_h)\Omega\|
\le nC h^2
\]
places \(U_\lambda\Omega\) in the closed range of \(P'\). This proves the vacuum mean-square decoupling.

For Lemma 7 use the center averaging described above. The vectors \(X_\infty(F)\Omega\) are dense because finite-dimensional Fourier characters times the everywhere positive Schrödinger vacuum are total, and the finite-mode factors exhaust the Fock space. From \(\int e_k\,d\mu_k\to0\) and \(0\le e_k\le1\), the norm of \(e_k\widehat F\) in the vacuum slab law tends to zero. Apply (12) on that dense set, extend by the norm bound on multiplication, and obtain the asserted weak limit of \([g_k]\) for \(g_k=1-e_k\). In the positive two-slab thermal trace, any finite subset of the limit energy eigenspaces contributes in the limit its one-unit transfer trace. The small positive transfer time adjacent to \([g_k]\) makes its convergence strong on each fixed compressed vector. The normalized lower bound tends to 1 as the finite subset increases, using \(\lim t_1^{(k)}=\tau_1\). Pointwise \(g_k\theta g'_k\le g_k\) then gives the small-box \(L^1\) limit. The projection defining \(f_c\) is the best approximation by a function of that copy under the box law, which completes Proposition 8.

## Transfer to the long box and the plane

The trace norm estimate in Lemma 9 is valid on lattice periods with odd site count as well. To make the split precise, let \(L=\ell_N\) count sites in one time cell of the first cut, \(U\) be the unnormalized one-step positive transfer of all relevant copies and \(D_e\) the insertion operator with \(\ell_e\) transfer steps. The rectangle has width less than \(L/2\), so \(\ell_e\le m=\lfloor L/2\rfloor\). Put \(\epsilon=L/2-m\). With \(A=U^{m-\ell_e}D_e U^\epsilon\), \(B=U^{L/2}\), the cyclic permutation commutes with \(U\), and
\[
\|B\|_2^2=\operatorname{Tr}U^L,\qquad
\|A\|_2^2=\operatorname{Tr}(D_e^*U^{2(m-\ell_e)}D_e U^{2\epsilon}).
\]
All whole gaps in the latter trace are integral, including \(2\epsilon\in\{0,1\}\). It therefore has the positive path law for a pair of reflected insertions, whose product lies between 0 and \(e\). This also proves the half-step recipe without requiring positivity of a fractional-step kernel in the path representation.

Write \(Z_1=Z_a(n_1,n_2)\), \(Z_2=Z_a(1,n_2)^{n_1}\), and \(Z_3=Z_a(1,1)^K\). The first trace comparison gives \(Z_1\mathbb E_{\rm long}e\le Z_2(\mathbb E'e)^{1/2}\), and the second gives \(Z_2\mathbb E'e\le Z_3(\mathbb E_{\rm box}e)^{1/2}\). Taking \(e=1\) in the latter gives \(Z_2\le Z_3\). Substitution gives \(Z_1\mathbb E_{\rm long}e\le(Z_2 Z_3)^{1/2}(\mathbb E_{\rm box}e)^{1/4}\le Z_3(\mathbb E_{\rm box}e)^{1/4}\). The same proof with one cycle for each long box matches the denominator \(Z_a(n,n)^{K/n^2}\). Choose \(b\) so that the support neighborhoods fit the claimed cell and rectangle margins before applying the transport or plane-state bound.

The periodized free variance estimate has an analytic bound. For a smear separation \(u\) with \(|u|\le1/4\), a wrapped image indexed by \(z\in\mathbb Z^2\setminus\{0\}\) obeys
\[
|(0,u)+nz|-|u|\ge n\|z\|_\infty-\tfrac12 .
\]
The integral representation \(K_0(x)=\int_0^\infty e^{-x\cosh t}dt\) implies \(K_0(x+a)\le e^{-a}K_0(x)\) for \(a\ge0\). The smear here is nonnegative, so integrating the image bound and summing the \(8j\) images of \(\|z\|_\infty=j\) gives
\[
0\le v_n-1
\le\frac{8e^{\pi/2}e^{-\pi n}}{(1-e^{-\pi n})^2}<10^{-6}
\quad(n\ge8).
\]
Every image in the cross covariance is positive, so \(r_n\ge r_{\rm plane}\) and \(e^{-v_n}\sinh r_n\ge e^{-10^{-6}}\kappa(J)\). The exact existence of \(J\) follows from \(-\log\kappa(J)/J\to\pi\). The particular tabulated smallest \(J\)'s remain numerical checks.

The boxed combination of constants is consequently \(\alpha(t_1)\ge(\frac34-\frac1{12}-\frac13)\kappa(J)=\frac13\kappa(J)\). Log-convexity and monotonicity of the positive transfer moments propagate it to all lattice times with the exponent stated, since \(t_1=J+3w\ge J\) and \(\alpha(0)\le1\). The limiting positive-time moments of the odd mode remain nonzero. The associated spectral measure has infimum of support at most \(\pi+\eta\), and the decay estimate gives the lower gap of the reconstructed observable space. An infimum of the excited spectrum is the conclusion supplied by this proof. The argument does not prove an isolated eigenvalue in the limit or a particle pole.

## Input corrections and scope

The V4 chart radius has the same source mismatch as R110yl. In terms of \(m(b)=e^{(\log\log b)^2}\), the chart radius provided by PairNumbers is \(O(P^k m(b)/\sqrt b)\). The squared error is therefore \(O(P^{2k}m(b)^2/b)\). The amplified Taylor error still tends to zero because \(P\) is polylogarithmic. For the Gaussian probability of the chart, use the actual chart \(4(r_{\rm a}+r_{\rm b})\) and its lower bound, together with the positive quadratic form estimate, rather than using only an upper bound on the radius. This is a normalization/rate correction to the paper input, and does not supply a separate derivation of (V4)–(V5).

The all-correlation-functions remark after §7 is beyond the result needed here. Simultaneous convergence for arbitrary prescribed distinct times requires compatible choices of supports, alignments, and copy numbers. Even with such a finite-family assertion, a theorem about one limiting law for a full determining family requires a suitable diagonal construction with its quantifiers stated. The weak-coupling spectral result on the length-1 circle does not by itself identify the state of all observables on the long plane. The note proves a nontrivial reconstruction for the observable family it actually builds, conditional on the named small-torus inputs.
