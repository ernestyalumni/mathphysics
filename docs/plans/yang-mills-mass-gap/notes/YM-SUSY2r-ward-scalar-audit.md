# YM-SUSY2r — Translation bootstrap and a sharp massless control

## Result

**REVIEW accept, conditional** for YM-SUSY2 at `b46fa6f0b` with the smooth-domain interpretation below. The projected Ward test, the high-energy tail and the iteration for every fixed \(\alpha>1\) work. Explicitly require that the Ward identities hold on finite-energy test vectors for compact smear products and that their adjoints act there. A merely dense common domain does not by itself justify inserting an energy projection.

The soft estimate supplies \(B(E)=O(E^5)\) directly. The strict entry condition can therefore be weakened to \(\liminf_{E\downarrow0} B(E)/E^5=0\). Conversely a gapless theory with the remaining hypotheses must keep \(B(E)\) at least a constant times \(E^5\) at every sufficiently small energy. The canonical free massless scalar realizes this latter behavior even with the **full operator** soft estimate of sharp exponent four. No pure Yang–Mills premise has been established here.

## Labels

**Source-claims.** The field conventions, hook, Ward charge and original iteration in Kai Xu, [The Chiral Ring and the Mass Gap in Four-Dimensional Super Yang-Mills Theory](https://arxiv.org/abs/2612.20720v2). **Reproduced** by paper derivation for the conditional implication in the reviewed note. **Conjectured** pending further review for the weaker entry criterion and the sharp all-state scalar example below.

## Evidence

The checked source is `SYM_mass_gap_reviewed.tex` from the v2 source archive, SHA-256 `8fc6803b050660df6e5c27e270f16cbc398f0145cf8c6dd6f942a8a4dfdb3b66`. In the following inspection commands, X names that file, and the working directory is the repository root.

```sh
git show b46fa6f0b:docs/plans/yang-mills-mass-gap/notes/YM-SUSY2-stress-ward-bootstrap.md | nl -ba
sha256sum "$X"
sed -n '1048,1192p;1706,1741p;1895,1944p;2127,2233p' "$X"
```

Xu gives the supersymmetric shell estimate at 1062–1069, the two-component tensor at 1071–1090 and via the multiplet at 1895–1919, the two separate hypotheses and consequences at 1109–1191, the operator conventions at 1706–1740, and the test and tail at 2127–2233. Deleting the current in the **test calculation** is valid. The source derives its field estimates for the combination containing the current. Deleting it in that derivation would need a new argument.

### 1. Tensor and support

With metric \(+---\), let
\[
 U_{\alpha\beta\gamma}=
 \tfrac12(\partial_\alpha T_{\beta\gamma}-\partial_\beta T_{\alpha\gamma}),
 \quad u_\beta=g^{\alpha\gamma}U_{\alpha\beta\gamma}.
\]
Symmetry already eliminates the three-form. With normalized antisymmetrization,
\[
 D_{\alpha\beta\gamma}=U_{\alpha\beta\gamma}
   -(g_{\alpha\gamma}u_\beta-g_{\beta\gamma}u_\alpha)/3 .
\]
Conservation gives \(u_\beta=-\partial_\beta {\rm tr}(T)/2\). There is no assumption of scale invariance. For the tensor \(C\) of SUSY2 lines 11–19, contraction on the first and third slots gives \((3-4+1)w_\beta/2\), and the cyclic sum vanishes by \(dB=0\). Thus \(C\cdot D=C^{\alpha\beta\gamma}\partial_\alpha T_{\beta\gamma}\), with no extra factor of two. Since \(\partial\cdot w=0\), differentiation leaves \((3-1)\partial_\gamma w_\beta/2\).

In the future region the derivative of \(x^2/6\) gives \(B=(x\wedge a)/3\), \(w=a\), \(C=0\). In the past these three tensors vanish. Xu uses a spatial cutoff. SUSY2's four-coordinate Euclidean cutoff also works because its derivative in the strip \(|t|\le R\) requires spatial radius at least \(\sqrt3 R\). For a test supported within \(|t|,|\mathbf x|\le M\), the sufficient separation is \((\sqrt3-1)R>2M\). This covers both the term differentiating the cutoff and the conservation step with \(w-a\theta\). The residual test contains \(\theta'(t/R)/R\) and integrates to one in time inside the causal reach of the fixed test. The same separation works uniformly for mollifiers in a common compact support. Fix the overall translation sign by \(i[L_R,A]=\partial A\).

### 2. Domains, tail and end of the argument

One sufficient convention is Xu's smooth domain \(\mathcal D_\infty=\bigcap_l{\rm Dom}(1+H)^l\). Compact smears and adjoints preserve it, their products on the vacuum are dense, and Ward holds as forms on it. Energy-cut point fields are compatible forms under nested spectral cuts, with translation covariance. This suffices for the following arguments. No norm bound for the full unsmeared product is used.

On a fixed finite band a compact approximate identity of unit \(L^1\) brings the compressed field and its derivative to the point in norm. Indeed the translation generators restricted to that band are bounded by the forward cone. Hence conjugation is norm continuous there. For the commutator, before taking that limit, insert intermediate spectral cuts and bound both orders separately. At energy \(\le E_n\) the cost is \(C R_n^4 B(E_n)^2\). On a band separated by \(h\), insert a smooth transfer multiplier zero for \(|k^0|\le h/2\) and one for \(|k^0|\ge h\) in the **smeared charge**. In scaled variables all derivatives required for an inverse Fourier \(L^1\) bound are Schwartz tails outside \(|R_n k^0|\ge R_nh/2\), with the cutoff derivative costs bounded when \(R_nh\ge1\). This gives \(C_N R_n^4(R_n h)^{-N}\). The other field contributes its compressed norm with no mollifier loss.

For the interval above \(E_n\) through \(2e\) take \(h=h_n\). For \((2^\ell e,2^{\ell+1}e]\), \(\ell\ge1\), take \(h=2^{\ell-1}e\). With \(B(Ke)\le C e^5K^m\), \(m\ge5\), the second tail after division by \(e^6\) is bounded by
\[
 C_N L^{4-N}2^{(8-2N)n}\sum_{\ell\ge1}2^{(2m-N)\ell}.
\]
The first interval gives \(C_N L^{4-N}2^{(8-N)n}\). Taking \(N>2m\) justifies summation uniformly in the mollifier. The polynomial envelope follows by using the small-energy bound until \(Ke\) reaches a fixed positive scale and then absorbing the global growth into \(K^m e^5\). Thus one may pass to the point **after** the intermediate cuts.

After the iteration gives \(P_{e/2}DP_{e/2}=0\), the same separated-tail argument with fixed \(d<e/2\) gives decay of \(L_RP_d\) and \(L_R^\dagger P_d\). For \(\psi\in P_d\mathcal H\subset\mathcal D_\infty\) the final Ward pairing is bounded by
\[
 \|L_R^\dagger\psi\|\|A\Omega\|+
 \|A^\dagger\psi\|\|L_R\Omega\|.
\]
This is the missing domain detail in the shorthand at line 58. The second factor involving \(A^\dagger\) is fixed for each \(\psi\). Weak pairing suffices. Cyclicity and boundedness of \(HP_d\) finish the proof. In particular, no general inference that an unbounded operator preserves norm convergence is required. The spectrum condition identifies zero energy with zero four-momentum, uniqueness identifies the vacuum, and boost invariance is separately needed for the invariant-mass claim.

### 3. General exponent and initial condition

Take a fixed smooth compact transfer cutoff that equals one near the origin. At energy \(E\), the Euclidean transfer norm is at most \(\sqrt5 E\). Pick fixed \(K\) large enough that the cutoff at \(K E\) equals one there. Compress the soft estimate for \((E',\tau)=(KE,KE)\) back to \(P_E\):
\[
 B(E)\le C K^5 E^5.
\]
For \(s=\tau/E\), division by a transfer component on a finite smooth angular partition of each dyadic shell has summable cost \(C/\tau\). Minimization in \(s\) gives \(b\le C g^p\), \(p=\alpha/(1+\alpha)\), also for \(g=0\) and \(g\ge1\) by the indicated limits and boundedness.

In SUSY2 line 56, the nonlinear term divided by the next target has exponents \(4p-(2p-1)\kappa\) and \(8p-(2p-1)\lambda\) in \(L\) and \(2^n\). Both can be made nonpositive exactly when \(p>1/2\). With those parameters fixed choose \(N>2m\) sufficiently large for both tail exponents to be strictly negative, then the target prefactor small, then \(L\) large, then one sufficiently small \(e\) with \(B(e)/e^5\) below the resulting fixed positive threshold. A vanishing **liminf** suffices. If the theory is gapless no such \(e\) is possible, proving the claimed uniform lower order. At \(\alpha=3/2\), \(\kappa=12,\lambda=25\) yield nonlinear exponents \(0,-1/5\).

### 4. Free scalar with a fourth-power soft bound

Use the vacuum-normal-ordered canonical stress tensor of the ordinary massless real scalar on four-dimensional Minkowski space. Its two-creation amplitude, apart from normalization and sign, is
\[
 t_{\mu\nu}=p_\mu q_\nu+q_\mu p_\nu-g_{\mu\nu}p\cdot q .
\]
For opposite spatial momenta of size \(\omega\) along axis 1, \(t_{00}=t_{11}=0\) and \(t_{22}=t_{33}=2\omega^2\). Thus \(D_{022}-D_{011}\) has amplitude \(2i\omega^3\) up to the same conventions. Trace terms cancel. An open neighborhood contributes nontrivially and the two invariant shell measures contribute four powers of energy in the squared norm. This verifies the exact scaling \(cE^{10}\) of that squared vacuum compression in SUSY2.

There is a stronger obstruction. For this field and fixed smooth cutoff as above,
\[
  \max_I\|P_E(D_I)_{\le\tau}P_E\|\asymp E\tau^4,
  \qquad 0<\tau\le E .
\]
Here the constants may depend on the cutoff. In particular the soft estimate with \(\alpha=4\), and hence also with \(\alpha=3/2\), is compatible with gapless excitations.

**Upper bound.** Use Fock one-particle measure \(d^3p\) and \(\omega_p=|\mathbf p|\), absorbing \(1/\sqrt{2\omega_p}\) into the field. On the cutoff support each kernel of the quadratic field \(D\) is bounded by \(C\tau\sqrt{\omega_p\omega_q}\). Each differentiated scalar contributes a momentum divided by \(\sqrt{2\omega}\), and the outer derivative contributes the transfer. Start on finite-particle vectors in the band, then use density.

For \(a^\dagger(p)a(q)\) the kernel also has \(|\mathbf p-\mathbf q|\le C\tau\). Its scalar majorant after removing the two square roots has Schur bound \(C\tau^4\). Use it between the functions \(\sqrt{\omega_p}\|a(p)\psi\|\) and \(\sqrt{\omega_q}\|a(q)\phi\|\), whose \(L^2\) norms are at most \(\sqrt E\) for unit band vectors. For \(a(p)a(q)\), instead use \(\omega_p+\omega_q\le C\tau\), a domain of six-dimensional volume \(O(\tau^6)\), and
\[
 \int d^3p\,d^3q\,\omega_p\omega_q\|a(p)a(q)\phi\|^2
 =\langle\phi,(H^2-d\Gamma(\omega^2))\phi\rangle\le E^2.
\]
Cauchy–Schwarz gives \(C\tau\cdot\tau^3 E\). The two-creation form obeys the same bound by adjunction with the reflected conjugate cutoff. No particle-number cap was used. Dropping transfer localization and using the energy bands instead yields \(B(E)\lesssim E^5\).

**Lower bound.** Use one-particle packets on two disjoint balls centered at \(\mathbf p=(E/2,0,0)\) and \(\mathbf q=(E/2,\delta\tau,0)\), each of radius \(\epsilon\delta\tau\). Take fixed \(\delta,\epsilon>0\) sufficiently small to stay within energy \(E\) and the region where the cutoff is one. In the \(a^\dagger a\) matrix element put \(k=p-q\), with the same \(t\) up to a common nonzero factor. The trace cancels in \(D_{200}+D_{211}\), leaving the numerator proportional to
\[
 i[k_2(t_{00}+t_{11})-k_0t_{20}-k_1t_{21}].
\]
The sum \(t_{00}+t_{11}=2(p_0q_0+p_1q_1)\) is bounded below by \(cE^2\), and \(k_2\) has fixed sign and magnitude comparable to \(\delta\tau\). The error terms have size \(O((\delta\tau)^2 E)\) since each mixed tensor contains a small transverse momentum. After dividing by \(\sqrt{\omega_p\omega_q}\) the kernel has constant phase and magnitude at least \(c' E\tau\). Pair normalized indicator packets to gain a further factor proportional to \(\tau^3\). At least one component has the stated lower order. The full theory contains one-particle states at arbitrarily small energy and fails the strict entry condition.

## Not done / not checked

No verification of the supersymmetric derivation of the shell bounds, existence of a pure-theory stress tensor in the desired representation, either smallness hypothesis for Yang–Mills, or a physical mass gap. This is a same-family independent paper review of a conditional adaptation. The scalar example is a counterexample to relying on the soft estimate and ordinary stress-tensor axioms alone. It satisfies neither strict entry condition. No numerical work or external transmission.

## Resume here

State the domain convention explicitly in SUSY2 and keep the strict initial estimate separate from the soft-transfer estimate when testing a proposed pure-theory input.
