# YM-R105. The physical gap as a variational limit of bounded local observations

## The actual physical Hilbert space

In the November source at `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`, an abstract `Attachment` is isometric. The **actual phase construction provides an onto attachment** for every character. See `lean/YM/EveryPhase/Projection.lean:20` (`reaches`), `Pack.lean:108–132,157` for the Almanac and both original spaces at the distinguished character, and `Extension.lean:44–72` for the completed construction. Here and below file names after the first path lie in that same directory. `Vacuum.lean:115–159` proves the rank-one zero-energy projection on that phase's own vacuum and Euclidean fixed-space uniqueness. The native attachment intertwines all measurable momentum projections. Thus a positive low-energy weight for an OS vector in this actual chamber has a physical Minkowski preimage of the same norm and weight. This also applies when a spectral set has continuous spectrum alone. Across different choices of the returned continuum hierarchy no uniqueness is asserted.

Write $X=e^{-tH}$ at a fixed $t>0$, $P_0$ for the full fixed projection and $v_w$ for an OS plant. Let $\Omega$ be the selected phase vacuum and $C_{uv}(d)=\langle v_u,e^{-dH}v_v\rangle$. For a finite complex linear combination $z$ use the sesquilinear extension of these readings. Let $E_*$ be the infimum of positive spectral energies, including a possible accumulation at zero. The nontrivial selected theory has positive-energy states.

Choose a nested finite dictionary of words whose complex span is dense. The source's full positive-time dictionary has this property by construction. The paper argument in YM-R101b restricts the dictionary to all basis-tag words at rational sites in any one open ball of strictly future points. Its density is a separate input when using that restriction. Every observation below then lies in a fixed bounded spacetime region, regardless of the dictionary size. The number of fields and the needed spatial and field-label resolution may increase without bound.

## Two or three fixed delay values

For the actual phase let $c_{uv}=\overline{\langle\Omega,v_u\rangle}\langle\Omega,v_v\rangle$. For any fixed delay $d\ge0$ form finite Hermitian matrices
$$
G_{uv}=C_{uv}(d)-c_{uv},\qquad K_{uv}=C_{uv}(d+t)-c_{uv}.
\tag{1}
$$
One-point readings determine $c$. The two matrices are the Gram and one-step forms of $e^{-dH/2}(I-P_0)v_u$. On an abstract chamber, even with an arbitrary fixed space, a version using three delays needs no centering data:
$$
G'_{uv}=C_{uv}(d)-C_{uv}(d+t),\qquad
K'_{uv}=C_{uv}(d+t)-C_{uv}(d+2t).
\tag{2}
$$
These are the forms for $e^{-dH/2}(I-X)^{1/2}v_u$. Both bounded filters have kernel exactly $P_0$'s range and dense range on its orthogonal complement. For either choice $0\le K\le G$; hence a singular $G$ is handled by passing to its quotient by its kernel. For the $n$th dictionary define
$$
q_n=\sup_{a^*Ga>0}\frac{a^*Ka}{a^*Ga},
\qquad q_n=0\ \text{if all denominators vanish}.
$$
Then $q_n\uparrow\|X|_{\Omega^\perp}\|=e^{-tE_*}$ in the actual phase. The supremum over the union of filtered spans equals the operator norm by density and positivity. Rational complex coefficients give the same supremum by continuity at strictly positive denominators. In particular $-\log(q_n)/t$ gives a decreasing sequence of upper bounds on the physical excitation energy. Proving $K\le qG$ for **every** prefix would prove the lower bound $-\log q/t$; finding it true on one finite prefix gives only its finite restriction. No rate of convergence in $n$ follows from density. For (2) with a generic degenerate fixed space replace $\Omega^\perp$ by $\ker(H)^\perp$.

The proof in `ledger/evidence/YM-R105/LocalGramBand.lean` checks (2)'s implication for the native chamber and its attached Minkowski PVM. It checks (1)'s sufficient quadratic test at $d=0$ with the full fixed projection, its identification in the true phase, and the equivalence of spectral exclusion for **any** measurable region under the actual onto attachment. Internally the band lemmas exclude $0<E\le b$ for $q<\exp(-tb)$; all $b<m$ give $0<E<m$ when $q=e^{-tm}$. The two- and three-time readings use full complex linear combinations. The paper convergence, bounded-ball density, physical input inequalities and numerical estimates of actual Wilson matrix entries are separate from these formal deductions.

## An individual rigorously resolved sign has a physical meaning

Choose $0<q=e^{-tm}<1$ and write $V=a^*(K-qG)a$ for either test and $v=\sum a_wv_w$. If $V>0$, the actual physical preimage of $v$ has positive weight below $m$. More precisely
$$
\|P_{(0,m)}v\|^2\ge
\begin{cases} V/(1-q), &(1),\\
4V/(1-q)^2, &(2).\end{cases}
\tag{3}
$$
On positive energies the scalar test integrands are $e^{-dE}(x-q)$ and $e^{-dE}(1-x)(x-q)$ with $x=e^{-tE}$. The fixed vector contributes zero. Both integrands are nonpositive for $E\ge m$. Their maxima on the low band are at most $1-q$ and $(1-q)^2/4$. This proves (3); for a normalized spectral probability divide by $\|v\|^2$. If each matrix entry has deterministic absolute error $\epsilon_{ij}^{K,G}$, a lower enclosure on $V$ subtracts $\sum_{ij}|a_i a_j|(\epsilon^K_{ij}+q\epsilon^G_{ij})$ from the real computed value. One may validate a proposed rational witness independently of how it was found. Applying this to the physical theory needs certified continuum, volume, phase and measurement errors for its selected readings.

A finite thermal trace can have the opposite sign. The reverse part of the second stencil has factor $x^k(1-x)(1-qx)\ge0$. Take two transfer eigenvalues $1,x$, a unit off-diagonal observable and a periodic trace $C(s)=(x^s+x^{M-s})/(1+x^M)$. At $M=2(n+1)$ the expression $qC(n)-(q+1)C(n+1)+C(n+2)$ is positive for every $0<x<1$, while its vacuum value is negative when $q<x<1$. The finite control gives both rational values. One reversed inequality in the selected vacuum refutes a proposed gap size; finite thermal signs need their own vacuum comparison.

## Exact finite readings shared by gapped and gapless four-dimensional fields

Fix any finite list of distinct Euclidean points in four dimensions and any finite set of separated elementary-scalar two-point derivative readings needed at these sites. There exist two local, reflection-positive, relativistic free multiplets for which a **cyclic observed scalar field** has exactly the same listed readings, but the first theory has a gap of at least one in chosen units and the second has a visible massless scalar. For statements with Wick products, include every pairwise contraction used, with its indicated derivatives; use normal-ordered products in their respective vacua. Wick's rule gives equality of every resulting specified local reading. One may include the field's leading two-point normalization. The following construction also preserves the number of species and the leading improved total-stress and stress-trace two-point coefficients within this class of theories.

For $m>0$ the free four-dimensional Euclidean kernel off coincidence is $D_m(r)=mK_1(mr)/(4\pi^2r)$. Its massless value is $1/(4\pi^2 r^2)$. The heat integral is
$$
 D_m(r)=\frac{1}{16\pi^2}\int_0^\infty u^{-2}\exp[-m^2u-r^2/(4u)]\,du.
$$
Include a row identically one and collect the finitely many contraction readings into a real vector $f(m)$, splitting complex readings if needed. It is real analytic for $m>0$, and continuous down to zero by dominated convergence for the finite separated derivatives. The span of $f(M)$ for $M$ in any open interval of $(1,\infty)$ contains all $f(m),m\ge0$: a linear functional vanishing on this open interval vanishes throughout by the identity theorem, then also at zero by continuity. Choose distinct $M_i>1$ whose vectors form a basis of that finite-dimensional span. Choose two further distinct massive values $a,b>1$ such that $c=(a^4+b^4)^{1/4}$ is distinct from all retained masses. Then
$$
 f(a)+f(b)-f(0)-f(c)=\sum_i h_i f(M_i)
$$
exactly, with $\sum h_i=0$ from the constant row. Start with positive weights on the $M_i$ and a small common weight $\eta>0$ on $a,b$, total one. Replace the last two nodes by $0,c$ with the same $\eta$, adding $\eta h_i$ to each retained weight. For sufficiently small $\eta$ every weight remains positive. The two observed fields $\Phi=\sum_j\sqrt{w_j}\phi_{m_j}$ therefore have exactly the same data and leading scalar short-distance coefficient. Every species is observable: distinct squared masses allow a polynomial in the d'Alembertian to extract each component of $\Phi$ on shell; it preserves compact support of test functions. Their full vacuum spaces are consequently cyclic for the observed field. Both have the usual conserved, translation-implementing local stress given by the sum of the individually improved free tensors. They have the same number of real species and $\sum m_j^4$ agrees. The leading stress two-point coefficient counts species; for the improved trace the centered two-point is $2\sum_jm_j^4 D_{m_j}(r)^2$, yielding the common $r^{-4}$ coefficient $\sum m_j^4/(8\pi^4)$. The gapless multiplet has a translation-invariant unique vacuum and its trace has no massless pole. Replacing zero by a positive arbitrarily small mass and modifying $c^4$ by its fourth power works as well.

The finite checker constructs such a pair at distances one and two, uses basis masses $1,2,4$, and replaces $3,5$ with $0,706^{1/4}$. It bounds the exact Cramer weights using decreasing Riemann sums for $4\pi^2r^2 D_m(r)=\int_0^\infty e^{-\sqrt{(mr)^2+v^2}}dv$ and an explicit positive tail allowance. All five species are visible in each multiplet. This example changes the native action and operator content. It explains why finite exact local readings, Gaussian positivity, translation generation, and these matched leading coefficients alone cannot certify the infrared behavior of the selected Wilson theory. It does not supply a gapless Yang–Mills solution.

## Reproduction

Run `python3 finite_data.py` and `bash check.sh PACKAGES NOVEMBER_REPLAY` from the YM-R105 evidence directory. The Lean check uses the same compiled source and isolated image as YM-R91b and rebuilds the preceding native four-time files. The spectral lower bound in the actual Yang–Mills theory still requires the uniform matrix inequality on its whole local word family, or an independent infrared estimate.
