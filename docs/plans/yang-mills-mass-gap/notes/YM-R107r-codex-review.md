# YM-R107r. Independent review of the twisted-tube seed

**Verdict — accept with corrections.** The weak-coupling conclusions of Theorems 7–10 survive rederivation on the stated dyadic boxes. Section 10's proposed all-coupling seed on one fixed box fails for small positive coupling when the small torus has more than one site. The finite-volume Wilson result is an upper bound with the electric-flux tension in its exponent. Equality of the two tensions would require another inequality.

**Labels.** The new mathematical arguments are **conjectured** under the program rule pending kernel checking or acceptance by a named human expert. This is an independent paper review by `codex-r107r` of the note at `15f1904`. The five numerical threshold decisions are **verified** by the original interval comparisons and the independent Rust determinant calculation, subject to the interval arithmetic implementation. The integration report and indicated statistical comparisons are **reproduced**. The previous kernel status of the Lean declarations is **source-claims** here. Literature-wide priority is **inconclusive**.


## Findings

1. **Substantive.** Section 10, item 2 conflates strong-coupling control of the full partition function with purity inside the odd sector. At fixed positive integer time extent and spatial circumference, the odd cost tends to $\log(\ell_3\ell_4)$ as $\beta\downarrow0$. For $(\ell_3,\ell_4)=(2,2)$ this excludes the suggested seed for every fixed starting size sufficiently close to zero. At zero coupling $A_1=0$ for either thickness. Restrict the certification proposal to a specified compact interval with a strict margin, and give a separate argument for the odd sector wherever that margin fails.
2. **Minor.** Section 1 should specify a weak-coupling seed for the *flux-resolved twisted* partition functions. The periodic four-dimensional seed remains open. Describe Theorem 10 as a Wilson area-law upper bound. Its proof supplies no matching lower bound on the Wilson expectation.
3. **Minor.** The interval script compares directed interval endpoints internally, then rounds both endpoints to the nearest 15 significant digits for display. A displayed singleton is a rounded value. Expanding each of the five rounded centers by one unit in its last place gives a conservative decimal interval. Retain the Boolean threshold check and print outward-rounded endpoints if the report is to give literal decimal enclosures.
4. **Minor.** In §6 the representative with links on the last coordinate cuts realizes the plaquette stack at the *last* pair of coordinates. For the signs in §3 put the special links on edges leaving coordinate zero, as in the example code, or first translate the stack by a central change of variables. A gauge transformation alone preserves the signed central plaquette values.
5. **Minor.** Section 9 correctly identifies the obstruction to doubling a twisted side within this argument. The transfer construction in that slicing produces a trace with a center insertion. The signed trace itself only establishes loss of the construction. The determinant counterexample below excludes a positive trace representation in a concrete weak-coupling family. At $\beta=0$, for example, $Z_a=1$ has a rank-one representation.
6. **Minor.** Qualify “order $1/\ell$” as a lower bound of order $1/n$ on the specified circles. The Gaussian frequency identifies a physical scale. The estimates give neither a matching upper bound on the interacting sector gap nor a uniform onset in growing thickness.
7. **Minor.** Section 8's $\ell=4$ masses at $\beta=32,16,8$ come from `corr-hot.report.txt`, while the $\beta=64$ row comes from `corr-ordered.report.txt`. Mark the starts in the table, in view of the subsequent caution about frozen defects. Give the finite-lag Gaussian comparator 0.75852 at thickness four alongside the lowest frequency 0.74782. A common seed alone also does not guarantee the cross-platform identical lines claimed in the evidence README.
8. **Minor.** Round the reduced integration values once for the Section 8 table. Direct rounding changes the cost at coupling 10 and the displayed standard error at 12 by one unit in their last displayed place.

## The strong-coupling endpoint

Fix a slice with circumference $s=L_2$ and $d=\ell_3\ell_4$ transverse sites. The temporal kernel before spatial multiplication is a gauge projection of a tensor product of central convolutions. In the Peter–Weyl decomposition a link of spin $j$ first appears at order $2j$ in $\exp(\beta\chi_{1/2}/2)$. Indeed the degree-$m$ term is a positive multiple of the character of the $m$th tensor power of the fundamental, whose highest spin is $m/2$. The spin-zero convolution eigenvalue tends to one and the fundamental eigenvalue is $\beta/4+O(\beta^2)$.

Gauge invariance gives even incidence of half-integer representations at each vertex. Odd center parity imposes an odd number of half-integer links through every transverse cut perpendicular to direction 2 (neighboring cuts differ by a central gauge transformation). Thus $\sum_{\rm links}2j\ge s$. Equality requires exactly one fundamental link on each cut and trivial representations elsewhere. The even-incidence condition connects these links into a straight winding circle at one transverse site. Each circle has one invariant contraction, the character of its holonomy. The $d$ circles are orthogonal. This counts labeled links also for $s=1,2$.

For precision, the kinetic operator in the odd invariant subspace divided by $(\beta/4)^s$ converges in trace norm to the rank-$d$ orthogonal projection onto these circles. On a fixed finite slice the positive Taylor series of the convolution has trace-norm summable coefficients on bounded coupling intervals: the trace of each positive character kernel is its value at the identity, and the sum there is the exponential series. Projection preserves the bound. All degrees below $s$ vanish and the degree-$s$ coefficient is the projection times $4^{-s}$. The spatial multipliers on both sides equal $I+O(\beta)$ in operator norm, including the signed plaquettes. The trace of each fixed positive integer power of the rescaled operator therefore tends to $d$. In $2\log A_1(t,s)-\log A_1(2t,s)$ the common eigenvalue scale cancels, leaving $\log d$. In particular for $d=1$ the limiting cost is zero. This argument makes no uniform assertion about $s$ varying with $\beta$.

## Transfer identities on the cubical torus

Use one directed edge per positive coordinate direction at each vertex and one oriented square per unordered pair of directions at each vertex. Size one identifies the vertices of a loop and can repeat a link in a plaquette word. Size two retains the two edges around the circle as separate integration variables. This convention gives $4V$ links and $6V$ faces, with $V$ the number of vertices. The lengths, time powers and circumference below are positive integers, and $\beta\ge0$.

Take axis 1 as time, write $U$ for the spatial links, and let $M$ multiply by $\exp(\beta\sum_{\rm spatial}\varepsilon_p a_0(U_p)/2)$. The ungauged kinetic operator $K_0$ is the product of single-link convolutions by $k(g)=\exp(\beta\chi_{1/2}(g)/2)$. Every term of the exponential series is a positive multiple of a tensor-power character. Such a convolution is positive semidefinite by orthogonality of matrix coefficients, including the constant term at $\beta=0$. Its trace is $k(1)$. The Taylor series converges in trace norm by summing the traces of its positive terms. The finite product is positive and trace class.

On a slab the temporal links $v_x$ replace the next spatial edge $U'_{xy}$ by $v_x U'_{xy}v_y^{-1}$. Haar integration is therefore the projection $Q$ onto slice gauge invariants. Joint gauge transformations preserve $K_0$, by centrality of $k$, and $M$ commutes with $Q$. The transfer operator $T=M Q K_0 Q M$ is positive and trace class. Multiplying slab kernels around the time circle counts each spatial action once and integrates each temporal link once. This proves $\operatorname{Tr}T^t=Z_a$ even for a single slab glued to itself. The kernel is continuous, so the diagonal trace also follows from the positive-kernel trace formula. The untwisted gauge-average formula appears at `documents/mono-notes/topics/yang-mills-lattice.tex:1347`.

Flip the sign of each spatial edge crossing the chosen direction-2 cut. This preserves Haar measure and defines a self-adjoint involution $C$. Every spatial plaquette has even incidence with that cut, counting repeated edges with multiplicity. Simultaneously flipping both ends of a slab leaves its kernel invariant. Thus $[T,C]=0$. Flipping just the final boundary changes one sign on precisely the $(1,2)$ plaquettes based at the temporal seam and that cut. In cell notation, changing links by a central 1-cochain $\eta$ takes the plaquette signs to $\varepsilon\,\delta\eta$. To move a $(1,2)$ stack one time step, choose the direction-2 links crossing its spatial cut on the intervening time slice, at every small coordinate. Their coboundary consists of the old and new stacks. Moving the spatial cut uses direction-1 links instead. Repetition moves the stack arbitrarily, with no effect on the $(3,4)$ signs. At length one a translation in that coordinate is the identity. This gives $\operatorname{Tr}(CT^t)=Z_b$. With $P_e=(1+(-1)^e C)/2$ the positive block $P_e T P_e$ has trace of its $t$th power equal to $A_e$.

The coordinate swap $1\leftrightarrow2$ preserves the small plaquette stack, reverses the orientation of the large plaquettes, and leaves their half traces unchanged. It fixes each small coordinate individually. The same slab argument with direction 2 as time supplies Lemma 1′ for arbitrary $\ell_3,\ell_4$. If $A_1(n,2n)>0$, the block on circumference $2n$ is nonzero, so *all* its positive integer trace powers are positive. For each $t$, interchange the directions at $(t,2n)$ and repeat with circumference $t$. This gives positivity on the entire positive integer quadrant. For $\beta>0$ there is also a direct argument: the gauge-invariant character of one spatial winding line is odd and has positive kinetic eigenvalue, and $M$ is invertible.

## Lemma 3 and the two-direction recurrence

In `formal/YMFormal` the declarations below are in namespace `YMFormal`. The Lean premises are about a sequence indexed from zero. `Spectrum` in `Purity.lean:36` requires a summable nonnegative sequence, a positive top entry and every entry bounded by it. To apply it, list the eigenvalues with multiplicity starting at the largest, padding finite rank with zeros. This use of the spectral theorem and the identification with the signed lattice integrals are paper arguments.

| Lemma 3 assertion | Declaration and hypotheses |
|---|---|
| $p(t)\ge0$ | `Doubling.lean:39`, `doublingCost_eq`, and `Doubling.lean:49`, `doubling_cost_nonneg`, for $t\in\mathbb N$, $t\ge1$. The cost is $2\log Z(t)-\log Z(2t)$. |
| $p(2t)\le(29/50)p(t)^2$ | `ShortSide.lean:49`, `doubling_cost_sharp`, same premises plus $p(t)\le1/9$. The older `Doubling.lean:63` uses $1/4$ and $4$. |
| $(\lambda_2/\lambda_1)^t\le e^{p(t)}-1$ | `Purity.lean:101`, `purity_bounds`, bounds the *whole* excited sum by reciprocal purity minus one. `Purity.lean:137`, `exp_neg_gap_le`, gives the logarithmic version with extra hypothesis `0 < lam 1`. A zero second eigenvalue satisfies the ratio bound directly. |
| $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$ | `Rectangle.lean:47`, `cost_swap`, for an arbitrary real function of four dyadic exponent coordinates. `dbl` increments one exponent by one. Embed a rectangular doubling orbit by ignoring the other two coordinates. The statement even allows $i=j$. |

Thus the constants are exact with the integer-time convention. Lemma 3's prose should state $t\in\mathbb N_{\ge1}$ explicitly. Trace class alone need not make $Z(t)$ finite for $t<1$. The sharper *two*-direction assembly in Proposition 4 is outside these declarations. Kernel acceptance of the cited library is **source-claims** for this review.

For an independent scalar check put $r_j=(\lambda_j/\lambda_1)^t$ for $j\ge2$, $u=\sum r_j$, $v=\sum r_j^2$, $y=e^p-1$. Then $v\le\min(u,u^2)$ and $1+y=(1+u)^2/(1+v)$. These give $u\le y$ and $2u\le y(1+u^2)\le y(1+y^2)$. At $p\le1/9$, monotonicity of $(e^p-1)/p$ gives $y\le1.0578p$. At time $2t$, $p(2t)\le2\log(1+v)\le2u^2\le [1.0578^2(1+(1.0578/9)^2)^2/2]p^2<(29/50)p^2$ for $p>0$, with zero immediate. Each $r_j\le u$. The rectangle identity follows by expanding four values of $F$ and using $D_iD_j=D_jD_i$.

Set $b=p_1(n,2n)\le1/19$, $c=29/50$. The square cost $p_2(2n,2n)=p_1(2n,2n)\le cb^2$. The rectangle identity and $p_2(n,2n)\ge0$ give $p_1(n,4n)\le(2+cb)b\le2.0306 b\le0.1069<1/9$. Applying the sharp doubling estimate again gives $b_{\rm next}\le c(2+c/19)^2 b^2<2.392 b^2\le(12/5)b^2$ for positive $b$. If $q=(12/5)b$, induction yields $b_k\le(5/12)q^{2^k}$ and preserves the threshold. Since $19(e^{1/19}-1)<1.027$, $(\lambda_2/\lambda_1)^{2^kn}\le1.027(5/12)q^{2^k}\le q^{2^k}$. Taking a $2^k$th root gives the same ratio bound at time $n$ uniformly in the circumference $2^{k+1}n$. The largest eigenvalue is simple, and the logarithmic gap is at least $\log(95/12)/n>2.06/n$.

## Flux recursion and electric tension

Write $r=Z_b/Z_a$, $\rho=A_1/A_0$ and $h=\beta\ell_3\ell_4$. Dividing the two block cost identities gives $\log\rho(D_i x)=2\log\rho(x)+p_i^{(0)}-p_i^{(1)}$. For every configuration the $b$ integrand is at least $e^{-2h}$ times the $a$ integrand, since $\Sigma_{12}$ has just $\ell_3\ell_4$ cells. Consequently $r\ge e^{-2h}$. Where $A_1>0$, $0<r<1$ and $-\log\rho=2\operatorname{atanh}r\ge2r$.

Take $q=(12/5)\max_e b_0^{(e)}$. Put $d_k=2^k$, $B_k=(d_kn,2d_kn)$ and $b_*=\max_e b_k^{(e)}$. The two doublings give a residual $E_k=\log\rho(B_{k+1})-4\log\rho(B_k)$, the difference between $2b_k^{(e)}+s_k^{(e)}$ for $e=0,1$, where $0\le s_k^{(e)}\le c(b_k^{(e)})^2$. Both quantities being subtracted lie in $[0,2b_*+cb_*^2]$. Thus $|E_k|\le2.04(5/12)q^{d_k}=0.85q^{d_k}$. With $a_k=-\log\rho(B_k)/|B_k|$, the successive differences have absolute values bounded by $0.85q^{d_k}/(8\,4^kn^2)$. This is summable, with tail at most $0.107(4/3)q^{d_k}/(4^kn^2)<0.15q^{d_k}/(4^kn^2)$ for $q>0$.

The resulting $\sigma$ is at least $(e^{-2h}-0.15q^{d_k})/(4^kn^2)$ for *each* $k$. This answers the floor question: after multiplication by area the tail error tends to zero whereas the lower bound on the unnormalized free energy stays positive at fixed $\beta$. Equivalently, if the limit vanished, the tail estimate would give an unnormalized free energy at most $0.30q^{d_k}$, contradicting the floor as $k\to\infty$. Here the coupling is fixed before the area limit. For the explicit bound choose the first $k$ with $q^{2^k}\le3e^{-2h}$. It exists, the numerator is at least $0.55 e^{-2h}$, and if $k>0$ then $2^{k-1}<(2h-\log3)/\log(1/q)\le h$. For $q=0$ take $k=0$. Thus $4^k\le4\max(1,h^2)$ and $\sigma\ge e^{-2h}/[8n^2\max(1,h^2)]$ with room to spare.

At $t=2^kn$, $L=2t$, let $\lambda_e$ be the block top and $\epsilon(L)=\log(\lambda_0/\lambda_1)$ with the subscript here denoting **flux**. By the excited-sum bound, $A_e(t,L)=\lambda_e^t(1+u_e)$ with $0\le\log(1+u_e)\le b_k^{(e)}$. Hence $|\epsilon(L)/L-a_k|\le(5/24)q^{d_k}/(4^kn^2)$. Adding $0.15$ gives less than $0.4$ as required. On any circumference, $A_1(t,L)\le A_0(t,L)$ for every $t$ gives $\lambda_1\le\lambda_0$ on taking $t$th roots. This sign is used again in Theorem 10.

## Flat orbits and the Gaussian integral

Write $V,E,P$ for cell counts and $f=\sum_p(1-\varepsilon_p a_0(U_p))$. Equality $f=0$ forces every plaquette to equal its prescribed central sign. On the universal cubical cover, two paths of the same endpoints and displacement differ by plaquette moves and cancellations. Each plaquette move changes transport by its specified central sign. Comparing two configurations with the same signs cancels these factors. After matching their four base holonomies up to simultaneous conjugation, parallel transport from the base site therefore defines a single-valued gauge transformation between them. Conversely, sliding two based winding paths across a rectangular section gives their group commutator equal to the product of the signs through that section. This argument uses transported plaquettes before specializing their values to center elements.

For the small-plane twist the small holonomies anticommute. Each is conjugate to its negative, so has trace zero and is an imaginary unit quaternion. Anticommutation makes the two unit vectors perpendicular. Rotation of the resulting ordered frame is implemented by conjugation in $SU(2)$. Their common centralizer is $\{\pm1\}$, leaving two independent central choices for the large holonomies. All four exist: put the fixed imaginary units on the direction-3 and direction-4 links leaving the zero cuts and the chosen central values on the two large cuts. A stabilizing gauge transformation is determined by its base value in this common centralizer, and its parallel translates are the same sign at every vertex. For the second twist the two large central elements would also have to anticommute. Compactness thus gives $\min f_b=m_*>0$. The regular cubical cellulation argument includes commutator faces when both small lengths are one.

In the adjoint representation the two small holonomies are rotations by $\pi$ about axes 1 and 2. Their signs on the three real color axes in directions $(3,4)$ are $(+,-),(-,+),(-,-)$. Write $p_j=2\pi(m_j+\alpha_j)/L_j$, $0\le m_j<L_j$, with $\alpha_j=0$ or $1/2$ according to that sign and $\alpha_1=\alpha_2=0$. A periodic or antiperiodic cut can equivalently be imposed on the boundary of a fundamental domain. On a complex Fourier component $d=v\wedge$ with $v_j=e^{ip_j}-1$. The contraction by the metric dual of $v$, divided by $|v|^2$, is a contracting homotopy. Each color has a half shift, so the denominator is strictly positive. In particular $d_0$ is injective and $\ker d_1=\operatorname{im}d_0$. On 0-forms $\Delta_0=d_0^*d_0=|v|^2$. On the three-dimensional space of 1-forms perpendicular to $v$, $d_1^*d_1=|v|^2 I$. Thus
$$
 D_0:=\det\Delta_0=\prod_{c,p}|v|^2,\qquad
 \det\nolimits_\perp(d_1^*d_1)=D_0^3.
$$
Complexification preserves the determinant of the original real operators, including self-conjugate momenta. A half shift at length one gives the single eigenvalue $e^{ip}=-1$ of the signed translation, and the two modes at length two remain distinct. Sections 4–7 require no lower bound of three on any length. The even-length restrictions of the heat-bath program concern the simulation.

In the metric $-2\operatorname{tr}(XY)$ write $X=i x\cdot\sigma/2$. Then $|X|^2=|x|^2$ and $a_0(e^X)=\cos(|x|/2)=1-|x|^2/8+O(|x|^4)$. The first variation of a plaquette in a parallel frame is its covariant oriented edge sum $d_1 X$. The Hessian of $f_a$ is consequently $d_1^*d_1/4$. Its transverse determinant is $4^{-D}D_0^3$ with $D=3(E-V)=9V$. The action map from $G^V$ to an orbit has differential equal to $d_0$ up to a sign and orthogonal frame choices. Its volume Jacobian is $\sqrt{D_0}$ throughout by equivariance and isometry. Divide by the two-point stabilizer and integrate the product metric volume to obtain $\operatorname{vol}(O)=c_G^V\sqrt{D_0}/2$, where $c_G$ is the Riemannian volume of one group. The four orbits have the same Jacobian and normal determinant.

**Laplace estimate.** These orbits are compact embedded submanifolds of a compact manifold without boundary. Use a finite partition of unity on the orbits and orthonormal normal frames. In tubular coordinates $(y,v)$ write
$$
 f(y,v)=\tfrac12 v^\mathsf{T}H(y,v)v,\qquad
 H(y,v)=2\int_0^1(1-s)\,\partial_v^2 f(y,sv)\,ds.
$$
$H(y,0)$ is the positive normal Hessian. Shrink the tubes so the smooth positive square root exists. The fiber change $w=H(y,v)^{1/2}v$ is a local diffeomorphism. Compactness permits a common small ball in $w$ in each of finitely many patches on the supports of the partition. All contributions outside these balls are exponentially suppressed. Relative to orbit volume the transformed density at $w=0$ is $\det H(y,0)^{-1/2}$. Its expansion is that value plus a linear function of $w$ and $O(|w|^2)$, uniformly on the patch. The linear term integrates to zero against the centered Gaussian on the ball. The quadratic bound integrates to $O(\beta^{-D/2-1})$. This proves the claimed relative $O(\beta^{-1})$ on each fixed box. A relative $o(1)$ on the two seed geometries would suffice for Theorem 9.

Multiplying the Gaussian volume $(2\pi/\beta)^{D/2}$ by the inverse square root of the normal determinant and the four orbit volumes, converting the Haar measure by $c_G^{-E}$, and restoring the action constant gives
$$
 Z_a=2e^{\beta P}c_G^{V-E}(8\pi/\beta)^{D/2}D_0^{-1}(1+O(\beta^{-1})).
$$
The leading $2$ is $4/2$ from the orbit count and stabilizer. Since $Z_b\le e^{\beta P-\beta m_*}$, step (g) follows with $r=O(\beta^{D/2}e^{-\beta m_*})$ at fixed geometry. Both flux projections supply another factor $1/2$ at leading order. Doubling time doubles $P,E,V,D$, so all these extensive factors cancel in the quotient. The unprojected ratio has prefactor $1/2$ and the projected ratio has prefactor one.

For fixed spatial $p$, $|v|^2=2\cosh\omega-2\cos p_1$, with $2\cosh\omega=2+\sum_{j=2}^4(2-2\cos p_j)$. Put $z=e^{-\omega}$. The identity $\prod_{k=0}^{N-1}(1-z e^{2\pi ik/N})=1-z^N$ gives the temporal determinant $z^{-N}(1-z^N)^2$. Squaring at $N$ and dividing by its value at $2N$ gives $(1-z^N)^2/(1+z^N)^2=\tanh^2(N\omega/2)$. Multiplying modes and taking minus logarithms gives $\kappa_G$ for each sector, and $\log2+\kappa_G$ before projection. The independent numerical method uses the transfer polynomial $b_0=2,\ b_1=2\cosh\omega,\ b_{j+1}=b_1 b_j-b_{j-1}$ and the spatial-mode cost $\log[(b_N+2)/(b_N-2)]$.

**Uniformity in Theorem 9.** Fix $(n,\ell_3,\ell_4)$ with strict Gaussian margin and take the maximum of the finitely many thresholds needed on the rectangle $(n,2n)$ and square $(2n,2n)$. These are the only uses of a large-$\beta$ asymptotic bound. Thereafter the exact transfer identities and recurrence propagate the seed for every $k$ at that same coupling. The tail estimate for $\sigma$ uses the vortex floor at that coupling. No uniform Laplace remainder over growing boxes enters. The summary notation $\beta_0(\ell_3,\ell_4)$ presupposes a choice of $n$ for each pair. The strictly positive transfer kernel makes its top eigenfunction unique and center even. In the time-infinite limit on each circle, centering a bounded center-even slice observable removes this eigenvector. The spectral theorem in the even sector bounds the remaining matrix element by $\|F\|\|F'\|(\lambda_2/\lambda_1)^t$ with that sector's ordered eigenvalues.

## Static charges and Wilson rectangles

Let $x,y$ be the two endpoints of a direction-2 line $B(U)$ of length $R$. Use $\operatorname{End}(\mathbb C^2)$ with the Hilbert–Schmidt norm for the pair of fundamental and conjugate charges. Gauge rotation acts on a matrix at its endpoints by $H\mapsto g_x H g_y^{-1}$, jointly with the pullback on link fields. Haar averaging this unitary representation gives the orthogonal projector $Q_{xy}$. The slab integration with temporal links inserts the endpoint matrices of these links and gives $T_{xy}=(M\otimes I)Q_{xy}(K_0\otimes I)Q_{xy}(M\otimes I)$. The gauge action commutes with $K_0\otimes I$ and $M\otimes I$. The charged matrix is therefore positive and trace class.

Let $B$ also denote multiplication from scalar to matrix fields by this open line. Its operator norm is $\sqrt{2}$, since $\operatorname{tr}(B^\dagger B)=2$ pointwise. In the charged slabs matrix multiplication concatenates the time links into temporal transporters $V_x,V_y$. Contracting the two open lines at the ends produces $\operatorname{tr}(B_0^\dagger V_x B_T V_y^\dagger)$, the Wilson rectangle in one orientation. The half trace supplies $1/2$. Closing charged slabs with no open line instead produces $\operatorname{tr} V_x\,\overline{\operatorname{tr} V_y}$, equal to $4P(x)P(y)$ for the two real normalized fundamental Polyakov loops. Thus
$$
 2Z_a\langle W\rangle
 =\operatorname{Tr}(T^{L-T_{\!r}} B^* T_{xy}^{T_{\!r}} B)
 =\|T_{xy}^{T_{\!r}/2} B T^{(L-T_{\!r})/2}\|_2^2,\qquad
 4 Z_a\langle P(x)P(y)\rangle=\operatorname{Tr}T_{xy}^L ,
$$
where $T_{\!r}$ denotes the temporal length of the rectangle. At $T_{\!r}=L$ both spatial sides occur on the same slice and the neutral segment is the identity. Applying Schatten Hölder with $p=2L/T_{\!r}$ and $s=2L/(L-T_{\!r})$ works because $1/p+1/s=1/2$. The charged and neutral norms are $(\operatorname{Tr}T_{xy}^L)^{1/p}$ and $Z_a^{1/s}$. At the endpoint use $s=\infty$ and neutral norm one. After squaring and dividing, $\langle W\rangle\le(4\langle P(x)P(y)\rangle)^{T_{\!r}/L}$.

Rotate the slicing. The winding line crosses the direction-1 cut once. Its real half trace is now a self-adjoint multiplication operator of norm at most one which takes each flux block into the other. Write $T_e$ for the rotated blocks and $\lambda_e$ for their tops. Positivity gives, term by term,
$$
 Z_a\langle PP\rangle
 =\sum_{e=0,1}\operatorname{Tr}(T_e^{L-R}\widehat P T_{1-e}^{R}\widehat P)
 \le\sum_e\lambda_{1-e}^R A_e(L-R,L).
$$
Divide by $Z_a\ge\lambda_0^L$. For $L-R\ge L/2$, every normalized excited ratio is at most one and its sum at $L-R$ is bounded by the sum at $L/2$. The latter is at most $e^{1/19}-1$ by Proposition 4 and Lemma 3. The sector-energy sign and $R\le L/2$ give
$$
 \langle PP\rangle\le e^{1/19}(e^{-R\epsilon(L)}+e^{-(L-R)\epsilon(L)})
 \le 2.11 e^{-R\epsilon(L)} .
$$
Since $4\cdot2.11=8.44<9$, Theorem 10 follows, including the endpoint $T_{\!r}=L$. The exponent tends to the electric-flux tension per unit area. For an infinite-plane Wilson state this argument bounds rectangular expectations in any local limit of the stated dyadic squares. It does not establish equality of string tensions or uniqueness of that limit.

## Scope, certification, and related work

A second way to see the small-$\beta$ obstruction is to expand the two finite Haar integrals before forming $A_1$. Only monomials with odd total degree on $\Sigma_{12}$ survive the difference. Link-sign invariance of Haar measure forces the faces of odd degree to form a closed mod-two 2-chain. Project it to the large two-torus. Its coefficient at the stack base point is one, so closure makes it the entire fundamental 2-cycle there. The degree is at least $tL_2$. Equality permits only one $(1,2)$ face over each base face and no other faces. Closure in the full lattice then forces one constant transverse site, giving precisely $d$ sheets. On a sheet each edge integration contracts a pair of fundamental matrices with factor $1/2$. Each vertex index loop contributes 2. With the plaquette factor $\beta/2$ multiplying the fundamental character, Euler characteristic zero leaves $(\beta/4)^{tL_2}$ per sheet. Thus the leading term of $A_1$ is $d(\beta/4)^{tL_2}$, also giving $\log d$ for the odd cost. The small-plane twist changes none of these leading monomials.

On a specified compact positive interval $[a,b]$, certification by finitely many rigorous integrations is meaningful *if* there is a strict margin. Here is one explicit derivative control even in the sector subject to subtraction. For a box with $P$ plaquettes, $|A_e'|\le P A_0\le P e^{bP}$. For the even sector $|(\log A_0)'|\le P$. For the odd sector use the unit character state $\phi$ of a straight winding line of length $s$. Its gauge-projected kinetic eigenvalue is at least $(a/4)^s$ by the positive character series. The test vector $M^{-1}\phi$ in the Rayleigh quotient of $T$ gives $\lambda_{\rm odd}\ge e^{-bP_s}(a/4)^s$, where $P_s$ counts spatial plaquettes in a slice. Hence $A_1(t,s)\ge[e^{-bP_s}(a/4)^s]^t$. Divide the derivative bound by this quantity and combine the bounds for $2\log A_1(t,s)-\log A_1(2t,s)$ to get a finite explicit Lipschitz bound. This can be very inefficient. Interval quadrature on finitely many compact link groups, or a Taylor expansion with a uniform remainder and exact Haar moments, can bound the two seed geometries. A grid certificate requires certified upper bounds *plus* interpolation error below $1/19$ and coverage of the two exterior tails. The fixed-box Laplace proof furnishes no numerical upper endpoint $b$. For $\ell=1$ the even and odd costs both tend to zero on approach to the strong-coupling endpoint (the even kinetic operator there is rank one). The middle interval remains open. At $\ell=2$ no amount of grid refinement repairs the fixed-box obstruction at small positive coupling. A single correlator places no upper bound on the full excited trace.

For a periodic $U(1)$ link field the product of all oriented plaquettes in a coordinate two-torus telescopes to one. The prescribed small-plane signs have product $-1$, so there is no configuration with those plaquette values. A frustrated minimum can distribute curvature. Adjoint $U(1)$ transport is trivial, and multiplying all links in a direction by a constant phase leaves plaquettes invariant and gives continuous holonomy modes modulo periodic gauge. Thus the abelian-filter observation is correct for the stated periodic-link construction. It identifies a failure of the isolated-flat-orbit mechanism; it does not settle confinement in the abelian theory.

Along a twisted direction a degree-two pullback squares the central flux to one. Slicing there gives a temporal center insertion $C$ in $\operatorname{Tr}(C T^s)$, and opposite signs in its spectral expansion. Gluing two copies removes the insertion. Keeping one insertion on a larger box remains possible, but the fixed positive-power trace used in Proposition 4 has then been lost. This accounts for the qualification to §9 in finding 5. At fixed aspect ratio $n=C\ell$ the gap lower bound in physical units scales as $1/(Ca_{\rm lat}\ell)$. It can vanish as the small torus decompactifies. Already free adjoint waves with these twisted momenta have a scale of this order in a massless infinite-volume theory. A four-dimensional gap would require additional uniform infrared control in that limit. The “first seed” language should identify the newly treated observable. The unprojected twisted cost itself tends to at least $\log2$, and periodic four-dimensional scaling boxes have different boundary conditions and are outside this result.

There is also a direct weak-coupling counterexample to signed-direction positivity. Set $\ell_3=\ell_4=1$ and double $\ell_3$, keeping $L_1,L_2$ fixed. For $L_1=L_2=1$ the three color factors of $D_0$ are $(4,4,8)$ at length one and $(32,4,36)$ at length two. Thus the limiting $Z_a(2)/Z_a(1)^2$ in this direction is $128^2/(2\cdot4608)=16/9$, whereas positive trace powers require this ratio to be at most one. For the sectors it is $32/9$. The violation persists for arbitrary fixed large sides when $\beta$ is sufficiently large. Indeed, write $z=1+(1-\cos p_1)+(1-\cos p_2)$. The periodic and antiperiodic color partners with $p_4=\pi$ give a joint determinant ratio $1-(z+2)^{-2}$. The remaining color, antiperiodic along 3 with $p_4=0$, contributes $(1+1/z)^2$. Their product exceeds one for each $z\ge1$, and the zero large-plane momentum alone contributes $32/9$ before the orbit factor $1/2$. This gives a finite-box test of the precise limitation in §9.

**Sources opened.** The November 4 construction's README (public source pin `c1bb5a5`) and the November 25 assessment (`yang-mills-group/submissions@923ac56:docs/assessments/november-4-assessment.tex:33`) describe existence and short-distance matching. Their stated results do not include this twisted-tube theorem. There is a direct predecessor for the recurrence mechanism in `openai/math@3344da599`, *Sharp mass bounds for the two-dimensional O(4) model*, §2, `build/sections/finite-volume.tex:53`–150. Its transfer-purity squaring and commuting doublings refer to a different model and finite-volume criterion. The classical electric-flux to Wilson-loop bound is displayed in arXiv:0707.2179v1, §6.1, equations (6.3)–(6.4), opened in text. It provides an antecedent for the implication from electric to Wilson confinement. Its reference background and hypothesis differ from this seed calculation.

**Sources identified at second hand.** The November v3 and December 8 v4 of preprint 202611.1282 concern a full periodic purity statistic at small Wilson $\beta$ in the passages identified for comparison. Hexagon 2610.00341v7 concerns strong-coupling or conditional block estimates in the cited results. The July and August Karcher-blocking submissions concern cutoff and continuum claims. None of those *reported statements* supplies a weak-coupling flux-projected seed at fixed transverse twist. Their full texts were not independently opened in this review, so absence elsewhere in them is **inconclusive**. From memory, unverified: work on twisted compactification by Tanizaki and Ünsal treats fractional topological excitations and semiclassical confinement on $\mathbb R^2\times T^2$. I do not know a reference giving these finite-lattice hypotheses, recurrence, and explicit bound together. No assertion of publication priority follows.

## Numerical replay

The commands and independent sources are in `ledger/evidence/YM-R107r/README.md`. Each row below uses $L_2=2n$ and $\ell_3=\ell_4=\ell$. The interval script's *entire* stdout matches the committed report byte for byte. The independent 80-decimal fixed-point Rust calculation uses the time transfer polynomial and the odd power series of $\operatorname{atanh}$, with $\pi$ obtained from Machin's formula. It is a numerical cross-check of the interval calculation. The five strict comparisons with $1/19$ all hold. The lowest frequencies from the author's binary64 script are $1.762747,1.316958,0.962424,0.747819$, also obtained from $\cosh\omega_{\min}=2-\cos(\pi/\ell)$.

| $(n,\ell)$ | Author binary64 | Author interval report, rounded | Independent Rust, rounded | Agreement |
|---|---:|---:|---:|---|
| $(4,1)$ | 0.025254 | 0.0252540611713245 | 0.0252540611713245 | all displayed digits |
| $(6,2)$ | 0.019422 | 0.0194216089559629 | 0.0194216089559629 | all |
| $(8,3)$ | 0.020459 | 0.0204587447703693 | 0.0204587447703693 | all |
| $(9,4)$ | 0.049265 | 0.0492647263145978 | 0.0492647263145978 | all |
| $(10,4)$ | 0.023791 | 0.0237911833539887 | 0.0237911833539887 | all |

These values agree with the truncated decimals in §8 and the four rounded examples in §1. The five internal widths range from $1.56\times10^{-58}$ to $2.92\times10^{-56}$. As an additional check, $(6;12,1,2)$ and $(6;12,2,1)$ both give $0.009335363495067277994058048843$. The small integration box gives $\kappa_G=4.1992884979947107533\ldots$, hence $\log2+\kappa_G=4.892435678554656\ldots$.

For the integration, index $\beta$ in integer tenths and build one coefficient $w_i$ per coupling by accumulating the three Lagrange quadrature weights $h(1,4,1)/3$ on each two-interval panel. Here $h=0.1$ through 4 and $h=0.2$ thereafter. A shared endpoint, including $\beta=4$, gets the sum of its adjacent weights *before* squaring for the variance. For independent input estimates from the two geometries the integrand is $I=2E_A-E_B$ and the variance of the integral is $\sum_i w_i^2(4s_{Ai}^2+s_{Bi}^2)$. The independent reducer checks 162 rows. Its cost, reported standard error, cost minus $\log2$, endpoint integrand, mean action column, two-point intercept and coefficient all reproduce the author's reduced report at its displayed precision.

| $\beta$ | Author reduced cost (SE) | Independent cost (SE) | Author §8 | Direct rounding to §8 precision |
|---:|---:|---:|---:|---:|
| 1 | 0.1195 (0.0055) | 0.11952043 (0.00553185) | 0.120(6) | 0.120(6) |
| 2 | 2.6021 (0.0096) | 2.60209880 (0.00962565) | 2.602(10) | 2.602(10) |
| 3 | 4.9007 (0.0133) | 4.90070600 (0.01326950) | 4.901(13) | 4.901(13) |
| 4 | 4.8473 (0.0139) | 4.84728097 (0.01388253) | 4.847(14) | 4.847(14) |
| 6 | 4.8602 (0.0147) | 4.86024250 (0.01472054) | 4.860(15) | 4.860(15) |
| 8 | 4.8692 (0.0151) | 4.86918243 (0.01510978) | 4.869(15) | 4.869(15) |
| 10 | 4.8765 (0.0153) | 4.87647483 (0.01532575) | 4.877(15) | 4.876(15) |
| 12 | 4.8801 (0.0155) | 4.88012417 (0.01545456) | 4.880(16) | 4.880(15) |

The original reducer also reproduces the committed report byte for byte. The two-point intercept $2K(12)-K(6)=4.90000583$ reproduces $4.9000$, and its $1/\beta$ coefficient is $-0.23858000$ against $-0.239$. Using the shared-node weights of the two cumulative integrals gives an intercept standard error of 0.01745958, consistent with the reported estimate of about 0.02. All TI job lines start from hot links. They provide no ordered-start TI comparison to diagnose a common sampling bias. The simulation measures the unprojected finite-$\beta$ cost. Neither the quadrature truncation error nor the asymptotic extrapolation bias is included in its reported standard error.

**Ordered correlators.** Both selected job lines used $400{,}000$ updates after the original warm-up. The quoted mass is $\log[C(0)/C(1)]$. The comparison column divides the absolute difference by the two quoted standard errors added in quadrature. It is a descriptive scale because the two runs use the same seeded update code.

| $\beta$ | Winding channel | Author | Replay | Difference in combined SE |
|---:|---|---:|---:|---:|
| 64 | $P_3$ | 1.3145(10) | 1.3140(10) | 0.35 |
| 64 | $P_4$ | 1.3139(11) | 1.3130(11) | 0.58 |
| 8 | $P_3$ | 1.2917(10) | 1.2903(10) | 0.99 |
| 8 | $P_4$ | 1.2917(10) | 1.2909(9) | 0.59 |

The two $P_3$ results in §8 are statistically consistent across machines. The compact receipt `masses.txt` also gives every printed effective mass for both winding channels and the connected energy channel at lags 0–7. At long lags a ratio can change sign in the full or jackknife sample. Those undefined masses provide no test of agreement. At $\ell=2$, $1.317-0.16/\beta$ describes a large-$\beta$ trend. At $\beta=6,8$ its deviations from the author's $P_3$ means are 0.0077 and 0.0053, respectively, compared with reported errors of 0.0009 and 0.0010. It is unsuitable as a fit at the precision of the full table.

For a finite-lag Gaussian comparison the winding line projects onto its axial color. Summing along the wound axis sets its momentum to zero, and the slice sum sets $p_2=0$. The transverse link component then has covariance proportional to the inverse scalar Laplacian. With $L_1=16$ the simulation's same-transverse-position correlator is proportional to
$$
 C_\ell(u)=\sum_{j=0}^{15}\sum_{m=0}^{\ell-1}
 \frac{\cos(2\pi j u/16)}
 {4-2\cos(2\pi j/16)-2\cos((2m+1)\pi/\ell)} .
$$
The Rust sum gives $\log[C_2(0)/C_2(1)]=1.316957888$ and $\log[C_4(3)/C_4(4)]=0.758520001$. At $\ell=4$ both transverse frequencies contribute at lag three, and there is backward propagation around the time circle. The $0.7478$ in §8 is the lowest frequency. The finite-lag value is the Gaussian comparator for the reported $0.7643(99)$ at $\beta=64$.

## Fresh energy chains

The replay used coupling indices $0,8,\ldots,80$ on both boxes with the original seeds, 5,000 warm-up updates and one million measured updates. The columns give the two reported energies and $z=(E_{\rm replay}-E_{\rm author})/\sqrt{s_{\rm author}^2+s_{\rm replay}^2}$. The two individual errors per comparison are in `ledger/evidence/YM-R107r/energies.txt`. All energies below retain the full output precision.

| $\beta$ | $L_1=2$ author | Replay | $z$ | $L_1=4$ author | Replay | $z$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | -0.011906 | -0.011906 | 0.000 | 0.002497 | 0.002497 | 0.000 |
| 0.8 | 37.676196 | 37.682013 | 0.614 | 75.127335 | 75.126666 | -0.047 |
| 1.6 | 75.128757 | 75.135333 | 0.451 | 147.923267 | 147.950277 | 1.534 |
| 2.4 | 120.816716 | 120.819830 | 0.237 | 240.228667 | 240.245195 | 0.661 |
| 3.2 | 142.562453 | 142.555126 | -1.116 | 285.210398 | 285.210132 | -0.028 |
| 4.0 | 153.499337 | 153.499126 | -0.039 | 307.009188 | 307.010007 | 0.115 |
| 5.6 | 165.144725 | 165.146040 | 0.343 | 330.283088 | 330.286413 | 0.724 |
| 7.2 | 171.347787 | 171.345131 | -1.017 | 342.689827 | 342.688739 | -0.302 |
| 8.8 | 175.212345 | 175.211812 | -0.250 | 350.420965 | 350.419777 | -0.374 |
| 10.4 | 177.855946 | 177.855520 | -0.198 | 355.708338 | 355.705805 | -1.030 |
| 12.0 | 179.778950 | 179.779475 | 0.350 | 359.558158 | 359.558853 | 0.253 |

Both complete printed rows at zero coupling are byte-identical. At all 20 positive-coupling entries the energies differ. The largest absolute standardized difference is 1.534 on the larger box at $\beta=1.6$. These reruns are statistically consistent at the reported precision. The data only compare printed summaries and cannot establish bit identity of microscopic configurations. All reported fresh chains ran under the shared CPU lock at nice 19 after an initial unlocked batch was discarded and restarted.

## Not done / not checked

No Lean build, kernel check of the new arguments, or human expert acceptance. The deterministic reductions used all 162 committed TI lines. The fresh simulations cover 22 of those lines and two of the eight ordered correlator jobs. I did not independently implement the heat bath, audit mpmath's directed rounding, or establish equilibration or rigorous Monte Carlo error bars.

The weakest quantitative step is the onset of the seed. The fixed-box Laplace proof supplies a relative remainder of order $1/\beta$ without a numerical remainder constant. The review therefore certifies no particular finite $\beta$ by this argument. The finite-$\beta$ projected costs, optimal tension, continuum scaling trajectory, growing transverse torus, and a four-dimensional mass gap remain outside the checks. For the literature, the primary sources opened and the second-hand comparisons are identified above.
