# Finite Wilson integral for the center-paired quadrature

**Paper proof, reviewed with clarifications in YM-A09r.** On every positive periodic four-dimensional $SU(2)$ rectangle at fixed $\beta>0$, an explicit common quadrature for the original Wilson kernel has ordinary traces converging to $Z$ and center-paired traces converging to the vortex partition $V$ through axes 1 and 2. The same $V$ admits positive ordinary transverse transfers in axes 3 and 4. This supplies paper realizations of the inputs to A08. The finite algebra of A08 was kernel-checked. The present change of variables and convergence statements have not been assembled with the pinned Wilson development in Lean.

### Normalize both partitions in the same way

Write $\tau(P)=\operatorname{ReTr}(P)/2$ and $p(P)=1-\tau(P)$. Each plaquette contributes $\exp[-\beta p(P)]$. For $V$, on the $(1,2)$ plaquettes based at $x_1=x_2=0$ use $p(-P)=1+\tau(P)$. All other weights are identical. Thus both $Z$ and $V$ equal the corresponding R107b half-trace partition times $e^{-\beta N_p}$, where $N_p=6\prod_i L_i$. The factor is the same in the two sectors, cancels from the flux ratio, and disappears in doubling costs since $N_p$ doubles with each side. Reversing the sign of the *whole price* would change the normalization. These integrals define single functions $Z,V$ of the positive box before a cut is selected. Extend both by zero on boxes with a zero side when a total function is required. We use normalized Haar on each link. The plaquette labels include the base point and two distinct coordinate directions, even if a geometric edge occurs twice in a short period.

### The exact endpoint integral

Cut along axis 1, and keep the other three spatial periods fixed. Let $X=(X_e)$ be the positive-oriented spatial links, $\mu$ their product Haar law, $s(e),d(e)$ the endpoints of a link, $|E|=3L_2L_3L_4$ the number of spatial link labels, and $u$ one temporal link per spatial vertex. Put
\[
 h(X)=\exp[-\tfrac{\beta}{2}\sum_{p\ {\rm spatial}}p(X_p)],\quad
 K(X,Y)=h(X)h(Y)\int\prod_e
 e^{-\beta p(X_e u_{d(e)}Y_e^{-1}u_{s(e)}^{-1})}\,du.                  \tag{1}
\]
This is the kernel of R54, `GraphTrace.transfer_weight`; the separation of the original rectangular Wilson energy is R55, `AxisEnergy.box_axis`. Multiplying \(K(X_j,X_{j+1})\) around a closed cycle gives every spatial weight once and every mixed weight at its own time. Integrating the \(t\) independent time-link fields gives precisely \(Z(t,L_2,L_3,L_4)\).

Define the bond sign $\eta_e=-1$ on positive axis-2 spatial links based at $x_2=0$, and $+1$ elsewhere. Write $(cX)_e=\eta_e X_e$. This involution preserves Haar measure and the product maximum chordal metric. Around a spatial plaquette the two parallel axis-2 signs cancel, since moving in another direction preserves $x_2$. This remains true when the parallel edges coincide. Hence $h(cX)=h(X)$. In (1) transforming both endpoints multiplies the mixed plaquette by $\eta_e^2=1$, so $K(cX,cY)=K(X,Y)$.

Now close the last slice with $X_t=cX_0$ in (1). In exactly the last mixed kernel each axis-2 temporal plaquette based at $x_2=0$ picks up one central minus sign; every other plaquette keeps its original weight. The two end half-weights still produce the ordinary spatial potential. Periodic translation sends the last time layer to $x_1=0$ and preserves all orientations and integration measures. An interchange of the order of the directions reverses the plaquette up to conjugation, which preserves $p(P)$ and $p(-P)$. Thus, for every positive integer $t$,
\[
 \int \prod_{j=0}^{t-1} K(X_j,X_{j+1})\,d\mu^{\otimes t}
 =V(t,L_2,L_3,L_4),\qquad X_t=cX_0.                                \tag{2}
\]
For $t=1$ this is $\int K(X,cX)d\mu(X)$; no two independent copies of $X$ are introduced. For $L_2=1$ the mixed plaquette has a spatial self-link. Its sign still occurs exactly once in $Y_e^{-1}$ at the closing layer.

### A finite paired matrix at every quadrature order

Take a measurable cell-label map $\ell_q$ into $n_q$ labels, tags $x_a$ and $r_q(X)=x_{\ell_q(X)}$ with $\sup_X d(X,r_q(X))\le\epsilon_q\to0$ on the compact slice. A finite ball cover with the first covering index chosen at each point suffices. Each cell has mass $w_a=\mu(\ell_q^{-1}\{a\})$, even when several labels have the same tag. We use the product maximum chordal metric here. For another compatible compact metric, convergence of the mesh in this metric follows by uniform continuity of the identity map. Form labeled points $x_{a,s}=c^s x_a$ of weight $w_{a,s}=w_a/2$, $s=0,1$. Their index involution $j(a,s)=(a,1-s)$ has precisely equal orbit weights. The finite matrix is
\[
 M_q(v,w)=\sqrt{w_vw_w}\,K(x_v,x_w).                                 \tag{3}
\]
The Wilson electric kernel is positive semidefinite and continuous for $\beta\ge0$ (R54, `GraphHeat.graph_step_positive`, `GraphTrace.transfer_cont`). Thus (3) is positive semidefinite, with $M_q(jv,jw)=M_q(v,w)$. Duplicating equal points, or having a zero cell weight, preserves these properties. The doubled point array is a *new quadrature sequence* of the same physical kernel. Symmetry of the originally chosen mesh is unnecessary.

Write $\nu_q$ for its atomic law. Couple $\mu$ and $\nu_q$ by drawing $X\sim\mu$, an independent fair $s$, and taking label $(\ell_q(c^sX),s)$ with point $X'=c^s r_q(c^s X)$. The label law is $w_a/2$ at $(a,s)$ by Haar invariance. Then $d(X,X')\le\epsilon_q$. Let $M=\sup |K|$ and $\omega$ be the uniform modulus of $K$ for the product maximum metric. On $t$ independent coupled slices the cyclic integrands, both ordinary and center-paired, differ by at most $tM^{t-1}\omega(\epsilon_q)$, including $t=1$. The square-root weights of (3) telescope to one full atomic weight per index in each trace expansion. For the paired sum $\sum_v(M_q^t)(jv,v)$ the end half-weights agree. Its path starts at $cX_0$ and ends at $X_0$; changing the summed variable $X_0$ to $cX_0$ gives the orientation of (2), since $\nu_q$ is invariant. Consequently
\[
 \lim_q\operatorname{Tr}M_q^t=Z(t,L_2,L_3,L_4),\qquad
 \lim_q\sum_v(M_q^t)(jv,v)=V(t,L_2,L_3,L_4).                        \tag{4}
\]
All quantities here are real. The same sequence, independent of $t$, works for every positive integer $t$ separately. No uniform limit over increasing boxes or times enters (4).

### Transverse transfers, exchange and strict inequality

For an axis-3 or axis-4 cut the vortex plaquettes are wholly spatial. In each slice replace $h$ in (1) by $h_v$, using $p(-P)$ on precisely the spatial stack section. This is a continuous, strictly positive gauge-invariant multiplier; central signs commute with the vertex gauge transformations. The electric factors across time are the ordinary ones. The positive-kernel argument of R54 therefore applies to $h_v$ unchanged. The cyclic product of endpoint half-weights counts the vortex action exactly once in every slice; ordinary sampled traces converge to $V$ by the same mesh estimate. Untwisted transfers work in all four directions. Permuting coordinates preserves the unmodified $Z$, while the transposition of axes 1 and 2 takes the based stack of $V$ to itself with inverse orientation. For $SU(2)$, $p(-P^{-1})=p(-P)$. Every integrand for $Z,V$ is strictly positive.

A direct lower bound proves strict $V<Z$ without requiring strict positive definiteness of (3). Fix a straight spatial axis-2 loop winding once, with character $g(X)=\operatorname{Tr}(\prod_{\ell\in\gamma}X_\ell)$. It is gauge invariant, real and odd under $c$. Its $L^2(\mu)$ norm is one: the loop uses distinct labeled links, its product is Haar, and the fundamental character has norm one. This includes a loop consisting of a single self-link. Write $c_\beta=\int e^{\beta\tau(U)}dU$ and $\rho=c_\beta'/c_\beta>0$ for $\beta>0$. The mean matrix of one link under the normalized electric convolution is $\rho I$, by conjugation invariance and the trace. On $g$ the unnormalized electric operator with gauge average has eigenvalue $\lambda=(e^{-\beta}c_\beta)^{|E|}\rho^{L_2}>0$, using independent convolutions and gauge invariance of $g$. This is the character argument of R107b, Lemma A, on the original slice.

Take $\psi=g/h$; it is continuous, bounded on this fixed slice, and odd. Its Rayleigh numerator for $K$ is exactly $\lambda$, because the two half-weights cancel against $\psi$ at the endpoints. Evaluate $\psi_q(v)=\sqrt{w_v}\,\psi(x_v)$. Then $j\psi_q=-\psi_q$, $\|\psi_q\|^2\to\int\psi^2d\mu>0$ and $\langle\psi_q,M_q\psi_q\rangle\to\lambda$, by the one- and two-variable mesh limits. If $P_-$ is the negative eigenspace projection of $j$, $M_q$ commutes with it. Positivity and the finite-dimensional variational principle give
\[
 \operatorname{Tr}(P_- M_q^t)\ \ge\
 \left(\frac{\langle\psi_q,M_q\psi_q\rangle}{\|\psi_q\|^2}\right)^t,
 \qquad
 \frac{Z-V}{2}\ \ge\
 \left(\frac{(e^{-\beta}c_\beta)^{|E|}\rho^{L_2}}{\int g^2h^{-2}\,d\mu}\right)^t>0.       \tag{5}
\]
The finite inequality is used only for sufficiently large $q$, when $\psi_q\ne0$. The trace limit in (5) is (4). In particular the strict odd weight survives the mesh limit. At $\beta=0$ one instead has $V=Z$; the strict R118 input needs $\beta>0$.

### Interface and scope

Equations (3)–(4) realize all fields of A08 `YMA08.PairedWilsonTrace` on axis 1, identifying its `periodic` member with the *symmetrized* ordinary sequence. Identify the doubled labels bijectively with the first $2n_q$ natural numbers, starting at zero. This choice fixes the matrix and involution for every positive time at those transverse lengths. Positive transverse sampling, plane exchange, positivity and (5) supply the residual hypotheses of `YMA08.r118_from_paired_kernel`. Ordinary axis sampling and coordinate symmetry supply the R112 interface. The paper construction works on every finite positive rectangle and uses the zero-face extension already handled by A08. A machine-checked native attachment still needs the doubled sampling array and measure coupling, the center-twisted box integral and seam identity, and lemmas instantiating the actual pinned Wilson representation and the A08 declarations in a compatible toolchain. R54, R55 and R57 name the relevant untwisted declarations; their existence alone does not check the new proof in Lean.

The strict flux weight in (5) allows arbitrarily small values and gives no useful upper bound on the sum over ordinary nonvacuum states. The continuum trajectory still needs the full-purity seed and the returning-regulator quantifier. No part of the construction establishes either.

**Review target.** Check the twist uses the correct price, the location and parity of the stack for all periods, the duplicated sampling and equality of weights at a paired endpoint, strict odd positivity through a common finite matrix, and compatibility with the *quantifiers* of the original two hypothesis records. The signed trace representation is classical; this packet provides its explicit finite-quadrature interface.

**Revision after review.** YM-A09r distinguishes cell labels from spatial tags, supplies the metric and indexing conventions and specifies the single integral used at each cut. The finite claims are unchanged. The link to R112 is outside the scope of that review.
