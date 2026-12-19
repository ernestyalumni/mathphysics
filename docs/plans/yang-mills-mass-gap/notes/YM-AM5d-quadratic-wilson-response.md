# YM-AM5d. A nonzero quadratic Wilson response of the projected map at Haar

## Proposed result

In the infinite-lattice Haar problem of YM-AM5a, the projected factor-two map of Hexagon v7 has zero linear response to every fine Wilson plaquette. For a specific pair of adjacent fine plaquettes, however, its mixed quadratic response is a nonzero coarse Wilson plaquette. More precisely, for the rectangle described below and its projected-square holonomy $C_P$,
$$
 \mathbb E_\lambda[W_1W_2\mid c]=b\,\tau(C_P),\qquad
 \frac3{256}\cos^4(7/8)\le b\le\frac3{256},
 \tag{1}
$$
where $W_1,W_2$ are normalized fundamental traces and $\tau(U)=\operatorname{Tr}(U)/2$. Both individual conditional means vanish. Equation (1) exhibits a genuine quadratic response to two independent local fine coupling parameters. It does not identify the full order-two coefficient of the uniform fine Wilson action, which also includes other plaquette pairs.

## Labels

- **conjectured**: the derivation and the coefficient bounds (1), conditional on the infinite line chart law in YM-AM5a.
- **source-claims**: the projected average and ordered block tree of Hexagon v7, main.tex:25091–25124 and 32939–33090, as in YM-AM5a.
- No measurement, formal verification or model call was used.

## Evidence

### 1. Two line facts and the path coefficient

Work on the infinite four-dimensional lattice with fine product Haar and its exact product Haar projected coarse law. Keep the notation of YM-AM5a. A single directional pair has eight crossing links with distinguished root crossing $g$. For every non-root offset $a$, the two path contributions are $p_a=u_a\ell_a$ and $q_a=\ell_aw_a$. The coarse variable is
$$
 c=g e^A,\qquad A=\frac1{16}\sum_{a\ne0}
       [\Pi_{\mathfrak{su}(2)}(g^{-1}p_a)
         +\Pi_{\mathfrak{su}(2)}(g^{-1}q_a)],
 \qquad |A|\le7/8 .
 \tag{2}
$$
At an active-type offset $a$ the inside links $u_a,w_a$ are both free Haar. The coordinate change $(\ell_a,u_a,w_a)\mapsto(\ell_a,p_a,q_a)$ preserves independent Haar on the three variables. In particular $\ell_a$ is Haar and independent jointly of $p_a,q_a,c$ in the single-pair marginal.

The infinite line argument of YM-AM5a Sections 1–2 extends this last statement to the conditional law given the entire coarse field. Indeed the joint law of any variables in the pair with its two neighboring inside columns depends only on this one coarse link value. Set the transporting line gauge to identity at the left endpoint; its value at the right endpoint is the one link $c$. The identity-coarse infinite conditional law is unique and common to all coarse fields. Transporting the specified pair variables back gives a distribution depending only on $c$. Averaging over all other coarse links then recovers the ordinary single-pair conditional law. This applies to $(\ell_a,p_a)$ even though one of its constituents $p_a$ includes an inside variable.

For a path or root link $X$ from the left to the right endpoint of a coarse pair, the conditional expectation in the fundamental representation has the form
$$
 \mathbb E[X\mid c]=\alpha_X c
 \tag{3}
$$
with real $\alpha_X$. To see this, left and right changes of the two endpoint gauges transport the Haar line variables and coarse link together. At coarse identity take the two endpoint gauge changes equal; the conditional expectation commutes with all SU(2) matrices, so is scalar identity. Its scalar is real since the trace of an SU(2) matrix is real. Right transport gives (3). Its scalar can be recovered by averaging $\tau(Xc^{-1})$ in the original unconditioned Haar law. No independence of all inside variables along the line is presumed in the conditional law.

For the root $X=g$, formula (2) shows
$$
 \alpha_g=\mathbb E\cos|A|\in[\cos(7/8),1].
 \tag{4}
$$
The root coefficient can depend on the direction because the ordered block tree has different active offset sets.

For an active path $X=p_a$, write $g^{-1}p_a=xI+v$ as a unit quaternion, with imaginary vector $v\in\mathbb R^3$, and set $A=B+v/16$. Here $B$ is independent of $(x,v)$: the active path variables $p_a,q_a$ are independent Haar, independent of $g$ and all the other pair variables, so $g^{-1}p_a$ itself is Haar independent of $g,q_a$ and the other path variables. This supplies the claimed independence even when other offsets have paired path contributions. Also $|B|\le13/16$. The trace of $g^{-1}p_a e^{-A}$ is
$$
 x\cos|A|+v\cdot A\,rac{\sin |A|}{|A|}.
$$
Given $v$, the scalar $x$ has symmetric sign under Haar measure on the unit three-sphere, so the first term has expectation zero. Put $F(w)=\cos|w|$. On the ball of radius $7/8$ the eigenvalues of $-\nabla^2F$ in radial and tangential directions are $\cos|w|$ and $\sin|w|/|w|$, respectively, with both equal to one at zero. They all lie in $[\cos(7/8),1]$. Since $v$ is independent of $B$ and has mean zero,
$$
 \alpha_{p_a}
 =\mathbb E[v\cdot(-\nabla F)(B+v/16)]
 =\mathbb E\int_0^{1/16}v^T[-\nabla^2F(B+tv)]v\,dt .
$$
Haar quaternion symmetry gives $\mathbb E|v|^2=3/4$. Thus
$$
 \frac3{64}\cos(7/8)\le\alpha_{p_a}\le\frac3{64}.
 \tag{5}
$$
This bound uses the exact projection formula on the full Haar domain and no small-angle expansion.

### 2. Adjacent plaquette geometry

Select two distinct directions $\mu<\nu$ in the source's ordered tree convention. Use fine coordinates $x\in\{0,1,2\}$ in direction $\mu$ and $y\in\{1,2\}$ in direction $\nu$, with all other coordinates zero. The fine rectangle thus comprises two coplanar unit plaquettes. It crosses exactly one even-block boundary in each of its two directions. At $y=1$ the lower directed $\mu$ path consists of an active inside link $u$ from $x=0$ to $x=1$ followed by an active-type crossing $\ell$ from $x=1$ to $x=2$. At $y=2$ the corresponding lower-$x$ inside link is tree-fixed to identity, because all higher transverse offsets are zero. The following crossing, denoted $D$, is the root crossing of its pair. For the three vertical $\nu$ links at $x=0,1,2$, denote them $l,e,r$ respectively. The two outer ones $l,r$ are root crossings. The middle $e$ is a non-root crossing in the same pair as $l$.

The two plaquette trace observables in this gauge can be written
$$
 W_1=\tau(u e l^{-1}),\qquad
 W_2=\tau(\ell rD^{-1}e^{-1}) . \tag{6}
$$
Their individual conditional means are zero by YM-AM5a. The surviving coarse boundary path is $C_P=c_l^{-1}c_\mathrm{bottom}c_r c_\mathrm{top}^{-1}$, with subscripted coarse links marking the four sides of the resulting square. This choice of base point for its trace is immaterial.

### 3. Exact cancellation of the shared-edge factor

Put $p=u\ell$. Given the entire coarse field, $\ell$ is independent Haar of $p$ by Section 1, and also of all the vertical and upper directional-line variables because the conditioned chart is a product across coarse lines in the Haar case. The two lower-side variables belong to a single $\mu$ pair; no claim about independence of two different pairs on the same coarse line is required.

For any fixed $X,Y\in\mathrm{SU}(2)$,
$$
 \int\tau(h^{-1}X)\tau(hY)\,dh=\frac14\tau(XY).
 \tag{7}
$$
For example, expand both traces in real quaternion coordinates and use that the four coordinates have covariance matrix $I/4$. This also follows from fundamental matrix element orthogonality and real SU(2) traces.

Writing $u=p\ell^{-1}$, applying trace cyclicity and then (7) yields
$$
 \begin{aligned}
 \mathbb E[W_1W_2\mid c,p,l,e,r,D]
 &=\int \tau(\ell^{-1}e l^{-1}p)\tau(\ell rD^{-1}e^{-1})\,d\ell\\
 &=\frac14\tau(l^{-1}p r D^{-1}).
 \end{aligned}
 \tag{8}
$$
The variable $e$ cancels before any independence assertion about $e$ and $l$. This matters because they inhabit the same coarse pair.

After (8), the four surviving variables $l,p,r,D$ belong to four different coarse directional lines. They are conditionally independent, and equation (3) applies to each. The coefficient in (1) is therefore exactly
$$
 b=\frac14\alpha_l\alpha_p\alpha_r\alpha_D.
 \tag{9}
$$
Bounds (4)–(5) prove (1). In particular the response is strictly positive. The unconditional mean of $W_1W_2$ vanishes as well: either average (1) over the Haar coarse boundary, or integrate a fine edge used by just one plaquette.

### 4. Interpretation as a local quadratic response

For real coupling parameters $s,t$ consider the finite-local perturbation of the infinite Haar family by density proportional to $\exp(sW_1+tW_2)$. Its projected logarithmic density relative to coarse Haar is
$$
 \log \mathbb E_\lambda[e^{sW_1+tW_2}\mid c]
       -\log \mathbb E_\lambda[e^{sW_1+tW_2}].
$$
The derivatives at the origin may be computed under the expectations since the two observables are bounded by one. The first derivatives vanish. The mixed derivative is the difference of conditional and unconditional covariances, hence is exactly $b\tau(C_P)$ by (1). The induced action, defined as negative log density, has mixed derivative $-b\tau(C_P)$.

This is a concrete nonzero Taylor coefficient despite the exact local annihilation at linear order. It supports a genuinely nonlinear analysis at Haar. A full uniform-coupling order-two statement must still sum and classify all relevant pairs, including possible terms with other coarse supports and cancellation. A uniform continuum or weak-coupling estimate is outside the result.

## Review targets

- Check the single-pair transport extension to $(p,\ell)$ using the full infinite conditional line uniqueness, including that $p$ rather than its two constituent links is a coarse endpoint covariant variable.
- Verify the ordered tree geometry at the lower and upper rows and the absence of any omitted link in (6).
- Verify the quaternion trace orthogonality (7), shared-edge elimination (8), and derivative normalization.
- Check the independence of $B$ and the Haar quaternion in (5), plus the Hessian bounds on the full projection range.
