# YM-G03b — Link changes, commutator squares, and the center-twist response

## Result

1. Link-induced plaquette sources factor into transported increments of the same links on all incident faces. Their Ward identities include the Haar Jacobian and the higher derivatives of the source.
2. On three periodic lattices a two-color commutator of genuine changes on the gauge quotient gives a positive square. The integrated remainder is exactly its negative. The remainder takes both signs even on one cell.
3. On every finite two-dimensional torus with every Wilson coupling positive, right sources fixed in independently averaged vertex frames have strictly negative definite Hessian. Its normalized magnitude can be exponentially small in sheet area. In a common tree frame the two-face torus has exact null coboundaries. On one cell the center endpoint has strictly smaller partition function at every $\beta>0$.
4. The real stack coupling has nonnegative even and odd sector coefficients. These give a differential inequality for their ratio and monotonicity on an explicit interval. On one cell the ratio increases for every positive coupling and fails convexity near zero.
5. The exact deterministic gradient identity fails in the independent vertex frames on positive two-dimensional tori and their weakened four-dimensional sheet embeddings. An approximate gradient estimate or a source in a common frame needs its own analysis. My probability for R1 in any form to prove the program's infrared input is **5%**.

## Labels

- Items 1 and 3 are **proved** below. Item 2 is **proved** with **exact computation** of its two terms. Item 4 is **proved** with **exact computation** of the counterexample coefficients.
- The obstruction in item 5 is **proved** with the scope in item 3. The probability and the assessment of other versions of R1 are **speculation**.
- In the program ledger a new paper proof has status **conjectured** pending expert acceptance or formal verification. The regenerated rational identities are **reproduced**. The cross-family review in YM-G03b-claude-review replayed the exact controls and supplied independent checks of the frame and size qualifications. The broader paper arguments retain their stated ledger status.

## Evidence

### 1. Which sources lift to links

**Proved.** Let $dU$ be probability product Haar measure on a finite link space $M=SU(2)^L$. Write $P_p=L_1\cdots L_4$ for the oriented plaquette word, $\tau$ for its quaternion scalar part, $F=\sum_p b_p\tau(P_p)$, and $Z=\int e^F dU$. Here $b_p$ is the full coupling on the face, including $\beta$ if present. We omit constant factors in $Z$. The quotient measure is the pushforward by vertex gauge transformations. Right insertions use the base vertex frame.

The following finite factorization is a necessary and sufficient lift criterion. Choose **one** increment $M_l(t,U)$ per positive link, initially the identity. Require $U\mapsto\Phi_t(U)=(M_l U_l)_l$ to be an invertible smooth change of variables. Put $S_j=L_{j+1}\cdots L_4$, with empty product $1$. Then the sources induced face by face are exactly
$$
 e^{B_p}=\prod_{j=1}^4 S_j^{-1}D_j S_j,\qquad
 D_j=\begin{cases}U_l^{-1}M_l U_l& L_j=U_l,\\
 M_l^{-1}& L_j=U_l^{-1}.
 \end{cases}                                                     \tag{1}
$$
Indeed the new word is $\prod_j L_jD_j=P_p e^{B_p}$. Conversely the common increments in (1) reconstruct a link lift with precisely these words. This criterion has unknowns on links, including winding links. Treating the four occurrences as independent unknowns would lose the constraint. A right increment is a left increment after conjugation. Composition evaluates the second increment on the changed links. Local logarithms suffice near zero. Equivalently one can integrate a smooth time-dependent link velocity and use (1) at each time. The first derivative is the covariant coboundary. Higher derivatives also differentiate the link increments and their ordered products.

There is also a differential test directly on a proposed path, without supplying a lift in advance. Form the tuple $Q_t(U)=(P_p(U)e^{B_p(t,U)})_p$ with $Q_0=P$. Solve the simultaneous linear equations
$$
          \partial_t Q_t(U)=d_U Q_t\,[Y_t(U)]
$$
for a smooth time-dependent link field $Y_t$. Such a solution is necessary and sufficient for a smooth isotopy lift. Necessity follows from $Q_t=P\circ\Phi_t$ by taking $Y_t=(d\Phi_t)^{-1}\dot\Phi_t$. Conversely, along the flow $\psi_t$ of $-Y_t$, $Q_t\circ\psi_t=P$. Compactness gives $\Phi_t=\psi_t^{-1}$ on the parameter interval. A Haar-preserving lift exists precisely when a divergence-free solution can be chosen. The same proof with projectable fields characterizes isotopies on the quotient arising from projectable lifts. Pointwise solvability alone need not supply a smooth field through rank changes.

A change of the quotient itself requires the lift and its inverse to map gauge orbits to gauge orbits. A sufficient construction uses equivariant left generators based at the link tail, or a tree gauge with an equivariant change under residual conjugation. An arbitrary fixed-color link translation upstairs gives an integral identity upstairs. Its point map need not descend. All quotient examples below have equivariant lifts in tree coordinates, up to an invariant Haar-null set.

**Proved.** Let $J_t$ be the product-Haar Jacobian of $\Phi_t$, $j_t=\log J_t$, and define
$$
 {\cal W}(B,j)=Z^{-1}\int \exp\!\left(j+\sum_p b_p\tau(P_p e^{B_p})\right)dU .
$$
Pullback gives $\mathcal W(B(t),j_t)=1$. More generally an initial source $A_p(U)$ satisfies the following counterpart of N1 (2.10),
$$
 {\cal W}(A,0)={\cal W}(\widetilde B,j_t),\qquad
 e^{\widetilde B_p}=e^{B_p(t)} e^{A_p(\Phi_t U)}.                \tag{2}
$$
For an equivariant lift $J_t$ is invariant along orbits, so (2) passes directly to the quotient. For a general projectable lift one can first integrate the pullback density on gauge orbits. A Haar-preserving lift has $j_t=0$. For a flow with Eulerian velocity $E_t$, $\partial_t j_t=(\operatorname{div}_{dU}E_t)\circ\Phi_t$, by differentiation of the pulled-back volume form. In particular, conditional translations by axes depending only on spectator links preserve Haar. General configuration-dependent translations carry a Jacobian.

**Proved.** Set $v_i=(B^{(i)}(0),j^{(i)}(0))$. At the origin, with derivatives of $\mathcal W$ acting on both arguments, (2) at $A=0$ gives
$$
\begin{split}
0&=D^2{\cal W}[v_1,v_1]+D{\cal W}[v_2],\\
0&=D^4{\cal W}[v_1^4]+6D^3{\cal W}[v_1,v_1,v_2]
   +3D^2{\cal W}[v_2,v_2]+4D^2{\cal W}[v_1,v_3]+D{\cal W}[v_4].
\end{split}                                                       \tag{3}
$$
Here $[v_1^4]$ denotes four arguments. For instance put $a=B'(0)$, $d=B''(0)$ and $X(a)=\sum_p b_p\tau(P_p a_p)$. The first line is
$$
 0=\left\langle (X(a)+j')^2-\sum_p b_p\tau(P_p)|a_p|^2+X(d)+j''\right\rangle .
$$
For four distinct labels $I$, write $H=j+F\circ\Phi-F$. The full mixed identity is
$$
 0=\left\langle\sum_{\pi\in\operatorname{Part}(I)}
                 \prod_{D\in\pi}\partial_D H(0)\right\rangle .    \tag{4}
$$
Equivalently $\sum_\pi D^{|\pi|}{\cal W}[(\partial_D(B,j))_{D\in\pi}]=0$. These are the product rule and the chain rule applied to (2). With a background source, differentiate both sides of (2). Neither annihilation of a straight source by the Hessian as in N1 (2.4)–(2.6) nor vanishing of the mixed logarithm as in (2.12) follows merely by differentiating a link change.

### 2. A square on the quotient and its remainder

**Proved.** Use a rooted tree gauge. Denote a free loop link by $U=h+x e_1+y e_2+k e_3$ and a spectator loop by $V$. Choose $e=e_3=\operatorname{Im}V/|\operatorname{Im}V|$ and put $p=x e_1+y e_2$, $L=|p|^2$. All operations below use only $p,e$ and the cross product. The choice of perpendicular coordinates drops out. Set both fields to zero at the two central values of $V$. Conditional on $V$ the flows are smooth on the compact $U$ fiber, so conditional Haar change of variables justifies the identities. Their parameter derivatives through each fixed order used here are bounded uniformly in the axis.

Let $A$ and $B$ denote vector fields acting on functions, with $\dot U=eU$ and $\dot U=pU$, respectively. These are two orthogonal color directions, with a configuration-dependent amplitude for the second. Both act on the quotient. Their bracket $C=[A,B]$ has $\dot U=-(e\times p)U$. In fact, for $Y_f U=f(U)U$ the bracket has generator $Y_f g-Y_g f-[f,g]$. Here $A p=e\times p$, which also gives $[A,C]=-B$. On functions of $(h,k)$ the three fields act by
$$
 A=-k\partial_h+h\partial_k,\qquad B=-L\partial_h,\qquad C=L\partial_k,
 \qquad L=1-h^2-k^2 .
$$
Haar is uniform on the disk times uniform azimuth of $p$. This follows by parametrizing $S^3$ by $(h,k,\arg p)$, whose induced volume determinant is one in the interior. Each azimuth velocity is independent of azimuth. Hence $\operatorname{div}B=2h$ and $\operatorname{div}C=-2k$. In particular $C$ moves a gauge-invariant coordinate, even on one cell. There is also a globally smooth version. With $r=|\operatorname{Im}V|$, use $rA$ and $r^2B$, whose generators are polynomial in the two links since $r^2 p=r^2\operatorname{Im}U-(\operatorname{Im}V\cdot\operatorname{Im}U)\operatorname{Im}V$. The fields leave $r$ fixed. Their bracket is $r^3 C$, and the vanishing nested bracket below persists. At $r=1$ the pointwise sign counterexamples apply to both versions.

Put $F=\beta f$. For a field $Y$ write $\mathcal L_Y=Y+\operatorname{div}Y$ for its action on densities relative to Haar, and $\sigma_Y=\beta Yf+\operatorname{div}Y$. Then
$$
 e^{-F}\mathcal L_Y^2 e^F=\sigma_Y^2+Y\sigma_Y,\qquad
 \langle Y\sigma_Y\rangle=-\langle\sigma_Y^2\rangle .            \tag{5}
$$
Integration of a Lie derivative on each compact fiber proves the equality. It gives the ordinary second Ward derivative for $Y=B$.

Use the pullback commutator $K(s,t)=e^{s\mathcal L_A}e^{t\mathcal L_B}e^{-s\mathcal L_A}e^{-t\mathcal L_B}$. Take $s=t_1+t_3$ and $t=t_2+t_4$. Its quadratic logarithm is $st\mathcal L_C$. Its $s^2t^2$ logarithm coefficient is $\tfrac14[\mathcal L_B,[\mathcal L_A,[\mathcal L_A,\mathcal L_B]]]$. To see this, conjugate the first $B$ exponential and expand the logarithm of $e^{t\exp(s\,\mathrm{ad}\,\mathcal L_A)\mathcal L_B}e^{-t\mathcal L_B}$ through $t^2$. Lie derivatives represent brackets, and $[B,[A,C]]=[B,-B]=0$. Exponentiating the quadratic term gives
$$
 e^{-F}\partial_s^2\partial_t^2 K(s,t)e^F\big|_0
       = 2\sigma_C^2+2C\sigma_C.                                 \tag{6}
$$
The mixed fourth derivative of the partition function is zero. Equation (6) identifies a sign-definite **commutator score square**, including the Jacobian. The integrated remainder is nonpositive. It cancels the whole square at every coupling. For other flows the nested bracket need not vanish and its first Lie derivative must also be retained. The special logarithm cancellation here concerns the **pullback operator**. Equation (5) for $Y=C$ cancels its square as part of the Ward identity of the preserved integral. N1 Proposition 2.2 instead uses the fourth derivative of the external deterministic source functional.

**Exact computation.** Write $[U,V]_g=UVU^{-1}V^{-1}$. All directions are periodic and every positive face occurs once. On the $2\times1$ torus set the first horizontal link to the identity by a tree change and let $U$ be the returning horizontal link. $V,W$ are vertical loops at the first and second site. Haar invariance leaves independent normalized Haar on the remaining links. The scalar actions are

| Torus | $f$ |
|---|---|
| $1\times1$ | $\tau([U,V]_g)$ |
| $2\times1$ | $\tau(WV^{-1})+\tau(UVU^{-1}W^{-1})$ |
| $1\times1\times1$ | $\tau([U,V]_g)+\tau([U,W]_g)+\tau([V,W]_g)$ |

Entries below are coefficients of $1,\beta,\beta^2$ in the **unnormalized** Haar integral with weight $e^{\beta f}$. Each remainder was integrated separately. The total in each column is zero to all orders by (5)–(6).

| Torus | Second derivative, square | Mixed fourth derivative, square | Remainder in each case |
|---|---|---|---|
| $1\times1$ | $(1,-1/2,11/24)$ | $(2,-1,11/12)$ | negative of the displayed triple |
| $2\times1$ | $(1,0,3/8)$ | $(2,0,3/4)$ | negative of the displayed triple |
| $1\times1\times1$ | $(1,-5/12,61/48)$ | $(2,-1/6,149/72)$ | negative of the displayed triple |

**Proved and exact computation.** Take $V=e_3$, $h=0$, $\beta=1$ on one cell. Here $f=1-2L$, $Cf=4kL$, and $C\sigma_C=4L(L-2k^2)-2L$. At $U=e_1$ the pair (square, remainder) in (6) is $(0,4)$. At $U=(3e_1+4e_3)/5$ it is $(6272/15625,-2556/625)$. The sum itself changes sign. Both inequalities persist on open sets.

**Proved, Haar-preserving control.** On the $2\times1$ torus condition on noncollinear $\operatorname{Im}V,\operatorname{Im}W$ and choose two fixed orthonormal left axes, $a=\widehat{\operatorname{Im}V}$ and $b$ along the projection of $\operatorname{Im}W$ onto $a^\perp$. The exceptional spectator set has Haar measure zero. These conditional translations descend by equivariance and have $j=0$. Their bracket is a left translation with axis $\pm2a\times b$, perpendicular to $\operatorname{Im}W$. The mixed logarithm term again vanishes since the double $a$ bracket is proportional to $b$. Conditional on the spectators the variable part of $f$ is $d\,\xi$, where $d=|\operatorname{Im}V||\operatorname{Im}W|$ and $\xi$ is the component of $\operatorname{Ad}_U a$ along $\widehat{\operatorname{Im}W}$. This unit vector is uniform on $S^2$ before Wilson weighting. The bracket rotates it at speed four. Thus $C^2 f=-16d\,\xi$, whereas $(Cf)^2=16d^2\eta^2$ for a component $\eta$ perpendicular to the axis defining $\xi$. The terms of (6) are $32\beta^2 d^2\eta^2$ and $-32\beta d\,\xi$. The second changes sign. Their weighted integrals cancel directly by integrating $\partial_\xi[(1-\xi^2)e^{\beta d\xi}]$ from $-1$ to $1$, using $\mathbb E[\eta^2\mid\xi]=(1-\xi^2)/2$. The integrated square begins with $6\beta^2$ since $\mathbb E[d^2]=(3/4)^2$. These axes differ from those in the table.

### 3. The physical path and an intrinsic obstruction

**Proved.** On an oriented twist stack $\Sigma$ representing a nontrivial center cocycle, put $g_p(\theta)=\exp(\epsilon_p\theta X)$ on the stack and $1$ elsewhere, with $|X|=1$ and $\epsilon_p=\pm1$ the orientation. Use $Z_\theta=\int\exp(F_\theta)dU$ with $F_\theta=\sum_p b_p\tau(P_pg_p(\theta))$. The endpoints $\theta=0,\pi$ are the ordinary and center-flipped Wilson actions. Intermediate insertions require a choice of color frame. One precise prescription is to fix the external axes in vertex frames upstairs and average the **Boltzmann weight** over all vertex gauges to obtain its density on the quotient. Haar invariance gives the same $Z_\theta$. Axes at a common base vertex must be averaged together. Parallel transport of axes or gauge fixing can define other interpolations and must be specified separately.

Put $Y=\partial_\theta F_\theta$, $D=\partial_\theta^2 F_\theta=-\sum_{p\in\Sigma} b_p\tau(P_p g_p(\theta))$. Since $Y'=D$ and $D'=-Y$,
$$
 Z_\theta'/Z_\theta=\langle Y\rangle_\theta,\quad
 Z_\theta''/Z_\theta=\langle Y^2+D\rangle_\theta,\quad
 Z_\theta^{(4)}/Z_\theta=\langle Y^4+6Y^2D+3D^2-4Y^2-D\rangle_\theta . \tag{7}
$$
Constant conjugation reversing $X$ gives evenness and hence vanishing odd derivatives at $0$ and $\pi$ by periodicity. This is a symmetry identity. At any $\theta$, (2) controls link variations of the entire background action. It also relates mixed link and angular derivatives when differentiated in $\theta$. It supplies no value for a pure angular derivative at a general angle. Indeed multiplying the background weight by a scalar function of $\theta$ preserves every normalized link Ward identity at fixed $\theta$. The Wilson normalization and the actual stack observable enter (7) separately.

**Proved, one-cell obstruction.** For $P=[U,V]_g$, write $Z(g)=\int e^{\beta\tau(Pg)}dU\,dV$. For the irreducible $SU(2)$ representation $D_m$ with highest weight $m$, let $d_m=m+1$ and $\chi_m$ be its dimension and character. Averaging the conjugate of $D_m(V)$ over $U$ gives $\chi_m(V)I/d_m$ by Schur averaging. Orthogonality of matrix entries then gives $\int D_m(P)dU\,dV=I/d_m^2$. Expand $e^{\beta\tau}=\sum_m c_m(\beta)\chi_m$. All $c_m$ are positive for $\beta>0$. Indeed $\tau^n=2^{-n}\chi_1^n$, and multiplication by $\chi_1$ steps from $m$ to $m+1$ and, for $m>0$, to $m-1$. This recurrence also follows by multiplying the finite weight sums for the characters. The term $n=m$ suffices for strict positivity. Consequently
$$
 Z(e^{\theta X})=\sum_{m\ge0}\frac{c_m}{d_m^2}
              \sum_{j=0}^m e^{i(m-2j)\theta}.
 \tag{8}
$$
At power $n$ the weights have magnitude at most $n$ and the tensor product has dimension $2^n$. Thus four angular derivatives are dominated by $\sum_n n^4\beta^n/n!$. The second derivative at zero is strictly negative by the sum of squared weights with its minus sign. The fourth is strictly positive by the sum of fourth powers. Also
$$
 Z(1)-Z(-1)=2\sum_{m\ {\rm odd}}c_m/d_m>0 .
$$
The linear-in-$\beta$ part of $Z(e^{\theta X})$ is $\beta\cos\theta/4$. A separate direct Haar calculation below gives the same coefficient and the strict endpoint inequality.

This proves two obstructions. Locally $g\mapsto Z(g)$ has zero gradient and a strictly negative definite Hessian at $1$ by (8) and conjugation invariance. Every smooth deterministic one-face source path with nonzero initial velocity has strictly negative second derivative there, whatever its acceleration. In particular an identity of the N1 form cannot replace it by a **deterministic** residual starting in degree two on this torus. Such a residual changes $Z$ only in degree four or higher. Geometrically $d(UVU^{-1}V^{-1})=0$ at $(1,1)$, so a smooth link lift cannot reproduce a nonzero deterministic plaquette velocity there even before integration. Globally every Jacobian-corrected link pullback has constant mass. The unequal endpoint masses exclude **every** such interpolation between the physical endpoint densities, including one with zero initial speed. Both integral obstructions survive discarding Haar-null singular orbits. A configuration-dependent residual with a nonzero averaged acceleration, as allowed in (2), evades the deterministic residual test. Estimating it is a separate problem.

**Proved, all finite two-dimensional tori.** There is a stronger obstruction to the gradient step in N1. Allow a deterministic right insertion $g_p$ at each positive face, with $b_p>0$. There is precisely one such face based at each vertex. Averaging the independent vertex frames in the integral therefore replaces each $\chi_m(P_p g_p)$ by $\chi_m(P_p)\chi_m(g_p)/d_m$. Expand each face weight as in (8). Integration of the two oppositely oriented occurrences of each link forces the two incident representation labels to agree by matrix-entry orthogonality and gives a factor $1/d_m$. The remaining contractions identify the corner indices around each vertex, leaving one free index and hence a factor $d_m$ per vertex. This also counts the self-identifications in a cell of width one. Connectedness forces a common label. Since $V-E=-|\Sigma_{\rm all}|$ on the torus, the result for all faces $\Sigma_{\rm all}$ is
$$
 Z(\{g_p\})=\sum_m w_m\prod_p\frac{\chi_m(g_p)}{d_m},
 \qquad w_m=\prod_p\frac{c_m(b_p)}{d_m}>0 .
$$
The finite character weights have zero first moment and second moment $m(m+2)/3$. For arbitrary tangent colors $v_p$ the unnormalized Hessian at the identity background is therefore
$$
 D^2 Z[v,v]=-\left(\sum_m w_m\,\frac{m(m+2)}{3}\right)\sum_p |v_p|^2 . \tag{8a}
$$
All off-diagonal blocks vanish. In the independent vertex frames, every nonzero deterministic face direction, including a nonzero ordinary link coboundary, has strictly negative curvature. In the common tree frame on the two-face torus, by contrast, $Z(g_1,g_2)=Z(g_1g_2,1)$, so the opposite pair is exactly null. The cross-family review also gives exact row coboundaries on a comb tree. For instance on $2\times1$ the opposite-sign pair $(X,-X)$ is the coboundary of an insertion on a single vertical link (up to the chosen sign). At equal coupling and $|X|=1$ its curvature starts at $-\beta^2/8$. Indeed $c_1(\beta)=\beta/2+O(\beta^3)$. A direct Haar calculation in the record gives $-1/16$ for the degree-two coefficient of each diagonal entry. This excludes the deterministic gradient invariance of N1 (2.6) even for a direction with zero total flux. The nonlinear, configuration-dependent link lifts in (1) still obey (2). For $F$ faces and $b_p\le\beta$, the normalized scalar curvature in (8a) is bounded by $C(\beta)q(\beta)^{F-1}$ with $q(\beta)<1$, by the character estimate in the cross-family review. If one face has zero coupling, all nontrivial common character weights vanish. An approximate identity with a volume-dependent error remains possible.

The same zero-flux counterexample embeds in four dimensions if weakened plaquette couplings are allowed. Retain positive couplings only on a periodic two-dimensional sheet and integrate the unused links against probability Haar. The sheet partition function and (8a) are unchanged. For any fixed nonzero sheet coboundary, extend its underlying link cochain by zero. The external face tangent is its ordinary coboundary on the full lattice. Its curvature remains strictly negative for all sufficiently small positive couplings on the deleted faces, by continuity of the finite integral and its derivatives. This excludes a deterministic gradient Ward relation uniform over those weakenings. The small outside-coupling neighborhood can depend on the box and direction. This embedding alone gives no isotropic four-dimensional curvature estimate. YM-G03c separately treats the isotropic four-dimensional Wilson action.

The endpoint obstruction concerns the physical **unnormalized** densities whose mass is the twist partition function. Normalizing both endpoints first would remove the quantity at issue.

### 4. A differential inequality for the real stack coupling

**Proved.** For the single modified temporal seam of YM-N09, let $M=|\Sigma|$, $X_\Sigma=\sum_{p\in\Sigma}\tau(P_p)$, and use the Wilson measure with the stack deleted as the reference for $Z(z)=Z(0)\mathbb E_0 e^{\beta z X_\Sigma}$. Here $Z(0)$ refers to deleted stack couplings. The physical untwisted coupling is $z=1$. Set $t_\pm=(Z(z)\pm Z(-z))/2$, $r=t_-/t_+$ and $\Delta=\log Z(z)-\log Z(-z)$. Direct differentiation gives
$$
 r'=\tfrac{\beta}{2}(1-r^2)(\langle X_\Sigma\rangle_z+
                         \langle X_\Sigma\rangle_{-z}),\qquad
 |r'|\le\beta M(1-r^2),\qquad \Delta=2\operatorname{artanh}r .   \tag{9}
$$
Convexity of $\log Z$ controls the difference of the two means. The sum in (9) requires information about the asymmetry of the deleted-stack distribution.

**Proved, positive coefficients.** Write $Z(z)=\sum_{j\ge0} a_j z^j$. For the Wilson seam with nonnegative other couplings and the ordinary common positive transfer step $T$ on the other time slices, **every** $a_j\ge0$, including the odd coefficients. Fix temporal gauge on the transfer step before projecting onto gauge invariants. The kinetic kernel is a product over spatial links of kernels with argument $u v^{-1}$. A coefficient of a selected link factor is a positive multiple of $\tau(uv^{-1})^l$. This is a positive semidefinite kernel, since it is the normalized character of a tensor power and hence a Gram kernel of representation matrices. Unselected factors $e^{b\tau(uv^{-1})}$ are sums of such kernels with nonnegative coefficients. Tensor products and sums over choices of degrees preserve positivity. Spatial Wilson factors sandwich the kinetic kernel by the same positive multiplication operator on each side. Temporal-link integration implements the gauge projector, equivalently compression to invariant states, which preserves positivity. Call the degree-$j$ transfer coefficient $K_j\ge0$. Then $a_j=\operatorname{Tr}(T^{n-1}K_j)\ge0$ since $T\ge0$. These traces can be obtained first for finite character sums and then by absolutely convergent kernel expansions on the compact links. The seam flip gives $C_kK_j=(-1)^j K_j$ by $T_{-z}=C_kT_z$. Thus the even and odd sums are the two physical sectors in this geometry.

Consequently $t_+$ and $t_-$ are absolutely monotone on $z\ge0$ (all their derivatives are nonnegative). For either nonzero sector the second derivative of $\log t_\pm$ in $\log z$ is the variance of $j$ with probabilities proportional to $a_j z^j$ on that parity. For $z>0$, $zt_-'\ge t_-$ since the least possible odd degree is one. The cosh representation of $t_+$ gives
$$
 0\le (\log t_+)' =
 \frac{\mathbb E_0[\beta X_\Sigma\,\sinh(\beta z X_\Sigma)]}
      {\mathbb E_0[\cosh(\beta z X_\Sigma)]}
 \le \beta M\tanh(\beta Mz).
$$
Together these yield a differential inequality stronger than the convexity assertion,
$$
 r'(z)\ \ge\ \big[z^{-1}-\beta M\tanh(\beta Mz)\big]\, r(z).       \tag{10}
$$
In particular $r$ increases strictly where $r>0$ and $(\beta Mz)\tanh(\beta Mz)<1$. Also $r(z)\cosh(\beta Mz)/z$ is nondecreasing. The explicit size factor gives no decay of the endpoint cost as the stack grows.

**Proved and exact computation, one-cell test.** Under product Haar let $u=\tau([U,V]_g)$. Given $v_0=\tau(V)$, conjugation by $U$ rotates $\operatorname{Im}V$ uniformly on its sphere. Thus $u$ is uniform on $[2v_0^2-1,1]$. Integrating the density $2\sqrt{1-v_0^2}/\pi$ of $v_0$ gives
$$
 p(u)=\frac{2}{\pi}\arcsin\sqrt{\frac{1+u}{2}}
      =\frac12+\frac{\arcsin u}{\pi},\qquad -1<u<1 .
$$
This increasing asymmetry also gives $Z(1)>Z(-1)$ for $\beta>0$ by pairing $u$ and $-u$ in the real-coupling integral. For $x=\beta z$, $t_+=\sinh x/x$ in Haar normalization, and
$$
 r=\frac{\int_{-1}^1 e^{xu}(2/\pi)\arcsin u\,du}
         {\int_{-1}^1 e^{xu}\,du}.
$$
Its derivative in $x$ is the covariance of $u$ and $(2/\pi)\arcsin u$ under the tilted uniform law. The two-copy formula for covariance gives strict positivity for every finite $x$. This proves strict monotonicity in the real coupling on this cell. The first four nonconstant Haar moments are $(1/4,1/3,5/32,1/5)$. Expanding the two sectors gives
$$
 r=x/4-x^3/64+O(x^5),\qquad \Delta=x/2-x^3/48+O(x^5).
$$
Both functions are strictly concave for sufficiently small positive $x$. This refutes convexity of either function even on a single positive seam. The moment integration and the independent tensor-power recursion agree exactly. Positivity of the two sector variances alone gives no sign for the difference of sector degree means that would prove $r'\ge0$ on arbitrary boxes.

### 5. Reproduction and sources

**Exact computation.** With `CARGO_TARGET_DIR` exported to an external build directory, run from the repository root.

```sh
cargo run --quiet --offline --locked --release --manifest-path docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03/Cargo.toml --bin ym-g03b
docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03b/run.sh
```

The first command produced [the complete stdout](../ledger/evidence/YM-G03b/exact.txt). The second regenerated it and checked it by `diff -u`. The [integration code](../ledger/evidence/YM-G03b/main.rs) polarizes the repeated link in each plaquette trace, including its second derivative. All products use exact rationals. The $U,W$ cubature checks every even monomial through degree six against independent sphere moments. Sign symmetry integrates the other monomials. The Taylor coefficients in the table have degree at most six in $U$, four in $W$, and four in the aligned spectator pair $(v_0,|\operatorname{Im}V|)$. Reversing the spectator axis fixes $B$ and negates $C$, leaving both tested derivatives invariant. Thus one may use a symmetric signed radius. Its square is $1-v_0^2$, and the even moments needed are fixed by $\mathbb E v_0^2=1/4$ and $\mathbb E v_0^4=1/8$. This supplies an exact quadrature at the stated orders.

A [second calculation](../ledger/evidence/YM-G03b/flow_check.rs) composes the four actual changes and their Jacobians in $\mathbb Q[s,t]/(s^3,t^3)$. It computes the oriented face words directly. At 72 link nodes on each torus and at $\beta=0,1,3/2$, the squared $st$ coefficient and the $s^2t^2$ log-density coefficient agree separately with (6), with the factorials as in that formula. The final line of the record records this check.

**Opened sources (protocol label *source-claims*).** The locators below identify the inputs. The proofs above use the stated finite-volume conventions.

- N1, *Exponential decay in two-dimensional classical O(n) models*, §2, pp. 4–7, (2.4)–(2.14), (2.20), and §3, (3.20). `openai/math@4eaee87:preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex:73`, especially lines 92–114, 161–230 and 285–290, and `build/sections/annulus.tex:350` at the same pin and paper directory. N1 bounds the external angular curvature by testing a Ward relation in spatial directions. Its external twist already has a nonconstant partition function.
- Strategy and equation concordance. `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/03-MASS-GAP-STRATEGY.md:98` and `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R01-n1-digest.md:25`.
- Orientation and preceding obstruction. `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/conventions.md:3` and `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-G03-gauge-fourth-variation-codex.md:164`, 196–237, 239–261. The straight covariant-coboundary test and the fourth plaquette-log coefficient belong to that packet.
- Real coupling and seam sectors. `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N09/design.md:9` and `mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-N09-codex-review.md:40`.
- Quaternion arithmetic and Haar moments. `mathphysics@63b204f:Rust/lie-groups/src/su2.rs:103` and `mathphysics@63b204f:Rust/qft-symbolics/src/sphere.rs:62`.

## Not done / not checked

**GAP:** An N1-type inequality would have to compare a physical stack response with a family of link responses, uniformly in the container size and background. Equations (3)–(6) give identities internal to link changes. Equation (10) gives a lower differential bound at a scale set by the number of seam plaquettes. An upper bound tending to zero for the positive endpoint cost, uniform under the program's admissible changes of coupling, remains open.

**GAP:** Global monotonicity of the sector ratio on general four-dimensional boxes is open in this calculation. The separate terms in the lattice table were computed through coupling degree two and their total exactly. The cube has three independent links at one vertex. Large-volume behavior, extension to blocked actions, and the implication for local gauge-invariant correlations were not checked. The new paper proofs await independent review.

## Questions for the strategist

**Speculation.** The comparison worth testing is whether the excess of the odd-sector mean insertion degree over the even-sector mean, weighted by their ratio, has a scale-small upper bound on a vortex container. Indeed $z r'=r(\mathbb E_{\rm odd}j-\mathbb E_{\rm even}j)$ wherever the odd sector is populated, by logarithmic differentiation of the two series. Such a bound with integrable control after division by $z$ would use information absent from positivity of the two transfer sectors. The further step from a twist estimate to an infrared bound for local correlations also enters my 5% assessment.

**Verdict.** Equation (8a) rules out the exact deterministic gradient Ward identity in independently averaged vertex frames at positive two-dimensional couplings, including the sheet embeddings with sufficiently weak outside couplings. The unequal one-cell endpoint masses obstruct implementing the physical twist solely by link pullbacks. N1 estimates an external twist curvature and does not require that implementation. Common-frame, approximate and configuration-dependent comparisons remain open.
