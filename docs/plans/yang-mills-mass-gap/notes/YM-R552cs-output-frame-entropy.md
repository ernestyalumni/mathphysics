# YM-R552cs. One-step output frame, localized information and the integrated past Hessian

## Result

The CL one-step loss is an actual conditional mutual information. Its
localizations admit an exact spatial chain rule and an approximate
entropy tensorization criterion. Conditioning on the outgoing temporal
connectors does not change the full loss, even for CL's raw earlier
probe. After this conditioning every input link has a common forward
staple. The local posterior comparison of R552cr then holds without
any spatial anchor restriction and with a smaller coefficient. The
remaining entropy tensorization is a property of the current slice
with the past integrated out. We give a Gaussian calibration, identify
its exact Wilson Hessian and give a short restricted-chart criterion.
A physical-size running-coupling estimate is open.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for
CL Sections 1–2, CM Section 1, CN Section 4, CQ, CH's normalized face
deletion consequence, and R552cr `13441d43e` Sections 2–4. This R552cr
citation denotes the earlier local score-overlap note. An independent
packet also named R552cr concerns conditioning on both ends of a
longer temporal slab. The two constructions have different pins.
The information and entropy inequalities in isolation are standard.

## Evidence

### 1. Exact localization of the loss

Use the actual CL periodic bridge, with starting slice \(C\), earlier
probe slice \(U\), current spatial slice \(X=Z_i\), and the adjacent
outgoing slice \(Y=Z_{i+1}\). The probe lies strictly before \(X\).
The full retained reveal list is bijective with \(U\); a retained
prefix or subset of terms below means the corresponding chain-rule
terms with the original histories \(R_j\). Write \(B=(Y,X_{S^c})\)
for a deterministic set \(S\) of current-slice links. At fixed
\(R_j,u\) use the two laws \(\mu,\nu\) of CL and density ratio
\(a(X)\). The likelihood ratio on \((X,Y)\) is still \(a(X)\), by
CL (2). Therefore, with \(a_B=E_\mu[a|B]\),
\[
 E_{\cal M}[g|B]=\frac{a_B-1}{1+\theta(a_B-1)}.
\]
The CL integrated square identity applied first to the entire current
slice and then to \(B\) gives
\[
 W_i^Y(S)=\sum_j I(U_j;X_S\mid R_j,Y,X_{S^c}),\qquad
 L_i=\sum_j I(U_j;X\mid R_j,Y).                         \tag{1}
\]
In particular for the entire reveal list, writing \(H=(C,Y)\),
\[
 W_i^Y(S)=I(U;X_S\mid H,X_{S^c}),\quad L_i=I(U;X\mid H).
\]
All conditional mutual informations here are averaged over actual
pins, with the original periodic law. The same identity holds for
an arbitrary additional future observation in the base if the
current-slice likelihood ratio still describes the joint marginal.
There is no such general identity for the full exterior \(O\),
which contains the probe itself.

For a partition of the input links into blocks \(S_1,\ldots,S_m\),
\[
 I(U;X|H)=\sum_a I(U;X_{S_a}|H,X_{<a}).                   \tag{2}
\]
To replace the prefix by the full outside, the exact discrepancy at
block \(A=X_{S_a}\) is
\[
 I(U;A|H')-I(U;A|H',B)
       =I(A;B|H')-I(A;B|H',U),                            \tag{3}
\]
where \(H'=(H,X_{<a})\), \(B=X_{>a}\). Both terms on the right
are genuine spatial conditional informations. For a two-block
overlapped bisection of \(S\), let \(A,B\) denote the exclusive
parts and \(Z\) the overlap (all stand for their variables). With
\(H'=(C,Y,X_{S^c})\), the analogous exact discrepancy is
\[
 I(U;A,B,Z|H')-I(U;A,Z|H',B)-I(U;B,Z|H',A)
  = I(A;B|H')-I(A;B|H',U)-I(U;Z|H',A,B).                 \tag{4}
\]
Thus small prior exclusive-piece dependence suffices for additive
localization. It is the prior with the other temporal arc integrated
out, rather than the prior given the full exterior, that is needed.

A multiplicative sufficient condition is approximate tensorization
of entropy for \(\pi_H={\cal L}(X|H)\). For nonnegative \(f\) write
\(\operatorname{Ent}_\pi f=E_\pi[f\log(f/E_\pi f)]\). Suppose
\[
 \operatorname{Ent}_{\pi_H} f\le K\sum_a
       E_{\pi_H}\operatorname{Ent}_{\pi_H(\cdot|X_{S_a^c})} f . \tag{5}
\]
Apply (5) to the posterior density of \(X\) at each probe \(U_j=u\),
conditional on \(R_j,Y\). The entropy losses, integrated over this
probe with its law given \(R_j,Y\), equal the conditional mutual
informations in (1). Thus \(L_i\le K\sum_a W_i^Y(S_a)\) when (5)
holds for these priors. For the full list one can instead work with
\(\pi_H\) at \(H=(C,Y)\) and the full probe. This also specifies
which prior is required for a localized entropy proof. The full
exterior specification of CQ by itself gives neither (3) nor (5).

### 2. One adjacent output frame is free

Let \(T=(T_v)\) be the temporal connectors from \(X\) to its adjacent
\(Y\), oriented forward in time. Gauge rotations \(\Omega_v\) at
current-slice vertices act by
\[
 T_v\mapsto\Omega_v T_v,\qquad x_{vw}\mapsto
                               \Omega_v x_{vw}\Omega_w^{-1}.
\]
They leave \(C,Y,U\), and each \(R_j\) unchanged. This uses strict
separation from the earlier probe slice, and works for its arbitrary
raw coordinates, not only invariant observables. It also holds at
arbitrary aligned current/output cuts with a single fine step between
them. By gauge invariance the conditional distribution of \(T\)
given \((C,Y,U)\), or \((R_j,Y,U_j)\), is independent product Haar:
left translation in each component leaves its conditional law
unchanged. One can see this without choosing exceptional-pin versions
by integrating each invariant identity against all tests of the
fixed conditioning variables. Conditioning on the whole current
slice instead separates the past probe from the outgoing connectors
by the actual Wilson Markov decomposition at both \(C\) and \(X\).
Consequently
\[
 I(U;T|C,Y)=I(U;T|C,Y,X)=0,\qquad
 I(U;X|C,Y,T)=L_i.                                       \tag{6}
\]
The same chain identity holds term by term with \((R_j,U_j)\).
For a local set define
\[
 W_i^T(S)=\left\langle E_{\cal M}\operatorname{Var}
                              (g|Y,T,X_{S^c})\right\rangle.
\]
The ratio on \((X,Y,T)\) is \(a(X)\). In the full-list notation the
chain rule gives
\[
 W_i^Y(S)=W_i^T(S)+I(U;T|C,Y,X_{S^c}),\qquad
 W_i^T(\mathrm{all})=L_i.                                \tag{7}
\]
The analogous statements hold for any retained chain-rule sum.
Equation (5) can therefore be sought for the prior with both \(Y,T\)
fixed instead of the original prior with only \(Y\) fixed.

Use \(\Omega_v=T_v^{-1}\) to express the current links as
\(\widetilde x_{vw}=T_v^{-1}x_{vw}T_w\). The outgoing connectors
are then identities. The conditional law of the transported current
slice and the earlier probe is independent of the realized \(T\),
by the same gauge invariance, since this transformation itself fixes
all earlier probe coordinates and both fixed slices. The likelihood
score in the current slice is invariant under these rotations, also
by the conditional-law identity. The coordinatewise change of
variables preserves the full loss in (6) and the conditioned
local forms \(W_i^T(S)\). The unconditioned local term \(W_i^Y(S)\)
in (7) is in the original raw variables and need not be invariant
when the outgoing frame is subsequently forgotten.
This argument is specific to one free endpoint of the connectors.
It does not assert independence for a product of connectors between
two fixed endpoints of a longer slab. It does not extend (6) to
arbitrary observations at the current vertices.

### 3. Local posterior return without spatial anchors

In R552cr (2)–(5) replace the base by \(B=(Y,T,X_{S^c})\).
For every link of \(S\), the forward temporal staple \(s_e\) is now
common to both conditional input copies. Only the backward staple
\(r_e\) is additional exterior data. The conditional input density
given that data is the ordinary Wilson density with a fixed spatial
potential, fixed forward field and the linear term \(\beta r\cdot x\).
The posterior of \(r\) at \(x\) is an exponential family with that
linear term, after cancellation of the common potential. Denote its
mean by \(\bar r_x=x+e_x\). R552cr (3) and exact symmetrized relative
entropy give
\[
 -\log {\cal K}_B(x,x')\le \tfrac{\beta}{2}
            (x-x')\cdot(\bar r_x-\bar r_{x'})
 \le \beta\|x-x'\|^2+\tfrac\beta4(\|e_x\|^2+\|e_{x'}\|^2). \tag{8}
\]
The factor \(\beta\) is already included in the symmetrized relative
entropy. For arbitrary \(S\), including the entire slice, the common
forward staple now supplies
\[
 \|x-x'\|^2\le2\sum_{e\in S}(|x_e-s_e|^2+|x'_e-s_e|^2),\quad
 \|e_x\|^2\le E_{r|x,B}\sum_{e\in S}|r_e-x_e|^2 .
\]
These are ordinary temporal plaquette chords, including on the
original unfixed lattice. Equation (1) of R552cr applies unchanged
to this base, because the likelihood ratio on the enlarged marginal
is still \(a(X)\). Normalize the squared-score-difference pair law
by \(2W\), where \(W=W_i^T(S)>0\), and put
\[
 H_* = \frac{M(10+288\beta)L_\beta}{2W},\qquad L_\beta=e^\beta/c(\beta)
\]
with \(c(\beta)=\int_{S^3}e^{\beta x_0}dx\).
The normalized CH deletion bound gives the actual tail
\(\Pr(\beta|U_p-1|^2>t)\le L_\beta e^{-t/2}\). The pair bound and
a tail integral majorized by \(\min(1,H_*e^{-t/2})\) give a mean
scaled face cost at most \(2(1+\log^+H_*)\) for either copy. The
posterior averages in (8) obey the same estimate by completing
each copy conditionally on its own input and base. Thus (8) has
mean cost at most \(9|S|(1+\log^+H_*)\) in this pair law. Jensen's
inequality in the exact variance return representation gives
\[
 W_i^O(S)\ge W_i^T(S)
               \exp[-9|S|(1+\log^+H_*)].                   \tag{9}
\]
For \(W=0\) the lower bound is zero. This removes the anchor
restriction of R552cr and retains a multiplicative estimate for
arbitrarily small localized losses. The constant still deteriorates
exponentially in the size of the block. A coarse alternative is
\({\cal K}_B\ge e^{-4\beta|S|}\), since the oscillation in the
posterior log likelihood ratio is at most
\(\beta\sum_e 2|x_e-x'_e|\le4\beta|S|\). The posterior ratio integrates
to one, so its minimum is at least the exponential of minus this
oscillation. This gives \(W_i^O(S)\ge e^{-4\beta|S|}W_i^T(S)\).

### 4. Existing entropy bounds and their scale

For the full finite pinned Wilson graph at very small \(\beta\),
the criterion of Caputo, Menz and Tetali, *Approximate tensorization
of entropy at high temperature*, Ann. Fac. Sci. Toulouse 24 (2015),
Theorem 2.1 and (2.1)–(2.2), doi:10.5802/afst.1460, applies to a
finite Haar-cell discretization. Each free link has at most eighteen
neighbors sharing a face in the ordinary lattice of side lengths
at least four; a pair shares at most one face. Changing the neighbor
changes the one-link conditional density by a ratio in
\([e^{-4\beta},e^{4\beta}]\). Thus their coefficients obey
\[\begin{split}
 \gamma+\kappa &\le 18(e^{8\beta}-1)
       +9(e^{4\beta}-e^{-4\beta})e^{8\beta}\\
 &\le27 e^{4\beta}(e^{8\beta}-1).
\end{split}\]
For \(\beta\le1/400\) the right side is bounded by
\(2700/4851<3/5\), using \(e^x\le(1-x)^{-1}\).
Theorem 2.1 yields \(K\le5/2\) uniformly in arbitrary fixed link
pins. The finite positive discretizations are ergodic. The continuous
one-link inequality for bounded continuous positive tests follows
by refining the product partition of Haar and evaluating the smooth
Wilson density at representatives, with all fixed pins kept exactly.
For each finite graph the integrals and conditional entropies converge
uniformly in the outside variables by uniform continuity and the
positive minimum of the density; bounded positive probe likelihoods
of CL are continuous. Marginalizing free variables preserves this
inequality for the remaining variables: the full conditional entropy
for any omitted variable vanishes for a test of the retained ones,
and conditioning the other variables more finely only decreases
the averaged conditional entropy, by convexity of \(x\log x\).
This proves (5) in the output frame at this high temperature, using
single links. It is a fixed-size strong-coupling calibration and is
far from the increasing Wilson coupling.

At arbitrary \(\beta\) a product-perturbation bound is finite but
useless for physical scaling. On a spatial \(n^3\) slice at most
\(9n^3\) Wilson faces touch its spatial links (three spatial
plaquettes per site and six temporal plaquettes per site).
Integrating other variables with all pins fixed shows that the
marginal density has maximum/minimum ratio at most
\(\exp(18\beta n^3)\). To see the resulting (5), use the variational
formula \(\operatorname{Ent}_\pi f=\inf_c E_\pi[f\log(f/c)-f+c]\),
whose integrand is nonnegative and whose conditional analogue
allows \(c\) to depend on the outside. Compare both infima to product
Haar and apply product entropy tensorization. The constant is at most
the indicated maximum/minimum ratio. Likewise a spatial cut extended
through the whole unobserved past arc can be decoupled by deleting
its crossed plaquettes. Given the endpoint and all other fixed pins,
the log density ratio against the corresponding independent spatial
parts is bounded above by \(2\beta\) times the number of deleted faces.
Marginalizing and minimizing relative entropy over product laws
gives the same upper bound on the exclusive-piece mutual information
in (3) or (4). For a macroscopic temporal arc this price includes
all time layers along the spatial interface. It does not yield a
small defect at a fixed physical cut or an entropy constant bounded
by an acceptable power of the lattice spacing.

### 5. Gaussian bridge calibration

A scalar nearest-neighbor Gaussian temporal bridge with fixed earlier
endpoint and adjacent output has current precision \(\beta A\), where
\(I+H_{\rm sp}\le A\le2I+H_{\rm sp}\). Here \(H_{\rm sp}\) is the
nonnegative spatial stiffness, with diagonal \(6+m_0^2\) for a scalar
of lattice mass \(m_0\) on the periodic three-dimensional slice.
The forward temporal quadratic contributes \(I\), the past arc
contributes a nonnegative Schur complement bounded above by \(I\):
minimize its quadratic over the earlier free variations, and use
zero for all their variations as a trial. Thus
\(\lambda_{\min}(A)\ge1\) and \(\max_e A_{ee}\le8+m_0^2\).
This conditional Gaussian example has (5) for any probe, with
\(K\le8+m_0^2\), even at zero mass. One proof follows. Whiten the
conditional Gaussian. The expectation fixing every input coordinate
but one is then Gaussian expectation along the unit vector
\(u_e=A^{1/2}e/\sqrt{A_{ee}}\). Write \(P_e=I-u_eu_e^T\), and
\(\sum_e u_eu_e^T\ge\kappa I\) with
\(\kappa=\lambda_{\min}(A)/\max_e A_{ee}\). The Ornstein–Uhlenbeck
flow commutes with each of these conditional expectations. At any
time, conditional Cauchy–Schwarz gives the relative Fisher bound
\(I(E_e f)\le E[|P_e\nabla f|^2/f]\). Integrate the Fisher
representation of entropy along the flow and sum. This gives
\(\sum_e\operatorname{Ent}(E_e f)\le(m-\kappa)\operatorname{Ent}f\)
for \(m\) coordinates, proving (5) by the entropy chain rule.
Approximation by positive smooth densities extends the inequality.
See also Ascolani, Lavenant and Zanella, *Entropy contraction of the
Gibbs sampler under log-concavity*, arXiv:2410.00858, Theorem 3.1
and Lemma 3.10, for the established Gaussian constant.
The fixed forward endpoint is fundamental to this comparison. The
unconditioned near-massless spatial Gaussian prior provides a scale
obstruction. On a Dirichlet cube with mesh \(a\) and fixed physical
side, take its Gaussian precision \(A=H_{\rm sp}+m_0^2 I\), where
\(m_0=O(a)\), a unit lowest eigenvector \(v\), and eigenvalue
\(\lambda\asymp a^2\). Let an earlier abstract probe be
\(U=\sqrt\lambda\,v\cdot X+\zeta\) with independent variance-one
Gaussian noise. Then \(I(U;X)=\tfrac12\log 2\). For any spatial block
\(S\) of side at most \(b\) mesh units,
\[
 I(U;X_S|X_{S^c})=\tfrac12\log(1+\lambda v_S^TA_{SS}^{-1}v_S)
                         \le C\lambda b^2\|v_S\|^2 .
\]
The compressed precision on such a block has Dirichlet stiffness,
whose inverse norm is \(O(b^2)\), including blocks intersecting the
cube boundary. For a partition into these blocks the total local
information tends to zero if \(ab\to0\). This shows why conditioning
on an actual adjacent output, and proving something about the
resulting conditional prior, matters. This particular obstruction
uses a Gaussian prior without the fixed adjacent temporal output.

### 6. Actual Wilson integrated-past Hessian

For fixed \(C,Y,T\) in the output frame, the effective density of
current links against Haar has a known forward-face factor and known
spatial factor. Integrating the past proper arc gives the remaining
factor
\[
 Z_{\rm past}(x)=\int\exp[\beta\sum_e x_e\cdot r_e]\,d\pi_C(r).
\]
Here \(r_e\) is the backward staple on the past arc (transported to
the same frame), and \(\pi_C\) is a finite positive measure independent
of \(x\). No past link has been fixed apart from \(C\) in this
expression. If a probe history is fixed, its extra restrictions can
be incorporated in \(\pi_C\), since they precede the current slice.
In the output-centered chart \(x_e=q(z_e)Y_e\),
\(q(z)=(s(z),z)\), \(s(z)=\sqrt{1-|z|^2}>0\), denote its Jacobian
by \(J\). The forward contribution to the negative log is
\(\beta\sum_e(1-s_e(z))\), the chart Haar contribution is
\(\sum_e\log s_e(z)\), and the past contribution is
\(-\log Z_{\rm past}\). Differentiating under the finite integral
in the compact group gives the exact past Hessian
\[
 -\beta\sum_e E_{r|x}[r_e]\cdot D^2x_e
          -\beta^2J^T\operatorname{Cov}_{r|x}(r)J .         \tag{10}
\]
The first term and the forward contribution together equal the block
matrix
\[ \beta\operatorname{diag}_e[(1+m_e)D_e],\quad
 D_e=I/s_e+z_ez_e^T/s_e^3,\quad
 m_e= E_{r|x}[(r_eY_e^{-1})_0].                         \tag{11}
\]
In particular the covariance term in (10) has a negative sign. It
can be collective even when every single backward face has a sharp
chord distribution. A useful sufficient chart gate would be
\(\inf_e m_e\ge m_*\) and
\(\beta\|J^T\operatorname{Cov}(r)J\|\le1+m_*-\gamma\),
with uniformly positive \(\gamma\) after paying the spatial and Haar
Hessian errors. This would yield a lower Hessian of order \(\beta\)
and an upper Hessian of order \(\beta\) on a bounded chart. The
spatial plaquette term has a Hessian lower bound
\(-C\beta(b+d)I\) on a chart of radius \(b\) about a reference of
maximum spatial plaquette chord \(d\): at the reference each squared
chord has a positive Jacobian-square term and a remaining Hessian
bounded in absolute value by the chord times a fixed constant; the
same argument holds throughout the chart with chord at most \(d+4Cb\).
Each row touches a bounded number of links. The Haar term has a
bounded Hessian on \(b\le1/2\). Neither the uniform covariance gate
nor a weighted defective version follows from CQ's full conditional
spatial argument.

### 7. A sufficient short-slab chart, with exact temporal convexity

There is a deterministic calibration of (10) when the past integrated
out is itself restricted to a short common chart. Consider temporal
connectors fixed to identities in a common transport frame on a slab
of \(h\) fine steps ending at a known fixed output. At each spatial link use
the fixed output link itself as the hemisphere reference for all time
layers, with chart coordinates \(z,w\). The temporal Wilson chord is exactly
\[
 F(z,w)=1-s_zs_w-z\cdot w.
\]
With \(J_z=Dq(z)\) and arbitrary variations \(\xi,\eta\),
\[
 D^2F[(\xi,\eta)]^2
 =\left\|\sqrt{s_w/s_z}\,J_z\xi
                  -\sqrt{s_z/s_w}\,J_w\eta\right\|^2
 =s_zs_w\left\|J_z\xi/s_z-J_w\eta/s_w\right\|^2 .          \tag{12}
\]
The diagonal Hessians are \((s_w/s_z)J_z^TJ_z\) and
\((s_z/s_w)J_w^TJ_w\), the mixed one is \(-J_z^TJ_w\). Thus (12)
is positive semidefinite throughout the common hemisphere. Bounds
on \(s_z\) and the tangential identity component of \(J_z\) show
that its sum along the chain dominates \(c h^{-2}\sum\|\xi\|^2\):
telescope the transformed variations, zero at the fixed output,
and apply Cauchy–Schwarz along each path. Reserve half the terminal
face Hessian, which itself dominates \(I/2\) on the adjacent current
variation. The remaining half of the full time Hessian still gives
the chain lower bound with a smaller constant.

If the common chart has radius at most \(b\le1/2\) and reference
spatial chord at most \(d\), the spatial and Haar lower bounds in
Section 6 cost at most \(C\beta(b+d+\beta^{-1})\). If this is at most
the remaining chain lower bound, the joint chart negative log minus
\(\beta\|z_{\rm current}\|^2/4\) is convex. Integrate the previous
time layers over a product chart cube, keeping the specified earlier
end data fixed if needed. Prékopa's theorem applied after this
quadratic subtraction gives a terminal marginal Hessian at least
\(\beta I/2\). Its upper Hessian on the cube is at most \(C'\beta I\)
(\(\beta\ge1\)): differentiating the integral gives the mean current
diagonal-block Hessian minus a positive covariance matrix, and this
block of the joint action is local with bounded second derivatives.
Consequently the short restricted problem has a cut-independent
entropy constant by Section 8.

The smallness condition is of the order \(b+d+\beta^{-1}\lesssim
h^{-2}\). The assertion concerns a product restriction in a common
fixed transport frame. It does not establish entrance into the chart,
the weight of its complement, removal of an earlier endpoint, or
uniformity after conditioning on products of connectors between two
fixed ends. The transported raw probe may depend on those products.
Fixing the entire past arc in such a chart is not an acceptable
substitute for the actual one-step prior (10).

### 8. Entropy tensorization on a product chart

The following elementary adaptation of the log-concave Gibbs
sampler argument of Ascolani, Lavenant and Zanella, arXiv:2410.00858,
Theorem 3.1 (their Assumption B and (3.2)), addresses the restriction
to product cubes. On a product cube suppose a positive density
\(\pi\propto e^{-V}\) has \(\lambda I\le D^2V\le L I\), with
\(0<\lambda\le L\). For a smooth positive density \(\nu\), let
\(Q\) be the triangular monotone rearrangement from \(\nu\) to
\(\pi\), in a fixed ordering of the scalar coordinates. For each
coordinate block \(S_a\) let \(Q_a\) leave its complement unchanged
and interpolate only that block by \(t=\lambda/L\) toward \(Q\).
All these maps preserve the product cube. They are triangular with
positive diagonal derivatives (monotone in the changed coordinates
with fixed previous coordinates). They are invertible in the
interior by recursive inversion of the strictly increasing
one-coordinate map. Sum the block smoothness upper bounds, and use
strong convexity between \(x\) and \(Q(x)\). This gives
\[
 \sum_a V(Q_a x)\le (m-t)V(x)+tV(Qx).
\]
The step uses \(Lt^2\le t\lambda\). By concavity of the scalar
logarithm for each diagonal Jacobian entry,
\(\sum_a\log\det DQ_a(x)\ge t\log\det DQ(x)\).
The differential entropy change-of-variables formula then gives
\[
 \sum_a \operatorname{KL}((Q_a)_\#\nu\mid\pi)
                              \le(m-t)\operatorname{KL}(\nu\mid\pi).
\]
The exact conditional resampling of \(S_a\) under the target law
minimizes relative entropy among laws having the same outside
marginal. In particular its cost is at most the cost of
\((Q_a)_\#\nu\). Subtract the sum of costs from \(m\) times the
original cost and use the conditional entropy chain rule. This
proves (5) with \(K=L/\lambda\) on the cube, including blocks
consisting of three real coordinates of one SU(2) link. The proof
for smooth positive densities extends to the bounded positive
likelihoods needed here by approximation on the compact cube;
conditional expectation is a contraction in \(L^1\) and the entropy
integrands converge for uniformly bounded densities. This is a
restricted chart comparison; no global gluing or small-probability
cost has been paid.

## Not done / not checked

No numerical experiment or hardware run. The entropy constant in the
actual output-frame Wilson marginal at increasing coupling is unknown.
No uniform covariance estimate in (10), chart entrance, far-end
marginal comparison or weighted chart removal is established. Even a
block entropy localization must be budgeted with the block-size
exponential in (9) and the required cumulative temporal loss of CL.
The conditional return, approximate tensorization and Gaussian tests
do not establish the desired running-coupling sign or mass gap.

Paper sources checked: the published Caputo–Menz–Tetali PDF at the
cited theorem and coefficient definitions, and the Ascolani–Lavenant–Zanella
PDF at the cited theorem, assumption and Gaussian calibration. The
internal source statements were opened with `git show` at the pinned
prior and its ancestors. No model or numerical validation is claimed.
