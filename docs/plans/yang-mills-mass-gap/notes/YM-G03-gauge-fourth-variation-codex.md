# YM-G03 — The gauge fourth variation

## Result

The O(3) calculations reproduce the second-variation Ward identity and N1
(2.10)–(2.12). On a single free bond the two second-order terms are separately
nonzero. On a three-bond path with two pinned endpoints the fourth variation
is nonzero and equals the sum of the two commutator Hessians.

For the plaquette twist in YM-G03, the change of link variables gives a
second-variation identity with an acceleration term. On the one-cell
two-dimensional torus the linear covariant coboundary has a strictly
negative second variation for every positive Wilson coupling on the gauge
quotient. The induced plaquette logarithm also has a nonzero mixed fourth
coefficient for the pattern $(a,b,a,b)$ at an explicit link configuration.
The quadratic Ward identity assumed in the packet fails for the linear
covariant coboundary.

## Labels

- **Proved** and **exact computation (reproduced)** for the O(3) identities
  and the two finite examples. The Rust integration checks exact
  coefficients through degree five in the coupling. The analytic
  evaluation below holds at every positive coupling.
- **Proved** for the local $SU(2)$ derivatives, the Ward identity for the
  nonlinear link-induced path, and the strict sign on the gauge quotient.
  **Exact computation** for the local derivative values, the rational
  Haar moment, and the mixed logarithm coefficient. This first derivation
  is pending independent review.

## Evidence

N1 is *Exponential decay in two-dimensional classical O(n) models*, §2,
pp. 4–6. The second-variation identity appears in the proof of Lemma 2.1.
Equations (2.10)–(2.12) concern the noncommuting change of spin variables,
the quadratic term of its residual logarithm, and the vanishing mixed
fourth derivative of that logarithm. The fourth derivative of the
partition ratio itself is (2.14). The relevant source file is
`openai/math@4eaee87548250b2682affda7d05d947c05554bae:preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex:73`,
with the Ward identity at lines 92–114 and the noncommuting calculation at
lines 161–230. The local source file matches the pinned Git blob.

From the repository root, run

```sh
docs/plans/yang-mills-mass-gap/ledger/evidence/YM-G03/run.sh
```

The command compares regenerated output with the
[exact receipt](../ledger/evidence/YM-G03/exact.txt). It uses the existing
Rust matrix, polynomial, rational, and sphere-moment implementations.
The coefficient of $\prod_{i\in I}t_i$ in the ring with $t_i^2=0$ is the
mixed derivative with the distinct labels in $I$. Every printed
integration coefficient is obtained from rational moments.

### 1. O(3) prerequisite

**Proved.** Write $a,b,c$ for cross product with the three coordinate
vectors, so that $[a,b]=c$. For $F$ zero at pinned sites, the change of
spin variables in N1 replaces $\exp(F_y-F_x)$ by
$$
 M_{xy}=\exp(F_x)\exp(F_y-F_x)\exp(-F_y).
$$
The substitution preserves the partition function, giving (2.10). The
degree-one term of $B_{xy}=\log M_{xy}$ vanishes and its degree-two term
is $[F_x,F_y]/2$, giving (2.11). For the pattern $(a,b,a,b)$, the labeled
fourth coefficient is fixed by conjugation by the half-turn about $a$
and by the half-turn about $b$. The fixed subspaces of these conjugations
in the real skew matrices intersect at zero, giving (2.12). For fields
with a common axis the same substitution gives $M_{xy}=I$. Two
derivatives give $0=\langle H_2+X^2\rangle$, where $X=DH$ in the
chosen direction.

**Proved and exact computation.** On the single free bond of coupling
$\beta$, the untwisted partition function is $Z=\sinh(\beta)/\beta$.
Rotational invariance and $\operatorname{tr}(a^2)=-2$ give
$$
 -\langle H_2\rangle=\langle X^2\rangle
 =\frac{2}{3}\beta\bigl(\coth\beta-\beta^{-1}\bigr).
$$
Both terms have nonzero magnitude for $\beta>0$. Their power series begin
with opposite coefficients $2/9$ and $-2/9$ at degree two. The Rust check
integrates each term separately and differentiates the whole partition
function.

**Proved and exact computation.** Orient a three-bond path from the first
pinned endpoint to the second, with both pins equal to the first coordinate
vector. The path embeds in the square lattice with all other bonds deleted.
A commutator requires adjacent free sites. On a tree with at most two bonds,
such a pair leaves at most one pin, and successive rotations of the free
spins remove all edge twists. The three-bond path permits a commutator
between free sites and a response between two pins.

At the free sites take $F_x=(t_1+t_3)a$ and $F_y=(t_2+t_4)b$. The two
outside residual matrices are identities. At the middle bond the four
cross-color second derivatives of $B$ are $c/2$ and the same-color ones
vanish. The mixed fourth derivative of the $11$ entry of $M$ is $-1/2$,
from the two pairings of quadratic coefficients in $\exp B$.

For a full-coupling evaluation, let $\mathcal Z(\rho)$ be the untwisted
path partition function with endpoint inner product $\rho$. Rotations
of the free spins put the product of edge matrices at the last endpoint.
The three kernels $s,s'\mapsto e^{\beta s\cdot s'}$ give
$$
 \mathcal Z(\rho)=\sum_{\ell\ge0}(2\ell+1)i_\ell(\beta)^3P_\ell(\rho),
 \qquad
 i_\ell(\beta)=\tfrac12\int_{-1}^1 e^{\beta z}P_\ell(z)\,dz .
$$
The zonal kernel $(2\ell+1)P_\ell(s\cdot s')$ is the projector onto
degree-$\ell$ spherical harmonics for probability sphere measure.
Rodrigues' formula and integration by parts give
$0<i_\ell(\beta)\le e^\beta\beta^\ell/(2^\ell\ell!)$, and convergence
after differentiating in $\rho$ follows from the polynomial bound on
$P_\ell'$ on $[-1,1]$. Since $P_\ell'(1)=\ell(\ell+1)/2$,
$$
 D_{1234}W(dF)=-\frac{\mathcal Z'(1)}{2\mathcal Z(1)}
 =2D^2W(c/2,c/2)<0
 \qquad(\beta>0).
$$
The Hessian acts at the middle bond. The direct spin-moment computation
compares all sixteen labeled coefficients on both sides of (2.10)
through coupling degree five and computes the paired Hessians separately.
It gives $D_{1234}W(dF)=-\beta^3/18+\beta^5/90+O(\beta^6)$.

### 2. Plaquette derivatives and the change of variables

Use the [plaquette conventions](conventions.md#plaquette-variations-in-ym-g03).
Write $P_p$ for the plaquette matrix and $u_p=\tau(P_p)$.

**Proved.** Put $H_k=D^kH(0)$ and $X=H_1$. For imaginary-quaternion
test fields $A_i$, polarization of $A^2=-|A|^2$, $A^3=-|A|^2A$,
and $A^4=|A|^4$ gives
$$
\begin{aligned}
 X(A_1)&=\sum_p b_p\tau(P_p A_1),\\
 H_2(A_1,A_2)&=-\sum_p b_p u_p(A_1\cdot A_2),\\
 H_3(A_1,A_2,A_3)
   &=-\tfrac13\sum_p b_p\tau\!\left(P_p\left[
   (A_1\cdot A_2)A_3+(A_1\cdot A_3)A_2+(A_2\cdot A_3)A_1\right]\right),\\
 H_4(A_1,A_2,A_3,A_4)
   &=\tfrac13\sum_p b_p u_p\big[
   (A_1\cdot A_2)(A_3\cdot A_4)+(A_1\cdot A_3)(A_2\cdot A_4)
   +(A_1\cdot A_4)(A_2\cdot A_3)\big].
\end{aligned}
$$
The fields in each summand are evaluated at $p$. For
$A_i=f_i e_{\alpha_i}$ with $\alpha=(a,b,a,b)$ and $a\ne b$, the only
potentially nonzero pair terms are $H_{13}$ and $H_{24}$. With $H_I$
denoting $H_{|I|}$ evaluated on the indicated labels and $X_i=X(A_i)$,
$$
\begin{aligned}
 H_{1234}&=\tfrac13\sum_p b_p u_p f_1f_2f_3f_4,\\
 D_{1234}W
   &=\left\langle
   X_1X_2X_3X_4+H_{13}X_2X_4+H_{24}X_1X_3+H_{13}H_{24}
   +\sum_{i=1}^4 X_i H_{\{1,2,3,4\}\setminus\{i\}}
   +H_{1234}\right\rangle .
\end{aligned}
$$
The terms of $D_{1234}W$ come from the set partitions of the labels
in the differentiation of $\exp H$. The trace check in the receipt
uses $P=(1,1,1,1)/2$, unit test amplitudes, and $b_p=1$.

**Proved.** For the Ward calculation take $b_p=\beta$, so the source
changes the full Wilson exponent. For a product-Haar-preserving link
deformation with plaquette word $P_p(t)$, define
$C_p(t)=\log(P_p^{-1}P_p(t))$. This is a configuration-dependent
field. Write $\mathcal W[C]=\langle\exp H(C(U))\rangle$ for the extension
to such fields. The exact change of variables gives
$\mathcal W[C(t)]=1$, and hence
$$
 0=\left\langle X(C')^2+H_2(C',C')+X(C'')\right\rangle . \tag{1}
$$

For a left insertion $\exp(tA_\ell)U_\ell$, let $L_j$ be the oriented
link in position $j$. Its left generator $A_j^\epsilon$ is $A_\ell$ in
the forward direction and $-\operatorname{Ad}_{U_\ell^{-1}}A_\ell$
in the reverse direction. Define
$Y_j=\operatorname{Ad}_{P_p^{-1}L_1\cdots L_{j-1}} A_j^\epsilon$.
Expansion of $P_p^{-1}P_p(t)=\prod_j\exp(tY_j)$ gives
$$
 C'_p=\sum_jY_j=(d_U A)_p,\qquad
 C''_p=\sum_{j<k}[Y_j,Y_k]. \tag{2}
$$
In two directions the mixed second derivative of $C_p$ is the
polarization of this commutator sum,
$$
 \tfrac12\sum_{j<k}
 ([Y_j^{(1)},Y_k^{(2)}]+[Y_j^{(2)},Y_k^{(1)}]).
$$
In general $d_U A$ depends on $U$, whereas the domain of the original
$W(B)$ consists of configuration-independent sources. Even with the
extension $\mathcal W$, eliminating the acceleration from (1)
requires an additional identity.

### 2.1. Counterexample on the gauge quotient

**Proved.** Consider the periodic lattice with one vertex and two loop
links $U,V$. Vertex gauge transformations act by simultaneous conjugation.
The quotient carries the pushforward of product Haar measure. Take the
slice $V=v_0+r e_3$, with $r=\sqrt{1-v_0^2}>0$, and use the fixed
generator $E=e_3$ there. Its covariant lift is $\operatorname{Im}V/r$.
The central values of $V$ have Haar measure zero. The remaining
conjugation freedom in the slice fixes $E$. Thus
$U(t)=\exp(tE)U,\ V(t)=V$ descends to the quotient and preserves the
reference measure by conditional Haar invariance. It changes the
invariant $\tau(U)$ for generic $U$, so it acts on physical link orbits.

Here $P=UVU^{-1}V^{-1}$ and $P(t)=\exp(tE)P\exp(-tE)$.
It follows that $C'=P^{-1}EP-E$ and $X(C')=0$ pointwise. The second
variation along the linear covariant coboundary is
$$
 \left.\frac{d^2}{dt^2}\mathcal W[t d_U A]\right|_{t=0}
 =-\beta\left\langle\tau(P)|P^{-1}EP-E|^2\right\rangle_\beta. \tag{3}
$$
The integrand descends to the gauge quotient.

Write $v=\operatorname{Im}V$, $w=\operatorname{Im}(UVU^{-1})$, and
$z=(v\cdot w)/r^2$. Under Haar measure conditional on $V$, $w$ is
uniform on the sphere of radius $r$, so $z$ is uniform on $[-1,1]$.
Quaternion multiplication gives $\tau(P)=v_0^2+r^2z$.
The vector part of $P$ perpendicular to $E$ is $v_0w_\perp-w\times v$,
with squared norm $r^2(1-z^2)$. Consequently
$|P^{-1}EP-E|^2=4r^2(1-z^2)$. In the Wilson integral, pair $z$ and
$-z$. The two factors $\tau(P)e^{\beta\tau(P)}$ sum to
$$
 2e^{\beta v_0^2}
 \big[v_0^2\cosh(\beta r^2z)+r^2z\sinh(\beta r^2z)\big].
$$
With the even factor $4r^2(1-z^2)$ and the positive partition
normalization, the expectation in (3) is strictly positive for every
$\beta>0$. At $\beta=0$ the normalized Haar moment is
$\tfrac83\langle v_0^2(1-v_0^2)\rangle_0=1/3$. The independent
Rust calculation uses $z=2(u_0^2+u_3^2)-1$ in the slice and integrates
polynomials over both $S^3$ Haar factors. Equation (3) begins with
$-\beta/3$. The acceleration term in (1) exactly cancels (3) along
the nonlinear link-induced path.

### 2.2. The mixed logarithm coefficient

**Proved and exact computation.** In a link deformation the induced
logarithm $C$ can have a nonzero mixed fourth coefficient. Take $U=1$,
$V=(3+4e_3)/5$, and deform $U$ by $\exp L$ with
$L=(t_1+t_3)e_1+(t_2+t_4)e_2$. Then
$C=\log(\exp L\,\exp(-\operatorname{Ad}_V L))$. For $J=L$ and
$K=-\operatorname{Ad}_V L$, the homogeneous fourth-degree
Baker–Campbell–Hausdorff term is
$-[K,[J,[J,K]]]/24=(J\cdot K)[J,K]/6$.
The adjoint rotation angle has cosine $-7/25$ and sine $24/25$.
Writing $L=u e_1+v e_2$, the fourth-degree term is
$\cos(\theta)\sin(\theta)(u^2+v^2)^2e_3/3$. Hence
$$
 D_{1234}C=-\frac{448}{625}e_3 .
$$
The Rust check expands the exponentials and logarithm directly.
This coefficient is fixed by the stabilizer of the example, which
rotates about $e_3$. The coefficient remains nonzero at nearby regular
orbits by continuity, using the slice with the transverse vector part
of $U$ along $e_1$ and approaching $U=1$ in that slice. The color
half-turns used in N1 also rotate the gauge background, so they provide
no cancellation at a fixed background.

## Not done / not checked

**GAP.** The linear covariant plaquette coboundary violates the
N1-type quadratic Ward identity required in item 2. The nonlinear
source path obeys (1), with an acceleration and, in general, a nonzero
mixed fourth coefficient. The calculation stops at this obstruction,
before the family square and remainder, the Phase B comparison, and
the power count. The sign of the complete fourth-order response
remains open.

## Resume here

A continuation requires a specified source family on the gauge quotient
with a valid Ward relation. For the full link-change path the higher
derivatives of (1) must retain the transport commutators. The one-cell
example tests any proposed elimination of those terms.

undecided (the linear covariant coboundary violates the required second-variation Ward identity)
