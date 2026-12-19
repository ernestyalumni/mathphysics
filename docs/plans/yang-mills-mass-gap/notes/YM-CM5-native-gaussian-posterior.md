# YM-CM5. Exponential Gaussian posterior control for the native Min linearization

## Result and scope

Follow CM4 at `4a44b352a`, with the same November source pin
`c1bb5a5566b2bad9d593980d470439f815895317`.
On the residual root-tree coordinates, suppose the explicit
aligned flat Hessian lower bound \(\lambda_{\rm flat}>0\)
of CM4 (9) holds. The actual native Min/Best linear prediction
and the actual preceding flat quadratic action then give an
exponentially decaying inverse with explicit constants uniform
over lattice periods. This implies exponential covariance of
bounded local observables in the **linear Gaussian**
conditional law, as well as its fully observed posterior
linear score bound, uniformly in a linear observed field.

This is a new finite-mesh Gaussian conditional control and a
paper derivation pending independent-family review. It does not
establish the same bounds for the compact conditioned law.
It does not supply the coarse-law weak variance premise,
the probability of curvature-chart exits, or a physical mass
gap. No measurements or Lean replay.

## 1. The exact quadratic conditional comparison

Use the actual SU(2) Min/Best prediction derivative \(P\)
from CM4 (1)–(2), the root-tree coordinate subspace with
all its within-block tree links set to zero, and the actual
preceding representative's flat action Hessian \(K\) from
CM4 (6)–(7). Write \(\rho=\beta\,\mathrm{kernel.penalty}>0\).
The conditional quadratic form is
\[
                    H=K+\rho P^*P .
\]
By CM4, its restriction to the residual root-tree coordinates
has the uniform lower bound
\[
     H\ge\lambda I,\qquad \lambda=\lambda_{\rm flat}>0 .
\]
Let \(W\) be any prescribed real coarse one-cochain, with
all its positive bonds and colors retained. Define
\[
 d\Gamma_W(A)\ \propto\
   \exp\!\left(-\tfrac12\langle A,K A\rangle
              -\tfrac{\rho}{2}\|P A-W\|^2\right)\,dA           \tag{1}
\]
on the independent root-tree coordinates. The positive
combined form makes this an ordinary probability Gaussian
even if the prior quadratic form by itself has zero modes
or fails positivity. It is a linear conditional comparison
family, not an assertion that an arbitrary compact observed
field has such a chart. Its mean is \(H^{-1}\rho P^* W\) and
covariance \(\Sigma=H^{-1}\), independent of \(W\).

We bound the complete \(\Sigma\), including all off-diagonal
physical link and color coordinates of that gauge. Tree
variables are absent, not included as a spurious covariance
block.

## 2. Weighted rows of the flat Hessian

For any scalar coordinate pair, take distance to mean the
periodic max-distance between coordinate base sites, embedding
coarse bases into the fine lattice when a map connects the
two grids. For a rectangular matrix \(T\) put
\[
 \|T\|_\chi=\sup_i\sum_j |T_{ij}|e^{\chi d(i,j)},\qquad \chi>0 .
\]
Its absolute-weight norm is submultiplicative, by the
triangle inequality on this common distance. For symmetric
matrices it also bounds the ordinary Euclidean operator norm,
by the ordinary row/column sum estimate. Restricting rows and
columns to the root-tree coordinates never increases the
weighted row bound.

Use preceding-level path width \(\sigma\), regular support
exponent \(\kappa>0\), cover radius \(B\), scalar direct
coefficient \(c_{\rm dir}>0\), row budget \(C\), quadratic
loop budget \(\Lambda\), regular budget
\(\delta_{\rm reg}\) and threshold \(t_0\) as in CM4.
Put \(h_1=L(J+6)\), \(r=L(J+3)\), \(S_P=24r+L\) and
\[
       \chi=\min\{\sigma,\kappa/[4(2B+1)],1/(2h_1),1\}>0 .
                                                               \tag{2}
\]

### Path terms

At identity the linear curvature map is the oriented
plaquette coboundary \(d\), with actual color normalization
by `Gauge/Curvature.lean:75–94`. For one fixed color
each positive plaquette row has four links at base distance
at most 1, and each positive fine link appears in six
plaquettes in four dimensions. Thus
\(\|d\|_\chi\le4e^\chi,\ \|d^*\|_\chi\le6e^\chi\).
The direct Hessian contribution has weighted bound
\(24e^{2\chi}\beta c_{\rm dir}\).

The linear transported row map \(\mathcal T\) acts on the
plaquette curls and is scalar in the color index at identity:
`RG/PathActions.lean:24–43,137–145,174–177`.
Its length-weighted coefficient budget
(`PathActions.lean:160–163`) gives
\(\|\mathcal T\|_\chi\le C\) because each slot displacement
is at most its length and \(\chi\le\sigma\).
For a fixed input curl coordinate and any given output
orientation, each row coefficient contributes at its unique
translated anchor, if the slot has the matching input
orientation. Summing the possible six output face orientations
therefore gives \(\|\mathcal T^*\|_\chi\le6C\).
The weighted row-square Hessian bound is
\(144 e^{2\chi}\beta C^2\).

For each degree-two atom and its translated anchor, the
Hessian on curl coordinates has the two ordered slot
products, with the coefficients of `Atom.poly`.
For a specified row face, base and color, each such term
contributes at most once for each choice of that row slot,
because its translation is fixed by that row. The relative
base separation is at most the sum of the two path lengths.
The coefficient magnitude includes the full absolute color
sum. The length-weighted loop budget therefore bounds the
weighted Hessian on curls by \(2\Lambda\). Composing with
\(d,d^*\) gives \(48e^{2\chi}\Lambda\).
The cubic and quartic terms make zero flat Hessian, and
the path masks are inactive in the fixed finite all-good
neighborhood. Signed orientation transforms preserve all
coordinate distances and the row-norm bound, so the
same inequalities hold after the actual signed average
(`PathActions.lean:197–229`).

### Regular terms

At the identity first derivatives of each regular gauge-
invariant payload vanish by common SU(2) conjugation
invariance. The mixed exponential-coordinate Hessian at this
stationary point agrees with the ordered left derivatives of
`RG/Masks.lean:121–124`; a possible same-link commutator
correction multiplies a first derivative, which is zero.
For a term \(i\) of bound \(b_i\), choosing the two normalized
single-link/color directions in
`RG/Masks.lean:142–167` gives entry absolute bound
\(b_i/t_0^2\), when both links are internal to its support
\(X_i\), and zero otherwise.

Write \(s_i=\operatorname{coverNumber}(B,X_i)\).
The connected cover geometry of CM1 bounds
\[
 |X_i|\le s_i(2B+1)^4,\qquad
 \operatorname{diam}X_i\le(2B+1)s_i.
\]
A support therefore contains at most
\(12s_i(2B+1)^4\) scalar internal positive-link coordinates
(four axes, three colors). At fixed row coordinate with
base \(v\), if a regular term reads this coordinate and is
anchored at \(x\), then \(d(x,v)\le(2B+1)s_i\).
Using \(\chi\le\kappa/[4(2B+1)]\) from (2) and
\(\sup_{s\ge0}s e^{-\kappa s/2}=2/(e\kappa)\),
\[
 b_i s_i e^{\chi(2B+1)s_i}
 \le b_i e^{\kappa s_i}\frac{2}{e\kappa}
        e^{-\kappa d(x,v)/(4(2B+1))}.
\]
The anchor mass cap in `RG/Activities.lean:98–101\)
bounds the sum of the first factor at each \(x\) by
\(\delta_{\rm reg}\). Summing over anchors with the same
finite lattice-shell function \(W(\gamma)\) of CM4 (7)
gives the uniform actual regular Hessian row bound
\[
 M_R= \frac{12\,\delta_{\rm reg}}{t_0^2}
             (2B+1)^4\,\frac{2}{e\kappa}
                  W\!\left(\frac{\kappa}{4(2B+1)}\right).
                                                               \tag{3}
\]
Absolute derivative sums justified in CM4 apply here too.
The forced gas is locally 1 at identity and contributes
no term. Equation (3) does not estimate its derivatives
at a nonempty flag pattern.

### Observation part

Equation (1) of CM4 bounds the frame first derivative
coefficient row sum by \(12r\), since each difference of
two route integrals has total length at most \(12r\).
The actual prediction derivative (CM4 (2)) has row
absolute coefficient sum at most \(S_P=24r+L\).
It is color scalar at the flat identity, and its whole
link support lies within distance \(h_1=L(J+6)\) of the
embedded base of its coarse output bond
(`RG/Block.lean:31–37`). Thus
\(\|P\|_\chi\le S_P e^{\chi h_1}\).
A given fine base belongs to at most \((2J+13)^4\)
such radius-\(h_1\) coarse-base regions, each of four
positive coarse output orientations. Bounding each
entry by the coefficient row sum gives
\(\|P^*\|_\chi\le4(2J+13)^4 S_P e^{\chi h_1}\).
This is the exact flat map of the native Min frame,
not a coarse-path-only predictor.

Together the flat Hessian \(H\) has weighted bound
\[
 \boxed{\quad M_\chi=
     24e^{2\chi}\big[\beta c_{\rm dir}+6\beta C^2+2\Lambda\big]
      +M_R+4\rho(2J+13)^4S_P^2e^{2\chi h_1}.\quad}             \tag{4}
\]
The estimate applies to the restriction to the non-tree
coordinates. Its constants depend on the same fixed-level
native caps, not on the retained periods or torus volume.
The weighted matrix row norm (4) is an upper bound even
though the loop and regular Hessian contributions may not
be positive separately.

## 3. Uniform inverse decay

With \(\lambda>0\) as in §1 choose
\[
          \mu=\min\{\chi/2,\ \chi\lambda/(4M_\chi)\}>0.
\]
For any fixed coordinate \(j_0\) conjugate the matrix \(H\)
by the diagonal \(D_{ii}=\exp(\mu d(i,j_0))\).
Its difference from \(H\) has entries
\[
 H_{ij}\,[\exp(\mu(d(i,j_0)-d(j,j_0)))-1].
\]
The distance difference is at most \(d(i,j)\) in absolute
value, and \(\mu\le\chi/2\), so
\[
 |\exp(\mu(d(i,j_0)-d(j,j_0)))-1|
   \le \mu d(i,j)e^{\mu d(i,j)}
   \le \frac{2\mu}{e\chi}e^{\chi d(i,j)}.
\]
The last inequality follows by maximizing
\(r e^{-(\chi-\mu)r}\) on \(r\ge0\). Both the row and
column absolute sums of this perturbation are therefore
at most \(2\mu M_\chi/(e\chi)\le\lambda/(2e)<\lambda/2\),
using symmetry of the original \(H\). The ordinary Euclidean
operator norm has the same bound by the row/column test.
The inverse of the conjugated operator consequently has
norm at most \(2/\lambda\), by the resolvent identity or
geometric inverse series around the positive \(H\).
Setting \(j_0=j\) in the conjugated inverse entry proves
\[
                    |\Sigma_{ij}|
                  \le (2/\lambda)e^{-\mu d(i,j)}.              \tag{5}
\]
In addition \(H\le M_\chi I\), so
\(\Sigma\ge M_\chi^{-1}I\). Both bounds apply to all
non-tree physical tangent coordinates. No assumption of
translation covariance of the root-tree coordinate restriction
is used.

## 4. Gaussian mixing for bounded local functions

For any disjoint coordinate sets \(A,B\), let
\(\Sigma_A,\Sigma_B\) denote the respective covariance
blocks, and \(\Sigma_{AB}\) the cross block. Each principal
block is bounded below by \(M_\chi^{-1}I\).
The whitened cross covariance
\(C_{AB}=\Sigma_A^{-1/2}\Sigma_{AB}\Sigma_B^{-1/2}\)
therefore has norm at most
\[
 \min\{1,\ (2M_\chi/\lambda)\sqrt{|A|\,|B|}
                                   e^{-\mu d(A,B)}\}.          \tag{6}
\]
Indeed the cross-block Euclidean norm is at most its
Frobenius norm, which is bounded by (5) times
\(\sqrt{|A|\,|B|}\). Positive joint covariance gives the
bound 1 after whitening.

The Gaussian maximal-correlation step here concerns the
ordinary bounded-function covariance, not just linear
coordinates. Whiten and center the two subvectors, and on
each side apply an orthogonal basis change diagonalizing
their cross covariance by singular value decomposition.
The matched standard-normal coordinate pairs have the
singular values as correlations; all unmatched variables
and different matched pairs are independent. Expand
centered square-integrable functions in orthonormal
products of Hermite polynomials. The pairwise Hermite
cross moment of orders \(m,n\) is zero unless \(m=n\),
then it is the correlation to the power \(m\). This
follows directly by comparing coefficients in the
Gaussian exponential generating function. For the
nonconstant tensor polynomials, the absolute product
of correlation powers is at most the largest
singular value. Applying Cauchy–Schwarz to the
Hermite coefficients and passing to their \(L^2\)
closure proves the maximal-correlation bound with
constant \(\|C_{AB}\|\). In particular for bounded
real functions \(F(A),G(B)\) in (1),
\[
 |\operatorname{Cov}_{\Gamma_W}(F,G)|
       \le (2M_\chi/\lambda)\sqrt{|A|\,|B|}
               e^{-\mu d(A,B)}\|F\|_\infty\|G\|_\infty .      \tag{7}
\]
Removing deterministic tree coordinates from a support
only decreases its cardinality. If the original local
coordinates are expressed in a different local root gauge,
one must include the additional route coordinates in the
declared support before applying (7).
All means of this Gaussian comparison may depend on
\(W\); the proof of (7) uses only its covariance, so
the bound is uniform in every prescribed \(W\).
It would provide the Gaussian counterpart of the
fine-field conditioned covariance premise of CM2 §3.

The uniformity in \(W\) does not give a bad-frame or compact
chart-tail probability for nonlinear branch tests: a
Gaussian with arbitrary mean shift can leave a fixed
curvature region. Equation (7) by itself is a statement
about the real linear conditional Gaussian family (1).

## 5. Fully observed Gaussian score sensitivity

There is also a direct comparison for the linear score
of (1) under variation of its fixed output \(W_e\) in a
unit color \(X\):
\[
             S_e^{\mathrm{lin}}(X)=\rho\langle X,PA_e-W_e\rangle .
\]
The cross covariance of this with \(S_f^{\mathrm{lin}}(Y)\)
is \(\rho^2\) times the corresponding entry of \(P\Sigma P^*\).
The linear coordinate row support of each scalar \(P\)
has \(\ell^1\) magnitude at most \(S_P\), and a unit
three-color generator has sum of absolute color components
at most \(\sqrt3\). The base distance of these two fine
support boxes is at least \(L d_c(e,f)-2h_1\), with
\(d_c\) coarse grid max-distance. Applying (5) entrywise
gives
\[
 |\operatorname{Cov}_{\Gamma_W}(S_e^{\rm lin}(X),
                               S_f^{\rm lin}(Y))|
 \le \frac{6\rho^2S_P^2}{\lambda}
             e^{2\mu h_1}e^{-\mu L d_c(e,f)}
 \le \frac{12\rho^2S_P^2}{\lambda}e^{-\mu L d_c(e,f)}.           \tag{8}
\]
The final inequality uses (2) and \(\mu\le\chi/2\),
giving \(2\mu h_1\le1/2\). It is a fully observed
Gaussian calculation: there is no conditioning with
missing cube interiors, and no averaging over the
linear output is needed.

For example, under the additional stage-size assumptions of
CM4 §5 and also \(\sigma^{-1},C=\widehat\beta^{o(1)}\)
from above, (2), (4) and the flat lower bound give
\[
       \mu L\ge\widehat\beta^{-o(1)},\qquad
       12\rho^2 S_P^2/\lambda\le\widehat\beta^{1+o(1)}.
\]
These are valid quantitative Gaussian model rates on
the sequence of such stages. The scale identity
\(\mathrm{scale}(k+1)=\mathrm{scale}(k)+\log L\) and
`Schedule.Gentle` at `Lattice/Scale.lean:117–123`
give \(\mathrm{scale}(k+1)/\mathrm{scale}(k)\to1\).
For cubes with \(n_k a_k\) bounded above and below by
positive physical lengths, \(n_k\) grows exponentially
in \(\mathrm{scale}(k)\), while \(\widehat\beta\) has
order \(\mathrm{scale}(k+1)\).
Thus the exponent and prefactor of (8) satisfy the
numerical growth condition CM1 (11) in this linear
Gaussian comparison. In this sense the score bound
has the required strength at the flat quadratic level.

What remains is to connect the actual compact posterior
to such a control, including bad-frame components and
the log exact-cover gas, with a returned estimate of
appropriate uniformity in the prescribed coarse field.
The weights and flat Hessian identification do not prove
that connection, and CM1's additional coarse weak
variance premise is still required. A locally correlated
conditional Gaussian can coexist with a long-range
unconditioned coarse field.
