# YM-SEED33. One-link transmission in the interleaved Wilson tree

## Result

We bound the contribution transmitted through the other late links while reading one bit. At a link outside the flux label, the exact contribution projects a conditional mean onto the six-staple field of that link. At resolution \(\delta\) its squared cost is bounded by that projected variance times a random factor of \(L^2\) size \(O(\beta\delta^2)\). The only smallness condition for this estimate is on **one link**, even when \(m\beta\delta^2\) is large. This also works anywhere on the tree before including the label.

On the positive time facet the label can change the reference. We bound the direct contribution after fixing the other holes, where the allowed set for the current link is known. For the transmitted contribution we give an exact signed identity on the whole suffix and a bound on its separate square. For fixed features this procedure accounts for the label once. Equation (12) turns these estimates into an absolute price for the derivative sum. The remaining projected variances can still be large. No uniform spatial decorrelation is assumed.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED12 and SEED29–32b. The PI supplied the direct and transmitted covariance split. A same-family collaborator contributed the projected variance refinement and a label countercontrol. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED12-infrared SEED29-parallel SEED31b-binary \
         SEED32-dyadic SEED32b-descendants
do
    git show 5299c1c54:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Actual bit and latent variables

Use SEED32 §§1–2 on the \(4s,8s,8s,8s\) periodic Wilson law. Keep the same level-by-level order of scalar coordinate bits on the m late Y links U, complement \(\Xi\), early list \(B_Y\), and label C. Let J denote the completed levels with a subscript giving the depth. For the derivative test fix \(R_i\) on the inner side, \(H\le i<D,\ H\ge2\), and start at level l just after \(J_l\). Use the root
\(\mathcal B=(R_i,B_Y,J_l)\).
Let F be a fixed Hilbert-valued function of \(\Xi\) and these root data. For example, F can be the outward force or the root-centered second moment feature in SEED32b (6). Take finite fourth moments, with stronger moments where indicated. Set
\[
                 G=E[F\mid\mathcal B,U].
\]

At a step after the root, let e be the current link, b the binary choice and V all other late links in their entirety. Use \(\mathcal H\) for the root plus the preceding bits, with C also included when working on the labeled tree. All probabilities below include the actual arrival law. Write \(p=E[b\mid\mathcal H]\), \(v=p(1-p)\) and use zero for normalized jumps at deterministic choices. With \(p_V=E[b\mid\mathcal H,V]\), the numerator of the normalized response is
\[
 \begin{split}
  \sqrt v\,T &=\operatorname{Cov}(F,b\mid\mathcal H),\\
  T&=D+I,\quad
  D=\frac{E[\operatorname{Cov}(F,b\mid\mathcal H,V)\mid\mathcal H]}{\sqrt v},
       \quad I=\frac{\operatorname{Cov}(E[F\mid\mathcal H,V],p_V\mid\mathcal H)}
                           {\sqrt v}.
 \end{split}                                                       \tag{1}
\]
Here D means the direct response and I the transmitted response, distinct from the separation and mutual information in earlier notes. The expected squared martingale change of the mean of F at this split is \(E|T|^2\). The two terms add **before** squaring. Conditioning the experiment on all the other links only computes the inner covariance in D.

### 2. A single observed link

First work either before C, or with C at a link it does not read. Temporarily take \(X=(\Xi,V)\). Given X and \(\mathcal H\), the current link w has probability law
\[
      h_X(w)\,d\lambda(w),\qquad
 h_X(w)=\frac{\exp(\beta S_e\cdot w)}
                   {\int\exp(\beta S_e\cdot u)\,d\lambda(u)}.       \tag{2}
\]
Here \(\lambda\) is normalized Haar on the current one-link cell, including any preceding entries at the current digit position. The vector \(S_e\in\mathbb R^4\) is the sum of the six unit staple quaternions, oriented so the real part on each incident square is its dot product with w. This follows from the four-factor Wilson action and the isometry of multiplication and conjugation. No marginal over V has been replaced by Haar.

For a split in level \(j+1\) the cell diameter is at most \(\delta_j=4\cdot2^{-j}\). Put \(\alpha_j=\beta\delta_j^2\), and let L be the oscillation of the exponent in (2). The one-link argument of SEED32 gives
\[
 L\le\beta\delta_j\sum_{f\ni e}(\sqrt{2c_f}+\delta_j),\qquad
 L^2\le144\alpha_j Z_e+72\alpha_j^2,\qquad
             Z_e=\tfrac16\sum_{f\ni e}\beta c_f                     \tag{3}
\]
at every actual representative of the current cell. The second inequality uses Cauchy and twice the sum of squares. Thus for \(0<\alpha_j\le1\),
\[
                    E\exp(L^2/(288\alpha_j))\le2^{3/2}e^{1/4}
\]
by SEED29 §4 and Jensen. The expectation is over histories and completions at this particular scheduled bit. One may keep deterministic branches with zero cost, so all histories together recover the original law.

Write \(q(S_e)=E[b\mid\mathcal H,X]\), \(p_0=\lambda(b=1)\), \(v_0=p_0(1-p_0)\). If both children have positive reference mass, the log odds of q differ from the reference log odds by at most L. The derivative of the logistic function is the Bernoulli variance, whose logarithm as a function of log odds has derivative bounded in magnitude by one. Consequently
\[
 |q-p_0|\le v_0 L e^L,\qquad
 v\ge E[q(1-q)\mid\mathcal H]\ge v_0/E[e^L\mid\mathcal H].
\]
It follows that
\[
  \rho=\frac{\operatorname{Var}(q(S_e)\mid\mathcal H)}v
   \le\min\{1,\ v_0 E[L^2e^{2L}\mid\mathcal H] E[e^L\mid\mathcal H]\},
        \qquad \|\rho\|_r\le C_r\alpha_j .                         \tag{4}
\]
The last bound holds for every fixed \(1\le r<\infty\), by Hölder, conditional Jensen and (3). Indeed \(L/\sqrt{\alpha_j}\) has bounded moments and L has bounded exponential moments of every fixed order in this range. If a child has zero reference mass use \(\rho=0\). For larger \(\alpha_j\) the bound one always holds.

### 3. What is projected onto the staple

For any X-measurable vector Z at this history define
\[
   \kappa_{\mathcal H}(Z)=
    \left\|\operatorname{Cov}\big(E[Z\mid\mathcal H,S_e]
                                  \mid\mathcal H\big)\right\|_{\rm op}.
\]
In (1) each of \(T,D,I\) equals \(\operatorname{Cov}(Z,q(S_e)\mid\mathcal H)/\sqrt v\) for the corresponding Z below,
\[
      Z_T=F,\qquad Z_D=F-E[F\mid\mathcal H,V],\qquad
      Z_I=E[F\mid\mathcal H,V]=E[G\mid\mathcal H,V].
\]
Indeed the completed fields of each covariance are independent of the current link once \(\mathcal H,X\) are given. Equivalently they are functions of those data. The identity for I uses \(p_V=E[q(S_e)\mid\mathcal H,V]\). Test each vector covariance against a unit vector in its own direction. For \(Y_*=T,D,I\) this proves
\[
       |Y_*|^2\le\rho\,\kappa_{\mathcal H}(Z_{Y_*}),\qquad
       E|Y_*|^2\le C\alpha_j\|\kappa_{\mathcal H}(Z_{Y_*})\|_2.       \tag{5}
\]
The second inequality uses \(\alpha_j\le1\). For example the actual off-support transmitted term only needs the part of the other-link prediction visible in the staple. In particular \(\kappa_{\mathcal H}(Z_I)\) is at most \(E[|G-E[G\mid\mathcal B]|^2\mid\mathcal H]\), by iterated projection and centering. Thus for \(\alpha_l\le1\), summing over any subset of the scheduled bits for which (2) holds,
\[
             \sum E|I|^2\le C m\alpha_l
                                      \|G-E[G\mid\mathcal B]\|_4^2 . \tag{6}
\]
We used four coordinates per link and \(\alpha_{j+1}=\alpha_j/4\). Equation (6) is an upper estimate and can be large. In particular one cannot absorb the right side merely by making the single-link cells small compared with \(1/\sqrt\beta\).

### 4. The label and the whole suffix

The actual C of SEED12 §5 reads only the positive time facet, including its spatial frame paths. Thus (2)–(6) apply directly to every bit outside that support even with C. On the support, first fix V for the direct part of (1). The reference in (2) is now Haar on the cell intersected with the exact C support at that V. It is independent of \(\Xi\) given \(\mathcal H,V\), can be disconnected and has positive Haar mass almost surely on an attained history. The same oscillation argument holds with that reference.

Use \(v_V=p_V(1-p_V)\), and let \(T_V\) be the normalized covariance of F and b at \(\mathcal H,V\). Cauchy and \(E[v_V\mid\mathcal H]\le v\) give
\[
                 |D|^2\le E[|T_V|^2\mid\mathcal H].                \tag{7}
\]
In particular the unconditional right side has the bound (5) with \(\mathcal H,V\) in place of \(\mathcal H\) and \(Z_T=F\). The direct bound applies on the support **without** removing C. At fixed V, all interleaved other-link bits are known. The right side of (7) summed for one link over all subsequent levels is also bounded after averaging by
\[
       E|G-E[F\mid\mathcal B,C,V]|^2 .
\]
This follows by the orthogonal martingale increments revealing just that link to completion with V and C known. The analogous sum of conditional bit informations about \(\Xi\) is \(I(\Xi;U_e\mid\mathcal B,C,V)\). It is at most
\(\frac92\alpha_l(\sqrt3+\sqrt{\alpha_l})^2\)
by the single-link comparison of SEED32 on the restricted reference. This argument does not condition the transmitted part on V.

For that remaining term, use subscript C for the full labeled tree and 0 for the tree before C. Let \(\mathcal E_C=\sum E|T_C|^2\), and similarly for 0, summing the full suffix to infinite precision. The dyadic coordinates generate U up to null sets. The terminal conditional mean is G in both cases. Orthogonality on the two filtrations gives the exact identity
\[
 \begin{split}
   \mathcal E_C
    &=\mathcal E_0-
          E|E[F\mid\mathcal B,C]-E[F\mid\mathcal B]|^2,\\
   \sum E\{2 D_C\cdot I_C+|I_C|^2\}
    &=\mathcal E_0-
          E|E[F\mid\mathcal B,C]-E[F\mid\mathcal B]|^2
                                  -\sum E|D_C|^2 .                \tag{8}
 \end{split}
\]
This retains the sign of the total correction to the direct part. Equation (7) summed over finitely many links shows finiteness of its direct square sum. The transmitted square is then finite by the triangle inequality. For finite suffixes the first equality needs an endpoint correction since the label may still help at the end. An upper bound by the entire prelabel sum remains valid by monotonicity.

For an explicit price define
\[
  U_F=C_0\sum_{j\ge l}\alpha_j\sum_{r\in{\cal L}_j}
             \|\kappa_{\mathcal H^0_r}(F)\|_2,\qquad
  D_F=C_0\sum_{j\ge l}\alpha_j\sum_{r\in{\cal L}_j}
             \|\kappa_{(\mathcal H^C_r,V_r)}(F)\|_2 ,
\]
where \({\cal L}_j\) is the list of \(4m\) bits in level \(j+1\) and \(C_0\) is the universal constant in (5). For \(\alpha_l\le1\), (5), (7) and (8) imply
\[
        \mathcal E_C\le\mathcal E_0\le U_F,\qquad
                   \sum E|I_C|^2\le(\sqrt{U_F}+\sqrt{D_F})^2.       \tag{9}
\]
This handles even the positive time facet. In (8)–(9) F must be a **fixed feature** at the root. Dropping C separately at every node for a different parent-centered feature would not follow from these equalities.

For perspective take two independent fair bits and their parity as label, with a complementary variable copying the second bit as the feature. At the first split given parity the other bit determines the split exactly. The direct covariance given that other bit is zero, and all the normalized response comes from transmission. Without the label that first split carries zero response. The total change of the first line of (8) is zero, since the initial parity alone has zero prediction and both schemes recover the feature. This example tests the algebra of label conditioning only.

### 5. Fixed features for the actual derivative total

We need a fourth moment for the core force. On the prelabel tree let \(\Delta_r\) be the change in the mean of F at bit r in \({\cal L}_j\). Then
\[
       \|\Delta_r\|_4^2\le C\alpha_j
                             \|\kappa_{\mathcal H^0_r}(F)\|_4
                                       \quad(\alpha_j\le1).         \tag{10}
\]
To verify it, with \(\mathcal H=\mathcal H_r^0\) let \(h_x(b)\) now denote the conditional bit density relative to its current Haar cell probabilities and \(\bar h(b)=E[h_X(b)\mid\mathcal H]\). Omit null reference children. We have \(e^{-L}\le h_x(b)\le e^L\) and \(|h_x(b)-1|\le L e^L\). Conditional on \(\mathcal H\) take X from its actual marginal and a bit j' independently from the actual bit marginal. The posterior law of X at j' has density \(h_X(j')/\bar h(j')\) against this marginal of X. The centered density has eighth moment at most \(C\alpha_j^4\) after averaging. Indeed under the Haar bit reference the difference \(h_X-\bar h\) has sixteenth moment \(O(\alpha_j^8)\) by (3), conditional Jensen and Hölder. The inverse fourteenth moment of \(\bar h\) is bounded by Jensen and the same exponential estimate. Use Cauchy on \(|h_X-\bar h|^8\bar h^{-7}\). Since the density depends on X only through \(S_e\), the squared conditional change at j' is at most \(\kappa_\mathcal H(F)\) times the second moment in X of this centered density. Square, average, apply Jensen in X and Cauchy to get (10).

For any Hilbert martingale starting at zero with increments \(\Delta_r\),
\[
   \left\|\sum_r\Delta_r\right\|_4^2\le4\sum_r\|\Delta_r\|_4^2 .
\]
In one step with old and increment fourth norms a and b, the first-order term vanishes. The fourth moment is at most
\(a^4+6a^2b^2+4ab^3+b^4\le(a^2+4b^2)^2\).
Iterate and take limits. Hence for
\[
    W_F=C_1\sum_{j\ge l}\alpha_j\sum_{r\in{\cal L}_j}
                   \|\kappa_{\mathcal H^0_r}(F)\|_4
\]
with \(C_1\) four times the constant in (10),
\[
          \|G-E[F\mid\mathcal B]\|_4^2\le W_F.                     \tag{11}
\]

Use the two features of SEED32b, renaming the centered force Z to avoid confusion with V,
\[
 Z=K^+-E[K^+\mid\mathcal B],\qquad
 \Phi=ZZ^*+\beta\operatorname{diag}_e(c_e I_3).
\]
The force and outward costs depend only on \(\Xi\) because \(i\ge2\). Work first on the enlarged tree revealing C before the fine digits, exactly as in SEED32b. The root-to-leaf second moment for \(\Phi\) is at most \(U_\Phi\) by the prelabel projection all the way to U. The root-to-leaf fourth moment of the Z predictor is at most \(W_Z^2\) by (11) and conditional Jensen from the completed U to any leaf. In (8)–(10) of SEED32b discard the nonnegative C-node prices and use Minkowski over the roots. The actual derivative costs on every finer suffix therefore satisfy
\[
 \boxed{\displaystyle
    2 A_i^>\le U_Z,\quad
    \sum_{\rm fine}|P_{i,r}|\le16 A_i^>,\quad
    2H_i^>\le(\sqrt{U_\Phi}+W_Z)^2 .}                             \tag{12}
\]
This retains the change of the node means in the Hessian. The label is absorbed in the endpoint projections, without identifying the prelabel Hessian sum with the labeled one.

For comparison with the old whole-cell price, one can always bound \(U_Z\) and \(W_Z\) by \(C m\alpha_l n_i\beta\) and \(U_\Phi\) by \(C m\alpha_l n_i^2\beta^2\) for \(\beta\ge1\) using raw moments as in SEED32b §5. Indeed conditional projection bounds the random operator norm by a conditional second moment and Jensen bounds each required norm by the corresponding unconditional one. The range \(\alpha_l\le1\) of (12) needs no restriction on \(m\alpha_l\). The crude bounds alone can be too large when \(m\alpha_l\) is large. Keeping the actual projected quantities in (12) makes a different sufficient test available. For the bounded linear multipliers of SEED31 (13), it suffices for a vanishing absolute derivative price to have
\[
      \sum_i b_i^2\left(\frac{U_Z}{\beta}
                   +\frac{U_\Phi+W_Z^2}{\beta^2}\right)=o(1)
\]
using the skin-specific features above and \(b_i\) of SEED31b (9). The information target of omitted bits must still be paid. The original relative test on retained nodes remains SEED31b (11).

## Not done / not checked

**GAP:** A projected covariance conditioned on a single staple still uses the fully coupled marginal. We have not bounded it at the size needed for the absolute test or proved that all the earlier splits satisfy SEED32 (7). The parity example concerns general conditioning only. In the running family keep the cutoff at fixed issued outer index and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), followed by the prescribed outer returns. The remaining terms in the first mask and the continuum gap remain open.

## Resume here

Approximate the bit likelihood in (2) using polynomials of the actual staple, averaging over the remaining holes before evaluating a signed information contrast. A useful criterion needs an accumulated error over every finer digit of every late link, including small child probabilities.
