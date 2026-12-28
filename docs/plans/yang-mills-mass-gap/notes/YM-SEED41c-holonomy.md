# YM-SEED41c. A loop penalty on the Wilson crossing and its two-copy law

## Result

At an actual Wilson cut, divide its gauge-integrated crossing by the geometric mean of its two diagonal values. The result lies in \((0,1]\). A discrepancy in the conjugacy angles around a cycle gives a quantitative penalty above an explicit coupling-dependent threshold. The estimates combine on edge-disjoint cycles, and a fractional version allows overlaps. For center data there is a separate strictly positive rate for frustrated squares at every \(\beta>0\).

On two independent fields the diagonal factors and the two end messages cancel in a swap ratio. This gives a probability bound at any fixed list of cuts through the **same** annulus. The sign of the estimate matters. It suppresses an assignment with a much better crossed alternative. It does not force an alternative to be competitive.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson multiplier monotonicity of R428c K3a, the crossing geometry of SEED39 and the orbit chain in SEED41. An author-side reader contributed the diagonal normalization argument, the cycle attenuation and the relative entropy improvement for signs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R428c-wilson-jumps SEED9-two-ended SEED39-cycles SEED41-annuli
do
    git show c8676fb3b:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Normalization on the full crossing graph

On a finite oriented graph with parallel edges allowed, write \(A,B\) for two SU(2) edge lists. In the application these are the inside and outside lists \(L_j,R_j\) of SEED39 on the actual graph at cut j. Use unit quaternions, with \(a\cdot b=\operatorname{Re}(a^{-1}b)\). Define
\[
 \begin{split}
 c_e(g)&=1-A_e\cdot(g_x B_e g_y^{-1}),\qquad e=(x,y),\\
 Z_{\bf t}(A,B)&=\int\exp[-\textstyle\sum_e t_e c_e(g)]\,dg,\\
 D_{\bf t}(A,B)&=
   Z_{\bf t}(A,B)/\sqrt{Z_{\bf t}(A,A)Z_{\bf t}(B,B)},\\
 J(t)&=\int_{SU(2)}e^{-t(1-\operatorname{Re}u)}du .
 \end{split}                                                     \tag{1}
\]
All Haar measures are probabilities. Use a scalar subscript for equal edge couplings. One list can be evaluated on the other side of a diagonal even if it would not be attainable there as a raw reading. The comparison is on the whole edge-list space.

For positive couplings the kernel \(Z_{\bf t}/\prod_e J(t_e)\) is positive semidefinite, and increases in positive semidefinite order when any coupling increases. Before the gauge average the operator on product Haar is a product of normalized central convolutions. At twice-spin n on an edge its multiplier is \(I_{n+1}(t)/I_1(t)\), positive and nondecreasing by the radial probability proof in R428c K3a §1. Tensor products are diagonal in the same basis. Averaging the second argument over gauges is orthogonal projection onto invariant functions. It commutes with the convolutions since the kernel is simultaneously invariant. This preserves the two operator orders. Continuity gives the corresponding finite Gram inequalities by using normalized Haar neighborhoods of each point. In particular \(D_{\bf t}\le1\).

For \(0<t'\le t\),
\[
                    J(t')/J(t)\le(t/t')^{3/2}.                   \tag{2}
\]
Indeed \(t^{3/2}J(t)=(2/\pi)\int_0^{2t}e^{-z}\sqrt{z(2-z/t)}\,dz\) increases. The exponent accounts for the three group dimensions.

### 2. Frustration after averaging the frames

Define two nonnegative costs
\[
 \begin{split}
 \mathcal L(A,B)
 &=\sup_{0\le v_e<1}\left\{
     \beta\min_g\sum_e v_e c_e(g)
               +\tfrac32\sum_e\log(1-v_e)\right\},\\
 \mathcal U(A,B)
 &=\beta\min_g\sum_e |A_e-g_xB_e g_y^{-1}| .
 \end{split}
\]
The norm is the Euclidean chord. Then
\[
       \boxed{ e^{-\mathcal U(A,B)}\le D_\beta(A,B)
                                     \le e^{-\mathcal L(A,B)} .} \tag{3}
\]
For the upper bound split off the indicated part of the action. The remaining integral has couplings \(t'_e=(1-v_e)\beta\). Cauchy–Schwarz bounds it by the geometric mean of its two diagonals. By §1 each attenuated diagonal is at most the corresponding original diagonal times \(\prod_e J(t'_e)/J(\beta)\). Apply (2). For the lower bound, after choosing frames for the closest lists, changing one argument of the integral changes its logarithm by at most \(\mathcal U\), by comparison of the integrands. Compare to each diagonal and average the two log inequalities. Independent gauge transformations of either list leave each kernel unchanged.

For a simple cycle C of length q define \(\theta_C\) to be the absolute difference of the two angles \(\arccos(\operatorname{Re}\operatorname{Hol}_C)\), using inverses for reversed edges. For every choice of frames,
\[
             \sum_{e\in C} c_e(g)\ge h_C=q(1-\cos(\theta_C/q)).
                                                                    \tag{4}
\]
Indeed the sum of edge angular distances bounds the distance of the two loop products by bi-invariance. That distance bounds the difference of distances to identity. Reduce the nonnegative edge angles until their sum is \(\theta_C\le\pi\). Averaging any pair does not increase the cost because the cosine of their half-sum is nonnegative. Successively averaging largest and smallest converges to the equal list, by the decrease of the sum of squares. This proves (4).

For \(v_e=\sum_{C\ni e}w_C<1,\ w_C\ge0\), one can therefore use
\(\beta\sum_C w_C h_C+(3/2)\sum_e\log(1-v_e)\) as a lower bound on \(\mathcal L\). On edge-disjoint cycles the optimized separate penalties add. With \(a=3q/2,\ x=\beta h_C\), each contributes
\[
   \ell(x,a)=
    \begin{cases}
      0,&x\le a,\\
      x-a-a\log(x/a),&x>a .
    \end{cases}                                                   \tag{5}
\]
This uses \(w_C=1-a/x\) in the positive case. In particular a square with relative center flux \(-1\) between center-valued lists has \(h_C=4-2\sqrt2\). Equation (5) alone can vanish at moderate coupling.

### 3. Center signs at all positive couplings

For center lists put \(\xi_e=A_eB_e\in\{\pm1\}\). The two diagonals coincide with the all-positive integral. Up to a common factor, the numerator and denominator are the integrals \(\mathcal Z_\xi,\mathcal Z_+\) with weights
\(\exp(\beta\sum_e \xi_e g_x\cdot g_y)\) and all signs positive, respectively, on unit four-vectors. If k edge-disjoint four-edge squares have negative sign product then
\[
 D_\beta(A,B)\le e^{-k c_\beta},\qquad
 c_\beta=4\left(1-\frac1{2\pi}\right)
     \log\frac{1+\tanh(\beta/1024)^4}{1-\tanh(\beta/1024)^4}>0 .   \tag{6}
\]
No requirement of independent squares or bounded graph degree is used.

To prove this, condition the Haar reference on all absolute coordinates of all spins. Conditional coordinate signs are independent fair signs. At fixed magnitudes the sign integrals split into four Ising partition integrals. Let R be the product of the four ratios, signed over all-positive, at these magnitudes. In a coordinate with edge strengths \(b_e=\beta |g_{x,a}g_{y,a}|\), expanding each bond as a hyperbolic cosine times \(1+\xi_e\tanh(b_e)\sigma_x\sigma_y\) leaves only even subgraphs. The denominator sum has positive weights \(\prod_{e\in U}\tanh b_e\) for these edge sets U. The numerator attaches \(\prod_{e\in U}\xi_e\).

Group the even subgraphs by toggling the indicated squares. Toggles preserve parity, the sign changes at each toggle, and disjoint edge sets make the weights factor over toggles within a class. On one square either choice has weight at least the product of its four hyperbolic tangents times the other weight. Thus the absolute signed sum over a class divided by its unsigned sum is at most the product over the squares of \((1-t_C)/(1+t_C)\), where \(t_C=\prod_{e\in C}\tanh b_e\). The same bound survives summation. Zero strengths follow by continuity. This proves \(R\le1\) and gains the corresponding log penalty for each square and each coordinate.

Let \(\nu_\xi,\nu_+\) be the actual marginal laws of the magnitudes. Then
\[
 \log(\mathcal Z_\xi/\mathcal Z_+)
       =E_{\nu_\xi}\log R-D_{\rm KL}(\nu_\xi\Vert\nu_+)
       \le E_{\nu_\xi}\log R .                                   \tag{7}
\]
Under the frustrated law each spin separately is uniform by simultaneous orthogonal symmetry. Any one coordinate has density at most \(2/\pi\). On a fixed square in a fixed coordinate the probability all four magnitudes exceed \(1/32\) is at least \(1-1/(2\pi)\) by a union bound. On this event \(t_C\ge\tanh(\beta/1024)^4\). Sum the log penalties in (7) to obtain (6). This center comparison does not apply to arbitrary noncommuting holonomies.

### 4. The actual Wilson pair on one or many cuts

Use all consecutive skins in SEED41 (1)–(2), sampled from the ordinary field, and then project each to its orbit. By the commuting projections the orbit chain is Markov. More explicitly, predicting an invariant function of the next state gives an invariant function of the current state, so conditioning further on any previous orbit history does not change that prediction. Its adjacent densities relative to the orbit marginals are exactly
\[
           k^\circ_{j,j+1}(x,y)=l_j(x)r_j(y)
                                     Z_\beta(L_j(x),R_j(y)).       \tag{8}
\]
This follows by the two separate gauge averages of SEED41 (11), whose relative gauge is product Haar at the endpoint vertices. The factors outside the integral are invariant and keep all the true open-side integrations.

Draw two independent full fields. At a given cut write A and \(A'\) for the two inside lists, B and \(B'\) for the outside lists, in original copy order. For a fixed set T of cuts swap copy names on the suffix after each of those cuts, composing the swaps. The ratio of the transformed orbit path density to the original is
\[
       \prod_{j\in T}
       \frac{D_\beta(A,B')D_\beta(A',B)}
            {D_\beta(A,B)D_\beta(A',B')}\ ,                        \tag{9}
\]
with lists evaluated at j in each factor. Indeed the reference is unchanged, and even at a cut with a preceding swap the two crossed products are the same in reverse order. All \(l_j,r_j\) and the two diagonal normalizations cancel. The expectation of (9) is one. Thus for \(u\ge0\)
\[
 \Pr\!\left\{\sum_{j\in T}\big[
       \mathcal L(A,B)+\mathcal L(A',B')
          -\mathcal U(A,B')-\mathcal U(A',B)\big]\ge u\right\}
                         \le e^{-u}.                             \tag{10}
\]
It is permissible to choose T from the unordered pairs of orbit readings at each skin, since the map then remains an involution preserving the product reference. Choosing T from signed advantages without an extra selection cost is not justified. Equation (10) uses one joint law, even if T contains every cut. It does not condition independently chosen exterior messages at the selected skins.

### 5. What this buys for the sign

For comparison a sufficient test in the needed direction is as follows. Write \(U_j^\Sigma\) for the sum of the two \(\mathcal U\)'s of the displayed assignment at cut j and \(L_j^\Sigma\) for the analogous sum of \(\mathcal L\)'s. Use superscript \({\rm cr}\) for the two crossed sums. Define
\[
        R_j^*=\max(U_j^\Sigma-L_j^{\rm cr},
                        U_j^{\rm cr}-L_j^\Sigma).
\]
The absolute log odds at that cut are at most \(R_j^*\) by (3), using both directions. This maximum is invariant under exchanging either pair. For endpoints i,l of SEED41,
\[
       G(S_i;S_l)\le E\prod_{j=i}^{l-1}\tanh^2(R_j^*/2).            \tag{11}
\]
Indeed the end density is separately invariant, so one may use their orbits for G. Reveal also the unordered intermediate pairs and the unordered pair at i. Given all unordered pairs, the copy assignments have independent successive orientation increments by the two possible products of transition densities, as in SEED9 (10). Their conditional means have magnitudes equal to the hyperbolic tangent of half the absolute log odds. The fair selector makes the selected member at i uniform among the two, so with the ordering at l fixed the magnitude of the posterior selector mean is the product of those magnitudes. Squared prediction cannot decrease upon this extra reveal. Ties can be independently ordered.

For instance, to reach the first-mask threshold it would suffice that, except on probability \(10^{-6}\), the sum of \(\operatorname{sech}^2(R_j^*/2)\) is at least 12. Then (11) is at most \(10^{-6}+e^{-12}<2/150000-1/150000^2\). This is a sufficient condition only. Equation (10) penalizes strongly **disfavored** assignments. Large odds in favor of the actual assignment remain possible and can make (11) ineffective. Integrating the intermediate orientations before squaring as in SEED41 allows a different test.

## Not done / not checked

**GAP:** No estimate of the required frequency of competitive pairings has been obtained at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) with the issued coupling, cutoff first at fixed outer index then the same outer returns. The bound in (3) controls a diagonal-normalized crossing. It is not an upper bound on (8) without the two actual messages.

## Resume here

Use (6) with the same geometry at every cut. Check whether changing only the single-skin potentials can support a persistent signal through the true crossing factors, including their shared vertex gauges and the deterministic path constraints.
