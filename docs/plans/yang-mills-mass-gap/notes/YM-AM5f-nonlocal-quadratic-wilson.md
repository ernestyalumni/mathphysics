# YM-AM5f. Exponentially decaying, genuinely unbounded-range quadratic Wilson interactions

## Proposed result

At the projected Haar fixed point of YM-AM5a, the quadratic coefficient of the uniform Wilson log action, defined by its local relative-pressure derivatives, has a representation by exponentially summable vertex-box potentials. It cannot be represented by interactions all supported on boxes of a single bounded diameter.

The obstruction to a finite-range representation is explicit. Take two coarse elementary plaquettes $P_i,P_j$ in the same $\mu\nu$ strip with $\mu<\nu$, separated along their lower $\mu$ row by at least two coarse plaquette positions. Write $R=j-i\ge2$. There is a bounded gauge-invariant observable $O_{ij}$, a transported inner product of the imaginary parts of the two plaquette holonomies along the intervening lower coarse links, for which the uniform Wilson expectation obeys
$$
 \mathbb E_0 O_{ij}=\left.\partial_\beta\mathbb E_\beta O_{ij}\right|_0=0,
 \qquad
 \boxed{
 \left.\partial_\beta^2\mathbb E_\beta O_{ij}\right|_0
 =\frac38\sum_{b} k_b>0 } .
 \tag{1}
$$
The sum is over $2^\mu$ transverse offset choices defined below. Each $k_b$ is a product of positive one-pair path and crossing moments times a strictly positive adjoint-transport multiplier to power $R-1$. That multiplier is uniformly less than $1/100$. Unlike the one-plaquette component of YM-AM5e, these terms have arbitrarily large supports even at order two.

## Labels

- **conjectured**: the new conditional path transport, adjoint multiplier estimates, selection rules, and interaction-range statement, pending independent source review.
- **source-claims**: the ordered block tree and projected average at the previously checked Hexagon v7 locations, as well as the Haar conditional maximal correlation estimates of the earlier AM5 packets.
- No measurement, formal verification or model call was used.

## Evidence

### 1. Active paths on a complete line

For one active offset of one directional line, let $u_k$ be the inside Haar link and $\ell_k$ the following non-root crossing. The active paths in the pair are $p_k=u_k\ell_k$ and $q_k=\ell_k u_{k+1}$. On a finite open interval of this alternating sequence the map from the independent node variables $(u_k,\ell_k)$ to one chosen node and all adjacent path products is invertible by successive Haar-preserving multiplications. Thus the path products in the interval are mutually independent Haar and independent of any one prescribed seed node. This finite-dimensional identity for all intervals proves the same assertion on the infinite line (for the full product path field and any specified seed). Different active offsets, the root crossings, and the tree-type crossings have independent variables.

It follows directly that on the infinite line the single-pair collections of paths, tree-type crossings and root are independent from pair to pair in the original Haar law. The coarse variable $c_k$ depends solely on its own collection. Given the entire coarse field, the collections have independent conditional distributions given their respective $c_k$ values. This assertion refers to the path coordinates, not the original inside and crossing coordinates. A chosen seed $\ell_i$ for an active line remains independent Haar of the full path field and coarse data.

The path recurrence gives
$$
 \ell_{k+1}=q_k^{-1}\ell_k p_{k+1},\qquad
 \ell_j=(q_i\cdots q_{j-1})^{-1}\ell_i(p_{i+1}\cdots p_j).
 \tag{2}
$$
The same argument applies to a finite open segment of a periodic line when only the segment's collections are used. Condition on the coarse variables of that segment to get exactly the same independence and recurrence. No claim of path independence around the entire finite periodic line is needed.

### 2. A strictly positive adjoint-transport multiplier

For a single pair and one active offset define the quaternion-linear-in-its-argument operator
$$
 M_c(B)=\mathbb E[q B p^{-1}\mid c].
$$
Both paths $p,q$ transform as two-endpoint covariant links. The endpoint transformation taking $(p,q,c)$ to $(p c^{-1},q c^{-1},I)$ gives
$$
 M_c(B)=M_I(c B c^{-1}).
 \tag{3}
$$
Conjugation by a common endpoint gauge at $c=I$ makes $M_I$ equivariant on the decomposition of the real quaternion space into scalar and imaginary parts. The two summands have dimensions one and three, and the latter is the irreducible real rotation representation. An equivariant real map is therefore scalar on each summand, with scalars $\lambda_0,\lambda_1$.

The scalar $\lambda_0$ equals $\mathbb E\tau(qp^{-1})=0$. The trace is gauge invariant and thus can be averaged in the original Haar law, where $p,q$ are independent Haar. The real four-dimensional trace of the linear operator $B\mapsto q B p^{-1}$ is $4\tau(q)\tau(p)$. For instance expand left and right quaternion multiplications in the scalar and three imaginary unit basis; their mixed terms have zero trace. Taking its conditional expectation at coarse identity and averaging the corresponding gauge-invariant scalar over the Haar coarse value proves
$$
 3\lambda_1=4\mathbb E[\tau(p c^{-1})\tau(q c^{-1})].
 \tag{4}
$$

To bound the scalar in (4), write $g^{-1}p=x+v$ and $g^{-1}q=y+w$ in scalar-imaginary quaternion coordinates. The two quaternions are independent Haar and independent of the remaining exponent vector $B_0$. Indeed the two active paths and all other pair variables are originally independent of the Haar root $g$ before multiplying by $g^{-1}$. The exponent vector is $A=B_0+a(v+w)$, $a=1/16$, with $|A|\le7/8$. The scalar signs of $x,y$ are separately symmetric conditional on $v,w$ and the remaining variables. Their contributions cancel in (4), leaving
$$
 \mathbb E[(v\cdot A)(w\cdot A) f(|A|)],\qquad
 f(r)=(\sin r/r)^2 .
 \tag{5}
$$
Use Haar sphere integration by parts in each quaternion separately. On the unit three-sphere a coordinate is an eigenfunction of the sphere Laplacian with eigenvalue $-3$; equivalently its polynomial moments give the identity
$$
 \mathbb E[v_m F(v)]=\tfrac13\mathbb E\sum_k(\delta_{mk}-v_m v_k)\partial_k F(v)
$$
for smooth functions depending on the imaginary coordinates. Put $P=I-vv^T$, $Q=I-ww^T$ and $H_{mn}(A)=A_m A_n f(|A|)$. Applying the identity twice, while keeping $B_0$ fixed, expresses (5) as
$$
 \frac{a^2}{9}\mathbb E\sum_{m,n,k,l}P_{mk}Q_{nl}
                           \partial_k\partial_l H_{mn}(A).
 \tag{6}
$$
All functions are smooth on the closed projection range, including the origin.

Here is a pointwise bound on the contraction in (6). Let $r=|A|\le7/8$, $s=\operatorname{Tr}P$ and $t=\operatorname{Tr}Q$, so $2\le s,t\le3$. Both matrices are positive and have norm at most one. The terms differentiating both explicit factors $A_m A_n$ give $f(r)[st+\operatorname{Tr}(PQ)]$, with $\operatorname{Tr}(PQ)\ge s+t-3$. The terms differentiating one of these factors and the scalar function have absolute sum bounded by $(2/3)r^2(s+t+2)$: expand them as $\operatorname{Tr}(P)A^TQ\nabla f$, $\operatorname{Tr}(Q)A^TP\nabla f$, and $A^TPQ\nabla f+A^TQP\nabla f$, and use $|f'(r)/r|\le2/3$. The last Hessian term has absolute value at most $(2/3)r^2$. Both derivative bounds follow from $f(r)=\mathbb E\cos((T+T')r)$ for independent uniform $T,T'$ on $[-1,1]$, whose summed second moment is $2/3$. The radial Hessian eigenvalues are $f''$ and $f'/r$.

Since $f(r)\ge(1-r^2/6)^2$, the full contraction has lower bound
$$
 f(r)(st+s+t-3)-\tfrac23 r^2(s+t+3)
 \ge 5(335/384)^2-\tfrac{14}{3}(49/64)
 =34277/147456>0 .
$$
The minimum of the first expression over $s,t\in[2,3]$ is at $s=t=2$, as its partial derivatives in these trace variables are positive on the stated range. The upper bound $12+6r^2$ follows from the same term estimates. Combining (4)–(6) gives
$$
 \boxed{
 0< \frac{34277}{1728\cdot147456}
 \le\lambda_1\le\frac{12+6(49/64)}{1728}<\frac1{100}.}
 \tag{7}
$$
Thus (3) kills the scalar part and transports the imaginary part by coarse conjugation with a strictly positive scalar multiplier. The constants in (7) are independent of the active offset, other pair variables and direction.

### 3. Two separated coarse squares and their fine pair response

Use the same fine transverse coordinates and direction order as YM-AM5e. The fine plaquettes $p_i,p_j$ with lower fine corners $(2i+1,1)$ and $(2j+1,1)$ project to the two coarse squares of the statement. All their other offsets $b_\sigma$ agree. First suppose all $b_\sigma=0$ for $\sigma>\mu$, $\sigma\ne\nu$; offsets with $\sigma<\mu$ can be arbitrary. This gives $2^\mu$ choices. Then the lower $\mu$ crossings $\ell_i,\ell_j$ are in the same active channel, whereas the upper $\mu$ crossings and the vertical crossings are tree type.

Write the traces as $W_k=\tau(\ell_k X_k)$, $k=i,j$, where $X_k=r_k D_k^{-1}l_k^{-1}$ is the other, three-edge fine path around its square. Let $X_k^c$ be the corresponding three-edge path of coarse links, and $c_k$ the lower coarse link. Put
$$
 C=c_{i+1}\cdots c_{j-1},\qquad
 A_i=X_i^c c_i,\qquad A_j=c_j X_j^c,
 \qquad
 O_{ij}=\tau(A_i C\,\operatorname{Im}(A_j^{-1}) C^{-1}).
 \tag{8}
$$
Here $A_i$ is based at the right lower vertex of $P_i$, and $A_j$ at the left lower vertex of $P_j$. The expression is a trace of transported imaginary parts: the scalar part of $A_i$ drops out. It is continuous, real, bounded by one and gauge invariant.

Using (2), the two traces contain the same Haar seed $\ell_i$ at both positions. Applying fundamental quaternion orthogonality as in YM-AM5d, with $\int\tau(hU)\tau(hV)dh=\tau(UV^{-1})/4$, gives
$$
 \frac14\tau\big(
 X_i q_i\cdots q_{j-1} X_j^{-1}p_j^{-1}\cdots p_{i+1}^{-1}
 \big).
 \tag{9}
$$
The six crossing factors needed for $X_i,X_j$, including two upper horizontal and four vertical crossings, lie in disjoint pair coordinate sets when $j-i\ge2$. In particular the four vertical pairs are all distinct; the two upper pairs are distinct and independent in the path representation of Section 1. They are also independent of the lower channel. Their conditional moments each contribute the scalar of YM-AM5d or AM5e (4). The endpoint lower path factors $q_i,p_j$ occur only once and contribute their positive path scalars. No independence of the two paths within an intervening pair is used. Instead the pair $k$, $i<k<j$, contributes the map (3) to the pair of enclosing path factors $q_k, p_k^{-1}$. Composition of these maps sends $B$ to
$$
 \lambda_1^{R-1} C\operatorname{Im}(B)C^{-1}.
$$
Taking $B=(X_j^c)^{-1}c_j^{-1}=A_j^{-1}$ in (9) proves the exact conditional formula
$$
 T(W_iW_j)=k_b O_{ij},\qquad
 k_b=\frac14\left(\prod_{m=1}^8\alpha_m\right)\lambda_1^{R-1}>0,
 \tag{10}
$$
where the eight scalars are the six other-edge crossing coefficients and the two lower endpoint path coefficients. The scalar multiplier may depend on the active direction, which has no effect on its uniform bounds (7). If $R=2$ there is one intervening pair; larger separations use the indicated powers.

This derivation used the infinite conditional path law for (10). For its tested expectation below, the same computation is valid on a finite fitting periodic lattice: use only the open lower row segment from $i$ through $j$, condition on its coarse links and the finitely many upper and vertical pair links in (8), and choose the side large enough that these pair sets are distinct and the segment does not wrap around its whole line. Section 1 gives the required finite open-segment coordinate identity.

### 4. Exhaustion of the tested quadratic coefficient

Under product coarse Haar the two square holonomies and the connector in (8) are independent Haar, since their edge sets are disjoint. Writing quaternion imaginary vectors in (8) gives the dot product of the independent imaginary vectors of $A_i,A_j$ after rotating one by $C$. Their three coordinates have covariance $I/4$, so
$$
 \mathbb E_0 O_{ij}=0,\qquad \mathbb E_0 O_{ij}^2=3/16.
 \tag{11}
$$
These identities hold for the finite local coarse law used here as well: the connector lower links are independent Haar by the open-segment path representation and the other pair sets are disjoint.

To classify all uniform fine Wilson pair insertions, use the first parity filter of AM5e on the test (8). It is odd under a sign change of any one edge of either square boundary and even under such a change of any connector link. Hence the crossing parity sets of the two fine plaquettes must have symmetric difference equal to the two disjoint square boundaries. One fine plaquette alone cannot do so, proving the first-derivative zero. For two plaquettes, both must project to coarse squares, whose boundaries must be disjoint since the target symmetric difference has eight edges. Each is one of the target squares: the two square boundaries form disconnected edge components because $R\ge2$, and any single-square boundary is connected. Thus the projecting fine corners are fixed as in Section 3 and the two fine plaquette orientations must coincide with $\mu\nu$.

The second, active-offset-line parity filter enforces equality of their transverse offsets $b_\sigma$: the obligatory lower $\mu$ active channel label contains the full transverse fine position. If some $b_\sigma=1$ with $\sigma>\nu$, the $\nu$ crossing channels are active and occur at distinct, unmatched transverse $\mu$ positions in the two separated squares. This gives zero. If $b_\sigma=1$ for some $\mu<\sigma<\nu$, both upper and lower $\mu$ crossings are active. The upper row connector is absent from the test (8), which involves only the two upper endpoint coarse links. Their underlying pair coordinate sets are disjoint for $R\ge2$. Under original Haar, the active upper crossing at the first square is independent Haar of its own coarse link and all variables in the other upper pair, and of the different directional lines (AM5a Section 2 or its finite single-pair calculation). The two inserted fine plaquettes contain no other variables from this upper pair. Integration of that one upper crossing forces zero. This excludes every remaining offset with a higher active transverse direction. The $2^\mu$ offsets of Section 3 and only those survive.

Each surviving unordered pair gives $k_b$ times the tested norm in (11). Elementary finite-volume differentiation of the uniform Wilson expectation as in AM5e then proves
$$
 \left.\partial_\beta^2\mathbb E_\beta O_{ij}\right|_0
 =2\sum_b k_b\,(3/16) .
$$
The first derivative and Haar mean are zero, so no normalization term remains. For the infinite expectation use the same hereditary original-link covariance and cumulant summation of AM5e Section 4, applied to the fixed finite coarse observable (8) as a local original fine function. This justifies the equality in (1) for each prescribed separation, without taking that separation large simultaneously with the volume limit.

### 5. Exponential interaction representation and the range obstruction

There is a useful upper estimate on the range of the *whole* quadratic relative-action coefficient. On the infinite Haar law, $TW_p=0$ for every fine plaquette. Assign the pair function $-\tfrac12 T(W_pW_q)$ for each ordered fine pair to the projected vertex box of their combined rectangular hull; quotient out its constant value. Diagonal terms are constant by AM5a. Locality of this assignment is AM5a Section 3. If its coarse hull has diameter $D\ge2$, the corresponding two local chart supports of the fine terms have separation at least $D-2$ in the coordinate attaining the hull width. Each projected fine plaquette support itself has width at most one. The conditional maximal correlation of AM5b at Haar thus gives
$$
 \operatorname{osc}T(W_pW_q)\le C e^{-\lambda(D-2)} .
 \tag{12}
$$
For boxes of diameter zero or one use the same bound with enlarged $C$. The number of unordered fine plaquette pairs with projected hull of diameter at most $d$ containing any prescribed coarse vertex is $O((1+d)^8)$, by choosing both lower corners in the corresponding enlarged fine cube and then their orientations. For every fixed weight $0<\gamma'<\lambda$, this proves that the quadratic interaction has finite exponential box norm at weight $\gamma'$; beyond diameter $d_0$ its norm tail is bounded by
$$
 C_{\gamma'}\sum_{d\ge d_0}(1+d)^8e^{-(\lambda-\gamma')d}.
 \tag{13}
$$
In particular the original AM5 input weight $\gamma$ is admissible. These estimates are for the quadratic coefficient, independent of the convergence rate of the nonlinear same-norm remainder.

To identify this interaction with the local relative-pressure coefficient, differentiate the finite coarse log action twice at Wilson parameter zero. For a change at one fixed coarse edge $e$, its second relative derivative is the negative difference of the two conditional variances of the fine Wilson sum. Expand each variance into ordered fine plaquette pair covariances. This difference has a uniform absolute summation bound before taking the infinite limit: for chart supports $U,V$ of the two plaquettes and their base distances, the AM5b comparison gives
$$
 |\Delta_e\operatorname{Cov}(W_p,W_q\mid c)|
 \le C\min\{e^{-\lambda d(U,V)},e^{-\lambda d(e,U\cup V)}\}.
 \tag{14}
$$
The first bound is hereditary maximal correlation; the second follows from the single coarse parameter replacement comparison in AM5b (7), applied to the two means and the product expectation. Direct argument changes where the edge is in a support are covered by distance zero. The supports have bounded diameter, so the larger of the two distances in (14) is at least half the maximum distance from $e$ to the pair's two supports minus a fixed constant. Polynomial counting of the pair positions then sums the right side absolutely, uniformly on fitting periodic tori. For any fixed finite pair, its conditional covariance converges to $T(W_pW_q)$ by local chart comparison and $TW_p=TW_q=0$. Absolute domination permits taking this limit in the relative variance sum. The existence and local convergence of the relative pressure derivatives themselves are the AM5b insertion estimates, which apply at this fixed Wilson input direction. Dividing the second derivative by two therefore identifies precisely the summed interaction assigned above with the coefficient of $\beta^2$ in local coarse relative actions. No second Fréchet differentiability statement in the interaction norm is required for this identification.

Finally if a bounded-radius box interaction could produce all these quadratic responses, its Haar covariance with the test (8) would vanish for large enough $R$: the test is odd on each of the two square boundaries, and any term on a box of diameter below the separation omits at least one of those edges. Flip the omitted coarse link's sign under product Haar to see the covariance is zero. For the interaction assigned above, its Haar covariance sum with the centered test equals minus one-half the second derivative (1) by conditional expectation and absolute summability. Any other absolutely summable interaction representing the same local relative-action coefficient has the same covariance sum: the difference of the two local energies is constant in the finite support variables of the test, conditional on their exterior, because all its finite-coordinate energy changes vanish. Integrating the centered local test under product Haar annihilates that constant. The linear induced Wilson direction at Haar is zero by AM5a. The nonzero second derivative (1) therefore contradicts a finite-radius quadratic interaction with those local relative-action coefficients. Equations (12)–(13) give an exponentially decaying substitute for a finite radius, and (7), (10) show an explicit nonvanishing component of that tail.

## Review and optional exact checks

- Independently derive the open-line path Haar coordinate identity, including the choice of seed and its independence of all paths, and verify the order of factors in (2) and (9).
- Check the scalar and imaginary blocks of $M_I$, the quaternion-linear trace identity and the two sphere integration-by-parts operations in (6). In particular verify the constants $34277/147456$ and $1728$ in (7).
- Verify the two parity selection rules and the removal of upper active offsets against the specific test (8), with distinct upper coordinate sets also at the minimum separation $R=2$.
- Test the local pressure derivative summability in (14) before relying on the interaction-norm tail or finite-radius obstruction. An exact arithmetic extension of the unexecuted AM5e reader can compute the two-path moment (4) by sphere moments with separate cosine/sinc truncation errors and compare it to (7). No such run has occurred.

All results in this note concern sufficiently small real Wilson coupling near projected Haar, with an explicit finite-field quadratic response. They do not provide a weak-coupling mass-gap or continuum estimate.
