# YM-SEED71qf. An ordinary point estimate and a larger perimeter range

## Result

On the ordinary periodic pure SU(2) Wilson field of SEED69 take
\[
 J_*=\lfloor\beta^{1/3}\rfloor,\qquad T=\lfloor\beta^{1/4}\rfloor,
 \qquad L=\lfloor\beta^{1/12}\rfloor^2,\qquad s\ge J_* .
\]
Use sufficiently large \(\beta\), the \(4s,8s,8s,8s\) periods and \(\delta=\beta^{-1/2}\). In one signed coordinate frame let \(V_i^R(f)=F_i(f)-Z_{v_f^R,i}\) denote the SEED61 (2) scaled imaginary face minus its scaled parallel score, in any unit color i. For \(R=T\) **and** the original \(R=L\), uniformly in faces up to maximum distance T from the root, I obtain
\[
                       \boxed{\|V_i^R(f)\|_2\le C/T .}             \tag{1}
\]
For every positive rectangle of maximum side \(t\le L\) this gives
\[
                 \boxed{E|U_\square-1|^2\le C t/\beta .}          \tag{2}
\]
No aspect ratio restriction is required. For each of the three one-bit masks of SEED71b the same local-test obstruction holds with
\[
                          w_*=\exp[-C s^2/(\beta L)] .             \tag{3}
\]
Thus under the hypotheses of SEED71b all three masks obstruct its local tests through \(s=o(\beta^{7/12})\), using the earlier result for \(s<J_*\). This range remains below the side at fixed physical width on the issued running family.

## Labels

**Conjectured** pending independent review. **Source-claims** for the closed-pairing estimate, parallel calculus, log convexity and connector geometry. The PI checked the closed point-current argument and emphasized retaining the actual cutoff and multiplying only boundary links. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R334-path-moment SEED61-conditional-moments SEED68b-plaquette SEED69-common-frame SEED71b-connector SEED71qe-closed-pairing
do
    git show c5d214893:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The closed term and the first generation of rotations

Use \(g_x\) for the canonical transports, \(L_e=g_xU_eg_y^{-1}\), \(A'_e=\delta^{-1}\operatorname{Im} L_e\) and \(F_i(f)=\delta^{-1}i\cdot\operatorname{Im}L_f\), with \(L_f\) the product around the framed face. All norms on random variables are ordinary probability norms. Put \(v,w,e\) equal to \(v_f^T,w_f^T,e_f^T\) of SEED61 (2), with actual plateau radius \(\lfloor2^{-20}T\rfloor\). In particular \(e=\delta_f-d_1v-d_2^*w\) uses the face point mass \(\delta_f\). By SEED69 (6)–(7)
\[
 \begin{split}
 V_i^T(f)&=F_i(e)+\langle w,d_2F_i\rangle+F_i(d_1v)-Z_{v,i},\\
 \|e\|_{\ell^1}&\le C,\qquad \|d_1^*e\|_{\ell^1}\le C/T .
 \end{split}                                                       \tag{4}
\]

The ordinary estimate SEED71qe (2) applies on this smaller range of s for supports at distance \(O(T)\). To check the volume condition, use a vertex box of dyadic side \(b\asymp T\) around the support. The proof there of the small-rectangle input uses SEED71b with \(J=J_*\le s\), with faces displaced by \(O(J_*^{1/3})\) and all derivative paths within \(J_*\). The remaining rectangles have sides \(O(T)=o(s)\) on this lift. The dyadic sum in (5) there is still bounded, and the product estimate after (6) holds since \(\delta\sqrt{\log\beta}(b+b^{3/2}/J_*^{1/6})=O(1)\). No step of that ordinary estimate uses the terminal patch.

Since \(d_0^*d_1^* e=0\), the closed estimate now bounds the second norm of \(\langle d_1^* e,A'\rangle\) by \(C/T\). At every face in (4), the linearization \(F-d_1 A'\) costs at most \(C\delta T\) in second norm by the fourth chord bounds of SEED69 (4) and the four-link expansion. Thus
\[
                         \|F_i(e)\|_2\le C/T+C\delta T.            \tag{5}
\]

For the remaining terms of (4), use the ordinary identity of SEED69 §2. Its quadratic cube remainder costs \(C\delta T\) in second norm. In each of the finitely many groups \(\sum_j b_jY_jF_a(g_j)\) there, the coefficients have bounded inverse-cube majorants and first norm \(O(T)\). The rotations have fourth norms at most \(C\delta\sqrt T\). At the incident faces replace \(F_a(g_j)\) by the unrestricted score with the same root and point cutoff length \(16T\), meaning plateau radius \(\lfloor2^{-20}16T\rfloor\). The fourth-norm residual is at most \(C/\sqrt T\) by the **prior** SEED69 (15). Indeed \(4(16T)^3\le\beta\) and \(16T\le s\) eventually. Initial distances are at most \(2T\), and the subsequent radii and incident margins in that proof occupy less than \(T\) for sufficiently large coupling. The total Hölder cost is \(C\delta T\).

The score part has second norm \(C\delta T\) by the single integration of SEED69 §3. More explicitly the weighted derivatives of the rotations sum to \(O(\delta)\) by the convolution and four-run bound there. The double sum of score Hessian majorants weighted by \(|b_jb_k|\) is \(O(T)\). The self derivative therefore costs \(C\delta T\) times the unknown second norm, the crossed rotation costs \(C\delta^2 T^{3/2}\), and the Hessian costs \(C\delta^2 T^2\) in the second-moment inequality. This gives the asserted norm. The derivative estimates use the inverse-cube majorants for both cochains and hold for the stated fixed ratio of radii. Together with (5) and \(\delta T\le C/T\) this proves (1) at T.

### 2. Returning to the smaller prescribed cutoff

For a deterministic link cochain a on this lift put
\[
 H(a)=\sum_g (1+|x_g|_\infty)
                              \left(\sum_{l\in g}|a(l)|\right)^2,
\]
using distances from the frame root. By parallel Haar integration and the real Hessian estimate of SEED68b (4),
\[
                E Z_{a,i}^2\le \|d_1 a\|_{\ell^2}^2+C\delta^2 H(a).
                                                                    \tag{6}
\]
Indeed the derivative of the scaled score is the unscaled parallel action Hessian. Site terms cancel, and the expansion at identity has no real term with two parallel insertions and one imaginary deviation. The remaining second-order link-chord bound has expectation \(C\delta^2(1+|x_g|_\infty)\) at each g by the strips.

Apply (6) to \(a=v_f^T-v_f^L\). The coefficient is zero through radius \(c L\) about f, then bounded by an inverse cube with inverse fourth-power differences including both cutoff regions. On a dyadic shell of size u the squared curl mass is at most \(C u^{-4}\) and the contribution to H is at most \(C(1+|x_f|_\infty+u)u^{-2}\). Hence
\[
          \|Z_{a,i}\|_2\le C\left(L^{-2}
                      +\delta(\sqrt{1+|x_f|_\infty}/L+L^{-1/2})\right)
                           \le C/T .
\]
This proves (1) with the prescribed score as well. A bound on the bare second counting norm of a alone would cost order \(1/L\).

### 3. Multiplying only the boundary

Use a root at a corner and the signed coordinate order beginning with the axes of the rectangle. Let h be its oriented face indicator with that base convention, and \(a=\sum_f h(f)v_f^T\). By (1),
\[
               \|F_i(h)-Z_{a,i}\|_2\le Ct^2/T .
\]
The curl of a differs from the infinite curl projection \(\Pi h\) by at most \(Ct^2/T^2\) in counting second norm, from the squared inverse fourth-power tail and the commutator as in SEED71b (5). Further,
\[
       \|\Pi h\|_{\ell^2}^2=\langle d_1^*h,A_4^{-1}d_1^*h\rangle
                         \le Ct,\qquad H(a)\le Ct^5 .
\]
The scalar four-dimensional Green function on edges here is bounded by an inverse square, uniformly summable along each of the four boundary runs. For H, each point cochain has \(H(v_f^T)\le C(1+t)\) by its inverse cube and the distance from the common root. Use the triangle inequality for \(H^{1/2}\) over at most \(t^2\) terms. By (6)
\[
             \|F_i(h)\|_2\le C(\sqrt t+t^2/T+\delta t^{5/2})
                                \le C'\sqrt t .                    \tag{7}
\]
Here \(t^{3/2}\le C T\) and \(\delta t^2\le C\).

Now linearize each face at its **own** local size bound \(C\delta t\) in second norm, since the paths to its links stay within \(O(t)\) of the root. The additive face sum telescopes. This costs at most \(C\delta t^3\) in passing from \(F(h)\) to the oriented sum of \(A'\) on the boundary. The actual rectangular holonomy is the ordered product of the framed boundary links up to conjugation. Subtracting one and the sum of the oriented imaginary parts leaves an error at most \(C(\sum_{\partial h}|1-L_e|)^2\) pointwise. Indeed telescope the product and bound each partial prefix minus one by the accumulated chords, using \(1-\operatorname{Re} L_e=|1-L_e|^2/2\). There are at most \(4t\) links of fourth chord norm \(C\delta\sqrt t\), so the **scaled** error costs \(C\delta t^3\) again. Since \(\delta t^{5/2}\le C\), (7) proves (2). This step avoids multiplying \(O(t^2)\) face factors in the quadratic remainder.

### 4. Actual pins in the three masks

With \(W(l_1,l_2)=E\operatorname{Re}U_{\partial(l_1,l_2)}\) and \(a_i=\min(l_i,L)\), R334 §1 gives as in SEED71qe §1
\[
 W(l_1,l_2)\ge W(a_1,a_2)^{l_1l_2/(a_1a_2)}
    \ge\exp[-C L l_1 l_2/(\beta a_1 a_2)]                         \tag{8}
\]
for lengths within the periods. Apply this at the actual \(3s+1,2s\) detour from SEED71b §1. The two P components, connector X and P,D detour Y there are unchanged. The actual \(E(X\cdot Y)\) is at least (3) after adjusting the absolute constant. Under any trial using the actual P,D marginal and a D-blind \(r_P\) for the cell Q, the conditional product has zero mean for this test by the P-preserving center flip on Y. Applying the binary channel of probability \((1+X\cdot Y)/2\) gives the same mean loss bounds
\[
   c_{\rm TV}\ge w_*/2,\qquad
   c_{\rm KL}\ge\log2-h_{\rm bin}((1-w_*)/2),\qquad
   c_{1-F}\ge 1-\tfrac12(\sqrt{1+w_*}+\sqrt{1-w_*}) .
\]
In particular \(s^2/(\beta L)\to0\) when \(J_*\le s=o(\beta^{7/12})\). For \(L\le s<J_*\), the earlier SEED71b (6) gives the same limiting conclusion using its own m. This establishes the stated enlargement of the obstruction.

## Not done / not checked

**GAP:** (1) is an ordinary second norm. It does not give the fourth norm needed to estimate the conditional squared face at the same scale. The earlier restored rows in SEED71f are still unpriced. At fixed physical side the issued running coupling grows logarithmically with the inverse spacing. The large-loop lower bound in (8) can then vanish, which leaves the conditional sign test and the full masks open. All estimates are at the finite cutoff before the original outer returns.

## Resume here

For the fourth norm interpolate (8) with a higher-moment rectangle bound from tiling at small sizes. Check the gain after summing the auxiliary frame increments and returning to the prescribed cutoff.
