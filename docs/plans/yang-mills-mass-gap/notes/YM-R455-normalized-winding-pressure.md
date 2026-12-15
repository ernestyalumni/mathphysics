# YM-R455. Normalized winding and twist pressure from connected histories

## Proposed result

Take the fixed-spatial-mesh rotor or Wilson transfer of K7b at 336b846f, on an even periodic spatial cube \(L\ge6\). Use its real coupling windows \(|u|\le9/80\) for the rotor and \(|s|\le3(1-e^{-4\kappa})/160\) for Wilson time, with \(q=p\kappa\) in both cases. The rotor period \(p\) is positive real and the Wilson period is a positive integer. Write \(V=L^3\). For an electric insertion \(z\in\mathbb F_2^3\), denote its vacuum-normalized partition by \(Z_p[z]\). Denote the ordinary probabilities of the electric blocks by \(p_e\), and put \(h(e)=\sum_{i=1}^3 e_i\).

Conditional on the subgraph extension, charge-preserving history decomposition, and absolute rooted bound of K7 and K7b, there are finite constants \(C_0,C_1,q_0\), independent of the spatial volume and admissible couplings, such that with \(\zeta=C_0e^{-(1-\delta)q}\) and \(\delta=71/360\),
\[
 \begin{aligned}
 &\left|2^{-3}\sum_z(-1)^{e\cdot z}\log Z_p[z]\right|
                       \le C_1 V\zeta^{L h(e)} \quad(e\ne0),\\
 &0\le \log \frac{Z_p[0]}{Z_p[z]}\le C_1 V\zeta^L,\qquad
   p_e\le C_1 ((V+1)\zeta^L)^{h(e)} \quad(e\ne0),\qquad q\ge q_0 .
 \tag{1}
 \end{aligned}
\]
The pressure argument removes the ambient neutral partition factor from the winding trace comparison in R438b. At fixed sufficiently large \(q\) the ordinary winding probability tends to zero exponentially up to the displayed polynomial factor in \(L\). This family does not remove the spatial cutoff.

## Charge and winding degree in each history

For a physical Fourier label \(\beta=(i_\ell)\), the parity of \(i_\ell\) gives a mod-two spatial one-cycle. A gauge invariant intertwiner at a vertex has an even sum of incident twice-spins, by acting with the central element there. A center cut perpendicular to axis \(i\) has character parity equal to the intersection of this cycle with the cut. Translating the cut preserves that parity. If \(e_i=1\), at least one odd bond crosses each of the \(L\) parallel cuts. Distinct cuts and distinct axes count distinct bonds. Hence the total electric degree obeys
\[
                   d_\beta=\sum_\ell i_\ell\ \ge\ L h(e).
 \tag{2}
\]

Each ancestral face in the K7 logarithm is a center-neutral function. Product decomposition on every link preserves parity, and electric multipliers and coordinate projections preserve flux. Thus all intermediate blocks in an individual closed history have the same charge, even before summing log terms. The log ground transform commutes with the cuts, and the vacuum is neutral. Inserting a cut in the trace multiplies each history by the character of its charge. The trivial-extension and support cancellation proof of K7 §§1,3 gives the same connected weights with this extra factor, since both charge and the ancestry are unchanged upon adding unused links. Vertex-disjoint connected components still factor, including the insertion. These statements concern electric insertions in the same ordinary spatial transfer. A magnetic background would change the transfer itself.

## Weighted group-algebra estimate

Use the finite convolution algebra on \(\mathbb F_2^3\). Its unit is the delta function at charge zero. Evaluation at \(z\) is the linear functional \(u\mapsto \sum_e(-1)^{e\cdot z}u_e\), and sends convolution products to scalar products. For \(R\ge1\) use \(\|u\|_R=\sum_e R^{h(e)}|u_e|\). It is submultiplicative since \(h(e+e')\le h(e)+h(e')\).

Let \(W(F)\) denote the connected history weight vector by charge for a connected edge set F, with the same vertex-disjoint polymer gas as K7. A history at every cyclic cut has degree at least four and satisfies (2). In K7b §2 fix \(a>0\) with \(e^{12a}w/v<1\), where \(v>w\) are its radii. Its root count (5) and weighted exponential histories (6) apply to the absolute sum with a charge factor. Because \(R^{h(e)}\le R^{d_\beta/L}\), the only change in (6) is replacement of its degree factor \(X=48C_a e^{3a}e^{-(1-\delta)q}\) by \(X R^{1/L}\). It follows that
\[
 \sup_x\sum_{F\ni x}e^{a|V(F)|}\|W(F)\|_R
    \ \le\ \frac{e^a}{1-e^{12a}w/v}
                  \sum_{d\ge4}(X R^{1/L})^d .                 \tag{3}
\]
This use of the rooted history bound avoids counting a connected completion independently of its drift expansion. It does not use K7b's separate spectral high-trace tail estimate.

Choose fixed \(r>0\) so small that the right side at \(XR^{1/L}=r\) is at most \(\eta=\min(1/8,a/4)\). Choose \(q_0\) so that \(X<r\). Then \(R=(r/X)^L=\zeta^{-L}\) and (3) holds at that R. For the group-algebra polymer partition on a vertex set A, delete a vertex x. As in K7, the ratio of partitions before and after deleting x is the unit plus weights of polymers through x times products of previously obtained inverse ratios. If the previous ratios have norm distance at most \(\eta\) from the unit, the inverse norms are at most \(e^{2\eta}\). The product for F contains \(|V(F)|-1\) inverses. Inequality (3) therefore gives distance at most \(\eta\) for the new ratio, since \(2\eta\le a\). Induction starts at the empty set. The logarithms by convergent power series about the unit each have norm at most \(2\eta\). Summing along a deletion order gives an algebra element \(f\), evaluating to \(\log Z_p[z]\) at every z, with \(\|f\|_R\le 2\eta V\). Evaluations of all ratios are real and positive because their distance from one is less than one. This proves the first line of (1). Subtracting evaluations at 0 and z gives the upper twist cost in (1). The lower twist cost follows from the nonnegative spectral weights of the ordinary electric sectors.

For probabilities let \(f^{\ne0}\) omit the charge-zero coefficient. Choose \(R'=R/(V+1)\ge1\), increasing \(q_0\) uniformly over \(L\ge6\) if needed. Then \(\|f^{\ne0}\|_{R'}\le2\eta V/(V+1)\le2\eta\). The normalized partition vector is
\[
      \exp_\ast(f^{\ne0}) / \exp\big(f^{\ne0}(z=0)\big).
\]
Its coefficients are \(p_e\) by the transfer insertion identity. The numerator has norm at most \(e^{2\eta}\) at weight \(R'\), and the scalar denominator is at least \(e^{-2\eta}\). In particular \(p_e\le e^{4\eta}(R')^{-h(e)}\), proving the last comparison.

## Review scope

Author derivation conditional on the cited histories and their gauge representation bounds. The older winding and charged trace comparisons are YM-R436 and YM-R438b. Here all eight electric sectors are retained simultaneously, and the pressure normalization does not pay an upper estimate of the ordinary neutral partition. No inference about magnetic twist classes, the neutral finite-size seed, or the isotropic spatial continuum follows from (1).


## Independent audit

Kimi K3.1 Pro independently checked (2), the weighted insertion at every cyclic cut, the polymer deletion and normalization. Its conditional acceptance at 956809c9 identified one precise source check: neutrality of the summed Wilson drift would be insufficient to tag individual histories. R455b makes the termwise assertion explicit by grading each link by its twice-spin parity. Every irreducible output of a product adds parities on that link, electric multipliers and Fourier block projections are diagonal, and every retained member of the Wilson multilinear defect uses exactly the same leaf parity. Thus the individual history selection follows from the concrete fusion and drift representation, conditional on the source's absolute convergence estimates. Evaluation of the deletion ratios is real at the real couplings here; norm distance from one then gives positivity. The review did not independently prove the full K7 or K7b prerequisites.
