# YM-SEED71qvzxnn. Deeper recursion and the Gaussian connected terms

## Result

This supplements SEED71qvzxnh (NH) §§3–5 in the notation of SEED71qvzxna (NA). It bounds the recursively generated terms of the high integration at fixed low input x. Direct Taylor replacements at the original observations are priced separately. The main gain comes from using a high-frequency restriction on **every** edge, including Gaussian pairings.

Use \(\lambda=t^{-1/2}\), \(L=\log t\) and integer periodic boxes in four dimensions with comparable polynomial periods. All norms on lattice arrays use counting measure. Write \(O_L\) for bounds with fixed powers of L. Take \(d=b^{-1}\ll r\ll R\ll1\) and \(\lambda\ll R^2\), where \(\ll\) denotes a fixed power saving and all scales are bounded below by inverse powers. The split by \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|\) on mean-zero transverse link fields is
\[
     S:\ \rho_\infty<r,\qquad M:\ r\le\rho_\infty<R,\qquad
     H:\ \rho_\infty\ge R .
\]
The angle a is constant with \(|a|=O(d)=O(\lambda^2)\). Fix \(x\in S+M\) with \(\|x\|_\infty\lesssim_L R\). The high covariance is \(G=P_H D^{-1}\) for the positive scalar Laplacian D, extended by zero. Use \(A=G^{1/2}\). A coordinate test means the projection of a coordinate vector onto the mean-zero low space, with first norm \(O_L(1)\). A Hessian test uses two counting-unit vectors below R.

Write \(E\) for expectation under the **actual** high conditional law, \(V\) for the scaled action minus the log Jacobian, and \(\Psi\) for the high negative log integral. Use
\[
 \Psi'[h]=E V'[h],\qquad
 \Psi''[h,k]=E V''[h,k]-\operatorname{Cov}(V'[h],V'[k]).
                                                                    \tag{1}
\]
Freeze \(a/\lambda^2\) in grading. In (1) take the direct polynomials through grade four for the coordinate and the Hessian mean, through grade three for each covariance input modulo terms constant in the high variable. Denote the resulting quantities by \(C_*,H_*\), respectively. In the definition of these two quantities, use the actual high expectation, with no change in its weight. Estimates (2) exclude the direct errors in replacing the tests in (1), including the cost of changing **both** covariance inputs. Let \(C_{\le3},H_{\le3}\) be the formal coefficients through grade three including their powers of \(\lambda\). Let \(H_4\) be the grade-four coefficient including its power. Then
\[
 \begin{aligned}
 C_*-C_{\le3}&=O_L(\lambda^4 R+\lambda^5/R),\\
 H_*-H_{\le3}&=O_L(\lambda^4),\\
 H_*-H_{\le3}-H_4
           &=O_L(\lambda^5+\lambda^6/R^2)
                                      &&\text{on two soft tests}.
 \end{aligned}                                                      \tag{2}
\]
In particular the grade-five Gaussian term is bounded at **fixed** x, even for its part linear in x. The second line includes the mixed soft–middle test. The sharper signed fourth-order comparison on soft tests must still be supplied. The bounds (2) alone do not extend a range of couplings.

**Conjectured** pending independent review. **Source-claims** are the high conditional moment and endpoint bounds in NH §§2,4, the rooted sums of NA §2, and its high expansion identities (7), (9). Here we use those bounds as explicit premises. No higher determinant estimate, uniform chart coverage or physical thermal bound is asserted.

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only d15d2c43e "$N" | grep -E '/YM-(R(369|373|375)-|SEED71qvzx(n[achlm]|mj)-)'
~~~

### 1. Inputs and recursion

Assume the high-law estimates of NH (2), (4) and negligible high integration-by-parts boundary errors for the fixed degrees used here. Write
\[
 \mathcal U=\nabla_y V(x+y)-Dy
          =\sum_{i=1}^3\lambda^i U_i+\mathcal U_*.
\]
The last summand has the two bounds of NH (5), namely its maximum norm and the operator norm of its high derivative are \(O_L(\lambda^4)\) in every needed fixed probability norm. It is used as a terminal vertex of grade four. The direct polynomials and the \(U_i\) have the following properties from NA and NH.

* An action vertex of grade j with m angular insertions has \(j+2-2m\) other slots. A determinant vertex has \(j-2m\). The count includes its original marks, outputs, and all remaining fields. Freeze the constant angular factors in its translation-invariant tensor. The rooted sums are \(O_L(1)\) from any one slot. The determinant uses derivatives at zero of total order at most four. Its internal kernels remain together inside one such tensor.
* All nontrivial recursive vertices have positive grade. Grade zero in the direct means is independent of y, and the covariance inputs start at grade one after removing constants. Each occurring grade-one vertex is the local action cubic \(S_3\) at zero angle. A possible one-slot term of that grade is translation invariant and killed on nonzero modes. The cubic vanishes on three constant inputs. The order-one Hessian mean is independent of y on two soft tests because their frequencies cannot add to a high one.
* For the estimates of actual terminal terms use NH (4) also with its interpolated high variables. In particular the output through G of an unmarked cubic with its two remaining fields equal to \(x+Y\), where Y is the interpolation there, has individual fixed moments \(O_L(1)\). A fixed first difference on that output has the same bound. This estimate concerns the sum at an output, with the equal interpolations retained.

Use the inverse \(\mathcal R\) of the positive Gaussian Ornstein–Uhlenbeck operator with constants removed. For polynomial f,
\[
   \nabla\mathcal R f(y)=
     \int_0^1 E_\gamma\nabla f(uy+\sqrt{1-u^2}Y_\gamma)\,du,
   \qquad
   \mathcal Bf=\langle\nabla\mathcal R f,G\mathcal U\rangle .
\]
Here each auxiliary \(Y_\gamma\) is independent with centered Gaussian law \(\gamma\) of covariance G. The identities up to negligible boundary errors are
\[
 \begin{aligned}
 Ef&=E_\gamma f-E\mathcal Bf,\\
 \operatorname{Cov}(f,g)
   &=E\langle\nabla\mathcal R f,G\nabla g\rangle
                        -\operatorname{Cov}(\mathcal Bf,g).
 \end{aligned}                                                      \tag{3}
\]
Recurse through grade seven. Stop above seven and whenever \(\mathcal U_*\) occurs. The covariance may join its components once at unchanged grade. Subsequent insertions increase the grade, so the number of operations and all degrees are bounded. The covariance starts with two marked components. In a Gaussian scalar branch their joining and the other insertions have built a connected tree, just as in the branch starting with a single mean. Each edge of this tree is a G. New auxiliary fields in the interpolation formula do not disconnect it.

For a true terminal term with N vertices, v of grade one, and total grade n including the powers at the original observations, the count of NH §4 is
\[
             O_L\big(\lambda^n R^{-2(N-1)+v}\big).               \tag{4}
\]
For clarity each scalar tree has \(N-1\) explicit G kernels of first norm \(O_L(R^{-2})\). A terminal covariance has \(N-2\), and the two A factors from the high variance estimate together cost \(R^{-2}\). Each grade-one vertex gains R by moving a first difference onto either of two chosen nonrandom legs, unless it is the end cubic handled by the third premise above. Such a cubic and its G together cost \(O_L(1)\), which also covers a difference from the adjacent vertex. For an isolated marked cubic in a terminal covariance, the variance derivative uses a field slot. Sum along the connecting tree with the rooted bounds and use counting second norms between unit marks or a mark and a differentiated output. For the terminal remainder hit by a derivative, use its operator bound on this arriving vector, followed by A. This is the terminal estimate of NH, with the same proof for the fixed larger number of operations. It uses fixed moments, not a random supremum over the outputs of an end cubic.

Since
\[
                 -2(N-1)+v=2-n+\sum_{j_i\ge2}(j_i-2),
\]
the count saves **two** powers of R when \(\mathcal U_*\) occurs. In a Gaussian scalar branch expanded into p specified x leaves it also has the general bound
\[
             O_L\big(\lambda^n R^{2-n}
                               \prod_{a=1}^p\|x_a\|_\infty\big)   \tag{5}
\]
at the grades \(n\ge4\) used below. This follows by the extracted-input argument of NH §4, using low support for those leaves and the Gaussian end-cubic estimate with x set to zero. Alternatively, localize the G edges and pair the remaining Gaussian leaves as in §§2–3 below. No extraction is made inside the nonpolynomial terminal term.

### 2. Gaussian terms with at most three external legs

In a Gaussian scalar branch let l be the number of original marks, one or two. After extracting p low fields as separate leaves, suppose \(l+p\le3\) and \(n\ge4\). We claim the stronger estimate
\[
             O_L\big(\lambda^n R^{4-n}
                              \prod_{a=1}^p\|x_a\|_\infty\big).    \tag{6}
\]
All statements here are multilinear. Repeated x inputs need not be distinguished after applying the bound.

Apply Wick pairing including the final Gaussian y and all independent auxiliary fields. Condition first on their scalar interpolation parameters. Every covariance joining two interpolated field occurrences is a scalar of modulus at most one times G, since the interpolations are scalar linear combinations of the same independent Gaussian copies with coefficient vectors of norm at most one. Polynomial derivatives only add bounded scalar coefficients. Thus each nonzero Wick term is a connected multigraph with the original tree and additional G edges. Loops from a vertex to itself and parallel edges are allowed.

**There is no bridge in any contributing graph.** An edge whose deletion disconnects the graph carries the signed sum of the external momenta on either part. This follows by translation invariance at each vertex, including a nonlocal determinant vertex kept as one tensor. Angular inputs contribute zero momentum. With at most three external legs, one part has at most one such leg. Thus the edge carries zero or one low momentum up to sign, contrary to its high support. This argument is an exact vanishing test before taking absolute values. It can be checked on plane waves and extended by multilinearity on the finite grid. We do not sum the absolute Fourier coefficients of x. In particular the argument applies to a projected coordinate.

Split each G into dyadic smooth shells of scale \(s\ge R\) up to constants, retaining the high projection. For zero, one or two fixed first differences the shell kernel has bounds
\[
            \|\nabla^j G_s\|_1\lesssim_L s^{-2+j},
           \qquad \|\nabla^j G_s\|_\infty\lesssim_L s^{2+j}.
                                                                    \tag{7}
\]
Use the ordinary transverse multiplier and the smooth shell bounds of NA §4. The sharp rectangular cutoff costs logarithms in first norm. The maximum bound follows directly from at most \(C W s^4\) Fourier frequencies at that scale and pointwise multiplier \(O(s^{-2+j})\). One may round the shell labels to powers of two between scales comparable with R and one, with only fixed constants.

Take a maximum-scale spanning tree, inserting the largest labels first whenever they join different components. Use the first bounds in (7) on tree edges and the second on all remaining edges. Each grade-one cubic gains its **largest incident scale**, including scale R for any external input. Indeed translate each local stencil to put one chosen leg at the summation site. Subtract the common zero-shift term by the vanishing on constants and telescope onto either remaining leg. Differences landing on an edge use (7), even when both ends differentiate the same kernel. On low inputs insert a smooth cutoff of scale R equal to one on their support, with first norm bounded and first difference of first norm \(O(R)\). For a coordinate first apply the actual low projection at cost \(O_L(1)\). The same tensor identities hold when slots are subsequently identified by a self-loop.

After using maximum norms on the complementary edges, sum outward from either original mark using the tree first norms and the rooted vertex bounds. In taking the second norm between two marks use both the row and column bounds. A single projected coordinate uses its first norm. Summing over a leg of a nonlocal vertex at a removed edge is included in that vertex's rooted sum. These operations bound the fixed-shell cost, apart from the external factors and logarithms, by
\[
       \prod_e s_e^{-2}\;
       \prod_{e\ {\rm outside\ tree}} s_e^4\;
       \prod_{v\ {\rm grade\ one}} \max(R,\max_{e\ni v}s_e).
                                                                    \tag{8}
\]
Thus the loop gain is counted in position space and does not use a momentum-space norm of the low inputs.

### 3. Cutting at every scale

At a dyadic threshold between R and the top scale call the edges below the threshold small. Let m be their number, C the number of components after keeping only the large edges, including isolated vertices, and u the number of grade-one vertices without any large incidence. Exactly \(C-1\) small edges are in the chosen tree, hence \(m-C+1\) small edges are outside it. The cumulative inverse power in (8) at this threshold is
\[
                      2m-4(m-C+1)-u
                           =4(C-1)-2m-u.                           \tag{9}
\]
If \(C=1\) this is nonpositive. For \(C\ge2\), contract each large component. Every contracted vertex must have at least two edges leaving it, since a sole leaving edge would have been a bridge. Consequently \(m\ge C\). Every large component costs at least two grades except possibly a singleton of grade one. Such a singleton cannot carry a large self-loop, since its cubic would have at most one slot left for attaching to the other components. Therefore every exception is counted in u, and \(n\ge2C-u\). These two inequalities make (9) at most \(n-4\).

For dyadic labels the logarithm to base two of the product (8) is the sum of the cumulative inverse powers over successive thresholds, up to a bounded error from rounding the extreme labels. It is at most \((n-4)\log_2(1/R)+O(1)\). There are only polylogarithmically many assignments because the graph has bounded size. This proves (6), also in the presence of arbitrarily different internal scales. In particular a two-edge connection to a subgraph at much higher frequency is charged by (9). No gain from a cancellation inside that subgraph has been assumed.

The same argument gives a separate verification of (5) with arbitrarily many low leaves at these fixed grades. A singleton grade-one vertex with a self-loop and one connecting edge has no external leaf, so that connecting edge would carry zero momentum. Thus \(n\ge2C-u\) still holds for contributing graphs with \(C\ge2\). Connectivity gives \(m\ge C-1\) without excluding all bridges. Formula (9) is then at most \(2(C-1)-u\le n-2\), as required.

### 4. Grade accounting

The number p of x leaves satisfies \(p\equiv n-l\pmod 2\) by the slot counts in §1 and pairing of all nonexternal slots. When \(p=0\) a scalar with one low mark is zero since translation invariance leaves a constant output and the coordinate is projected off zero. With two marks and \(p=0\), disjoint bands give zero by the same argument. These assertions concern Gaussian terms at the fixed angle, not terminal true expectations.

The following bounds on **Gaussian scalars** omit the common \(\lambda^n\) and logarithms, and include \(\|x\|_\infty\lesssim_L R\).
\[
\begin{array}{c|cccc}
     n&4&5&6&7\\ \hline
 \text{one projected coordinate}&R&R&R^{-1}&R^{-1}\\
 \text{two low unit marks}&1&1&R^{-2}&R^{-2}
\end{array}                                                        \tag{10}
\]
For the first row use (6) for one or two x's and (5) for the rest. At even n the first possible count is one, then three. At odd n the first nonzero count is two, then four. In the second row use (6) for zero or one x and (5) from two onward. For example, at grade six without x one gets \(R^{-2}\) directly from (9). Two or more x's give \(R^{-4}R^2\) or better. At grade seven one x costs \(R^{-3}R\), and at least three cost \(R^{-5}R^3\) or better.

In grade five with two marks the part linear in x has the bound \(O_L(\lambda^5 R^{-1}\|x\|_\infty)\). The terms of degree at least three together cost \(O_L(\lambda^5 R^{-3}\|x\|_\infty^3)\) by (5). This improves the linear estimate in NH (9) and gives \(O_L(\lambda^5)\) at fixed input. It also applies to the mixed soft–middle slot. A later average of the linear term may still use its value on the mean.

True terminal terms with \(\mathcal U_*\) start at grade five for a coordinate or a general Hessian, and grade six for the two-soft Hessian. Indeed two covariance inputs have total grade at least two, and the only grade-one two-soft Hessian term is independent of y. From (4) the terms with this remainder are \(O_L(\lambda^5/R)\) in the former cases and \(O_L(\lambda^6/R^2)\) in the last, since each has the extra two powers. In particular even the mixed **terminal** grade five is within \(O_L(\lambda^5 R^{-2})\). The remaining terminals past seven together cost \(O_L(\lambda^8 R^{-6})\) by (4). This is \(o(\lambda^6 R^{-2})\) by the power slack in \(\lambda/R^2\). These estimates prove (2). More explicitly, for two general marks the terms after grade four together are \(O_L(\lambda^5/R+\lambda^6/R^2)\). The coordinate bound in (2) is \(O_L(\lambda^4 R)\) under the same power slack.

### 5. What stays separate

Through grade three the retained terms are unchanged from NH, by the same identities (3). The Hessian through four is also complete in this recursion. In its direct mean a further score insertion of grade at least four would require an initial y-dependent term of grade at least one. In the covariance the other input has grade at least one. Thus the formal identifications in NA (10), (13) apply through the indicated orders. This is a statement about the Taylor coefficients at a fixed box. We never need the **complete** grade-five through grade-seven coefficients of the true chart.

For instance, if one keeps \(Q_a\) exact in NA (13), let \(\mathcal P\) denote its displayed part. Its angular orders beyond grade four have operator cost \(O(d^3)\). On two soft marks the nonrecursive grade-four accounting of NA after (13) gives, with \(B_H\) an available norm bound on \((W\beta_H)''(0)\) in these slots,
\[
  |(H_*-\mathcal P)[h,k]|\lesssim_L
     \lambda^2 dR+\lambda^4 R^2+\lambda^4 B_H+
                    d^3+\lambda^5+\lambda^6/R^2.                   \tag{11}
\]
Here one uses the **signed** grade-four identity, including its genuine angular columns. The unsigned grade-four line in (10) cannot replace that identity. For a projected coordinate the lower orders of NA (14) retain the separate discarded changes \(O_L(\lambda d R^2+\lambda^3 R^3)\) before adding the first line of (2), with the angular remainder of \(Q_a x\) beyond grade three bounded by \(O_L(d^2 R)\).

For orientation, if \(R=\lambda^\zeta, d\asymp\lambda^{2+\sigma}\) with \(0\le\sigma<\zeta<1/2\), the two new soft charges \(\lambda^5,\lambda^6/R^2\) divided by \(d^2\) have exponents \(1-2\sigma\) and \(2-2\zeta-2\sigma\), both positive. This is only the recursion check.

**GAP.** All estimates for (1) itself require adding the direct replacement errors to (2) and (11). In particular the NH direct covariance error \(O_L(\lambda^5/R)\) and direct Hessian-mean error \(O_L(\lambda^4 R)\) do not in general have the required savings near \(\sigma=1/2\). This argument neither estimates those errors nor supplies a sharpened bound on \(B_H\). The conditional high estimates and the middle-band argument must also hold at any proposed new exponents.
