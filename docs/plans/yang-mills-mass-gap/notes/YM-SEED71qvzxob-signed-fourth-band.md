# YM-SEED71qvzxob. A signed soft row after a fourth frequency split

## Statement and inputs

**Conjectured**, conditional on the stated paper **Source-claims**. This note is abbreviated FS in the last-band calculation. FB is SEED71qvzxoa at b3f6302fa. The evidence for the high sixth coefficient appears separately in NZ at 530397f0e.

Use the periodic four-dimensional SU(2) Wilson chart of NW with the full log Jacobian j including the twelve constant columns. Uppercase suffixes abbreviate SEED71qvzx followed by the suffix. FB denotes the companion *A fourth band in the ordinary Wilson chart*. The calculation uses NV, NW and their inputs, notably NA, NC, NL, NR, NS and NT. We assume the preliminary high and intermediate curvature and **upper** middle mean of FB. The reference geometry and the signed three-loop constant are separate.

Use choice C of FB with the following powers.
\[
 \begin{gathered}
 L=\log t,\quad \lambda=t^{-1/2},\quad
 1\le\sigma\le1.001,\quad d=b^{-1}\asymp\lambda^{2+\sigma},\quad
 b\le N_i\le2b,\qquad\theta=d/\lambda,\\
 R=\lambda^{.95},\qquad Q=\lambda^{1.01},\qquad
 r=\lambda^{2.0025},\qquad
 S=[0,r),\quad M=[r,Q),\quad I=[Q,R),\quad H=[R,\infty).
 \end{gathered}                                                     \tag{1}
\]
Thus FB's N, M and q are our M, I and Q. Use maximum chord frequency and the mean-zero co-closed subspace. Fix the angle a anywhere in the allowed set of NK (3) and write
\[
 v=\lambda(x+y),\quad x=p+i,\quad p=z+m,\qquad
 z\in S,\ m\in M,\ i\in I,\ y\in H .
\]
The product cutoffs on \(z,m,i,\lambda y\) are respectively \(\epsilon\theta,QL^{12},RL^{12},c_*R\) in maximum norm. Starting with \(V=tS_a(v)-j_a(v)\), denote successive negative log integrals over H, I, M by \(\Psi(x),\Xi(p),\Phi(z)\). Expectations \(E_H,E_I,E_M\) use these successive actual laws given x, p, z. All curvature derivatives are scaled, except derivatives of individual j and S. Grades count powers of \(\lambda\) with \(a/\lambda^2\) frozen. Write \(H_{\le4}^A,C_{\le4}^A\) for the full formal Hessian and gradient through grade four after Gaussian elimination of the frequencies A. Use counting norms and \(O_L\) allowing fixed logarithmic powers.

Assume the preliminary estimates of FB at C. In particular the high law satisfies NW (4), \(\Psi''|_I\asymp D|_I,\ \|E_I i\|_\infty\lesssim_L Q\), and on the remaining space \(\|\Xi''-Q_a-\lambda S_3[p]\|\lesssim_L\lambda^2Q^2\), where \(Q_a\) is the bare action Hessian and \(S_j\) the zero-angle jth action tensor at zero. Thus \(\Xi''|_M\asymp D|_M\), D the positive Laplacian. Use the corresponding centered D-metric tails, Poincaré and upper cutoff estimates, and the uniform chart inverse. The final M mean step will use an averaged score estimate.

Let \(\mathfrak M^H_6\) be the fixed-box grade-six Hessian coefficient of the negative log high integral at zero x and a, with its power removed. It includes **all** Taylor terms of j through degree six. Then the proposed comparison on soft counting-unit tests is
\[
 \boxed{\quad E_M\Xi''-E_M H_{\le4}^{H\oplus I}
                    =\lambda^6\mathfrak M^H_6+O_L(\lambda^{6.01}).\quad}   \tag{2}
\]
In particular an upper bound on the negative part of \(\mathfrak M^H_6\) on S of size \(o(\lambda^{2\sigma-2})\) suffices for the soft lower curvature. A norm estimate with that rate suffices for two-sided curvature. At \(\sigma=1.001\) the required power is .002. The calculation leaves the signed constant at R.

**Evidence.** The fixed-order derivation below uses these exact versions of the high expansion and upper conditional comparison.

~~~sh
git show 782446139:docs/plans/yang-mills-mass-gap/notes/YM-SEED71qvzxnw-fifth-score.md
git show b3f6302fa:docs/plans/yang-mills-mass-gap/notes/YM-SEED71qvzxoa-four-band-conditional.md
~~~

### 1. A determinant estimate using the smallest scale

We distinguish preliminary moments, under \(E_I E_H\) at any fixed allowed p, and joint moments, under \(E_M E_I E_H\) given z **assuming temporarily** \(\|E_M m\|_\infty\le\epsilon\theta\). All probability norms below are of fixed finite order and the estimates are uniform as indicated. Let s range over dyadic rectangular frequencies from d to order one, with the zero block treated separately at d and the bands clipped to their actual endpoints. In a dyadic field piece at s, the maximum norm of v costs \(O_L(\lambda s+d)\) in the joint case. In the preliminary case the M part costs only \(O_L(\lambda Q)\), supported at frequencies at least r. These statements follow from the centered estimates and the projected means, using sharp first norms.

Use MJ (3) with \(P\) the gradient-plus-constant projection, complement \(I+\Delta\), and fixed kernels K of order zero or minus one as in NR §1. In this section I in the complement formula denotes the identity. Define
\[
    b_s=\lambda+d/s+\mathfrak e\,\lambda Q/\max(s,r),\qquad
       \mathfrak e=1\text{ preliminarily},\quad 0\text{ jointly}.
\]
For shell projectors \(\Pi_a,\Pi_b\) (letters a,b local to this estimate), the row and column first norms of \(\Pi_a\Delta\Pi_b\) are \(O_L(b_{\max(a,b)})\). Indeed the linear multiplier \(P\,{\rm ad}(v)B_0 P\) uses only field frequencies \(O(\max(a,b))\). Between nonconstant gradient columns it is symmetric by R369 (7) and co-closure. Transpose if needed to place the inverse on the larger frequency. A constant input has bounded \(B_0\), and a constant output against a gradient has that inverse on the gradient already. The order-zero \(C-I\) costs \(O_L(\lambda^2)\). Pure angular coefficients have size \(O(d)\) and preserve frequency. The mixed angular coefficients cost \(O_L(\lambda d)\) even before division by the minimum d. All kernel first norms on individual shells cost logarithms after the indicated inverse powers. In the M contribution there is nothing below a small multiple of r on both sides. This proves the bound also with the last term of \(b_s\).

For \(H'=P\,{\rm diag}(h)K,\ \|h\|_2\le C\), and \(j=k+l\) fixed, we obtain
\[
 \begin{split}
 \|\Delta^k H'\Delta^l\|_{\rm HS}
       +\sup_i\|e_i^* K\Delta^j\|_2 &\lesssim_L\sup_s s\, b_s^j,\\
 \sup_i\|\Delta^j P e_i\|_2&\lesssim_L\sup_s s^2 b_s^j.                \tag{3}
 \end{split}
\]
Insert all shell projectors, with s now the **smallest** shell in the product. For a chain terminating on a vector \(e_i\), propagate in first norm to that shell, use the shell projection again from first to second norm at price \(O(s^2)\), then continue in second norm. For the marked product use the same argument on whichever side of the diagonal contains s, from the diagonal outward. The resulting uniform column or row second norm against the squared diagonal weights gives the Hilbert–Schmidt estimate. K costs at most \(1/s\) up to logarithms. All suprema over sites or marked inputs here are controlled by the same field maximum bounds. Thus in joint moments the first line costs \(O_L(\lambda^j+d)\), the second \(O_L(\lambda^j+d^2)\). Preliminarily, the first line costs \(O_L(\lambda^j)\) for \(1\le j\le2\), the second for \(1\le j\le3\), by the additional prices \(r(\lambda Q/r)^j,r^2(\lambda Q/r)^j\).

Write \(j'_{\le k},j''_{\le k}\) for the Taylor polynomials of the unscaled derivatives with v of weight one and a of weight two. The error bounds below include the outside scalings and use maximum norm for the gradient and operator norm for the Hessian.
\[
 \begin{array}{c|cc}
  &\lambda(j'-j'_{\le k})&\lambda^2(j''-j''_{\le l})\\ \hline
 {\rm preliminary}& k=4,\ O_L(\lambda^6)& l=2,\ O_L(\lambda^5)\\
 {\rm joint}& k=5,\ O_L(\lambda^7)& l=4,\ O_L(\lambda^7).
 \end{array}                                                        \tag{4}
\]
In the preliminary Hessian the **signed high average** of that remainder costs \(O_L(\lambda^5R)\) in the outer I moments.

For the resolvents use the exact finite inverse identity of NR and NT. In the gradient stop at five deltas for the preliminary remainder, six for the joint. Put two or three on the row, respectively, and three on the column in both cases. For the double trace in the Hessian stop at three or five total deltas. Since the inverse commutes with its own increment, split these between the two marked factors as one plus two or two plus three, respectively. This works for every distribution across the gaps by allocating the adjacent powers from each gap to either mark. Use (3) and the uniform inverse. In the single second-mark trace use its summable coefficients times the same row and column estimates. For the signed preliminary Hessian keep **three** deltas and bound the four-delta remainder by two plus two.

For finite monomials, a cycle with p marked slots costs \(O_L(s^{4-p})\) times the block costs of the unmarked factors. Indeed for a single marked diagonal take a maximum entry of the remaining chain by passing at s from first to maximum norm at price \(O(s^4)\). For two separate marks use this estimate on the segment containing s, and the row and column first norms on the other segment. The two unit tests then sum by Schur. If both marks share a site use their summable product. The fixed marked kernels lose at most \(1/s\) each. This proves the stated cost also for the homogeneous parts of a changed mark, with their extra coefficient sizes. The smooth local log determinant is easier.

Specifically a term with u factors v and h angles costs at most
\[
     C_L s^{4-p}
       b_s^u (d/s)^h .                                               \tag{5}
\]
Each linear \(P\,{\rm ad}(v)B_0 P\) uses the co-closed bound proved above. The \(d/s\) term inside \(b_s^u\) pays for soft fields even at zero angle. Higher local changes in \(C-I\) are of order zero, and any angular multiplier times a nonconstant coefficient has at most one inverse paid by its angular factor. Local smooth Taylor tails obey the same estimates with the corresponding vanishing factors. Jointly, expanding the positive bound and taking endpoints gives \(O_L(\max(\lambda^u d^h,d^{4-p}))\). Thus for the joint gradient, \(u+2h\ge6\) gives at most \(\lambda^6\) before scaling up to logarithms. For the joint Hessian \(u+2h\ge5\) gives at most \(\lambda^5\) up to logarithms. For the preliminary analogs the maximum of each additional monomial can be checked at \(s=d,r,1\), by expanding the positive bound in (5). At d the price is at most \(O_L(d^{4-p})\), at 1 use \(\lambda^u d^h\). At r the exponent is at least
\[
                 (4-p)2.0025+.0075u+.9975h .
\]
This suffices even for the signed preliminary Hessian beyond weight three. This proves (4).

For the signed preliminary Hessian at weight three, the \(av\) terms are bounded by \(O_L(d\lambda)\) unscaled. For the pure cubic with a field in x, a linear block on that input has improved bound
\[
    O_L\!\left(\lambda\min(1,R/s)+d/s+
                       \mathfrak e\,\lambda Q/\max(s,r)\right).
\]
At \(s>R\) this follows by using the full x maximum and dividing by s. A local product involving that field uses its extra factor R directly. Thus the price is \(O_L(\lambda^3R)\) before scaling, checking (5) also at R. For the pure high cubic use NR §4 at fixed x. With largest field frequency u, the entrywise high expectation is \(O_L(\lambda u^2)\) on scaled y by one integration by parts on the smallest field and NW (4). The five-line loss is at most \(1/u\) by the singleton support test. This proves the signed assertion after restoring the three field scalings and two derivative scalings. One may not use co-closed cancellation on the individual entries of a signed moment tensor after taking absolute values.

### 2. The two high error budgets

Put \(C=C_{\le4}^H,\ \mathcal H=H_{\le4}^H\). They are the gradient and Hessian of the same polynomial. In preliminary probability moments over I we claim
\[
 \|\Psi'-C\|_\infty=O_L(\lambda^{5.95}),\qquad
 \|\Psi''-\mathcal H\|_{\rm op}=O_L(\lambda^{5.05}).                  \tag{6}
\]
In joint outer M,I moments the second bound improves to \(O_L(\lambda^{5.95})\). More precisely, **after** taking the outer expectations,
\[
 \begin{aligned}
  \|E_M E_I(\Psi'-C)\|_\infty&\lesssim_L\lambda^{6.05},\\
  E_M E_I(\Psi''-\mathcal H)|_{S,S}
       &=\lambda^6\mathfrak M_6^H|_{S,S}+O_L(\lambda^{6.05}).
 \end{aligned}                                                      \tag{7}
\]
Here and below the x variables in C and \(\mathcal H\) are the actual random ones. A joint estimate assumes the temporary mean hypothesis from §1.

For (6) first take the preliminary gradient. In NW keep the high score insertion and direct action through grade five, with the direct determinant through grade four. The true insertion error costs \(O_L(\lambda^6)\) in maximum norm by (4), and this **mean** needs no derivative on the final insertion. Stop at any fixed order with \((N+1)(1-.95)+1.90\ge7\). Thus NW (6)–(7) for true terminals cost at most \(O_L(\lambda^7+\lambda^7/R)\). A fifth determinant tensor on an insertion uses NW §4 because of its outgoing high projection. Scalar Gaussian terms above grade four cost \(O_L(\lambda^5 R^2+\lambda^6)\) by NV (1) and NW (10).

The direct gradient of weight five including its scaling has preliminary outer price \(O_L(\lambda^5 R)\). The angular terms \(av^2,a^2\) obey this directly. An x in the quartic improves (5) as for the cubic in §1, with \(s^3\) in place of \(s^2\). The all-high quartic differs from its high Gaussian constant by \(O_L(\lambda)\) before the five scalings by NT (7), using the individual B bound of NW (4). Projection removes that constant. These are bounds after \(E_H\) with outer moments, since the deterministic shell estimates hold in such moments by Jensen.

For the preliminary Hessian instead retain both covariance inputs and inserted scores through grade four, and use (4) for their maximum and derivative errors \(O_L(\lambda^5)\). In a covariance input the derivative refers to the high gradient of the marked score error. The standard deviation of the actual marked score is \(O_L(\lambda)\) by NW §3. Thus covariance replacement costs \(O_L(\lambda^6/R)\) by conditional Poincaré. The same cost covers true insertions by NW (7), including when the variance derivative hits the terminal. The direct determinant error is \(O_L(\lambda^5R)\) after the high average. Keep the action in the mean through six and use NV (1). This proves (6). For the joint moment improvement use the grade-five insertions and covariance inputs of NW as written, with (4) giving even the gradient bound beyond that prescription. The proof of NW (3) gives the improved bound before outer averaging, since every signed high comparison just used is made at fixed x before the outer moments. Equivalently use the refinement below, estimating an exposed x of frequency below R by its cutoff until explicitly averaging it.

### 3. Direct high means to order six

For (7) use both covariance inputs and the high insertions through grade five and the direct means through six. For the latter retain the sixth weighted determinant contribution separately. By (4) the unexpanded direct errors cost \(O_L(\lambda^7)\). The fifth-grade insertion prescription has maximum and derivative errors \(O_L(\lambda^6)\), since the added sixth homogeneous jets cost \(O_L(\lambda^6)\) by (5). The true terminal and covariance replacement costs are \(O_L(\lambda^7+\lambda^7/R)=O_L(\lambda^{6.05})\) by NW §§2,5. In particular every ordinary coefficient of the covariance through grade six is present, since its two inputs start at grade one. The same holds for high insertions in the direct means since only a positive-grade observation can depend on y.

Use (5) to separate the direct sixth determinant term. At degree six with an angle the contribution is \(O_L(\lambda^7)\), since \(d\le C\lambda^3\) and the number of angles in a nonzero gradient or Hessian is at most two. In the pure term with at least one x argument we apply the improved block estimate in §1 to obtain \(O_L(\lambda^6 R)\). The worst endpoint prices for the Hessian before scaling are \(O_L(\lambda^4 R+d^2)\) from \(s=1,R,d\), and for the gradient \(O_L(\lambda^5 R+d^3)\). These bounds include local products.

The remaining degree-six term has four high fields in the Hessian or five in the gradient. Its actual high expectation can be replaced by the high Gaussian at error \(O_L(\lambda^7)\) after scaling. To check this, fix ordered high dyadic radii \(u_1\le\cdots\le u_k,\ k=4,5\). At any specified entries the discrepancy of the two moments of the scaled y pieces is at most
\[
                            C_L\lambda\prod_{j=2}^k u_j .
\]
Integrate on the first entry. The score error costs this much by the projected individual B estimate. In any paired term use the induction hypothesis on the remaining entries, paying \(C u_1 u_j\) for the first pair. This suffices since \(u_1\) is smallest. The base case is the high mean. The covariance used here is \(G_H\) and the cutoff error is negligible.

In a six-kernel cycle with each field separate the biggest field forces a kernel at least comparable to \(u_k\), and at least two kernels have scale \(\gtrsim u_{k-2}\) because one edge can cover at most two of the three largest field vertices. The NR (8) rooted loss is therefore at most \(C_L/(u_k u_{k-2})\). For five kernels at most two fields share a vertex with another slot, so at least two singleton fields remain and the loss is at most \(C_L/u_2\). Shorter cycles cost logarithms. These support tests precede the componentwise bound, and all the denominators are paid by the product from \(j=2\). The Gaussian gradient here vanishes. The Gaussian Hessian is part of the full grade-six constant. This check avoids applying the recursive uniform rooted price to an unrestricted sixth derivative.

For the **direct fifth** determinant contribution to the means, handle any part with no high field as follows. Mixed and pure angle terms satisfy the indicated sixth-order accuracy when evaluated on x only, after projection of the constant gradient. In particular the gradient \(av^2\) costs \(O_L(\lambda^3 d R^2)\) and the Hessian \(av\) costs \(O_L(\lambda^3 d R)\). The pure low terms from the five-line tensor have price \(O_L(\lambda^5R^2)\) or smaller by (5) with every linear factor restricted to x. Indeed the two-mark maximum before scaling is \(\sup_s O_L(s^2(\lambda\min(1,R/s)+d/s)^3)=O_L(\lambda^3 R^2+d^2)\). All terms containing a high variable can enter the same recursion as ordinary observations. At least one high leg is then present on the fifth tensor. At grade five itself a self-pair gives a rooted bound \(O_L(1)\) because the G shell maximum is \(O(u^2)\) and the fifth vertex costs \(O_L(1/u)\) there. The coordinate Gaussian constant is projected out, the remaining coordinate terms have at least two x's, and a Hessian linear term uses only x below \(2r\) by translation. That low piece costs \(O_L(\theta)\) in joint moments by the M mean hypothesis and the inverse diagonal below \(2r\). Hence all these grade-five costs fit (7).

### 4. Gaussian comparisons needed for (7)

Terms involving at least one five-line vertex and at least two vertices in all satisfy NW (10), also for a direct fifth observation with a high input. Graphs of grade at least seven thus cost \(O_L(\lambda^7/R)\) or less after summing to the fixed stopping order. At grade six there are only two vertices, the exceptional one and a cubic. The refined threshold count in NW §5 gives the exponent \(6-n\) **before** x factors if there is no bridge. With a bridge, a coordinate has at least three x inputs, giving \(O_L(\lambda^6R)\). For the two-mark case with a bridge and exactly two x inputs use the thin restriction below. Bounded rooted extra vertices with angular inputs or additional action vertices are covered by NV §5. In comparing at grade six, use the complete ordinary coefficient as justified above.

For the remaining terms with the quartic Jacobian, NV (1) handles grades at least seven, and the coordinate at grades five and six. Here a retained extra action term at grade six with a coordinate and no high insertion has at least one x after the Gaussian contraction and projection. Its cost also fits. For the Hessian at grades five and six, an angular factor in the weighted polynomial brings \(\lambda^\sigma\) in addition to the bounds of NV (1), since those bounds allow \(a/\lambda^2\) of order one and hold at each fixed angular count. At zero angle, let P be the number of x arguments. At grade five the \(P=1\) bound of NV (1) is a rooted bound of order one before the x factor, by NV (9). Again use x below \(2r\). For \(P\ge3\), NV (8) gives at least \(R^2\) after the x factors, since \(n=2j+P\) gives \(j\le1\) in that formula.

At grade six \(P=0\) contributes to the desired constant. For \(P\ge4\) the same \(R^2\) argument works. For \(P=2\) use the centered tree representation of NV §3 with \(j=2\) there. The single centered vertex costs \(O_L(1)\) before the x's, by the second line of NV (4) with four slots. In any actual tree with at least one connecting edge, deleting it separates the four inputs into two pairs, each consisting of one soft test and one x. Indeed a single input is below R, and the two soft tests alone are also below R. This argument applies also to the exceptional bridge case above. Impose the restriction
\[
                         R-2r\le \rho_\infty<R
\]
on both x arguments **before** taking rooted sums. The maximum on that layer has second moment \(O_L(Rr+Q^2)\), by the inverse diagonal from at most \(C W R^3(r+d)\) frequencies and the I mean. The rooted cost before these two x inputs is \(O_L(R^{-2})\), by NV (7) or NW §5 with one exceptional vertex. Thus the net dimensionless loss on this row is at most
\[
                 O_L(r/R+Q^2/R^2)=O_L(\lambda^{.12}).
\]
These arguments prove (7), since \(\lambda^5R^2,\lambda^5\theta,\lambda^6R\) and all the stated extra prices are \(O_L(\lambda^{6.05})\). They do not assume a bound on the signed grade-six constant.

For identification, take the formal coefficient in the fixed-box expression for
\[
   E_H V''[h,k]-{\rm Cov}_H(V'[h],V'[k])
\]
at zero x and a. Gaussian recursion with true signs, through grade six, produces precisely \(\mathfrak M^H_6[h,k]\). In particular a quintic Jacobian in a covariance input and a sextic Jacobian in a direct Hessian are both present. Equivalently write \(-\varepsilon\log I\) for the centered potential of NV with \(\varepsilon=\lambda^2\) using the full Jacobian jet through six. Then \(\mathfrak M^H_6\) is the Hessian in the unscaled external field of its \(\varepsilon^3\) coefficient at zero. Centering the high variable does not change that Hessian, by translation and the argument of NV §3 for two low marks. The signs are for the negative log.

### 5. True upper middle recursion

We give the expansion at \(i\in I\), retaining the H-integrated polynomial only through grade four in insertions and covariance inputs. Write \(G_I=P_I D^{-1},\ A_I=G_I^{1/2}\), zero off I. Let
\[
          U=\Psi'-C,\qquad U'=\Psi''-\mathcal H .
\]
By (6), \(\|U\|_\infty\) costs \(\lambda^{5.95}\) in fixed preliminary moments and \(\|U'\|\) costs \(\lambda^{5.05}\), improved to \(\lambda^{5.95}\) in joint moments. Suppress logarithms in the rest of this section. In the identities
\[
  \Xi'=E_I C+E_I U,\qquad
  \Xi''=E_I\mathcal H+E_I U'-{\rm Cov}_I(C+U,C+U)
\]
keep the two direct errors **outside** the recursion. At each fixed p the standard deviation of a unit low marked polynomial score is \(O_L(\lambda R^2/Q)\), by the mixed gradient norm and Poincaré. Indeed the grade-zero cross vanishes, the general cubic gradient costs \(O_L(\lambda R^2)\), and the remaining gradients fit that bound by NA (11) and the fourth-grade rooted sums. The centered marked U has standard deviation \(O_L(\Lambda/Q)\) in outer moments for either \(\Lambda=\lambda^{5.05},\lambda^{5.95}\) as appropriate. Thus the covariance replacement costs
\[
                   O_L\big((\lambda R^2+\Lambda)\Lambda/Q^2\big).
\]
The cross term has powers 5.93 and 6.83, respectively.

Use NW (5) on the I Gaussian with interactions \(P_I(C-Dx)+P_I U\). The boundary error is negligible by FB. All inverse Ornstein–Uhlenbeck interpolations use the polynomial vertices only, so Gaussian values outside a chart present no extension problem. Stop immediately on insertion of \(P_I U\) or above total polynomial grade six. Here are the detailed counts.

A retained H-integrated vertex of positive grade at most four and with l field slots has a rooted cost \(O_L(R^{4-l})\) after removing its \(\lambda\) powers, with **one exception**. Angular tuples now cost \(\lambda^\sigma\lesssim R\) per slot, in addition to the two grades each. Use NA (11), including the tree estimates, or NV (7) with loop index 0 or 1. In detail the vertices without angles at grades one to four have respectively 3, \(4,2\), \(5,3\), \(6,4,2\) slots. At the last two-slot vertex the two-loop term need only have rooted cost \(O_L(1)\) by NV (4). It is a translation-invariant matrix B of grade four, with operator norm \(O_L(R)\) by NC (2) or NL (1), before the power. This is the exception. All rooted estimates here include smooth restrictions equal to one on the frequencies being tested, and the costs of sharp projections are logarithmic. One-slot terms are killed by projection.

For a connected terminal with v ordinary vertices, J of them exceptional, n total grade and l original marks, the estimate is
\[
                  O_L\left(\lambda^n R^{4-l}
                    (R/Q)^{2(v-1)}R^{-2J}\right).                 \tag{8}
\]
Indeed every free field costs R by the I cutoff and the I Gaussian maximum estimate, also on interpolation. The explicit G edges cost \(Q^{-2}\) each in first norm. Counting the two slots per edge proves (8). In a terminal covariance there are \(v-2\) edges and two variance derivatives, consuming two free fields with cost \(Q^{-2}\) from the two A factors. This gives the same count. Schur bounds use two counting norms along the marked path or between the mark and the derivative output. For a Gaussian scalar term one can also prove (8) after pairings, using \(O(R^2)\) for each extra G maximum entry and the original connecting edges as the tree.

For an insertion of the actual U and n,v,J counting only the other vertices, (8) changes to
\[
                     O_L\left(\Lambda\lambda^n R^{1-l}
                            (R/Q)^{2v}R^{-2J}\right).              \tag{9}
\]
Indeed an extra edge and one ordinary field slot are used, giving \(Q^{-2}R^{-1}\). If the variance derivative hits U itself, there is one fewer ordinary slot consumed. End the differentiated path with \(A_I(U')^*G_I\) as in NW §2. The loss is no larger since \(R<1\). Otherwise U uses its maximum bound on a leaf. Thus the true remainder is never tested on an auxiliary interpolation. For coordinates we always use \(\Lambda=\lambda^{5.95}\). For (9) in the preliminary Hessian use \(5.05\), or \(5.95\) under the joint expectation.

In this last convention there is one needed refinement. For \(n=1,l=2\) the term can only be an insertion into a direct cubic Hessian. It has no Poincaré derivative. Use the **maximum** bound \(5.95\) even preliminarily. This term is zero on two soft tests because their sum is below Q. All other two-mark stopped terms have \(n\ge2\). Since \(v\le n-3J\), the additional exponent in (9) is at least
\[
                         .88 n+.95(1-l)-1.54 J .
\]
For \(l=1,n\ge1\) it is at least .88. For \(l=2,n\ge2\) it is at least .67, even allowing a single exceptional vertex at grade four. It is at least \(-.07\) in the improved \(n=1,l=2\) case. Thus all stopped U insertions fit the claimed precisions.

For (8) the exponent at \(l=2\) is at least
\[
                             .88 n+2.02-1.54 J .
\]
At \(7\le n\le10\) this is at least 6.64 except possibly at \(n=8,J=2\). That case has only two exceptional vertices. No marked exceptional vertex can attach to another vertex, because its remaining frequency at one low mark is below Q, and at two marks it is constant in i. The same applies for coordinates, whose bound improves by .95. No larger grade can be the first above six, since each insertion has grade at most four and the initial covariance has grade at most eight.

### 6. Gaussian terms on I

The scalar terms through grade four are precisely the full formal coefficients at cutoff Q. To see this, work at fixed finite box with positive quadratic forms on disjoint frequency bands. Expand the numerator and denominator of the Gaussian integral formally. Wick expectations on H and I commute, and the H-normalization contributes its negative logarithm to the I potential. At each grade through four all its nonconstant terms are present in C and \(\mathcal H\), including the determinant exactly once. High vacuum constants have no derivatives and cancel in each normalized expectation. This verifies the claim also for the mixed traces and angular coefficients. In particular the formal one-loop derivative linear in a now costs \(O_L(\lambda^2dQ)\) by NA §4 at Q.

At grades five and six (8) suffices when \(J=0\), with smallest exponent 6.42. For one exceptional vertex at five, the coordinate exponent is at least 5.83 by (8), but there is an additional exact cancellation. The only possible coordinate configuration is a cubic marked once and the unmarked diagonal quadratic. Its two surviving legs must both be high I legs, since a single leg connecting a translation-invariant quadratic to a field below Q gives zero. The resulting Gaussian contraction is a constant projected out. For two marks the marked quadratic is also impossible. A direct cubic with two marks and one connecting line has only that line into the quadratic, whose second leg would then have to be a low field. Thus no term with \(J=1\) survives at five.

At six with \(J=1\), (8) suffices for the coordinate, and for arbitrary preliminary Hessian entries at cost \(O_L(\lambda^{5.76})\). For two soft marks we need a further saving. The quadratic B has no marks and both its legs are on I. A self-pair would disconnect it. Collapse its two lines to \(G_I B G_I\), up to interpolation scalars of modulus at most one. The collapsed edge satisfies
\[
              \|G_I B G_I\|_{2\to2}\lesssim_L R/Q^4,\qquad
              \sup_{i,j}|(G_I B G_I)_{ij}|\lesssim_L R .
\]
The second assertion uses the two column norms of \(G_I\), bounded by the normalized inverse-fourth sum up to logarithms. This step uses the signed matrix coefficient before taking absolute values.

If one grade-two vertex remains, it must be the quartic with two marks and two I slots. The collapsed self-edge costs \(O_L(R)\) by the maximum estimate. Otherwise two cubics remain, with one test on each since a pair of soft tests cannot feed an I leg at a cubic. A second line between the cubics gives cost \(O_L(R^3/Q^2)\) by taking its first norm, the maximum on the collapsed line and the two cubic factors. With a low field p at each cubic instead, use the operator estimate between the two vectors \(P_I S_3[h,p]\) and \(P_I S_3[k,p]\), each of second norm \(O_L(RQ)\). The price is again \(O_L(R^3/Q^2)\). Here \(3(.95)-2(1.01)=.83\). These exhaust the possible connections. No absolute first norm for the improved matrix B was used.

Together §§2–6 prove, with the same temporary hypothesis for the last two rows,
\[
 \begin{aligned}
 \|\Xi''-H_{\le4}^{H\oplus I}\| &\lesssim_L\lambda^{5.05}
                       &&\text{uniformly at fixed }p,\\
 \|E_M(\Xi'-C_{\le4}^{H\oplus I})\|_\infty
                                 &\lesssim_L\lambda^{6.05},\\
 E_M(\Xi''-H_{\le4}^{H\oplus I})|_{S,S}
               &=\lambda^6\mathfrak M^H_6|_{S,S}+O_L(\lambda^{6.05}) .
 \end{aligned}                                                      \tag{10}
\]
The direct error \(E_I U'\) uses (6) in the first row, and (7) after middle averaging in the third. The direct \(E_I U\) in the second row uses (7). This distinction is essential for the last two rows. The row for the mixed derivative after removing the displayed terms of NA (13) incurs only the additional mixed grade-four cost \(O_L(\lambda^2 dQ+\lambda^4 Q^2)\) by translation and NA (11). This fits \(o(\lambda dQ)\).

### 7. Last mean, mixed row and curvature

Here we close the temporary M hypothesis. One point about a maximum-norm inverse matters. Put \(T=-(W\beta_{H\oplus I})''(0)\) in the notation of NL, so the two-loop linear field term is \(\lambda^4T p\). This is a translation multiplier. At any dyadic M shell of scale s, NL (1) gives
\[
                     \|T(s)\|_{2\to2}\lesssim_L Q^2+d+s\lesssim s
\]
where the second comparison of the powers uses \(Q^2\ll r\). On that shell put \(B_s=\lambda^4 D^{-1}T\). The same proof works with \(Q_a^{-1}\) in FB §6. Use Parseval as there on **both** the first and second iterates. The shell rank is at most \(C(s/d)^4\). For a translation multiplier, the kernel first norm is at most the square root of this rank times its operator norm up to component constants, by Fourier normalization and Cauchy. Hence
\[
          \|B_s\|_{\infty\to\infty}\lesssim_L\lambda^4s/d^2,\qquad
          \|B_s^2\|_{\infty\to\infty}\lesssim_L\lambda^8/d^2=o(1).
\]
Apply \((I-B_s)(I-B_s^2)^{-1}\) to the shell inverse of D of first norm \(O_L(s^{-2})\). After summing the shells this gives
\[
         \|(D_M+\lambda^4T_M)^{-1}\|_{\infty\to\infty}
              \lesssim_L r^{-2}+\lambda^4/(d^2r)\lesssim_L r^{-2}.
                                                                    \tag{11}
\]
Here \(\lambda^4r/d^2\ll1\) by \(2.0025>2\sigma\). This argument does not require the first iterate small on every shell.

Use NA (15)–(20) in M at the temporary mean, with \(e=dQ,\ \eta=e/r\). The ratios \(r/\theta,e/r^2,e/\theta^2,\eta/\theta\) have positive powers \(1.0025-\sigma,\ \sigma-.995,\ 1.01-\sigma,\ .0075\). The general Hessian hypothesis and centered estimates from FB suffice. In particular the half-cutoff errors are negligible here. The projected mean equation keeps the two linear terms of (11) on the left and uses (10) on the right. Its maximum estimate before the factor \(O_L(r^{-2})\) is
\[
 O_L\left((dQ+\lambda^2 Q^2)\theta+\lambda Q(e+\theta^2)
       +\lambda^2(\theta Q^2+\eta Q^2+\theta^3)
       +\lambda dQ^2+\lambda^3Q^3+\lambda^4Q^3+
                  d^2 Q+\lambda^{6.05}\right).                     \tag{12}
\]
Indeed the projected Gaussian pair in the cubic is constant. The remaining pair and triple use NA (19)–(20). For grade four, after the linear mass has been retained, the nonlinear bare and one-loop terms cost \(\lambda^4 Q^3\) by NA (11) or NV (7). The angle changes are included in the stated \(\lambda dQ^2\) and \(d^2 Q\) allowances. All terms in (12) are \(o(\theta r^2)\) by powers. For example \(dQ\theta/(\theta r^2)\lesssim\lambda^{.005}\) and \(\lambda^{6.05}/(\theta r^2)\lesssim\lambda^{.044}\). Starting at z zero where translation gives zero mean, continuation closes the hypothesis with a power saving. Thus (10), hence (2), hold uniformly at every allowed z.

For the final variance use NA (22)–(26) with Q as upper frequency and the mixed row following (10) for NA (25). The error after restoring the factor \(\lambda^2\) is at most \(C\epsilon^2 d^2+O_L(\lambda^2(e+\eta\theta))\), with the second price strictly smaller by powers. On soft tests the fourth coefficient relative to the displayed terms of NA (13) costs
\[
                 O_L(\lambda^2dQ+\lambda^4(Q^2+r+d)+d^3)
                                =o(d^2)
\]
by NL, using the positive margin \(2.0025-2\sigma\) on the term with r. The mean cubic-order terms and the mixed trace are treated as in NA §8, with the three-band complement \(H\oplus I\) in place of the upper modes in that step. The full one-loop term after the variance subtraction uses the lower cutoff r, costs \(O_L(\lambda^2r^2)=o(d^2)\), and includes the log Jacobian just once. Consequently for a soft unit test h, \(d_h=\|D^{1/2}h\|\),
\[
      \Phi''[h,h]=Q_a[h,h]+\lambda^6\mathfrak M^H_6[h,h]
          +O((\epsilon+\epsilon^2)d_h^2)+o(d_h^2).
                                                                    \tag{13}
\]
The constants on the explicit \(\epsilon\) terms are those of NA §8 without logarithms. As \(d_h\gtrsim d\), the error of (2) has a power saving. This proves the conditional curvature implication.

### 8. Scope of the remaining signed input

**GAP within this calculation.** The separate coefficient estimate is at the **first cutoff** \(R=\lambda^{19/20}\), zero background and zero angle on the same finite periods, on projected external frequencies below r. An absolute \(O_L(1)\) coefficient bound at order six does not give \(o(\lambda^{2\sigma-2})\). A bound \(O_L(R^\kappa)\) with \(.95\kappa>.002\) suffices for the displayed range. At this cutoff the coefficient includes the fourth-degree Jacobian convention of NQ, the fifth derivative both as a direct term coupled to the cubic and as a covariance input, and the sixth derivative in the direct mean. In the inserted score recursion at zero x the grade-one direct Hessian has no high dependence for two soft tests. Thus an internal fifth score cannot contribute at six on that branch. The four corrections, with their signs, are displayed in NZ §11. Formula (13) is conditional on the cited estimates and gives no unqualified coverage, thermal bound or physical mass gap.
