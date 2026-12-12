# YM-R141 | Why the shear comparison leaves the Wilson cost unresolved

## Result

The same sheared Wilson integral can be built from an ordinary four-dimensional torus and from a long ring with three single-site directions.
The three-ratio expression \(J_m=K_m-E_m+a_{2m}\) retains the full unknown initial cost. Dropping the favorable term strengthens the target by \(a_{2m}\), at most \(12K_m^2\) when \(K_m\le1/45\).
For the defining \(\mathrm{SU}(d)\) representation the remaining ring cost tends to zero if \(0\le\beta\le C\log m\), with fixed \(d,C\).
For \(\mathrm{SU}(2)\) the two ring log ratios have size at least a constant times \(m^4\beta/(1+6\beta)^2\).
Separate nonnegative budgets for the magnitudes cannot supply the cancellation. There is no physical seed estimate in this reformulation.

## Labels

**conjectured** under the program's standard for paper arguments. The two companion proofs are `ledger/evidence/YM-R141/terminal.md` and `ledger/evidence/YM-R141/singleton.md`. The short and long sides below always use the same bare coupling, including in each comparison with a ring.

## Evidence

### 1. Edge labels and two presentations

Fix \(G=\mathrm{SU}(d)\), \(d\ge2\), in its defining representation. Use independent normalized Haar on all **positive** edge labels \((x,i)\) with \(x\) a site and \(0\le i<4\). The sites form a finite abelian group with distinguished displacements \(e_i\). A displacement can vanish, two displacements can coincide, and an edge can have the reversed endpoints of a different positive edge. Keep a separate field \(U_i(x)\) for each label. A traversal opposite to this label uses its inverse. The Wilson integral is
\[
 Z=\int e^{-\beta\mathcal S(U)}dU,\quad
 \mathcal S(U)=\sum_{x,\ i<j}
 P\big(U_i(x)U_j(x+e_i)U_i(x+e_j)^{-1}U_j(x)^{-1}\big),\quad
 P(W)=1-\Re\operatorname{Tr}(W)/d,\qquad \beta\ge0 .
 \tag{1}
\]
Reversing the order of the plane replaces the word by its inverse and preserves \(P\). In particular one can choose any time direction. A local gauge transformation acts on an edge by left multiplication at its source and inverse right multiplication at its target.

Let \(m\ge2\) be an integer, \(B=2m\), \(T=m,2m\) and \(N_T=TB^3\). Write \(O_T\) for the ordinary torus integral at \((T,B,B,B)\), and \(F_T\) for the ordinary torus integral at \((N_T,1,1,1)\). Define \(Y_T\) by (1) on the quotient of \(\mathbb Z^4\) with relations
\[
 T e_0=e_1,\qquad B e_1=e_2,\qquad B e_2=e_3,\qquad B e_3=0.       \tag{2}
\]
Reducing the coordinates in order gives representatives \(0\le x_0<T,\ 0\le x_i<B\) for \(i>0\). The map
\[
 x\longmapsto s=x_0+Tx_1+TBx_2+TB^2x_3\pmod {N_T}
\]
respects the relations and is bijective on these digits. In the first presentation a wrap adds one to the next digit, with any further carries. In the second, \(s\) lies on a ring of length \(N_T\), \(e_0\) moves one site, and the three directions of period one wrap by respective translations of
\[
                       T,\quad TB,\quad TB^2
\]
sites along the ring. The edge map sends \(U_i(x)\) to the label \((s,i)\) with its **same** group element. Every neighbor index in (1) goes to the corresponding translated site. This preserves the entire word and the product measure. Setting a singleton translation to zero later turns its edges into loops with independent group variables. It never deletes those edges or sets them to the identity.

### 2. The sign on every intermediate geometry

Let \(H\) be any finite abelian transverse group with three displacements \(h_i\). Add \(n\ge1\) time slices, wrapping the last by \(h\in H\). Write \((\tau_h X)_i(x)=X_i(x+h)\), and \(V(X)\) for the spatial part of (1) on the slice. With normalized product Haar on the spatial links, consider
\[
 \begin{split}
 D(X,Y)&=e^{-\beta(V(X)+V(Y))/2}\,
         \prod_{x,i} e^{-\beta P(X_i(x)Y_i(x)^{-1})},\\
 A(X,Y)&=\int D(X,g.Y)\,dg,\qquad
 (g.Y)_i(x)=g(x)Y_i(x)g(x+h_i)^{-1}.
 \end{split}                                                    \tag{3}
\]
The integration is over one gauge variable per site of \(H\). Taking these variables to be the time links gives precisely the mixed plaquettes of (1), with the spatial direction first. The next slice on the final step is \(\tau_h X_0\), so the target time-link factor at \(x+h_i\) is correct even on wrapping. Spatial half weights multiply into the full spatial action because translation preserves \(V\). In particular this derivation still works when \(n=1\) and the first and last slices are the same integration variable. No time link is integrated twice.

The real overlap \(\Re\operatorname{Tr}(XY^*)/d\) on a link is an inner product of matrix entries over \(\mathbb R\). Its exponential with nonnegative coefficient is a positive semidefinite kernel by the power series and tensor powers. Products and the two endpoint weights preserve this property. The kernel \(D\) is invariant under simultaneous gauge transformations of the arguments. Thus \(A\) equals the double gauge average of \(D\) with independent gauges at the two arguments and is positive semidefinite as well. Both kernels are continuous, strictly positive pointwise and invariant under simultaneous translation. These facts use only the displacement maps on \(H\), including when some \(h_i\) vanish or already encode other shifts.

Write \(A^n\) for kernel composition. Pointwise positive semidefiniteness holds for every power. For an even power use the inner product of the two half-path kernels. For an odd power greater than one place \(A\) between equal half-path kernels and use positivity of its quadratic form on functions, which follows by approximating integration by finite sums. Therefore
\[
 0< Z_h(n)=\int A^n(X,\tau_h X)dX
       \le\int A^n(X,X)dX=Z_0(n).                                \tag{4}
\]
Indeed the two diagonal entries in the kernel Cauchy inequality are equal by translation. For \(n\ge2\) the left integral is also the trace of \(A^n\) composed with a translation (up to inverting its sign according to the operator convention). Split into two Hilbert–Schmidt factors and integrate their product. In particular \(Z_0(n)=\sum_j\lambda_j^n\) with nonnegative eigenvalues. The trace formula at exponent one is unnecessary.

Here is the removal order for (2).

- Remove the \(e_0\) wrap first, with \(n=T\) and \(H\) presented by the last three relations. The wrap translates this actual \(H\) by \(e_1\), including all its internal carries. After removal the time circle is independent.
- Remove the \(e_1\) wrap next, with \(n=B\) and \(H\) the product of that independent time circle and the group generated by \(e_2,e_3\) with the last two relations. The translation is by \(e_2\).
- Remove the \(e_2\) wrap by \(e_3\) on the remaining product, again with \(n=B\).

At each step the displacements in the transverse group remain unchanged during the comparison. Removing a later carry first could change the meaning of an earlier wrap. In the **ring** presentation keep \(N_T\) fixed. Each singleton is a time direction with \(n=1\) over the same ring \(H\), with the long displacement and the two other singleton translations as transverse displacements. Set the chosen translation to zero, leaving both others at their current ring values. Continue in any order, without recomputing digit lengths from an intermediate lattice. Applying (4) gives
\[
            0<R_T=Y_T/O_T\le1,\qquad 0<S_T=Y_T/F_T\le1 .            \tag{5}
\]

### 3. An exact re-expression of a strengthened target

Define \(a_T=-\log R_T,\ b_T=-\log S_T\) and the costs
\[
 K_m=2\log O_m-\log O_{2m},\qquad E_m=2\log F_m-\log F_{2m}.
\]
Both costs are nonnegative by the positive spectrum formula in §2, with time lengths \(m\) and \(N_m\) respectively. Substitution gives the exact equality
\[
 \begin{split}
 K_m&= E_m + J_m-a_{2m},\\
 J_m&=b_{2m}-2b_m+2a_m
      =\log\frac{S_m^2}{S_{2m}R_m^2}
      =\log\frac{O_m^2 F_{2m}}{F_m^2 Y_{2m}} .
 \end{split}                                                     \tag{6}
\]
In particular \(Y_m\) cancels. Substituting \(S_m=Y_m/F_m\) and \(R_m=Y_m/O_m\) gives \(S_m/R_m=O_m/F_m\). The ratio still involves \(O_m^2\), and (6) reads \(J_m=K_m-E_m+a_{2m}\). For \(E_m\le U_m\) at any target \(q\),
\[
 \frac{S_m^2}{S_{2m}R_m^2}\le \exp(q-U_m)
 \quad\Longleftrightarrow\quad
 K_m+a_{2m}+(U_m-E_m)\le q .                                    \tag{7}
\]
The last expression in (6) only needs the sheared integral at the doubled length. The three-ratio expression uses only normalized shifts. It drops the favorable term \(-a_{2m}\), while retaining the positive \(2a_m\). Controlling only the two singleton ratios from above would give the wrong sign for the denominator. Both extra terms on the right in (7) are nonnegative. A proof of (7) would have to control the original cost together with this slack. The identity gives no independent smallness estimate.

For any two presentations \(P_0,P_1\) on the same labels, let \(\Delta=\mathcal S_1-\mathcal S_0\). Then \(Z_1/Z_0=\mathbb E_0 e^{-\beta\Delta}\), and
\[
 \log(Z_1/Z_0)=-\beta\int_0^1 \mathbb E_{\mathcal S_0+t\Delta} \Delta\,dt.
\]
Boundedness of the finite sums justifies differentiation. This gives signed action comparisons for each log in (6). The intermediate interpolating actions need no positivity assumption beyond real, finite Boltzmann weights. Unlike a projection onto a single symmetry sector, (6) retains every sector's contribution to the original integral. All cancellation estimates must be proved for the actual actions.

### 4. What is lost by dropping the fourth ratio?

For \(0\le K_m\le 1/45\) we claim
\[
             0\le J_m+E_m-K_m=a_{2m}\le12K_m^2.                   \tag{8}
\]
This is a conditional accuracy estimate, with no use of (8) to establish its own premise.

Insert the three wraps of (2) at \(T=B\) in the reverse of the removal order, beginning with the ordinary cube. After \(j\) insertions let \(A_j\) be minus the log ratio to the cube, so \(A_0=0,\ A_3=a_{2m}\). Before insertion \(j+1\), the chosen time axis still closes without shift. Shortening it to \(m\) gives a box whose remaining wraps can be removed by §2, yielding integral at most \(O_m\). For example at \(j=1\), the transverse group is \(\mathbb Z/B\times\mathbb Z/B^2\) with \(e_2\) wrapping by \(e_3\). After shortening \(e_1\), removing that one wrap gives \((B,m,B,B)\), whose integral is \(O_m\) by isotropy. At \(j=2\), remove the \(e_1\) wrap before the \(e_2\) wrap. In each case the doubled integral before the new insertion equals \(O_{2m}e^{-A_j}\). Hence the cost \(y\) in this new time direction satisfies \(0\le y\le K_m+A_j\).

Use the transfer \(A\) on that particular transverse graph. Its top eigenvalue is simple, with strictly positive eigenfunction invariant under translations. Indeed a real sign-changing maximizer of the Rayleigh quotient strictly improves upon taking its absolute value because \(A(X,Y)>0\), and the eigenfunction equation gives an everywhere positive version of a nonnegative maximizer. Orthogonality now rules out a second maximizer independent of the first. For \(p_i=\lambda_i^m/\sum_k\lambda_k^m\) in descending order,
\[
 p_1\ge\sum_i p_i^2=e^{-y},\qquad
 \frac{\sum_{i>1}p_i^2}{\sum_i p_i^2}\le e^y(1-e^{-y})^2 .
\]
The translation contributes exactly the top eigenvalue's full power to the shifted trace. Indeed \(\operatorname{Tr}(P_1\tau)=1\) for the top projection \(P_1\). In the remaining eigenbasis each diagonal entry of the unitary translation \(\tau\) has modulus at most one, giving \(|\operatorname{Tr}(A^{2m}(I-P_1)\tau)|\le\sum_{i>1}\lambda_i^{2m}\). Thus
\[
 A_{j+1}-A_j\le-\log(1-2e^y(1-e^{-y})^2)\le \tfrac52 y^2
                                             \quad(0\le y\le1/32).
\]
For the last inequality use \(e^y\le32/31,\ 1-e^{-y}\le y\) and \(-\log(1-z)\le z/(1-z)\). Inductively \(A_j\le4jK_m^2\). Indeed at step \(j+1\) with \(j\le2\), \(y\le K_m+4jK_m^2\le(1+4j/45)K_m\). The middle factor is \(1+4/45\), and the final factor gives \(y\le(1+8/45)K_m<1/32\) at the stated maximum and \(\tfrac52(1+8/45)^2<4\). This proves (8).

### 5. What the two endpoint estimates buy

For each \(\epsilon>0\), the first appendix gives a completely specified \(c_{d,\epsilon}>0\) such that
\[
       0\le E_m\le U_m
       =2e^{24\beta}\exp\{-c_{d,\epsilon}(8m^4-2)e^{-\epsilon\beta}\}.
                                                                    \tag{9}
\]
For \(0\le\beta\le C\log m\) with fixed \(C>0\), take \(\epsilon C<4\). Then \(U_m\to0\) uniformly over that interval. The proof uses the geometry of commuting triples in **the defining \(\mathrm{SU}(d)\) group** and gives no general compact-group extension.

For the defining \(\mathrm{SU}(2)\) group, the second appendix gives
\[
       b_T\ \ge\ \frac{N_T\beta}{40(224\,\mathrm e)^2(1+6\beta)^2}.
                                                                    \tag{10}
\]
An elementary upper bound on the mismatch is available. Changing (ordinary) wraps to (2) changes at most \(N_T(1/T+2/B)\) positive displacement locations. Changing the neighbor map in a direction at a site can affect at most three plaquettes based there, each price by at most two. The field labels in (1) are held fixed. Hence
\[
 a_T\le6\beta N_T(1/T+2/B),\qquad
 K_m\le12\beta B^3 .
\]
For the second inequality identify two copies of the short box with the two halves of the doubled box. Only the forward time neighbors at the two seams of \(B^3\) sites each change. It follows by (6) that
\[
   |b_{2m}-2b_m|\le 12\beta B^3+E_m+2a_m+a_{2m}.
\]
For the defining \(\mathrm{SU}(2)\) group with \(1\le\beta\le C\log m\), the two diverging contributions therefore cancel to relative error \(O((1+\beta)^2/m)\). The implied coefficient can be chosen absolute once \(m\) is sufficiently large depending on \(C\). Indeed (9) then gives \(E_m\le1\) and (10) is a lower bound on either magnitude. No matching upper bound on \(b_T\) of the scale in (10) has been proved. This relative estimate still allows an error of order \(\beta m^3\). In particular separate nonnegative budgets for the two magnitudes cannot prove a constant bound for (7). The argument establishes no fixed positive lower bound for the **signed** residual.

### 6. The physical quantifiers

For the application in YM-R56 fix a positive integer physical \(L\) **outside** the original ordered filter and put \(m=L\) times the mesh denominator. Use the family's own bare coupling at that regulator, common to all geometries. For any fixed \(0<\delta<1/45\), asking for \(J_m\le1/45-\delta\) means exactly asking for \(K_m+a_{2m}\le1/45-\delta+E_m\). Consider this condition together with \(0\le\beta\le C\log m\) frequently in that filter, assuming \(m\to\infty\) there. The filter has period index outside and mesh index inside. In the usual two integer indices this means arbitrarily large period indices each with arbitrarily far mesh indices satisfying the joint bound. Eventual smallness of (9) then gives \(K_m\le1/45\) on a frequent set. Every direction follows by relabeling the isotropic integral. Without the growth hypothesis, (7) still has the exact meaning displayed there, but \(U_m\) from (9) may make it vacuous as a test. Both formulations assume a strengthening of the sought estimate when the slack is positive. The original hypotheses on periods, realization and continuum attachment are unchanged.

### 7. Provenance and inspection

The background on sector weights and translated traces is `notes/YM-R12-symmetry-sectors.md` §§1–3. The undeformed positive kernel follows the same construction as `notes/YM-R54-unequal-wilson-transfer.md` and `ledger/evidence/YM-R54/GraphHeat.lean`. Section 2 above supplies its own argument for the intermediate geometries. For the target and index order see `notes/YM-R56-original-wilson-seed-to-band.md` and the YM-R56 paragraph of `notes/YM-O09-claude-series-review.md`. Read-only inspection from the plan folder used the following selections.

```sh
sed -n '1,66p' notes/YM-R12-symmetry-sectors.md
sed -n '1,22p' notes/YM-R54-unequal-wilson-transfer.md
sed -n '1,96p' ledger/evidence/YM-R54/GraphHeat.lean
sed -n '1,88p' notes/YM-R56-original-wilson-seed-to-band.md
sed -n '24,35p' notes/YM-O09-claude-series-review.md
```

## Not done / not checked

**GAP:** The signed upper comparison (7) at a fixed physical length remains open. Neither the logarithmic restriction on the running coupling nor the period and continuum hypotheses are established here. No lattice measurement, Lean verification, novelty claim or physical spectral conclusion is made.

## Resume here

For the three independent paper readings and factor checks see `notes/YM-R141r-review-record.md`. For progress on (7), seek a bound directly on the joint signed action integrals of §3 that removes the order-\(m^3\) seam estimate in §5.
