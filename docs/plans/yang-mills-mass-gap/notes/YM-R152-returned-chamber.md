# YM-R152 | A six-percent return tested on the separated words themselves

## Result

Fix an original November return with the pointwise, local insertion, unselected chamber and attachment properties specified below. Suppose the same bare Wilson coupling gives (1) at a fixed length \(L\) frequently in the ordered return. On paper the unselected chamber embeds isometrically into the continuous time-evolution space of YM-R149. The fixed space is a line and the energy interval \(0<E<\log(100/99)/L\) is empty in the attached theory. The character space of this return is a singleton. **The frequent bound is open.** This implication uses the integral-operator trace calculation in YM-R149, the folding below and the matching of ledger and source Wilson laws. For the physical assertion retain the common native witnesses and attachment in YM-R152s. A bare public convergence record alone does not specify these data. No uniqueness between different returns follows.

## Labels

**conjectured** for this paper implication and for its application conditional on the indicated records. **source-claims** for the November construction. **kernel-checked** only for the earlier separately recorded finite ratio and numerical comparison. No new kernel proof of the folding, return, embedding or combined theorem.

## Evidence

### 1. What the input means

Use a fixed compact matrix gauge group with the given normalized trace price and probability Haar. At period index \(p\) and mesh index \(N\) write \(P=P_p\) for the physical period, \(M=M_N\) for the integer mesh denominator, \(2n=PM\) for the side in lattice steps, and \(\beta=\beta(N,p)\). The native side is even. Both \(P\) along the returned volume sequence \(p_k\) and \(M\) along the full mesh sequence tend to infinity. Fix an integer \(L>0\), \(m=LM\). The input on the **same** regulator is
\[
 \beta\ge0,\qquad 50 Z_\beta(m,2m)^2\le53 Z_\beta(2m,2m),           \tag{1}
\]
where \(Z_\beta(t,s)\) is on sides \(t,s,s,s\). Evaluate the two smaller boxes at \(\beta(N,p_k)\), not at separately tuned couplings. Require
\[
 \forall k_0\ \exists k\ge k_0\ \forall N_0\ \exists N\ge N_0
 \quad (1)\text{ at }(N,p_k).                                      \tag{2}
\]
This is frequency for the filter with eventuality given by all sufficiently large \(k\), then all sufficiently large \(N\) depending on \(k\). In particular \(n/m=P/(2L)\to\infty\). A base of tails is given by \(k\ge k_0,\ N\ge N_0(k)\). At each of the unboundedly many \(k\) with arbitrarily fine hits, any finite list of eventual mesh tests still leaves arbitrarily fine hits. One way to arrange the hypothesis before extraction is to enumerate an unbounded set of period indices, each with arbitrarily fine seed hits at the same \(L\), as the request. Every further volume refinement then retains this property if the full mesh is used. A general frequent set of pairs need not be retained by such a refinement. A diagonal of selected pairs is insufficient. For example \(\log M\le P\) is eventually false at every fixed period however large. Thus the example of polynomial heights under \(\log M=o(P)\) in YM-R151 does not apply here.

We use the following return properties.

* The law on the cube is precisely the Wilson law, with the indicated price. Insertions of each fixed microscopic token are continuous at a fixed regulator and depend only on bonds of a fixed finite stencil translated to its anchor. Translation is exact. For a fixed token the adjoint starToken (distinct in role from the reality operation conjugate) is eventually the conjugate under the lattice time reflection, including inversion of a reflected forward time bond with its base shifted by one.
* For a finite list of tokens and any fixed separated configuration in the interior of the period patch, the finite moment at approximating sites converges along the full mesh to the fixed-period reading. The latter tends along the returned periods to the **unselected** reading. In particular this is available at reflected configurations, including those with equal times on distinct spatial sites. These are all-separated-point statements, stronger than a generic-configuration limit.
* The unselected reading has a chamber with dense complex span of plants of strictly positive-time words, including the empty word. The plant of the empty word is the unit vacuum. The inner product is the reading of the reflected left word followed by the right word. Positive time translation of the right word gives the strongly continuous self-adjoint contraction semigroup. Spatial translations give the stated unitary action. For the final physical assertion use the resolution and attachment data in section 6.

There is no uniform bound on the inserted functions in these hypotheses. At a fixed regulator compactness gives finite bounds. The argument below needs only finitely many fixed, separated configurations for each matrix element and each fixed delay.

### 2. Folding an interval

On the same cube use the transfer \(T\) of YM-R149 and set \(W=T/\|T\|\). Write \(\Omega\) for its positive unit leading vector, \(P_o\) for the projection onto it, and \(Z'=\operatorname{Tr}W^{2n}\). Eventually \(512\le m\le n\). The finite inputs and normalization in YM-R149 §1 give, on (1),
\[
 \sum_{i\ne o}\lambda_i^n\le\delta=(425/6796)(99/100)^{n/m},
 \qquad 1\le Z'\le1+\delta^2.                                      \tag{3}
\]
In particular \(\delta\to0\) in the outer period, independently of the mesh threshold at each such period.

Take \(h>0\) consecutive time steps. A mark can use links of the entire interval, including the spatial links on its two endpoint slices and time links based at steps \(0,\dots,h-1\). Integrate the mark against the product of the \(h\) normalized step weights of YM-R151 §1, keeping the initial and final spatial fields fixed. This gives a kernel \(A(x,y)\), oriented from initial \(x\) to final \(y\), acting on functions by integration in \(y\). It is Hilbert–Schmidt at the fixed regulator. The unmarked kernel is \(W^h\).

Here are the finite identities used below. Splitting at an intermediate slice, one integrates the product of two kernels over exactly one copy of that slice. The two spatial half weights there multiply to the full spatial weight. Each time link belongs to exactly one step and every mixed plaquette is counted exactly once. This gives operator composition, including when the marks use common endpoint fields. Reversal takes a slice at offset \(i\) to \(h-i\), and a time bond at offset \(i\) to the inverse at \(h-i-1\). It reverses the sequence of slices and replaces each time bond by its inverse on the reversed step. Product Haar and the real step weights are invariant, by cyclicity and inversion of the real trace. A reversed conjugate mark therefore gives \(A^*\). Finally closing an interval by \(2n-h\ge1\) unmarked steps gives the normalized periodic reading
\[
 C(A)=\operatorname{Tr}(W^{2n-h}A)/Z'.
\]
These are Fubini and Hilbert–Schmidt trace pairings. There is no division by an insertion and no assertion that \(A\) is positive. One can evaluate local marks by assigning fixed values outside their support. The stencil condition makes the result independent of the extension.

### 3. The extra word fits a fixed physical patch

Let \(h/M\) converge to a finite number. For sufficiently large periods take \(b=M,\ c=n-h-b>0\), put \(D=W^b A W^c\), and define
\[
 J(A)=\frac{\operatorname{Tr}D^*D}{Z'}
     =\frac{\operatorname{Tr}(A^* W^{2b} A W^{2c})}{Z'}.
\]
The powers flanking \(A\) add to \(n-h\), so
\[
 \begin{split}
 C(A)-\langle\Omega,A\Omega\rangle
     &=\operatorname{Tr}[(W^n-Z'P_o)D]/Z',\\
 \|W^n-Z'P_o\|_{\rm HS}^2&=Z'-2Z'+(Z')^2=Z'(Z'-1),\\
 |C(A)-\langle\Omega,A\Omega\rangle|
     &\le\sqrt{Z'-1}\sqrt{J(A)}\le\delta\sqrt{J(A)} .                 \tag{4}
 \end{split}
\]
The projection here is rank one. In particular its coefficient is \(Z'\), not one. This avoids an additional error proportional to the unknown leading matrix element.

Suppose the mark is a product of finitely many fixed tokens at anchor sites with separated limiting coordinates. Assume they lie within the interval with their stencils, and their coordinates relative to the initial slice have finite limits. By section 2, \(J(A)\) is a single ordinary moment. Place the forward block on \([b,b+h]\) and its conjugate reflection on \([-b-h,-b]\). The near gap is \(2b\) and the closing gap \(2c\). The second set of tokens is the reflected adjoint list by the insertion rule. Each half is separated, and times in different halves differ by at least **two** in the chosen units. All anchors therefore converge to a single separated configuration in a fixed bounded region. Only the unmarked closing interval can grow macroscopically with \(P\).

For precision about this step, use the limiting coordinates themselves as a singleton compact set. For all sufficiently large periods it is strictly inside the period patch. The fixed-period clause gives a positive tolerance in position for any prescribed reading error. At that fixed period, increasing \(N\) puts the rounded coordinates within this tolerance. The limiting period reading has the asserted outer limit. This proves eventual boundedness of \(J(A)\) on the ordered filter, even if the allowable position tolerance depends on the period. It also proves convergence of \(C(A)\) to the corresponding unselected reading. For the empty mark both statements follow by normalization. No coincident square of a microscopic insertion, short-period moment hypothesis or exchange of limits is needed.

### 4. Mixed Gram entries at every delay

For a positive-time word \(w\), choose an integer \(\ell_w\) exceeding its last time by more than one, and use \(h_w=\ell_w M\) steps starting at zero. Round each coordinate once to a nearest multiple of \(1/M\), reducing indices modulo the lattice side. Use exact integer mirrors and translates of those chosen sites for all copies. The position map returns these coordinates on any fixed sufficiently large patch. Each nonempty word has a strictly positive minimum time. The finite stencil offsets therefore stay strictly inside the interval eventually. Finitely many distinct anchors stay distinct. Let \(A_w\) be its folded kernel, and \(v_w=A_w\Omega\). Extra unmarked steps on the far end do not change this vector. Use \(\ell_w=1\) for the empty word.

For \(u,v\) two such words and \(s\ge0\), put \(k=\lfloor sM\rfloor\). Use the single composite kernel
\[
 A=A_u^*W^k A_v,\qquad h=h_u+k+h_v .
\]
The middle gap can be zero. Viewed from the inner end of the left block, the anchors tend to the reflected \(u\) and the time translate of \(v\) by \(s\). They are separated even at \(s=0\). Translating the whole interval to start at zero changes no finite reading, and the anchors relative to that start have limits. Apply (4) to **this composite**. The doubled chain, read cyclically, is \(A_v^*,W^k,A_u,W^{2M},A_u^*,W^k,A_v,W^{2(n-h-M)}\). The two gaps of \(k\) steps may be absent. The finite list version of the adjoint condition follows by taking the maximum of finitely many cutoff thresholds. We obtain on the seed-restricted ordered filter
\[
 \langle v_u,W^k v_v\rangle\longrightarrow
 S(\theta u\,\tau_s v)=\langle [u],E(s)[v]\rangle.                  \tag{5}
\]
Here \(S\) is the unselected table, \([w]\) its plant, and \(\theta\) includes the token adjoint. One may evaluate \(C(A)\) with the plane at zero and \(J(A)\) with the translated placement in section 3. No covariance of the selected phase has been assumed.

In particular the norms of the \(v_w\) are eventually bounded by (5) with identical words at \(s=0\). Finite linear combinations are handled by expanding their inner products. No single common mesh threshold for infinitely many words is required. The empty word maps to \(\Omega\) and the mixed pairs with it give the scalar vacuum subtraction.

### 5. The continuous chamber and its translations

For the band alone, (5) on finite sums already suffices. Subtract the component in the leading line, using the empty word, and use \(\lambda_i^k\le q^{k/m}\) for \(i\ne o\), with \(q=99/100\). Pass to the limit at fixed delay and extend by continuity. This gives (6) below directly on the supplied chamber. Equivalently, two realizations with the same Gram readings are unitarily identified by matching plants on their dense spans. Translation of the plants identifies their semigroups. The auxiliary construction that follows gives an additional embedding, with a target that can depend on the ultrafilter.

Extend the ordered filter and the seed event to a common ultrafilter. In the Hilbert space of YM-R149 define \(J[w]=[v_w]\), using bounded representatives off an ultrafilter member for each word separately. At \(s=0\), (5) makes this a well-defined isometry on the plant span, extending to the chamber by density. Write \(B=[W^M]\) and \(\Pi=1_{(0,1]}(B)\). For \(s>0\), the uniform power comparison of YM-R149 gives
\[
 J^* B^s J=E(s).
\]
As \(s\downarrow0\), the two sides converge strongly to \(J^*\Pi J\) and the identity. Thus the image is in the continuous space \(\Pi\mathcal H\). The embedding actually intertwines. Indeed for \(x\) in the chamber,
\[
 \|(I-JJ^*)B^s Jx\|^2
   =\langle x,E(2s)x\rangle-\|E(s)x\|^2=0 .
\]
The closed image reduces every \(B^s\). It need not exhaust the continuous space or lie in the smaller bounded sector of YM-R150.

For a spatial displacement choose integer translates converging in the given units. The pullback on spatial slice functions is unitary, commutes with \(W\) and fixes \(\Omega\) by positivity and simplicity. Choose its sign so that translating the input links in a mark moves its anchors by the desired vector. The same computation of (5) with the translated right word gives compression of the limiting unitary to the chamber's spatial translation. Both are isometries, so the orthogonal residual again vanishes. On this image the spatial translations form the specified strongly continuous representation. This does not pass a rounding-dependent group law to the entire auxiliary space.

From (3) every nonleading eigenvalue satisfies \(\lambda_i^M\le(99/100)^{1/L}\). Consequently for every chamber vector \(x\) and \(s>0\),
\[
 0\le\langle x,E(s)x\rangle-|\langle\omega,x\rangle|^2
 \le (99/100)^{s/L}\big(\|x\|^2-|\langle\omega,x\rangle|^2\big).      \tag{6}
\]
The fixed space is exactly the vacuum line. Equation (6) could also be proved directly by applying the finite power bound to the finite linear combinations in (5).

### 6. One resolution and physical attachment

There are two checks on the phase assertion.

* In the unselected chamber the fixed space is a line, so its unital compression algebra is the scalars. The resolution bijection with characters gives one point. The normalized barycenter then identifies its separated readings with \(S\).
* For a public separated word \(w\), shift it by an integer \(a\) far enough into positive time. For integer \(j\ge2a\) the two-car train with first car adjointed and second unmodified is, up to a common translation, the Gram reading of this shifted word at delay \(j-2a\). Translation invariance of unselected readings follows also by translating the approximating lattice sites. Equation (6) shows that this train tends to the squared modulus of the unselected mean. The phase law identifies the limit with the mean squared modulus of the character readings. Their variance is zero by the mixture identity. Continuity and full support give equality at every character for each word, and separation by the signatures gives one character. In this proof the limit \(j\to\infty\) comes **after** the two ordered limits.

In the attached setting of YM-R26/BoundaryGap, boundary_band_from_mixed_words, take its \(t=L\) and \(q=99/100\). Its word premise is (6) at \(s=2L\). Therefore every \(b\ge0\) with \(b<\log(100/99)/L\) has zero attached energy projection on \((0,b]\). To see the content directly, equality of the separated readings identifies the Gram and heat forms in the selected and unselected chambers. The attachment maps the physical vacuum to the chamber vacuum isometrically and identifies diagonal heat forms with the physical energy Laplace integrals. A vector supported on \((0,b]\) is orthogonal to the vacuum and would have heat at \(2L\) at least \(e^{-2Lb}\) times its squared norm, strictly above the bound in (6) unless it vanishes. The estimate alone does not exclude spectrum at the upper threshold. See YM-R152s for the common witnesses and the distinction between the two maps.

### 7. Provenance and extent

Source paths in this paragraph are relative to the November pin c1bb5a5566b2bad9d593980d470439f815895317 under lean. The cited definitions specify the interfaces used here. We do not rerun that construction.

* The native assembly uses Comparators/Existence/Solution.lean lines 27–74 **with the strengthened choice predicate in YM-R152s §1**. The statement here applies to a matched return. It does not recover the hidden witnesses for the original unstrengthened choice. The witness, the inner mesh, the selected volume indices, the pointwise return and the unselected and selected records must be the ones used together there. YangMills/Existence.lean lines 20–31 and 41–46, FiniteVolume.lean lines 15–18 and 33–42 in that same directory, and YM/Extraction/Orders.lean lines 38–68 specify the order and the point tests. YangMills/WilsonLattice.lean lines 20–57, YangMills/PerturbativeMatching/NativeLattice.lean lines 12–23, YangMills/WilsonProof/WilsonBridge.lean lines 13–36 and YM/Lattice/Scale.lean line 69 give the finite conventions and native even side.
* YangMills/CorrelationHierarchy.lean lines 12–22 and YangMills/LatticeFields.lean lines 20–27 and 50–66 give the stencils, reflection, adjoints and translation. Under YangMills/WilsonProof/NativeSupport see IssuedRuns/FinalWilsonData.lean lines 40–61, IssuedBridge/OriginalAdjointTrain.lean lines 11–20 and IssuedBridge/OriginalUnselectedWords.lean lines 11–23 for the actual tokens and the unselected reading. YangMills/Phases.lean lines 13–48 and YangMills/CorrelationHierarchy.lean lines 124–134 give the train and mixture assertions.
* YM/Spec/Closed.lean lines 24–31 and 69–78, YM/Phase/Mixture.lean lines 25–58, 65–91 and 113–145, YM/Hilbert/Kolmogorov.lean lines 42–46, YM/Euclid/Words.lean lines 80–82 and 119, and YM/OS/Schwinger.lean lines 26–28 and 79–92 identify the unselected chamber and dense span. YM/OS/Flow.lean lines 94–106 and YM/OS/Dynamics.lean lines 57–61 specify both translations. The selected uniqueness field in the phase certificate is not used as an unselected uniqueness hypothesis.
* YM/EveryPhase/Pack.lean lines 117–132, YM/Fields/Spectrum.lean lines 103–106 and YM/EveryPhase/Projection.lean lines 35 and 91–100 give the attachment and heat identification. YangMills/WilsonProof/Hierarchy.lean lines 13–23 and PublicView.lean lines 30–49 identify the public action and projections. See also the program's ledger/evidence/YM-R26/ChamberGap.lean lines 120–152 and BoundaryGap.lean lines 91–102, and the common-parameter use in YM-O09/FinalBand.lean.

YM-G05 already draws the single-return phase consequence of scalar centering. YM-R56, YM-O09 and YM-O10 treat the earlier seed and its attachments. YM-R127 already removes the dyadic restriction on paper at log cost \(1/45\). The present argument uses the weaker numerical input \(\log(53/50)\) with a smaller guaranteed rate, an asymmetric placement of a doubled point word, and an intertwining isometry. The reflected norm idea is shared with YM-R42, YM-R48 and YM-R134S. This is not a first proof of a conditional transfer to a selected chamber.

## Not done / not checked

GAP: (1)–(2) are not established at any fixed physical length on the required return. All conclusions are conditional on the stated source properties and this seed. We have no new independent proof of the November existence result, no comparison of different returns, and no unconditional mass gap. The proof is on paper even where it uses an already checked theorem as input.

## Resume here

Check (4) directly against the original time-link conventions and formalize the passage from finite stencil products to the two closed moments. Keep the three notions of boundedness distinct, namely at a fixed regulator, for one separated returned moment, and uniformly over the cutoffs for the microscopic mark itself.
