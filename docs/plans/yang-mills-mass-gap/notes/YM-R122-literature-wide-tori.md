# YM-R122. Where YM-R118 and YM-R119 stand in the sources opened

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R122.md](../tasks/YM-R122.md). This note is an unreviewed draft. It compares the second versions of [YM-R118](YM-R118-wide-tori-area-law.md) and [YM-R119](YM-R119-limit-state-area-law.md) with pages opened in this session. Every quotation and address is in [sources.md](../ledger/evidence/YM-R122/sources.md). A page not listed there supports nothing. The seed stays open. Nothing below decides whether the seed holds, and nothing below is a mass gap.

## Result

The comparison is a reading of the opened pages and of the two notes. It is conditional on the seed wherever it uses a theorem of those notes.

1. **Chatterjee's area law.** In arXiv:2006.16229v5, \(G\) is a closed connected subgroup of \(U(n)\). Definition 2.3, exponential decay of correlations under arbitrary boundary conditions, asks for constants \(K_1,K_2\) depending only on \(G\), \(\beta\), and \(d\), such that on every cube and under every boundary condition, truncated correlations of local functions supported on single edges, with values in \([-1,1]\), decay as \(K_1e^{-K_2\mathrm{dist}}\). Theorem 2.4 states that this hypothesis implies unbroken center symmetry and Wilson's area law (2.3) for every Gibbs measure, when the Wilson loops are taken in a finite-dimensional irreducible unitary representation that acts nontrivially on the center. The constants \(C_1,C_2\) in (2.3) are not numerical. The HTML does not contain the phrase "strong mass gap". The slides opened in this session use that phrase for Definition 2.3, and they describe the usual mass gap as decay under one boundary condition.
2. **The seed, as used in the two notes, is not Definition 2.3.** YM-R119, Result item 6, does not treat boundary conditions other than periodic. Theorem 5 is a bound in the one periodic limit state \(\omega\), for separation in a coordinate direction, with rate \(\theta^{d/t}\). Theorem 4 is an area law in that same state, with coefficient \(1/(28t^2)\), for rectangles in coordinate planes. Neither statement quantifies over arbitrary boundary conditions on cubes.
3. **The method of Theorem 2.4 does not take Theorem 5, or a uniform bound on periodic costs, as its hypothesis.** The proof opened here couples two boundary conditions on a slab, concludes that the Gibbs measure on the infinite slab is unique, and only then obtains at least linear growth of the function \(V\) of Theorem 2.2. The periodic cost bound is the input of YM-R119, not of that coupling.
4. **Finite gauge groups separate ordinary decay from an area law.** Adhikari and Cao, Theorem 1.1, give exponential decay of covariances of conjugacy-invariant functions of Wilson loops in distant rectangles, for a finite group, at large \(\beta\), in one finite-volume measure. Chatterjee, arXiv:1811.09770v3, Theorem 1.1, and Forsström, Lenells and Viklund, Theorem 1.1, give a leading term \(e^{-c(\beta)\ell}\) for a loop of \(\ell\) edges in four-dimensional \(\mathbb Z_2\) and \(\mathbb Z_n\) gauge theory at large \(\beta\). For a rectangle the static potential extracted from that leading term tends to a constant as the time side tends to infinity. These statements were read separately. They were not combined into a single kernel-checked theorem.
5. **Surface tension and the vortex bound are different statements.** Pfister, display (1.4), defines the Ising surface tension as a limit of \(L^{1-d}\) times the logarithm of a ratio of partition functions with mixed and constant boundary conditions, for \(\beta>\beta_c(d)\). Lemma 1 of YM-R118 is an upper bound on the vortex free energy from a doubling cost \(Q\le\frac19\), in the trace class, conditional on that smallness. No statement of that lemma was found in the pages opened.
6. **A finite-volume criterion that was opened.** Theorem 5.1 of arXiv:2305.19371v3 says that one finite domain, with a contraction of Wasserstein distances between its Gibbs measures for every pair of boundary conditions, yields at most one limit Gibbs distribution for a translation-invariant lattice spin system. The hypothesis is not one inequality between periodic partition functions, and the conclusion is not an area law.

The statements of YM-R118 and YM-R119 that receive a verdict in Section 6 are labeled there. The remaining statements are listed under "Not done".

## Labels

| Statement | Label |
|---|---|
| Theorems 2.2 and 2.4, Definition 2.3, and display (12.1) of arXiv:2006.16229v5 | **source-claims** (HTML opened; the published journal body was not compared line by line) |
| The name "strong mass gap" for Definition 2.3 | **source-claims** (slides opened; absent from the article HTML) |
| Adhikari–Cao, Theorem 1.1; Chatterjee, arXiv:1811.09770v3, Theorem 1.1; Forsström–Lenells–Viklund, Theorem 1.1 | **source-claims** |
| Pfister, display (1.4); arXiv:2305.19371v3, Theorem 5.1 | **source-claims** |
| Items 2 and 3 of the Result, the comparison of hypotheses | a reading of the opened pages and of the two notes; **conjectured** as a paper comparison until a reviewer accepts it |
| Item 4, the static potential of the leading term | arithmetic on the opened displays; **conjectured** as a paper reading |
| The seed; an area law for \(SU(2)\) at weak coupling; uniqueness for boundary conditions other than periodic | not addressed (open) |

## 1. The theorem in Chatterjee

The article opened is arXiv:2006.16229v5. Section 2.1 fixes a closed connected subgroup \(G\subset U(n)\), a dimension \(d\ge 2\), and a coupling \(\beta\). The Wilson loop of a loop \(\ell\) is the character of a fixed finite-dimensional irreducible unitary representation \(\pi\), equation (2.2). Equation (2.3) is the area law \(|\langle W_\ell\rangle|\le C_1e^{-C_2\mathrm{area}(\ell)}\) for every rectangular loop, with \(C_1,C_2>0\) independent of the loop.

Definition 2.1 says that the theory has unbroken center symmetry if, for some slab thickness \(N\ge 1\), every Gibbs measure of the theory on that slab, under every boundary condition, is invariant under the center transforms defined there. Theorem 2.2 assumes that unbroken center symmetry, assumes that \(\pi\) acts nontrivially on the center, and concludes that for every Gibbs measure and every rectangle with side-lengths \(R\le T\), \(|\langle W_\ell\rangle|\le e^{-V(R)T}\) with \(V(R)\to\infty\) as \(R\to\infty\). The function \(V\) is not asserted to be linear.

Definition 2.3 is the decay hypothesis quoted in the Result. A local function supported on an edge depends only on the group elements of the edges that share a plaquette with it. Theorem 2.4 assumes Definition 2.3 and the same condition on \(\pi\), and concludes both unbroken center symmetry and the area law (2.3) for every Gibbs measure.

The proof of Theorem 2.4, as opened, first couples two boundary conditions on a finite slab that agree on the temporal faces. The coupling makes the probability that the two configurations differ on an edge decay exponentially in the distance of that edge from the spatial boundary. Sending the longitudinal size to infinity, the text concludes that each boundary condition on the infinite slab has a unique Gibbs measure, and therefore that center symmetry is unbroken. The same coupling gives exponential approach of a vertical chain variable to its mean in that Gibbs measure, and center symmetry forces the mean to vanish. The text then says that \(V\) has at least linear growth, and displays
$$
|\langle W_\ell\rangle|\le e^{(C_1-C_2 R)T}
$$
for rectangles with \(R\le T\). The rest of the section removes the term \(C_1 T\). The step that uses the center is Lemma 12.1: if a probability density on \(G\) is bounded above and below, the character of a representation that sends some central element to \(cI\) with \(c\ne 1\) is contracted. That step is false if the center acts trivially in \(\pi\).

The fundamental representation of \(SU(2)\) sends \(-I\) to \(-I\), so the group and the representation lie in the hypotheses of Theorems 2.2 and 2.4. The standard representation of \(U(1)\) also acts nontrivially on the center, and \(U(1)\) is a closed connected subgroup of \(U(1)\). The same two theorems therefore include four-dimensional compact \(U(1)\). The introduction of the article states that four-dimensional \(U(1)\) is not confining at weak coupling, attributing the statement to Guth and to Fröhlich and Spencer. Those articles were not opened. What the opened text supports is the author's attribution, together with the logical consequence inside his own theorem: if that attribution is correct, four-dimensional \(U(1)\) at weak coupling fails Definition 2.3. The theorem does not separate \(SU(2)\) from \(U(1)\) by any step of the argument. The separation, if it exists, is in whether Definition 2.3 holds.

The article HTML does not use the words "strong mass gap". The slides opened in this session give that name to exponential decay under arbitrary boundary conditions, and they say that the usual mass gap means decay under one boundary condition. The same slides say that a theory which is gapped and not confining must have some boundary conditions under which the correlations do not decay exponentially. That sentence is the author's account of the gap between the two hypotheses. It is not a theorem of the article.

## 2. Comparison with Theorems 4 and 5 of YM-R119

Theorem 5 of YM-R119, conditional on the seed at \(t\), bounds \(|\omega(fg)-\omega(f)\omega(g)|\) by \(\|f\|\,\|g\|\,\theta^{d/t}\) when \(f\) and \(g\) are local observables separated by \(d\) lattice steps in one coordinate direction. The state \(\omega\) is the periodic limit along dyadic boxes. Result item 6 of that note says that boundary conditions other than periodic are not treated.

Definition 2.3 asks for three things that Theorem 5 does not state. The decay holds on every cube under every boundary condition. The constants depend only on the group, the coupling, and the dimension. The observables are functions of the star of a single edge, and the distance is Euclidean distance between edge midpoints, in every direction. Theorem 5 is stronger in one respect that the definition does not use: the observables may depend on any finite set of links, including links of the transfer direction. A bound in one state, in coordinate directions, is the shape the slides call a usual mass gap. It is not Definition 2.3.

Theorem 4 of YM-R119, conditional on the seed and on Theorem 3 (d) of YM-R118, gives \(\omega(W(R\times T))\le\exp(-RT/(28t^2))\) for rectangles in coordinate planes, in the same state \(\omega\). The coefficient is numerical once \(t\) is fixed. There is no prefactor \(C_1\) left in the limit. The class of loops is the rectangles in coordinate planes, not every rectangular loop in every Gibbs measure. Equation (2.3) has the opposite pattern: an unspecified positive coefficient, every Gibbs measure, and every rectangular loop.

The seed is one inequality \(\kappa(t)\le\kappa_0\le\frac1{80}\) between periodic partition functions, in the normalization of the two notes. YM-R119 derives Theorem 5 from that inequality by the cost bound on dyadic cubes and the transfer factorization in one periodic state. The derivation does not produce a constant \(K_2\) that works for every boundary condition. No statement opened in the program's notes YM-R118 and YM-R119 asserts Definition 2.3. The comparison in this paragraph is a reading of those notes. It is not a search of every file in the repository.

The proof of Theorem 2.4 uses the arbitrary boundary conditions twice: once to couple them, and once to force the mean of the vertical chain variable to vanish in the unique slab state. A bound on the periodic doubling costs does not enter the coupling. Replacing Definition 2.3 by Theorem 5 removes the coupling step. Replacing it by the uniform periodic cost bound of YM-R112 likewise removes that step. The method, as opened, does not give Theorem 4 from Theorem 5 alone, and it does not give Theorem 4 from a uniform bound on periodic costs.

Theorem 2.2, which assumes unbroken center symmetry rather than Definition 2.3, yields only \(V(R)\to\infty\). The linear area law in the article is the conclusion of Theorem 2.4, after the coupling has upgraded \(V\) to linear growth. Unbroken center symmetry on slabs, in the sense of Definition 2.1, is not a statement of either note.

## 3. Decay without an area law, for finite groups

Theorem 2.4 excludes finite groups because \(G\) is connected. The following two statements were opened separately.

Adhikari and Cao, Theorem 1.1 of arXiv:2202.10375v3, fix a finite group and a finite lattice \(\Lambda\). For
$$
\beta\ge\frac1{\Delta_G}\bigl(114+4\log|G|\bigr),
$$
the covariance of two conjugacy-invariant functions of holonomies, supported in rectangles at \(\ell_\infty\)-distance at least \(L\), is at most
$$
4\bigl(4\cdot 10^{24}|G|^2\bigr)^{|B_1|+|B_2|}\,\|f_1\|_\infty\|f_2\|_\infty\,e^{-(\beta/2)\Delta_G(L-1)}
$$
under the single measure \(\mu_{\Lambda,\beta}\) of their display (1.3). Remark 1.2 includes functions of Wilson loops. The display does not say "for every boundary condition".

Chatterjee, Theorem 1.1 of arXiv:1811.09770v3, for four-dimensional \(\mathbb Z_2\) gauge theory and all sufficiently large \(\beta\), approximates the infinite-volume Wilson loop of a generalized loop by \(e^{-2\ell e^{-12\beta}}\), where \(\ell\) is the number of edges. Forsström, Lenells and Viklund, Theorem 1.1 of arXiv:2001.07453, give the same shape for \(\mathbb Z_n\), with leading factor \(e^{-\ell(1-\theta(\beta))}\) and \(\theta(\beta)\to 1\).

For a rectangle of sides \(R\le T\) in the \(\mathbb Z_2\) case, \(\ell=2(R+T)\), so the leading term is \(e^{-4(R+T)e^{-12\beta}}\). Then
$$
\limsup_{T\to\infty}\frac1T\log\bigl|e^{-4(R+T)e^{-12\beta}}\bigr|=-4e^{-12\beta},
$$
which does not depend on \(R\). In the sense of the paragraph after equation (2.2) of arXiv:2006.16229v5, a potential that tends to a finite limit as \(R\to\infty\) is not the growth \(V(R)\to\infty\) of Theorem 2.2. The leading term is a perimeter expression. The error term of Theorem 1.1 was not converted into a second potential. The arithmetic is on the leading term only.

These two displays sit in the same regime of large \(\beta\) and finite gauge group. One is decay of truncated correlations of functions of loops in distant regions, in one finite-volume measure. The other is a Wilson loop whose leading term does not produce a potential growing in the separation. The article of 2021 already says that finite gauge groups are believed to be gapped and not confining, and that the decay in the references it cites is not Definition 2.3. The displays opened here are consistent with that distinction. They are not a proof that Adhikari–Cao's measure fails Definition 2.3, because that definition was not checked for their measure.

## 4. Surface tension and the vortex free energy

Pfister, arXiv:0911.5232v1, display (1.4), defines the Ising surface tension at zero field and \(\beta>\beta_c(d)\), \(d=2,3\), by
$$
\tau(\mathbf n)=-\frac1{\beta\,|\pi(\mathbf n)\cap V|}\lim_{L\to\infty}L^{1-d}\log\frac{Z_{LL}^{\mathbf n}}{Z_{LL}^{+}},
$$
with mixed boundary condition \(\eta^{\mathbf n}\) against the constant plus boundary condition. The page says the limit is independent of the wall coupling once that coupling is at least the bulk coupling, and that \(\tau(\mathbf n)\) is the free energy of the planar interface. The existence of the limit is asserted for the Ising model below the critical temperature. The method indicated on the page is the ratio of partition functions with different boundary conditions, not a bound on a doubling cost of a periodic trace. Onsager's value and the proof of Abraham and Martin-Löf were not opened.

Lemma 1 of YM-R118 assumes \(Q=p_j(x)+\delta(D_jx)\le\frac19\) for a transverse direction and concludes
$$
\delta(D_j^{\,i}x)\le 2^{i-1}\Bigl(\delta(D_jx)+\tfrac3{10}Q^2\Bigr).
$$
The input is smallness of one periodic cost plus one vortex free energy. The output is an upper bound, linear in the number of doublings, with a quadratic error. Proposition 5 extends the bound past the width \(2w_k\), conditional on the seed, with a factor \(\max\{1,a/(2w_k)\}\max\{1,b/(2w_k)\}\). Pfister's \(\tau(\mathbf n)\) is a limit of a free-energy difference per unit area, for the Ising model, and it is not stated as a consequence of a doubling cost at most \(\frac19\). No display opened in this session states Lemma 1 or Proposition 5 of YM-R118.

The vortex free energy \(\delta=\log Z-\log Z^v\) is a ratio of two periodic partition functions, one of them twisted. Pfister's ratio compares two different boundary conditions of a spin system. The formal analogy is that both are logarithms of ratios of partition functions, and both are interpreted as free energies of a defect. The hypotheses, the class of models, and the conclusions differ as above. 't Hooft's 1978 article and the papers of Mack and Petkova were not opened. Their bibliographic line in Chatterjee's references was read. They support nothing in this note.

## 5. Finite-size criteria

Theorem 5.1 of arXiv:2305.19371v3, for a translation-invariant lattice spin system satisfying the regularity conditions (C1) and (C2) of that paper's Theorem 3.5, assumes that there exists one finite domain \(\Lambda_0\) such that for every pair of exterior configurations the Wasserstein distance between the two Gibbs measures in \(\Lambda_0\) is at most \(\sum_{k\notin\Lambda_0}r(k)\rho(\eta_k,\eta_k')\), with \(\frac1{|\Lambda_0|}\sum r(k)=\lambda<1\). The conclusion is that there is at most one limit Gibbs distribution with the stated moment bound.

The hypothesis quantifies over every pair of boundary conditions. It is not one inequality between two periodic partition functions. The conclusion is uniqueness of the infinite-volume Gibbs measure. It is not an area law, and it is not a rate \(\theta^{d/t}\) for a gauge theory. Corollary 3.11 of the same paper, under the one-point Dobrushin condition rather than under Theorem 5.1, gives an exponential bound on the Wasserstein distance between the marginals in a fixed window as the volume grows, for nearest-neighbor interactions. That corollary was read. It compares finite volumes with the same boundary condition and different outer boxes. It is a volume comparison for spin systems under a Dobrushin contraction, not the doubling estimate of Lemma 1 of YM-R119.

Dobrushin and Shlosman, 1985, is cited by this paper and by Chatterjee. The 1985 body was not opened. Martinelli and Olivieri were not opened. No finite-size criterion for percolation was opened.

What the opened criterion shares with the two notes is the shape "a condition checked in a finite volume has infinite-volume consequences". The condition that was opened is a contraction for all boundary conditions. The condition in the notes is one periodic cost. The consequences that were opened are uniqueness, and an exponential comparison of marginals under the one-point criterion. The consequences in the notes, conditional on the seed, are one periodic limit state, coordinate clustering, and an area law in that state.

## 6. Verdicts on the statements that were compared

Each verdict is restricted to the pages in `ledger/evidence/YM-R122/sources.md`.

| Statement | Verdict |
|---|---|
| YM-R119, Theorem 4, coefficient \(1/(28t^2)\), one periodic state, coordinate rectangles, conditional on the seed | No prior statement found in the sources opened. Theorem 2.4 has a different hypothesis and a different conclusion, as in Section 2. |
| YM-R119, Theorem 5, rate \(\theta^{d/t}\) in one periodic state | No prior statement of this bound found in the sources opened. The slides describe ordinary decay under one boundary condition; they do not state this rate or this state. A classical transfer-matrix reference for the same bound was not opened. |
| YM-R118, Theorem 3 and Corollary 4, the area law on the cubes with coefficient \(1/(28t^2)\) | No prior statement found in the sources opened. The same distinction of hypotheses as for Theorem 4 applies. |
| YM-R118, Lemma 1 and Proposition 5 | No prior statement found in the sources opened. Section 4 records the different Ising statement that was opened. |
| Definition 2.3 implies an area law, for connected \(G\subset U(n)\) with \(\pi\) nontrivial on the center | Known, as Theorem 2.4 of arXiv:2006.16229v5. |
| Exponential decay in one finite-volume measure implies an area law for a finite gauge group | Not supported by the pages opened. Section 3 records a decay theorem and a perimeter leading term in that regime, read separately. |

## Evidence

The addresses, the places, and the quotations are in `ledger/evidence/YM-R122/sources.md`. No program was run. The arithmetic in Section 3 is the identity
$$
\frac1T\log e^{-4(R+T)e^{-12\beta}}=-4\Bigl(\frac RT+1\Bigr)e^{-12\beta}
$$
for the leading term of the \(\mathbb Z_2\) display, followed by the limit \(T\to\infty\).

## Not done, not checked

- A classical reference for the doubling comparison of Lemma 1 of YM-R119. The digest YM-R04 records a volume comparison for the two-dimensional model of the October source. That manuscript was not opened, and the digest is not a substitute for it.
- The bodies of 't Hooft (1978), Mack and Petkova, Osterwalder and Seiler (1978), Göpfert and Mack (1982), Simon and Yaffe (1982), Dobrushin and Shlosman (1985), and Cao, arXiv:2001.05627.
- Martinelli and Olivieri, and a finite-size criterion for percolation or for the Ising model other than Theorem 5.1 of arXiv:2305.19371v3.
- A paper of Duminil-Copin on lattice gauge theory. The searches named in `sources.md` did not yield one that was opened.
- Forward citations of arXiv:2006.16229 beyond Adhikari–Cao, the \(\mathbb Z_n\) paper, and the finite-size paper opened here.
- The error term in the \(\mathbb Z_2\) Wilson-loop approximation, and whether Adhikari–Cao's measure satisfies Definition 2.3.
- Verdicts for Lemma 2 and Theorem 3 of YM-R119, and for Theorem 2 of YM-R118, beyond the area-law rows in Section 6.
- The published journal pagination of arXiv:2006.16229 was not checked against the HTML.

## Questions for a reviewer

1. Is the coupling step in the proof of Theorem 2.4 correctly described as unusable once the hypothesis is reduced to one periodic state?
2. Does the leading term \(e^{-4(R+T)e^{-12\beta}}\) already rule out \(V(R)\to\infty\), or must the error term of Theorem 1.1 of arXiv:1811.09770v3 be included before that conclusion?
3. Which classical transfer-matrix statement, if any, is Lemma 1 of YM-R119?

## Self-review

The comparison in Section 2 was checked against the quantifiers, not against a paraphrase. Definition 2.3, as opened, contains the words "any cube" and "any boundary condition". Theorem 5 of YM-R119, as printed in that note, is a bound for \(\omega\). The constant \(1/(28t^2)\) was not replaced by the unspecified \(C_2\) of equation (2.3). The group hypothesis was checked in both directions that the abelian filter requires: \(SU(2)\) in the fundamental representation meets the center condition, and so does \(U(1)\). Finite groups are outside Section 2.1 of the article, so they were not used as a counterexample to Theorem 2.4. They were used only as a separate regime in Section 3.

The static-potential limit was recomputed from \(\ell=2(R+T)\) and the factor \(2\ell e^{-12\beta}\) in the exponent. The limit does not depend on \(R\). The error term was left out of that limit, and the omission is stated in Section 3 and in the questions. The Ising display (1.4) was not described as an upper bound under a hypothesis \(Q\le\frac19\). Theorem 5.1 was not described as a periodic-cost criterion.

No numerical test was run. The only arithmetic is the potential limit above, which uses no model beyond the opened leading term.
