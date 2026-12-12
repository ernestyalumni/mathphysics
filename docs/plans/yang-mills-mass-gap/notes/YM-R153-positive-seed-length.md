# YM-R153 | A successful Wilson seed has a positive physical length

## Result

Fix **one family** with the return hypotheses in section 1. Write \(M=M_N\) for the mesh denominator and use the native coupling \(\beta(N,p)\) in
\[
 K_b=2\log Z_\beta(b,2b,2b,2b)-\log Z_\beta(2b,2b,2b,2b).
\]
There exist \(\eta>0\) and \(p_0\) such that
\[
 \forall p\ge p_0\ \exists N_0(p)\ \forall N\ge N_0(p)\ \forall b\in\mathbb N,\qquad
 512\le b\le\eta M_N\quad\Longrightarrow\quad K_b>1/17.              \tag{1}
\]
In particular the six-percent ratio of YM-R152 cannot hold in this window. There are variants for smaller integer blocks and a higher tolerance below. The length is in the units of the returned points. There is no numerical determination of \(\eta\).

This is a **necessary** scale bound. Besides the source hypotheses, it uses the identification of the normalized Wilson integrals, the paper trace argument for an infinite-dimensional transfer in YM-R149, and the finite folding and adjoint calculation in YM-R152 §2, including the time-link base shift. The stronger numerical corollary also uses YM-R138b. We do not assume that any seed exists. We use the public point and phase laws directly. The main argument requires neither a physical attachment nor a uniform bound on the field insertions.

## Labels

**conjectured** paper implication under the program's convention. **source-claims** for the linked November premises. The finite ratio estimate has its own **kernel-checked** record. No new kernel proof or measurement.

## Evidence

### 1. Quantifiers and hypotheses

Assume probability Haar, the normalized Wilson price and finite stencil and adjoint laws of YM-R152 §1. The native cube has even side \(2n=P_pM_N\) eventually, with physical period and mesh denominator tending to infinity in their own indices. This parity follows in a realization from \(4\mid P_p\) in the trajectory. If one keeps only the weaker point-limit record, require this evenness explicitly. The bare parameter is eventually nonnegative, as follows from positive logarithmic running. Use the same group, representation, price, normalized measures and parameter for every finite comparison. In particular assume the identification with the Wilson integrals of YM-R134L. There is no separate running on a test box.

Fix the lattice data and the fixed-period point table **before** the following request. For every strictly increasing sequence of period indices there is a further strictly increasing subsequence with the following properties.

* At each fixed period the approximating sites converge in readings at every fixed separated interior configuration along the **full inner mesh**. The resulting readings converge to the unselected table \(S\) along the returned periods. The limiting hierarchy may depend on the request and refinement.
* For this return use the public mixture, probability, continuity, full support and two-car train law with the genuine adjoint on microscopic words. The projection of tokens covers the grade-four centered trace of this return. Its selected two-point test satisfies
\[
 \lim_{r\downarrow0}r^8\log^2(1/r)\,\mathrm{traceTwo}(r)=a>0.       \tag{2}
\]
Here the two positions are on the time axis at \(-r/2\) and \(r/2\).

We require these assertions together for each refinement used. Only one such refinement per request is needed. Later references to limits on a return use the ordered filter of eventual returned periods followed by eventual mesh indices at that period. Its tails allow a different mesh threshold for every period. For example the conclusion does not rule out one exceptional mesh index at each period.

### 2. How failure survives refinement

If (1) fails, for every \(j\ge1\) choose \(p_j>p_{j-1}\) (arbitrary first index) with arbitrarily large \(N\) at that one period admitting
\[
 512\le b=b(j,N)\le M_N/j,\qquad K_b\le1/17.                       \tag{3}
\]
Request just these period indices. Write the returned ones \(p_{j_i}\). Each still has arbitrarily large mesh hits. Restrict the ordered filter to the hit set. It remains proper, since every tail intersects that set. Choose one such \(b\) at each hit. Then \(b/M_N\to0\) and \(n/b\to\infty\) on this restriction. We never pass a general frequent event through an arbitrary refinement. A procedure allowed to refine the mesh as well might lose every hit.

### 3. Factorization at any strictly positive separation

Let \(W\) be the normalized Wilson transfer on the target spatial side \(2n\), with unit positive leading vector \(\Omega\) and its rank-one projection \(P_o\). We use the paper trace identity proved by slicing in YM-R149 §1 and YM-R152 §2. The positive kernel is Hilbert–Schmidt at each regulator, gauge averaging preserves positive semidefiniteness, and the normalized eigenvalues lie in \([0,1]\). Set
\[
 q_*=\frac{1699}{100}\frac1{17}=\frac{1699}{1700}<1,\qquad
 \delta=\frac{425}{6796}q_*^{n/b}.
\]
At a hit with \(n\ge b\), wilson_ratio_wide at \(d=1/17\) implies
\[
 1\le\operatorname{Tr}W^n
 \le \frac{(\operatorname{Tr}W^n)^2}{\operatorname{Tr}W^{2n}}
 \le1+\delta .
\]
Thus \(\sum_{i\ne o}\lambda_i^n\le\delta\), \(Z'=\operatorname{Tr}W^{2n}\le1+\delta^2\), and for \(k=\lfloor sM\rfloor\) with **fixed** \(s>0\)
\[
 \|W^k-P_o\|\le\delta^{k/n}\le q_*^{k/b}\longrightarrow0.           \tag{4}
\]
The first inequality uses \(k>0\) eventually. The last limit follows from \(k/b\ge(s-1/M)j_i\). This does not require \(b\) itself to diverge.

For a fixed strictly positive-time word \(w\) use its folded kernel \(A_w\) of YM-R152 §§2–4 with width \(\ell_w M\) and \(v_w=A_w\Omega\). Include the empty word. For positive-time words \(u,v\) and any fixed \(s\ge0\), fold \(A=A_u^*W^{\lfloor sM\rfloor}A_v\) with total width \(h\). The proof of YM-R152 (4)–(5) needs only the trace tail tending to zero, not a fixed seed length. In detail, take \(D=W^M A W^{n-h-M}\). For every sufficiently large period this is defined, since \(h/M\) is bounded. By cyclicity and the Hilbert–Schmidt inequality the difference between the periodic moment and \(\langle\Omega,A\Omega\rangle\) is at most
\[
 \sqrt{Z'-1}\sqrt{\operatorname{Tr}(D^*D)/Z'} .
\]
The second factor stays bounded. Its square is the moment of the composite on a fixed physical interval and its reflected adjoint across a gap of two physical units. This whole list has separated limiting sites, also for \(s=0\), since the original words are in open positive time. After translation the near ends of the two copies are at \(+1,-1\). Only the unmarked closing gap grows with the period. Apply the fixed-period point assertion to the limiting singleton configuration in a sufficiently large patch and then the outer point assertion. This gives
\[
 \langle v_u,W^{\lfloor sM\rfloor}v_v\rangle\longrightarrow
 S(\theta u\,\tau_s v).
\]
Here \(\theta\) reverses the word, reflects time and applies starToken, and \(\tau_s\) translates time by \(s\). The case \(s=0\) with identical words bounds each norm. The empty word gives \(\langle\Omega,v_w\rangle\to S(w)\). Combining with (4),
\[
 S(\theta u\,\tau_s v)=\overline{S(u)}S(v),\qquad s>0.             \tag{5}
\]
All of this takes place on the one hit restriction. No uniformity in the words, in \(s\), or in the returned hierarchy is needed.

### 4. The public phase and trace contradiction

The unselected table is translation invariant on separated words. Indeed translate the finite sites by integer approximants to any fixed displacement. In sufficiently large patches the original and shifted points are interior, and the fixed-period assertion applies to both despite rounding. The finite expectations agree by translation of the links and product law. Take the ordered limits.

For any separated word \(w\) translate by a positive integer \(a_0\) so \(u=\tau_{a_0}w\) lies in positive time. For every integer \(j>2a_0\) its public train with first car adjointed and second car unmodified is, after a common translation by \(-a_0\), \(\theta u\,\tau_{j-2a_0}u\). By (5) its reading is \(|S(w)|^2\). Only **now** let \(j\to\infty\). The train law identifies the result with the integral of the squared modulus of the signature of \(w\). The mixture gives its mean \(S(w)\), so this continuous signature is identically \(S(w)\) by full support. This reasoning applies separately to every word. In particular the selected and unselected readings agree. No identification of two character spaces is used.

Take a token \(v\) projecting to the centered trace. At time \(r/4\) and spatial origin put the single-token word \(v_r\) with token \(v\), and \(u_r\) there with token starToken of \(v\). In (5) set \(s=r/2\). Involution and common translation by \(-r/4\) put the two **same** tokens at \(-r/2,+r/2\). Therefore
\[
 \mathrm{traceTwo}(r)=\overline{S(u_r)}S(v_r)\qquad(r>0).
\]
The right side is constant by translation invariance, in contradiction to (2). There is no assumption that the token is self-adjoint or that its unselected mean vanishes. This proves the conditional (1).

### 5. Consequences and checks

* For \(1\le b\le\eta M/512\), eventually in the same order one has \(K_b>1/45\). Otherwise axis symmetry gives the four-direction bound. Apply dyadic_cost at \(j=9\) to obtain \(K_{512b}\le1/45\), contradicting (1).
* Conditional also on the paper estimate YM-R138b, \(16384\le b\le\eta M/23\) implies \(K_b>61/1000\). Otherwise \(0\le K_b\le61/1000\) gives \(K_{23b}<1/17\). Both corollaries use the original \(\beta(N,p)\) throughout.
* For this bullet alone assume also the chamber realizations, with the reflected Gram law induced by the point reflections. Even without any seed, an unselected chamber realizing these point and Gram laws cannot be just the vacuum. That would imply (5) directly. In a selected chamber with the same adjoint Gram law and strongly continuous self-adjoint contraction semigroup \(e^{-tH}\), the trace plant at any positive time even has **unbounded** energy support. To see this, write \(x_r,y_r\) for the plants of \(v,\mathrm{starToken}(v)\) at \(+r/2\). Then \(\langle y_r,x_r\rangle=\mathrm{traceTwo}(r)\). If \(x_{r_0}\) had support in \([0,D_0]\), so would \(x_r\) for \(0<r<r_0\), since \(x_{r_0}=e^{-(r_0-r)H/2}x_r\) and the exponential is injective. On this interval the inverse multiplier is at most \(e^{r_0D_0/2}\). Thus both \(x_r\) and the projection of \(y_r\) onto this interval are uniformly bounded by that factor times their respective norms at \(r_0\). This contradicts (2). To transfer the assertion to physical vectors requires the same onto isometric attachment and heat identification. Unbounded support says nothing about the bottom of the positive spectrum.

### 6. Source audit

Use November pin c1bb5a5566b2bad9d593980d470439f815895317, paths under lean. These references locate the assumptions. No verification of the underlying construction is claimed.

* YangMills/Existence.lean lines 20–46 and Comparators/Existence/Solution.lean lines 27–74 specify the fixed family, full inner order and further volume indices. YangMills/FiniteVolume.lean lines 15–18 and 33–42 give the inner point tests. YangMills/WilsonLattice.lean lines 20–57 give the measure and positions. Use YangMills/CutoffTrajectory.lean lines 30–39 for periodFour in WilsonTrajectory, which is part of Realizes.
* YangMills/CorrelationHierarchy.lean lines 12–22, 117–134, 145–158 and 177–197 give the stencils, projection, mixture and the actual test with \(a=3\dim\mathfrak g/\pi^4\). YangMills/LatticeFields.lean lines 50–66 and 75–83 specify running, translation, adjoint and coverage. YangMills/Phases.lean lines 13–48 give the reflected trains. For the additional chamber claim see YM/OS/Flow.lean lines 94–106 and YM/OS/Dynamics.lean lines 57–61. For an onto map see the hypotheses and conclusion of YM/EveryPhase/Projection.lean lines 20–25.
* In the program ledger see YM-R134L/Realization.lean lines 120–135, YM-R134S/RawWilson.lean lines 19–35, YM-R56/WilsonDyadic.lean lines 28–42, YM-R57/IsotropicBox.lean lines 95–102 and the normalizations in notes/YM-A07A08s-seed-scales.md. The fixed multiplier 23 is from notes/YM-R138b-diagonal.md, with its separate review and scalar checks.

## Not done / not checked

GAP: a lower bound on lengths rules out using arbitrarily short scales. It gives no upper bound on the first successful length, hence no proof of a seed at any finite physical length. It is compatible with no successful length at all. The proof allows exceptional mesh indices depending on the period and gives no universality between different bare trajectories. Neither nontriviality nor the high-energy conclusion excludes arbitrarily small positive energies.

## Resume here

For an upper bound it would suffice to show that some block cost crosses the required threshold before a fixed physical length on arbitrarily fine meshes in each of an unbounded set of periods. Request that set as the volume sequence. The cost need not cross at the same integer block on every hit. Test the needed step from such variable blocks to a common physical length separately.
