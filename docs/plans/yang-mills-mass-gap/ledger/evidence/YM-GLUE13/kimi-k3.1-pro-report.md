1. **Inequality (1): correct.** Write \(t=j-1-S\), and let \(B_W\) be the event that the pins of \(W\) are bad in at least one copy immediately before step \(j\).

   For a common block, the two representatives agree on the block after the update. For a cone block with good pins, conditioning on the past and applying (G*) gives the contribution
   \[
   \sum_{l\in\partial W}c_W(f,l)\,p_{j-1}(l).
   \]
   If the pins are bad in a copy but agree, the outcomes are equal. Thus only \(B_W\) with a differing pin requires the crude bound \(1\).

   If a pin differs immediately before step \(j\), deterministic propagation of the reachable set shows that some \(e\) with \(\operatorname{dist}(e,W)\le v\) satisfied \(Y_e\ne Y'_e\) after step \(t\). Moreover, conditional on the joint history through \(t\), each of \(Y\) and \(Y''\) has the future marginal law of its own heat-bath dynamics. For \(Y''\), this uses gauge covariance; the accumulated gauge transformations do not change good/bad status because the good sets are gauge invariant. Hence
   \[
   \Pr(B_W\mid\mathcal H_t)\le 2\tau .
   \]
   Taking a union over the possible \(e\)'s therefore bounds the bad contribution at \(f\in W\) by
   \[
   2\tau\sum_{e:\operatorname{dist}(e,W)\le v}p_t(e).
   \]
   No conditioning on the future event that a pin differs is needed.

   The step’s gauge transformations and gauge resets are supported at sites all of whose incident links lie in the relevant block. Consequently, they change no link outside that block, and \(p_j(f)=p_{j-1}(f)\) for nonupdated \(f\). These observations give exactly
   \[
   p_j\le M_kp_{j-1}+2\tau A_kp_{j-1-S}.
   \]
   Finally, the column sum of \(A_k\) at \(e\) is the total number of links in the relevant blocks, so \(\|A_k\|\le w\).

2. **Round iteration and induction: correct.** Expansion of (1), with the bad term at step \(i\) propagated through the remaining good-pin matrices, gives
   \[
   p_{nq+k}\le M_k\cdots M_1p_{nq}
   +2\tau\sum_{i=1}^kM_k\cdots M_{i+1}A_i\,
   p_{(n-s)q+i-1}.
   \]
   Taking column sums and using the definition of \(\Gamma\), including the empty product, yields the displayed estimate for \(N_{nq+k}\). The \(q\) bad-pin indices lie in the range defining \(B_{n-s}\), hence
   \[
   a_{n+1}\le\theta_*a_n+\eps B_{n-s},\qquad
   B_n\le\Gamma a_n+\eps B_{n-s}.
   \]

   The finite initialization through \(a_s\) is valid: all these quantities are bounded by the size of a finite structural cone, uniformly in the initial configurations. For \(n=s,s+1,\ldots\), the stated induction then gives
   \[
   B_n\le Ky^n(\Gamma+\eps y^{-s}b)=Kby^n,
   \]
   and
   \[
   a_{n+1}\le Ky^n(\theta_*+\eps y^{-s}b)\le Ky^{n+1}.
   \]
   At \(y=1\), the condition on \(y\) has left side \(\theta_*+\Gamma\eps/(1-\eps)<1\). Continuity therefore gives a \(y<1\), close to \(1\), satisfying both required inequalities. The induction as written assumes the intended \(s\ge1\).

3. **Remark (ii): correct.** Here \(c_W(l)=\sum_{f\in W}c_W(f,l)\). During the remaining lifetime of any link, the total weight of its possible children is at most \(\theta\), since those creation steps form a subset of the steps of one round.

   A nonzero chain surviving a complete round must undergo at least one creation in that round: the current link is eventually updated, its identity matrix element then vanishes, and at that same step it cannot instead act as a pin. Thus a chain surviving \(m\) rounds has \(g\ge m\) creations. Summing path weights generation by generation bounds the total weight of chains of length \(g\) by \(\theta^g\). Consequently,
   \[
   \|M^m\|\le\sum_{g\ge m}\theta^g=\frac{\theta^m}{1-\theta}.
   \]

4. **Lemma B: correct.** Put \(a=n/4\), and write \(r_\nu\) for the chosen residue \(x_\nu-\sigma_\nu\pmod n\), so \(a\le r_\nu<3a\). If \(d(f,l)<D=a-1\), then its initial-site displacement \(t\) satisfies \(t\le a-2\). Every endpoint coordinate has offset from the cube origin between
   \[
   r_\nu-t-1\ge1
   \quad\text{and}\quad
   r_\nu+t+1<n-1 .
   \]
   Thus both endpoints really do lie in the selected cube, and the link is updated at step \(\sigma\).

   A link belonging to one block of a step cannot be a pin of another block of that step: otherwise a plaquette containing those two links would meet both blocks.

   If every link on a surviving full-round chain stayed within distance \(D\) of \(l\), the link present at step \(\sigma\) would be updated there; it could neither persist nor serve as a pin. Hence some chain vertex has distance at least \(D\), and the triangle inequality gives \(\sum_i d(f_i,f_{i-1})\ge D\). Splitting the exponential in half, the sum for fixed creation steps is at most
   \[
   (CK)^g e^{-D/(2\xi)}.
   \]
   Summing over subsets of the 16 steps gives \((1+CK)^{16}e^{-D/(2\xi)}\). Omitting this geometric factor gives the stated bound on \(\Gamma\).

5. **Section 3 numerics: correct.** The condition \(\theta_*<1\) follows when
   \[
   16\log(1+CK)-\frac{n/4-1}{2\xi}<0,
   \]
   namely \(n>4+128\xi\log(1+CK)\). Also,
   \[
   \theta_*+\frac{\Gamma\eps}{1-\eps}<1
   \iff
   \eps<\frac{1-\theta_*}{1-\theta_*+\Gamma}.
   \]
   For fixed \(s\), \(w\) grows polynomially in \(n\), so the resulting requirement on \(\tau\) is indeed inverse-polynomial.

6. **Massless field: correct, with a small exposition repair.** At zero mass each update matrix is row stochastic, since harmonic extension with constant boundary value \(1\) returns \(1\); nonupdated rows contribute an identity row. Therefore \(M\) is row stochastic. On a finite compatible torus this immediately makes the average column sum \(1\), and periodicity gives the same conclusion for the periodic infinite-volume matrix. Hence its largest column sum satisfies \(\theta_*\ge1\). The proof should explicitly mention the finite-torus or periodic-average step: row stochasticity alone would not justify the column-average assertion for an arbitrary infinite matrix.
