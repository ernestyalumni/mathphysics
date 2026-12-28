# YM-SEED71qp. A second separated family and a size-independent conditional sign estimate

## Result

Use the one-bit Wilson experiment of SEED71qm with its actual initial levels \(H_0\), separated local messages Z with all public seeds, \(r=\lfloor\beta^{1/4}/16\rfloor\) and
\[
    2\le d\le\beta^\zeta,\quad 0<\zeta<1/33,\quad
    0<\eta<1/2-33\zeta/2 .
\]
Let \(r'=\lfloor r/16\rfloor\). Choose a deterministic second list R from the supplied initial tangents at odd multiples of d, satisfying the following conditions.

* Use the two end and in-facet margins of SEED71qm at radius \(r'\).
* Keep distinct second tails at maximum distance at least \(24r'\), and every second tail at distance **greater** than \(3r+3r'\) from every original transcript center.

Write \(H_0=(H_1,R)\), keeping **all** its other readings, and set \(H=(H_1,Z)\). For a reading G let \(\Pi(G)=E[E(S\mid G)^2]\). Fix \(K_0\ge2\) and put
\[
     \alpha'=C_{K_0,\eta}d^{21/2}\beta^{-1/2+\eta}\log^{9/2}(2\beta),
      \qquad \lambda=-\log(1-\alpha') .
\]
For large \(\beta\), \(\alpha'<1/2\). For \(0<\tau\le1\) take an independent public time T uniform on \([0,\tau]\). There are additional local messages \(A_T\) including T and their independent tape such that
\[
 \boxed{\displaystyle
      0\le \Pi(H,R,A_T)-\Pi(H,A_T)\le\lambda/\tau .}              \tag{1}
\]
The left side is the sum of squared posterior gains for **all** the actual R entries in any order after the extra messages. The error is independent of the number n of second sites. It does not bound their gain at H alone.

Use \(\tau=\sqrt\lambda\). For \(d=\lfloor\beta^{1/40}\rfloor,\ \eta=1/80\), the right side is \(O(\beta^{-9/80}\log^{9/4}(2\beta))\). The expected extra length beyond the public randomness is at most \(1+O(n\sqrt\lambda)\) bits. At the cut with \(H_1\) withheld we also have, with U as in SEED71qm,
\[
                       \Pi(\mathcal C,Z,A_T)\le U(k/10)^2 .        \tag{2}
\]
In particular the right side vanishes at \(k=\lceil50(1+6\beta)\log s\rceil\le s/2\). Section 5 keeps the cost of reattaching \(H_1\) in the sign bound.

## Labels

**Conjectured** pending independent review. **Source-claims** for the one-bit geometry, signed score estimates and threshold comparison. The PI suggested a second separated family with private edges and checked the nested Poisson and flagged-index construction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qi-sparse-separators SEED71qk-threshold-bits SEED71qm-blind-windows SEED71qo-signed-blocks
do
    git show d0fcdb273:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The original kernels at the second sites

The input to Z remains the original \(H_0\). At every second interior all of its raw arguments, including the local pins used to make the first flag, select the envelope and resolve the orientation, lie outside the closed \(3r'\) box. This follows from SEED71qm §2 and the strict interfamily separation. In particular none of the R links is an input to Z. No redesign of Z after withholding R is involved.

At each second site i let \(W_i\) be the raw radius-\(3r'\) separator and \(L_i\) the raw pins of \(H_1\) strictly inside it. The levels at multiples of \(2d\) are still supplied, all j rails are present, and both end margins ensure the low sole pivots are erased and unobserved. As in SEED71qi (3), at fixed \(H,(W_i)_i,S\) the law of R is the product of the true channels with \(P_i={\cal L}(R_i\mid L_i,W_i)\). Indeed no action factor crosses a pinned separator and the only interior pins are local raw links. All the remaining conditioned observations can be read from the exterior of the interiors and the fixed pins. This retains the dependence of the separators themselves on the sign and on Z.

Use spacing \(a=2d\) and the canonical coordinates of SEED71qm for each channel. The requisite two plaquettes on the preceding multiple of a lie strictly inside its box, in \(L_i\). At fixed \(L_i\) this change is invertible on the raw tangent almost surely. The common Gaussian \(\gamma_i\) from the tapered column in SEED71qo is defined by these pins and the deterministic pattern alone. For any fixed \(1<p<\infty\),
\[
              \|h^2(P_i,\gamma_i)\|_p\le C_p (2d)^9/\sqrt\beta .   \tag{3}
\]
Here and below one can use the inverse chart on the Gaussian side. To check the estimate, use SEED71qo §§2–3 with \(r'\) in place of r. The cutoff satisfies \(r'\asymp\beta^{1/4},\ 2d\le r'/16\) eventually, and \((2d)^2/r'\) still decays by a fixed power. The signed-current estimate operates within the original ordinary box. Freeze all the separators before integration by parts, since the moving support at this site is strictly within \(3r'\). Thus \(2D(P_i\Vert\gamma_i)\) is bounded by the conditional second moment of the same chart residual at these readings. The \(2p\) estimates in (9) of that note and the regular chart terms give the stated \(L^p\) bound. At the pole, use SEED71qh §4 with the conditional peak from mixing the one-link law and the ordinary exceptional probability \(Ce^{-c\beta/(2d)}\). This takes no full stereographic moment of order three or above. Finally \(h^2\le D\). Averaging is in the original Wilson law.

### 2. Thresholds and exceptional indices

Repeat the localized construction of SEED71qm §2 with \(a=2d\), replacing its first squared Hellinger threshold by
\[
                       b=\beta^\eta (2d)^9/\sqrt\beta .
\]
Keep the same cap test at spacing a. By (3) and fixed-order Markov with \(p>(K_0+2)/\eta\), and the SEED60 cap estimate in SEED71qk, each flag has probability at most \(q=\beta^{-K_0}\). Extrema at fixed \(L_i\) use all unflagged separator values, with an invariant dummy on an empty family. For the resulting upper and lower envelopes \(u_i,l_i\) on probability Haar, the cost \(\kappa_i=\int(\sqrt{u_i}-\sqrt{l_i})^2\) satisfies
\[
       \kappa_i\le C\big[a^{3/2}\log^{9/2}(2\beta)
                         (b+\beta^{-2K_0-12})+\beta^{-2K_0-9}\big]
                    \le\alpha' .                                \tag{4}
\]
This is the leverage bound SEED71qk (7)–(8) with the same analytic approximation space. Only the radius b changed. The actual tests still evaluate exact densities. The ordinary test at a site means the following. Sample v with density \((\sqrt{u_i}-\sqrt{l_i})^2/\kappa_i\) and z uniformly from the interval of allowed density values at v, and output the bit indicating whether the actual density exceeds z. Use a constant bit if \(\kappa_i=0\). The test coordinates use public seeds and local pins.

For any prior on the latent field supported on the good fiber, one such test made with probability \(\alpha'\) dominates one fresh raw observation in expected squared sign prediction. Indeed SEED71qk (4) bounds the gain of the raw observation by \(\kappa_i\) times the unconditional-test gain, which is nonnegative. The test is interpreted with known seeds and \(H_1\) at this comparison. This holds also under any posterior induced by independent previous tests of the same channel. At a flagged site use a public rejection index as in SEED71qk §5, with independent Haar proposals and uniforms and a uniform peak \(C\beta^{3/2}\). An index together with that fresh tape gives a sample from the correct channel and so dominates a fresh raw reading. The index itself can disclose more.

### 3. The extra observations and the shift estimate

For deterministic \(t\ge0\), \(A_t\) supplies all second flags and the following site data.

* On every unflagged site send one ordinary test bit for each arrival through time t of an independent rate-one Poisson process.
* On every flagged site send \(\lfloor t/\lambda\rfloor\) independent public rejection indices.

All generators use fresh independent public seeds, with no dependence on the actual R values at fixed \(H,(W_i)_i,S\). Use nested prefixes of the tapes. The public tape includes the clocks and sampling uniforms, and no field-dependent test arguments. Write \(F(t)=\Pi(H,A_t)\). It is nondecreasing and in \([0,1]\).

At each fixed t,
\[
                    \Pi(H,R,A_t)\le F(t+\lambda).                 \tag{5}
\]
For clarity, first condition on the clocks and test randomness used through t and the corresponding observations, leaving the unused increments independent. At fixed latent variables the actual R still has its original independent channels. The already sent observations are functions of the latent values and their own seeds. At a good site the new independent clock increment gives at least one test with probability \(1-e^{-\lambda}=\alpha'\). Keep the first if present. At a flag the number of new indices is exactly one. Replace the R channels by these new observations one site at a time, conditioning at each step on the previous transcript and all other sites' outputs in the current assignment. These other outputs use no fresh seeds of the current site. The arbitrary-posterior comparison of §2 applies each time, with the active local pins already in \(H_1\). For the good-site comparison the absence of a test is known and independent of the latent state conditional on its good flag. The remaining new tests can only increase the posterior square. This proves (5). Future unused tape is independent on the left and can be adjoined at either stage after the corresponding comparisons. In particular the proof averages the new test choices, without claiming domination at a fixed chosen threshold.

Integrate (5) at public T uniform on \([0,\tau]\). Since T is independent and known,
\[
\begin{split}
 \Pi(H,R,A_T)
 &\le \frac1\tau\int_0^\tau F(t+\lambda)\,dt\\
 &\le \Pi(H,A_T)+\lambda/\tau .
\end{split}
\]
The last inequality uses the two end integrals of length \(\lambda\) and \(0\le F\le1\). This proves (1) with the original R. In contrast to a probability bound on a single exception, the shift in (5) covers every site at once.

For bit lengths, the flag code and index code of SEED71qk give the upper bound
\[
     1+n\left[h_2(q)+\tau+Cq(\tau/\lambda)\log(2\beta)\right].
\]
The clocks and flags specify how many good bits are read. At \(\tau=\sqrt\lambda\) the bracket is \(O(\sqrt\lambda)\) by \(K_0\ge2\). No proposal cap or union bound is needed.

### 4. Keeping both window families on the same cut

Before supplying \(H_1\), all the extra messages including public seeds are gauge invariant at fixed tape on their raw radius-\(3r'\) windows, by the same oriented root frames and local kernels as for Z. The two families may share rail lines. Along any one line at most \(k/(10r)\) first centers touch it, by the end margins and separation. At most \(k/(24r')+1/2\) second centers touch it if \(k\ge12r'\), and fewer than one if \(k<12r'\). This follows since their longitudinal positions span at most \(k-12r'\). Each family uses at most \(6r+1\) or \(6r'+1\) steps per such window.

If \(k\ge12r\), the unavailable fraction is at most
\[
         \frac{6r+1}{10r}
          +\frac{6r'+1}{24r'}+\frac{6r'+1}{2k}<9/10
\]
eventually, since \(r'\le r/16\). When \(k<12r\) the first family is absent and the second alone leaves the required fraction. Thus SEED71qm (2) gives (2) of this note. The bound includes all flags of both families.

There are large legal second lists even for a maximal first packing. Suppose \(s/r,k/r\to\infty\). On the high time facet take \(x\in[k/4,3k/4]\) and each other in-facet spatial coordinate in \([s/4,3s/4]\). Keep one orientation of tangent at every odd multiple of d in x. All are in \(H_0\). At this distance from the boundary only first centers on that very facet can exclude them. Use the three-dimensional volume of this rectangle, denoted by V. There are \((1+o(1))V/(2d)\) candidates. The first centers close enough to exclude any have disjoint open cubes of maximum radius \(5r\) fitting in the rectangle enlarged by \(9r\). Their count is at most \((1+o(1))V/(10r)^3\). Each excludes at most
\[
             (1+o(1))(6r+6r')^3/(2d)
\]
candidates since \(d=o(r)\). The excluded fraction is thus below \(1/2\) eventually. Greedy selection at spacing \(24r'\) consumes at most \(C(r')^3/d\) candidates per choice. This leaves a valid list of size at least \(c s^2 k/r^3\). In particular (1) applies to lists exponentially large in \(\beta\) on the issued logarithmic family.

### 5. What is and is not paid at the endpoints

Use the actual \(m_f=E[S\mid B,D]\). Define
\[
      \Delta_1=E\big(E[S\mid H_1,Z,A_T]-E[S\mid\mathcal C,Z,A_T]\big)^2 .
\]
By SEED71qm (5), projection to the larger comparison and (1)–(2),
\[
 \begin{split}
  E m_f^2
      &\le\Pi(H_0,Z)+{\cal R}_{\rm after}\\
      &\le\Pi(H,R,A_T)+{\cal R}_{\rm after}\\
      &\le U(k/10)^2+\Delta_1+\lambda/\tau+{\cal R}_{\rm after}.
 \end{split}                                                       \tag{6}
\]
Here \({\cal R}_{\rm after}\) is the gain of all subsequent readings in the **original** Wilson order after the first tested raw list at \(H_0\). There is no simulation of that suffix at changed prefixes. The extra observations may increase \(\Delta_1\). The \(2d\) levels and the rest of the unremoved initial readings remain there.

## Not done / not checked

**GAP:** The count-independent error applies to the gain of R after the auxiliary tests. This does not give the same estimate at \(H_1,Z\) alone. No upper beyond the trivial budget is proved for \(\Delta_1\) or the full remaining suffix at physical size. For \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and \(\beta\) asymptotic to a positive multiple of \(\log(1/a_{\rm lat})\), the specified k fits eventually. The finite experiment precedes any further ordered returns. No continuum mass gap follows.

## Resume here

Seek a bound on the actual increments of \(H_1\) after the enlarged messages. Any further use of the same comparison must preserve the common private rail count and the support of both existing transcripts.
